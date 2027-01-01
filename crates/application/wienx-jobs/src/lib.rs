//! Calculation jobs.
//!
//! A job is one calculation: a directory of its own (`<jobs>/<id>/` with the manifest `job.json`, the
//! record of events `events.jsonl`, the output `log.txt` and the files of the calculation in `case/`),
//! and a process of its own, the engine started with `calculate case -events ../events.jsonl ...`.
//! The directory is the truth: the manager keeps nothing that is not in it, so jobs survive the
//! application. Nothing here knows any physics; what a job computes is decided by the options it is
//! given and done by the engine (`wienx-workflow`).
//!
//! States: `queued` → `running` → `completed` (the engine ended; its result, converged or not, is in the
//! record of events), `failed` (the engine could not go on), `cancelled` (by the user), `interrupted`
//! (the application ended first).
//!
//! A calculation that converged can be given more to do afterwards: a band structure, densities of states
//! ([`Manager::post_process`]). The job goes through the queue once more with the engine started as
//! `calculate case -events ../events.jsonl -post ...`, and is `completed` again whatever became of that step,
//! because the calculation itself is not touched; if the step was not done, the message of the job says why.

use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::BTreeMap;
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, MutexGuard};
use std::time::Duration;

/// What can go wrong.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// No job has this identifier.
    #[error("there is no job {0}")]
    NotFound(String),
    /// The request cannot be carried out as it is.
    #[error("{0}")]
    Invalid(String),
    /// A file or directory of the jobs cannot be used.
    #[error("{what}: {source}")]
    Io {
        /// What was attempted.
        what: String,
        /// The error of the system.
        source: std::io::Error,
    },
}

/// Result of this crate.
pub type Result<T> = std::result::Result<T, Error>;

fn io(what: impl Into<String>) -> impl FnOnce(std::io::Error) -> Error {
    let what = what.into();
    move |source| Error::Io { what, source }
}

/// The program that computes: started as `program arguments... calculate case ...` in the directory of the
/// calculation.
#[derive(Clone, Debug)]
pub struct Engine {
    /// The executable.
    pub program: PathBuf,
    /// Words before the command, such as `engine` if the application itself is the program.
    pub arguments: Vec<String>,
}

/// The state of a job.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum State {
    /// Waits for a free place.
    Queued,
    /// Its process runs.
    Running,
    /// The engine ran to its end.
    Completed,
    /// The engine stopped with an error.
    Failed,
    /// Stopped by the user.
    Cancelled,
    /// The application ended while the job was queued or running.
    Interrupted,
}

impl State {
    /// Whether the job will not change any more.
    #[must_use]
    pub fn is_final(self) -> bool {
        !matches!(self, State::Queued | State::Running)
    }
}

/// What is asked for.
#[derive(Clone, Debug, Deserialize)]
pub struct Request {
    /// The project the calculation belongs to.
    pub project_id: String,
    /// A name for the list.
    pub name: String,
    /// The text of the WIEN2k struct file to start from.
    pub struct_file: String,
    /// Options of the initialisation, as on the command line of `wienx init`.
    pub init_options: Vec<String>,
    /// Options of the cycle, as on the command line of `wienx scf`.
    pub scf_options: Vec<String>,
    /// Whether the engine first finds the conventional cell and the equivalent atoms (`sgroup`).
    #[serde(default)]
    pub find_symmetry: bool,
    /// With `find_symmetry`: the tolerance with which the symmetry is found before positions and cell are
    /// made exact for it; without it the structure must be exact to the tolerance of WIEN2k.
    #[serde(default)]
    pub symmetry_tolerance: Option<String>,
    /// For an antiferromagnet whose spin down follows from spin up: the operation between the spins, a
    /// translation `X,Y,Z` or the rows `R R R T; R R R T; R R R T` (`wienx calculate -afm`).
    #[serde(default)]
    pub spin_operation: Option<String>,
    /// Whether the struct file was written from the structure of the project.
    #[serde(default)]
    pub from_structure: bool,
    /// Whether the engine sets the sphere radii from the neighbour distances first.
    #[serde(default)]
    pub set_radii: bool,
    /// Number of threads of the engine; `None` leaves the choice to it.
    pub threads: Option<u32>,
    /// The settings as they were asked for, before they became options of the engine: kept so that another
    /// calculation can be started with the same ones. Not read by the manager.
    #[serde(default)]
    pub settings: Option<serde_json::Value>,
    /// With it the band structure follows a cycle that converged: the options of `wienx bands`.
    #[serde(default)]
    pub bands_options: Option<Vec<String>>,
    /// With it the densities of states follow a cycle that converged: the options of `wienx dos`.
    #[serde(default)]
    pub dos_options: Option<Vec<String>>,
    /// With it the optical spectra follow a cycle that converged: the options of `wienx optics`.
    #[serde(default)]
    pub optics_options: Option<Vec<String>>,
    /// With it the calculation is a series of volumes with the fit of the equation of state: the options
    /// `-volumes …` of `wienx calculate`, with `-eos`, `-refine` and `-vtol` if given. A series of ratios c/a
    /// is carried here too: `-coa …` with `-refine` and `-ctol`.
    #[serde(default)]
    pub volume_options: Option<Vec<String>>,
    /// With it the atomic positions are optimized, at every volume if the calculation is a series: the
    /// options `-positions …` of `wienx calculate`, with `-fmax`, `-steps`, `-maxstep`, `-fix` and `-fixz` if
    /// given.
    #[serde(default)]
    pub position_options: Option<Vec<String>>,
    /// With it the calculation has an orbital potential (Hubbard U): the options `-hubbard …` and `-dc …` of
    /// `wienx calculate`.
    #[serde(default)]
    pub hubbard_options: Option<Vec<String>>,
    /// With it the calculation is one of phonons: the options `-phonons …` of `wienx calculate`, with
    /// `-displacement`, `-qmesh`, `-tmax`, `-born` and `-epsilon` if given.
    #[serde(default)]
    pub phonon_options: Option<Vec<String>>,
}

/// What a calculation that has converged is asked to do afterwards.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Post {
    /// The options of `wienx bands`, if a band structure is asked for.
    pub bands_options: Option<Vec<String>>,
    /// The options of `wienx dos`, if densities of states are asked for.
    pub dos_options: Option<Vec<String>>,
    /// The options of `wienx optics`, if optical spectra are asked for.
    #[serde(default)]
    pub optics_options: Option<Vec<String>>,
}

impl Post {
    /// What is asked for, as the subject of a sentence with its verb.
    fn subject(&self) -> &'static str {
        match (&self.bands_options, &self.dos_options, &self.optics_options) {
            (Some(_), None, None) => "the band structure was",
            (None, Some(_), None) => "the densities of states were",
            (None, None, Some(_)) => "the optical spectra were",
            (Some(_), Some(_), None) => "the band structure and the densities of states were",
            _ => "what was asked for after the calculation was",
        }
    }
}

/// The manifest of a job, `job.json`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Job {
    /// Identifier, also the name of the directory.
    pub id: String,
    /// The project it belongs to.
    pub project_id: String,
    /// Name given by the user.
    pub name: String,
    /// State.
    pub state: State,
    /// Why it failed or was interrupted, or why it waits in the queue for memory; empty otherwise.
    pub message: String,
    /// When it was submitted (RFC 3339, UTC).
    pub created_at: String,
    /// When its process started.
    pub started_at: Option<String>,
    /// When it reached a final state.
    pub finished_at: Option<String>,
    /// Options of the initialisation.
    pub init_options: Vec<String>,
    /// Options of the cycle.
    pub scf_options: Vec<String>,
    /// Whether the engine finds the conventional cell and the equivalent atoms first.
    #[serde(default)]
    pub find_symmetry: bool,
    /// The tolerance for rounded positions, if the structure is made exact for its symmetry.
    #[serde(default)]
    pub symmetry_tolerance: Option<String>,
    /// The operation between the spins of an antiferromagnet, if the calculation uses it.
    #[serde(default)]
    pub spin_operation: Option<String>,
    /// Whether the struct file was written from the structure of the project.
    #[serde(default)]
    pub from_structure: bool,
    /// Whether the engine sets the sphere radii first.
    #[serde(default)]
    pub set_radii: bool,
    /// Threads given to the engine.
    pub threads: Option<u32>,
    /// The options of the band structure that follows the cycle, if one was asked for; after a band structure
    /// made later, the options of that one.
    #[serde(default)]
    pub bands_options: Option<Vec<String>>,
    /// The options of the densities of states that follow the cycle, if they were asked for; after densities
    /// of states made later, the options of those.
    #[serde(default)]
    pub dos_options: Option<Vec<String>>,
    /// The options of the optical spectra that follow the cycle, if they were asked for; after spectra made
    /// later, the options of those.
    #[serde(default)]
    pub optics_options: Option<Vec<String>>,
    /// The options of the series of volumes, if the calculation is one (`wienx calculate -volumes …`).
    #[serde(default)]
    pub volume_options: Option<Vec<String>>,
    /// The options of the optimization of the atomic positions, if the calculation does one
    /// (`wienx calculate -positions …`).
    #[serde(default)]
    pub position_options: Option<Vec<String>>,
    /// The options of the orbital potential, if the calculation has one (`wienx calculate -hubbard …`); what
    /// follows a converged calculation gets them too.
    #[serde(default)]
    pub hubbard_options: Option<Vec<String>>,
    /// The options of a phonon calculation, if the calculation is one (`wienx calculate -phonons …`).
    #[serde(default)]
    pub phonon_options: Option<Vec<String>>,
    /// The settings the calculation was asked for with, as they were given (calculations made before these
    /// were kept have none). What ran is in the options above; these are for starting another one alike.
    #[serde(default)]
    pub settings: Option<serde_json::Value>,
    /// While the job is queued or running only for what follows a converged calculation: what was asked for.
    #[serde(default)]
    pub post: Option<Post>,
    /// How many times the engine was started only for what follows the calculation.
    #[serde(default)]
    pub post_runs: u32,
    /// Process identifier while running.
    pub pid: Option<u32>,
    /// Exit code of the engine, once it has ended by itself.
    pub exit_code: Option<i32>,
    /// How many times the job was continued after it had ended before its time.
    #[serde(default)]
    pub continued: u32,
    /// Whether the user asked the running job to end after the iteration it is in.
    #[serde(default)]
    pub stop_requested: bool,
    /// Seconds its process ran in earlier runs, before it was continued.
    #[serde(default)]
    pub elapsed_seconds_earlier: f64,
    /// What its process used, as last measured; `None` if it never ran long enough to be measured.
    #[serde(default)]
    pub usage: Option<Usage>,
    /// How many times the job was ended and put back in the queue because the memory did not suffice.
    #[serde(default)]
    pub displaced: u32,
}

/// What the process of a job used, measured by the manager from `/proc` while it runs: the processor time
/// ten times a second and once more when the process has ended (so it is that of its whole life), the memory
/// about twice a second (the peak is the kernel's own figure at the last measurement, so a rise in the last
/// half second can be missing).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Usage {
    /// Processor time of all threads in seconds, user and system, all runs of the job together.
    pub cpu_seconds: f64,
    /// The part of `cpu_seconds` from runs before the job was continued.
    #[serde(default)]
    pub cpu_seconds_earlier: f64,
    /// The largest resident memory of its process in bytes, over all runs.
    pub peak_memory_bytes: u64,
    /// Resident memory now; `None` when the process does not run.
    pub memory_bytes: Option<u64>,
    /// Threads of the process now; `None` when it does not run.
    pub live_threads: Option<u64>,
}

impl Job {
    /// Whether the calculation can go on from what it left: it was ended before its time (by the user, by
    /// the end of the application or by an error), or it used all its iterations without converging.
    #[must_use]
    pub fn can_continue(&self) -> bool {
        match self.state {
            State::Interrupted | State::Cancelled | State::Failed => true,
            State::Completed => self.exit_code == Some(1),
            State::Queued | State::Running => false,
        }
    }

    /// Whether a band structure or densities of states can be made now: the calculation has converged and
    /// nothing of it is queued or running.
    #[must_use]
    pub fn can_post_process(&self) -> bool {
        // a phonon calculation leaves a displaced supercell behind: its bands are not those of the crystal
        self.state == State::Completed
            && self.exit_code == Some(0)
            && self.post.is_none()
            && self.phonon_options.is_none()
    }

    /// Seconds the process of the job has run, all its runs together: until now while it runs, until its
    /// end afterwards; `None` if it never started.
    #[must_use]
    pub fn elapsed_seconds(&self) -> Option<f64> {
        let earlier = (self.continued > 0 || self.post_runs > 0).then_some(self.elapsed_seconds_earlier);
        match self.this_run_seconds() {
            Some(now) => Some(now + earlier.unwrap_or(0.0)),
            None => earlier,
        }
    }

    /// Seconds of the run that began last.
    fn this_run_seconds(&self) -> Option<f64> {
        let parse = |t: &str| time::OffsetDateTime::parse(t, &time::format_description::well_known::Rfc3339).ok();
        let start = parse(self.started_at.as_deref()?)?;
        let end = match &self.finished_at {
            Some(t) => parse(t)?,
            None => time::OffsetDateTime::now_utc(),
        };
        Some((end - start).as_seconds_f64().max(0.0))
    }

    /// Back in the queue, to be continued or for what follows the calculation (`post`): the figures of the
    /// run that ended are kept as those of earlier runs.
    fn requeue(&mut self) {
        self.elapsed_seconds_earlier += self.this_run_seconds().unwrap_or(0.0);
        if let Some(usage) = self.usage.as_mut() {
            usage.cpu_seconds_earlier = usage.cpu_seconds;
            usage.memory_bytes = None;
            usage.live_threads = None;
        }
        self.state = State::Queued;
        self.message = String::new();
        self.started_at = None;
        self.finished_at = None;
        self.exit_code = None;
        self.pid = None;
        self.stop_requested = false;
        if self.post.is_some() {
            self.post_runs += 1;
        } else {
            self.continued += 1;
        }
    }

    /// Record how a run ended. A run for what follows a converged calculation leaves the job `completed`
    /// as it was, with the reason in its message if that step was not done.
    fn settled(&mut self, mut state: State, message: &str, mut exit_code: Option<i32>) {
        let mut message = message.to_string();
        if let Some(post) = self.post.take() {
            let subject = post.subject();
            if state == State::Completed && exit_code == Some(0) {
                self.bands_options = post.bands_options.or(self.bands_options.take());
                self.dos_options = post.dos_options.or(self.dos_options.take());
                self.optics_options = post.optics_options.or(self.optics_options.take());
                message = String::new();
            } else {
                message = match state {
                    State::Cancelled => format!("{subject} cancelled"),
                    State::Interrupted => format!("{subject} not made: the application ended first"),
                    _ if message.is_empty() => format!("{subject} not made: the engine ended before its time"),
                    _ => format!("after the calculation had ended, {subject} not made: {message}"),
                };
            }
            (state, exit_code) = (State::Completed, Some(0));
        }
        self.state = state;
        self.message = message;
        self.pid = None;
        self.exit_code = exit_code;
        self.stop_requested = false;
        if let Some(usage) = self.usage.as_mut() {
            usage.memory_bytes = None;
            usage.live_threads = None;
        }
        self.finished_at = Some(now());
    }

    /// Take a measurement of the process into the figures of the job.
    fn measured(&mut self, now: wienx_resource::ProcessUsage) {
        let earlier = self.usage.as_ref().map_or(0.0, |u| u.cpu_seconds_earlier);
        let peak = self.usage.as_ref().map_or(0, |u| u.peak_memory_bytes);
        self.usage = Some(Usage {
            cpu_seconds: earlier + now.cpu_seconds,
            cpu_seconds_earlier: earlier,
            peak_memory_bytes: peak.max(now.peak_memory_bytes),
            memory_bytes: Some(now.memory_bytes),
            live_threads: Some(now.threads),
        });
    }
}

/// What the record of events says about a job.
#[derive(Clone, Debug, Default, Serialize)]
pub struct Progress {
    /// `init`, `scf`, `bands`, `dos` or `optics`: the stage that began last.
    pub stage: Option<String>,
    /// The program of the cycle that runs now.
    pub program: Option<String>,
    /// The iteration that began last, counted from one.
    pub cycle: Option<u64>,
    /// Every finished iteration, as the engine recorded it.
    pub iterations: Vec<Value>,
    /// The last event of a calculation that reached its end: result, energy and so on.
    pub end: Option<Value>,
    /// Why the last run for what follows the calculation did not do it, if the engine recorded that.
    #[serde(skip)]
    pub post_error: Option<String>,
    /// Whether the run that began last has finished an iteration: from then on its memory is known, because
    /// every iteration runs the same programs on the same problem.
    #[serde(skip)]
    pub settled: bool,
    /// What the engine expects the cycle to hold at most, in bytes: its estimate after the initialisation.
    pub estimated_memory_bytes: Option<u64>,
    /// Of a series of volumes: every volume that was begun, as the engine recorded it last (`started`, or
    /// `finished` with volume and energy), in the order of the calculation.
    pub volumes: Vec<Value>,
    /// Of a series of volumes: the last fit of the equation of state, as the engine recorded it.
    pub eos: Option<Value>,
    /// Of a series of ratios c/a (its points are in `volumes`, each with `vary: "ratio"`): the last fit of
    /// the polynomial, as the engine recorded it.
    pub shape: Option<Value>,
    /// Of a grid of volumes and ratios (its points are in `volumes`, each with `vary: "both"`): the last
    /// harmonic surface, as the engine recorded it.
    pub surface: Option<Value>,
    /// Of an optimization of the atomic positions: every geometry that was begun, as the engine recorded it
    /// last (`started`, or `finished` with energy, positions and forces), in the order of the calculation; in
    /// a series of volumes each with the number of its volume.
    pub geometries: Vec<Value>,
    /// Of an optimization of the atomic positions: how the last one ended, as the engine recorded it.
    pub relaxation: Option<Value>,
    /// Of a phonon calculation: what Phonopy asked for (version, supercell, number of displacements).
    pub phonopy: Option<Value>,
    /// Of a calculation with sphere radii given by hand or a factor for nn: the spheres as its initialisation
    /// left them, with their neighbours, as the engine recorded them last (in a series of volumes, those of
    /// the volume initialised last).
    pub spheres: Option<Value>,
    /// Of a phonon calculation: every displaced supercell that was begun, as the engine recorded it last
    /// (`started`, or `finished` with energy, largest force and drift; the forces on all atoms are left in
    /// the record of events), in the order of the calculation.
    pub displacements: Vec<Value>,
    /// Of a phonon calculation: the summary of its result, as the engine recorded it.
    pub phonons: Option<Value>,
}

/// A file of a calculation.
#[derive(Clone, Debug, Serialize)]
pub struct FileEntry {
    /// Name within the directory of the calculation.
    pub name: String,
    /// Size in bytes.
    pub size: u64,
}

fn now() -> String {
    time::OffsetDateTime::now_utc()
        .format(&time::format_description::well_known::Rfc3339)
        .unwrap_or_else(|_| "1970-01-01T00:00:00Z".into())
}

#[derive(Debug, Default)]
struct Table {
    jobs: BTreeMap<String, Job>,
    children: BTreeMap<String, Child>,
    /// Jobs whose process was killed on request of the user.
    cancelled: Vec<String>,
    /// Jobs whose process was killed because the memory did not suffice, with the reason; `true`: the job
    /// goes back in the queue, `false`: it ran alone and has failed.
    over: Vec<(String, String, bool)>,
}

/// Reads the memory of the machine: available and total bytes.
struct Probe(Box<dyn Fn() -> (u64, u64) + Send + Sync>);

impl std::fmt::Debug for Probe {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("Probe")
    }
}

/// The memory of a running job as the memory check sees it.
#[derive(Clone, Copy, Debug)]
pub struct Held {
    /// Resident now.
    pub now: u64,
    /// What it is expected to hold at most: the largest it has had, or the estimate of the engine if that is
    /// more. It may come (back) to it.
    pub peak: u64,
    /// Whether that figure is known: the engine has given its estimate, or the run has finished an iteration.
    pub settled: bool,
}

/// What the machine must keep free whatever the jobs do: 2 % of its memory, at least 256 MiB.
#[must_use]
pub fn floor(total: u64) -> u64 {
    (total / 50).max(256 << 20)
}

fn mib(bytes: u64) -> String {
    format!("{} MiB", bytes.div_ceil(1 << 20))
}

/// Whether a job may start beside the running ones. `need`: the largest memory the job had in earlier runs,
/// if it ran before; else the largest peak of the running jobs is taken, as a guess (calculations side by
/// side are often alike; the guard corrects a wrong guess). `limit`: the most all jobs together may use.
///
/// # Errors
/// With the reason for which the job waits.
pub fn admit(
    need: Option<u64>,
    running: &[Held],
    limit: Option<u64>,
    available: u64,
    total: u64,
) -> std::result::Result<(), String> {
    if running.is_empty() {
        return Ok(());
    }
    if running.iter().any(|r| !r.settled) {
        return Err(
            "waits until the memory of the calculation started last is known (after its initialisation)".into(),
        );
    }
    let peaks: u64 = running.iter().map(|r| r.peak).sum();
    let largest = running.iter().map(|r| r.peak).max().unwrap_or(0);
    let (need, word) = match need {
        Some(n) => (n, "known from its earlier run"),
        None => (largest, "taken from the largest running calculation"),
    };
    if let Some(limit) = limit {
        if peaks + need > limit {
            return Err(format!(
                "waits for memory: {} ({word}) beside {} of the running calculations is more than the limit of {}",
                mib(need),
                mib(peaks),
                mib(limit)
            ));
        }
    }
    // the running jobs may grow back to their peaks
    let growth: u64 = running.iter().map(|r| r.peak.saturating_sub(r.now)).sum();
    let free = available.saturating_sub(growth).saturating_sub(floor(total));
    if need > free {
        return Err(format!(
            "waits for memory: {} ({word}), {} free on this machine",
            mib(need),
            mib(free)
        ));
    }
    Ok(())
}

/// Whether the running jobs use more than they may, or are expected to: more than the limit together; or,
/// while several jobs run, so much that the machine has less than its floor left, or expected figures (the
/// estimates of the engine, earlier peaks) that do not fit. The reason, if so.
#[must_use]
pub fn exceeded(running: &[Held], limit: Option<u64>, available: u64, total: u64) -> Option<String> {
    let used: u64 = running.iter().map(|r| r.now).sum();
    if let Some(limit) = limit.filter(|l| used > *l) {
        return Some(format!(
            "the calculations used {}, the memory limit is {}",
            mib(used),
            mib(limit)
        ));
    }
    if running.len() < 2 {
        return None;
    }
    if available < floor(total) {
        return Some(format!("only {} of memory were left on this machine", mib(available)));
    }
    // what is foreseen: the jobs will come to what they are expected to hold
    let expected: u64 = running.iter().map(|r| r.peak.max(r.now)).sum();
    if let Some(limit) = limit.filter(|l| expected > *l) {
        return Some(format!(
            "the calculations are expected to hold {}, the memory limit is {}",
            mib(expected),
            mib(limit)
        ));
    }
    let growth: u64 = running.iter().map(|r| r.peak.saturating_sub(r.now)).sum();
    let free = available.saturating_sub(floor(total));
    (growth > free).then(|| {
        format!(
            "the calculations are expected to take {} more, {} are free on this machine",
            mib(growth),
            mib(free)
        )
    })
}

#[derive(Debug)]
struct Inner {
    root: PathBuf,
    engine: Option<Engine>,
    limit: AtomicUsize,
    /// The most memory all jobs together may use, in bytes; 0: no limit.
    memory_limit: std::sync::atomic::AtomicU64,
    probe: Mutex<Probe>,
    table: Mutex<Table>,
    closing: AtomicBool,
}

/// The jobs of one data directory.
#[derive(Debug)]
pub struct Manager {
    inner: Arc<Inner>,
}

/// Name of the calculation inside its directory: the files are `case.struct`, `case.scf` and so on.
pub const CASE: &str = "case";
/// Environment variable and value with which the engine is started: blocks above 1 MiB are taken from and
/// returned to the system one by one (see where it is set).
pub const ALLOCATOR_THRESHOLD: (&str, &str) = ("MALLOC_MMAP_THRESHOLD_", "1048576");

/// The file that asks the cycle to end after the running iteration, as in WIEN2k.
const STOP: &str = ".stop";

impl Inner {
    fn table(&self) -> MutexGuard<'_, Table> {
        // A panic while the table was held leaves it readable; the jobs on disk stay the truth.
        self.table.lock().unwrap_or_else(std::sync::PoisonError::into_inner)
    }

    fn dir(&self, id: &str) -> PathBuf {
        self.root.join(id)
    }

    fn save(&self, job: &Job) -> Result<()> {
        let path = self.dir(&job.id).join("job.json");
        let text = serde_json::to_string_pretty(job)
            .map_err(|e| Error::Invalid(format!("the manifest of job {} cannot be written: {e}", job.id)))?;
        let temporary = path.with_extension("json.new");
        std::fs::write(&temporary, text).map_err(io(format!("writing {}", temporary.display())))?;
        std::fs::rename(&temporary, &path).map_err(io(format!("writing {}", path.display())))
    }

    /// Record a new state; a manifest that cannot be written is not allowed to stop the bookkeeping.
    fn settle(&self, table: &mut Table, id: &str, state: State, message: &str, exit_code: Option<i32>) {
        if let Some(job) = table.jobs.get_mut(id) {
            job.settled(state, message, exit_code);
            let _ = self.save(job);
        }
    }

    fn memory(&self) -> (u64, u64) {
        (self.probe.lock().unwrap_or_else(std::sync::PoisonError::into_inner).0)()
    }

    fn memory_limit(&self) -> Option<u64> {
        Some(self.memory_limit.load(Ordering::SeqCst)).filter(|l| *l > 0)
    }

    /// The running jobs as the memory check sees them, without those that are being ended for memory.
    fn held(&self, table: &Table) -> Vec<Held> {
        self.running(table).into_iter().map(|(_, held)| held).collect()
    }

    fn running(&self, table: &Table) -> Vec<(String, Held)> {
        table
            .children
            .keys()
            .filter(|id| !table.over.iter().any(|(o, _, _)| o == *id))
            .filter_map(|id| {
                let job = table.jobs.get(id)?;
                let usage = job.usage.as_ref();
                let progress = progress_of(&self.dir(id));
                Some((
                    id.clone(),
                    Held {
                        now: usage.and_then(|u| u.memory_bytes).unwrap_or(0),
                        peak: usage
                            .map_or(0, |u| u.peak_memory_bytes)
                            .max(progress.estimated_memory_bytes.unwrap_or(0)),
                        settled: progress.settled || progress.estimated_memory_bytes.is_some(),
                    },
                ))
            })
            .collect()
    }

    /// The guard of the memory: if the running jobs use more than they may, the one started last is ended.
    /// Beside others it goes back in the queue and is continued when it fits; alone it has failed, because
    /// it cannot run within the limit at all.
    fn guard(&self) {
        let mut table = self.table();
        if !table.over.is_empty() {
            return; // one is being ended; look again when it is gone
        }
        let running = self.running(&table);
        let held: Vec<Held> = running.iter().map(|(_, h)| *h).collect();
        let (available, total) = self.memory();
        let Some(reason) = exceeded(&held, self.memory_limit(), available, total) else {
            return;
        };
        let last = running
            .iter()
            .filter_map(|(id, _)| table.jobs.get(id))
            .max_by(|a, b| a.started_at.cmp(&b.started_at).then(a.id.cmp(&b.id)))
            .map(|j| j.id.clone());
        let Some(id) = last else { return };
        let beside = running.len() > 1;
        if let Some(child) = table.children.get_mut(&id) {
            if child.kill().is_ok() {
                table.over.push((id, reason, beside));
            }
        }
    }

    /// Start queued jobs, oldest first, while places are free.
    fn schedule(self: &Arc<Self>) {
        let mut table = self.table();
        while table.children.len() < self.limit.load(Ordering::SeqCst) && !self.closing.load(Ordering::SeqCst) {
            let next = table
                .jobs
                .values()
                .filter(|j| j.state == State::Queued)
                .min_by(|a, b| a.created_at.cmp(&b.created_at).then(a.id.cmp(&b.id)))
                .map(|j| j.id.clone());
            let Some(id) = next else { break };
            // the memory check: the oldest waiting job starts when it fits, and none overtakes it
            // what the job is known to need: the most it held in earlier runs, or the estimate of the engine
            let measured = table.jobs[&id].usage.as_ref().map(|u| u.peak_memory_bytes);
            let need = match (measured, progress_of(&self.dir(&id)).estimated_memory_bytes) {
                (Some(a), Some(b)) => Some(a.max(b)),
                (a, b) => a.or(b),
            };
            let (available, total) = self.memory();
            if let Err(reason) = admit(need, &self.held(&table), self.memory_limit(), available, total) {
                if let Some(job) = table.jobs.get_mut(&id) {
                    if job.message != reason {
                        job.message = reason;
                        let _ = self.save(job);
                    }
                }
                break;
            }
            match self.spawn(&table.jobs[&id]) {
                Ok(child) => {
                    if let Some(job) = table.jobs.get_mut(&id) {
                        job.message = String::new();
                        job.state = State::Running;
                        job.started_at = Some(now());
                        job.pid = Some(child.id());
                        let _ = self.save(job);
                    }
                    table.children.insert(id.clone(), child);
                    let inner = Arc::clone(self);
                    std::thread::spawn(move || inner.watch(&id));
                }
                Err(e) => self.settle(&mut table, &id, State::Failed, &e.to_string(), None),
            }
        }
    }

    fn spawn(&self, job: &Job) -> Result<Child> {
        let engine = self
            .engine
            .as_ref()
            .ok_or_else(|| Error::Invalid("no engine is configured".into()))?;
        let dir = self.dir(&job.id);
        // a request to stop that an earlier run did not come to read is not meant for this one
        let _ = std::fs::remove_file(dir.join("case").join(STOP));
        // a job that is continued keeps the log of its earlier runs
        let log = std::fs::OpenOptions::new()
            .create(true)
            .write(true)
            .append(job.continued > 0 || job.post_runs > 0)
            .truncate(job.continued == 0 && job.post_runs == 0)
            .open(dir.join("log.txt"))
            .map_err(io("creating the log of the job"))?;
        let errors = log.try_clone().map_err(io("creating the log of the job"))?;
        let mut command = Command::new(&engine.program);
        command
            .args(&engine.arguments)
            .args(["calculate", CASE, "-events", "../events.jsonl"]);
        let after = |command: &mut Command,
                     bands: &Option<Vec<String>>,
                     dos: &Option<Vec<String>>,
                     optics: &Option<Vec<String>>| {
            command
                .args(
                    bands
                        .iter()
                        .flat_map(|o| std::iter::once("-bands").chain(o.iter().map(String::as_str))),
                )
                .args(
                    dos.iter()
                        .flat_map(|o| std::iter::once("-dos").chain(o.iter().map(String::as_str))),
                )
                .args(
                    optics
                        .iter()
                        .flat_map(|o| std::iter::once("-optics").chain(o.iter().map(String::as_str))),
                );
        };
        if let Some(post) = &job.post {
            command.arg("-post").args(job.hubbard_options.iter().flatten());
            after(
                &mut command,
                &post.bands_options,
                &post.dos_options,
                &post.optics_options,
            );
        } else {
            whole(&mut command, job);
            after(&mut command, &job.bands_options, &job.dos_options, &job.optics_options);
        }
        command
            .current_dir(dir.join("case"))
            .stdin(Stdio::null())
            .stdout(log)
            .stderr(errors);
        if let Some(threads) = job.threads {
            command.env("OMP_NUM_THREADS", threads.to_string());
        }
        // lapw1 works on several k-points at the same time, as far as their matrices fit into half of the
        // free memory; with a limit for the calculations, half of the limit bounds it as well.
        if let Some(limit) = self.memory_limit() {
            command.env("WIENX_MEMORY_LIMIT", limit.to_string());
        }
        // The programs of the cycle run one after the other in this process. The allocator of glibc keeps
        // freed blocks of up to 32 MiB for itself once such a block was freed, so the arrays of one program
        // stay while the next allocates its own: measured 130 MiB instead of 92 MiB on a small cell. With a
        // fixed threshold larger blocks go back to the system when they are freed, and the process holds
        // what the estimate counts (D-038). A value set by the user is left alone.
        if std::env::var_os(ALLOCATOR_THRESHOLD.0).is_none() {
            command.env(ALLOCATOR_THRESHOLD.0, ALLOCATOR_THRESHOLD.1);
        }
        command
            .spawn()
            .map_err(io(format!("starting {}", engine.program.display())))
    }

    /// Wait for the process of a job and record how it ended.
    fn watch(self: &Arc<Self>, id: &str) {
        for tick in 0_u64.. {
            std::thread::sleep(Duration::from_millis(100));
            let mut table = self.table();
            let Some(child) = table.children.get_mut(id) else {
                return;
            };
            // what the process uses: memory about twice a second, processor time every time, the last time
            // when the process has ended and was not yet waited for
            let pid = child.id();
            let whole = if tick % 5 == 0 {
                wienx_resource::process(pid)
            } else {
                None
            };
            let cpu = wienx_resource::process_cpu_seconds(pid);
            if let Some(job) = table.jobs.get_mut(id) {
                if let Some(now) = whole {
                    job.measured(now);
                }
                if let (Some(cpu), Some(usage)) = (cpu, job.usage.as_mut()) {
                    usage.cpu_seconds = usage.cpu_seconds_earlier + cpu;
                }
            }
            let Some(child) = table.children.get_mut(id) else {
                return;
            };
            let status = match child.try_wait() {
                Ok(None) => {
                    drop(table);
                    // about twice a second: is the memory still enough, and does a waiting job fit now
                    if tick % 5 == 0 {
                        self.guard();
                        self.schedule();
                    }
                    continue;
                }
                Ok(Some(status)) => Ok(status),
                Err(e) => Err(e),
            };
            table.children.remove(id);
            let over = table
                .over
                .iter()
                .position(|(o, _, _)| o == id)
                .map(|at| table.over.remove(at));
            let cancelled = table
                .cancelled
                .iter()
                .position(|c| c == id)
                .map(|at| table.cancelled.remove(at));
            let (state, message, code) = if cancelled.is_some() {
                (State::Cancelled, String::new(), None)
            } else if let Some((_, reason, beside)) = over.filter(|_| !self.closing.load(Ordering::SeqCst)) {
                if beside {
                    // back in the queue; it is continued when the memory it is now known to need is free
                    if let Some(job) = table.jobs.get_mut(id) {
                        job.finished_at = Some(now());
                        job.requeue();
                        job.displaced += 1;
                        job.message = format!("put back in the queue: {reason}");
                        let _ = self.save(job);
                    }
                    drop(table);
                    self.schedule();
                    return;
                }
                (
                    State::Failed,
                    format!("ended by the memory check: {reason}; the calculation does not fit into the limit"),
                    None,
                )
            } else if self.closing.load(Ordering::SeqCst) {
                (
                    State::Interrupted,
                    "the application ended while the job was running".to_string(),
                    None,
                )
            } else {
                match status {
                    // 0: done; 1: ran to its end without the result asked for (not converged)
                    Ok(s) if matches!(s.code(), Some(0 | 1)) => (State::Completed, String::new(), s.code()),
                    Ok(s) => {
                        let post = table.jobs.get(id).is_some_and(|j| j.post.is_some());
                        (State::Failed, self.reason(id, &s.to_string(), post), s.code())
                    }
                    Err(e) => (
                        State::Failed,
                        format!("the process of the job cannot be watched: {e}"),
                        None,
                    ),
                }
            };
            self.settle(&mut table, id, state, &message, code);
            drop(table);
            self.schedule();
            return;
        }
    }

    /// Why a job failed: the message of its last event, else the last line of its log, else its exit status.
    fn reason(&self, id: &str, status: &str, post: bool) -> String {
        let progress = progress_of(&self.dir(id));
        let from_events = if post {
            progress.post_error
        } else {
            progress
                .end
                .and_then(|e| e.get("message").and_then(Value::as_str).map(str::to_string))
        };
        from_events
            .or_else(|| {
                tail(&self.dir(id).join("log.txt"), 4096)
                    .lines()
                    .rev()
                    .find(|l| !l.trim().is_empty())
                    .map(str::to_string)
            })
            .unwrap_or_else(|| format!("the engine ended with {status}"))
    }
}

/// The options of a whole calculation, or of one that is continued.
fn whole(command: &mut Command, job: &Job) {
    command
        .args((job.continued > 0).then_some("-continue"))
        .args(match (&job.symmetry_tolerance, job.find_symmetry) {
            (Some(tolerance), true) => vec!["-exact", tolerance.as_str()],
            (None, true) => vec!["-sgroup"],
            (_, false) => vec![],
        })
        .args(job.set_radii.then_some("-setrmt"))
        .args(
            job.spin_operation
                .iter()
                .flat_map(|operation| ["-afm", operation.as_str()]),
        )
        .args(job.volume_options.iter().flatten())
        .args(job.position_options.iter().flatten())
        .args(job.hubbard_options.iter().flatten())
        .args(job.phonon_options.iter().flatten())
        .arg("-init")
        .args(&job.init_options)
        .arg("-scf")
        .args(&job.scf_options);
}

/// The end of a file as text, at most `limit` bytes, starting at a line if it was cut.
fn tail(path: &Path, limit: u64) -> String {
    let Ok(mut file) = std::fs::File::open(path) else {
        return String::new();
    };
    let size = file.metadata().map_or(0, |m| m.len());
    let cut = size > limit;
    if cut && file.seek(SeekFrom::Start(size - limit)).is_err() {
        return String::new();
    }
    let mut bytes = Vec::new();
    if file.read_to_end(&mut bytes).is_err() {
        return String::new();
    }
    let text = String::from_utf8_lossy(&bytes);
    match (cut, text.find('\n')) {
        (true, Some(at)) => text[at + 1..].to_string(),
        _ => text.into_owned(),
    }
}

fn progress_of(dir: &Path) -> Progress {
    let mut progress = Progress::default();
    let Ok(text) = std::fs::read_to_string(dir.join("events.jsonl")) else {
        return progress;
    };
    for line in text.lines() {
        // A line that is still being written does not parse; it is read the next time.
        let Ok(event) = serde_json::from_str::<Value>(line) else {
            continue;
        };
        let word = |key: &str| event.get(key).and_then(Value::as_str).map(str::to_string);
        match event.get("event").and_then(Value::as_str) {
            Some("stage") => progress.stage = word("stage"),
            // the calculation goes on: how an earlier run ended is no longer its end
            Some("continued") => {
                progress.program = None;
                progress.end = None;
                progress.settled = false;
            }
            Some("cycle") => progress.cycle = event.get("number").and_then(Value::as_u64),
            Some("program") => {
                progress.program = if word("state").as_deref() == Some("started") {
                    // of a spin-polarized cycle: "lapw1 -up", as the program is called
                    word("name").map(|name| word("spin").map_or(name.clone(), |spin| format!("{name} -{spin}")))
                } else {
                    None
                };
            }
            Some("estimate") => progress.estimated_memory_bytes = event.get("memory_bytes").and_then(Value::as_u64),
            Some("iteration") => {
                progress.settled = true;
                progress.iterations.push(event);
            }
            Some("volume") => {
                // the record of a volume that was begun again (after an interruption) replaces the earlier one
                let number = event.get("number").cloned();
                progress.volumes.retain(|v| v.get("number") != number.as_ref());
                progress.volumes.push(event);
            }
            Some("eos") => progress.eos = Some(event),
            Some("shape") => progress.shape = Some(event),
            Some("surface") => progress.surface = Some(event),
            Some("geometry") => {
                // as for a volume: the geometry that was begun again replaces its earlier record
                let same = |g: &Value| g.get("number") == event.get("number") && g.get("volume") == event.get("volume");
                progress.geometries.retain(|g| !same(g));
                progress.geometries.push(event);
            }
            Some("relaxation") => progress.relaxation = Some(event),
            Some("phonopy") => progress.phonopy = Some(event),
            Some("spheres") => progress.spheres = Some(event),
            Some("displacement") => {
                let mut event = event;
                if let Some(fields) = event.as_object_mut() {
                    fields.remove("forces");
                    // of a cell for the Born charges: the phases of every string of k-points
                    fields.remove("phases");
                }
                let number = event.get("number").cloned();
                progress.displacements.retain(|d| d.get("number") != number.as_ref());
                progress.displacements.push(event);
            }
            Some("phonons") => progress.phonons = Some(event),
            Some("end") => {
                progress.program = None;
                progress.end = Some(event);
            }
            // a run for what follows the calculation: the end of the cycle stays what it was
            Some("post") => {
                progress.program = None;
                progress.post_error = (word("state").as_deref() == Some("failed"))
                    .then(|| word("message"))
                    .flatten();
            }
            _ => {}
        }
    }
    progress
}

/// Whether a process with this identifier works in this directory.
fn works_in(pid: u32, dir: &Path) -> bool {
    match (std::fs::read_link(format!("/proc/{pid}/cwd")), dir.canonicalize()) {
        (Ok(cwd), Ok(dir)) => cwd == dir,
        _ => false,
    }
}

fn terminate(pid: u32) {
    if let Some(pid) = i32::try_from(pid).ok().and_then(rustix::process::Pid::from_raw) {
        let _ = rustix::process::kill_process(pid, rustix::process::Signal::KILL);
    }
}

impl Manager {
    /// Open the jobs in `root`, creating the directory if needed. Jobs that an earlier run of the application
    /// left queued or running become `interrupted`; a process of theirs that still runs is ended.
    /// `limit` jobs run at the same time (at least one). Without an engine, jobs can be read but not started.
    ///
    /// # Errors
    /// If the directory cannot be created or read.
    pub fn open(root: &Path, engine: Option<Engine>, limit: usize) -> Result<Self> {
        std::fs::create_dir_all(root).map_err(io(format!("creating {}", root.display())))?;
        let inner = Arc::new(Inner {
            root: root.to_path_buf(),
            engine,
            limit: AtomicUsize::new(limit.max(1)),
            memory_limit: std::sync::atomic::AtomicU64::new(0),
            probe: Mutex::new(Probe(Box::new(|| {
                let memory = wienx_resource::memory();
                (memory.available_bytes, memory.total_bytes)
            }))),
            table: Mutex::new(Table::default()),
            closing: AtomicBool::new(false),
        });
        let mut table = inner.table();
        for entry in std::fs::read_dir(root)
            .map_err(io(format!("reading {}", root.display())))?
            .flatten()
        {
            let Ok(text) = std::fs::read_to_string(entry.path().join("job.json")) else {
                continue;
            };
            let Ok(mut job) = serde_json::from_str::<Job>(&text) else {
                continue;
            };
            if entry.file_name().to_string_lossy() != job.id {
                continue;
            }
            if !job.state.is_final() {
                if let Some(pid) = job.pid.filter(|p| works_in(*p, &entry.path().join("case"))) {
                    terminate(pid);
                }
                job.settled(
                    State::Interrupted,
                    "the application ended while the job was queued or running",
                    None,
                );
                let _ = inner.save(&job);
            }
            table.jobs.insert(job.id.clone(), job);
        }
        drop(table);
        Ok(Self { inner })
    }

    /// Whether jobs can be started.
    #[must_use]
    pub fn has_engine(&self) -> bool {
        self.inner.engine.is_some()
    }

    /// The k-mesh a calculation from this struct file would get, asked of the engine (`kmesh case options...`)
    /// in a directory of its own that is removed afterwards: the line of JSON the engine prints. No job is
    /// created, and the call waits for the engine (the steps before the first program of the cycle).
    ///
    /// # Errors
    /// `Invalid` with the engine's message if it refuses (no engine, symmetry not found, a mesh the lattice
    /// does not allow); `Io` if the directory or the process cannot be made.
    pub fn kmesh(&self, struct_file: &str, options: &[String]) -> Result<String> {
        self.preview("kmesh", struct_file, options)
    }

    /// The spheres a calculation would start with, as the engine finds them for a struct file with the options
    /// of `wienx spheres`: its answer, one JSON object with the inequivalent atoms, their radii, their
    /// neighbours as nn lists them, the spheres that overlap and the output of nn. Runs in a directory of its
    /// own that is removed afterwards, not as a job.
    ///
    /// # Errors
    /// `Invalid` with the message of the engine if it refuses, or if no engine is configured.
    pub fn spheres(&self, struct_file: &str, options: &[String]) -> Result<String> {
        self.preview("spheres", struct_file, options)
    }

    /// Runs a command of the engine that answers with one line of JSON on a copy of a struct file.
    fn preview(&self, command: &str, struct_file: &str, options: &[String]) -> Result<String> {
        static COUNTER: AtomicUsize = AtomicUsize::new(0);
        let engine = self
            .inner
            .engine
            .as_ref()
            .ok_or_else(|| Error::Invalid("no engine is configured".into()))?;
        let dir = std::env::temp_dir().join(format!(
            "wienx-{command}-{}-{}",
            std::process::id(),
            COUNTER.fetch_add(1, Ordering::Relaxed)
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).map_err(io("creating a directory for a preview"))?;
        let run = std::fs::write(dir.join(format!("{CASE}.struct")), struct_file)
            .and_then(|()| {
                Command::new(&engine.program)
                    .args(&engine.arguments)
                    .args([command, CASE])
                    .args(options)
                    .current_dir(&dir)
                    .stdin(Stdio::null())
                    .env("OMP_NUM_THREADS", "1")
                    .output()
            })
            .map_err(io("running the engine for a preview"));
        let _ = std::fs::remove_dir_all(&dir);
        let run = run?;
        let last = |bytes: &[u8]| {
            String::from_utf8_lossy(bytes)
                .lines()
                .rev()
                .find(|l| !l.trim().is_empty())
                .unwrap_or("")
                .to_string()
        };
        if run.status.success() {
            Ok(last(&run.stdout))
        } else {
            let message = last(&run.stderr);
            Err(Error::Invalid(
                message.strip_prefix("invalid input: ").unwrap_or(&message).to_string(),
            ))
        }
    }

    /// Whether the engine finds Phonopy on this machine: its answer, one JSON object (`available`, and
    /// `version` and `python` or `message`).
    ///
    /// # Errors
    /// `Invalid` if no engine is configured or it gives no answer.
    pub fn phonopy(&self) -> Result<String> {
        let engine = self
            .inner
            .engine
            .as_ref()
            .ok_or_else(|| Error::Invalid("no engine is configured".into()))?;
        let run = Command::new(&engine.program)
            .args(&engine.arguments)
            .arg("phonopy")
            .stdin(Stdio::null())
            .output()
            .map_err(io("running the engine to look for Phonopy"))?;
        let answer = String::from_utf8_lossy(&run.stdout).trim().to_string();
        if run.status.success() && !answer.is_empty() {
            Ok(answer)
        } else {
            Err(Error::Invalid("the engine did not say whether Phonopy is there".into()))
        }
    }

    /// The infrared and the Raman spectrum of the phonons of a job, asked of the engine (`spectra case
    /// options...` in the directory of the job, where nothing is written): its answer, one JSON object.
    ///
    /// # Errors
    /// `NotFound` for an unknown job; `Invalid` with the engine's message if it refuses (no engine, no phonons,
    /// no intensities, an option out of range); `Io` if the process cannot be made.
    pub fn spectra(&self, id: &str, options: &[String]) -> Result<String> {
        let dir = self.case_dir(id)?;
        let engine = self
            .inner
            .engine
            .as_ref()
            .ok_or_else(|| Error::Invalid("no engine is configured".into()))?;
        let run = Command::new(&engine.program)
            .args(&engine.arguments)
            .args(["spectra", CASE])
            .args(options)
            .current_dir(&dir)
            .stdin(Stdio::null())
            .env("OMP_NUM_THREADS", "1")
            .output()
            .map_err(io("running the engine for the spectra"))?;
        let last = |bytes: &[u8]| {
            String::from_utf8_lossy(bytes)
                .lines()
                .rev()
                .find(|l| !l.trim().is_empty())
                .unwrap_or("")
                .to_string()
        };
        if run.status.success() {
            Ok(last(&run.stdout))
        } else {
            let message = last(&run.stderr);
            Err(Error::Invalid(
                message.strip_prefix("invalid input: ").unwrap_or(&message).to_string(),
            ))
        }
    }

    /// Create a job and put it in the queue.
    ///
    /// # Errors
    /// Without an engine, with an empty name or struct file, or if the directory of the job cannot be written.
    pub fn submit(&self, request: &Request) -> Result<Job> {
        if !self.has_engine() {
            return Err(Error::Invalid(
                "this installation has no engine to run calculations".into(),
            ));
        }
        let name = request.name.trim();
        if name.is_empty() || name.chars().count() > 120 {
            return Err(Error::Invalid(
                "a calculation needs a name of 1 to 120 characters".into(),
            ));
        }
        if request.struct_file.trim().is_empty() {
            return Err(Error::Invalid("the struct file is empty".into()));
        }
        if request.threads == Some(0) {
            return Err(Error::Invalid("the number of threads must be at least 1".into()));
        }
        let job = Job {
            id: uuid::Uuid::new_v4().to_string(),
            project_id: request.project_id.clone(),
            name: name.to_string(),
            state: State::Queued,
            message: String::new(),
            created_at: now(),
            started_at: None,
            finished_at: None,
            init_options: request.init_options.clone(),
            scf_options: request.scf_options.clone(),
            find_symmetry: request.find_symmetry,
            symmetry_tolerance: request.symmetry_tolerance.clone(),
            spin_operation: request.spin_operation.clone(),
            from_structure: request.from_structure,
            set_radii: request.set_radii,
            threads: request.threads,
            bands_options: request.bands_options.clone(),
            dos_options: request.dos_options.clone(),
            optics_options: request.optics_options.clone(),
            volume_options: request.volume_options.clone(),
            position_options: request.position_options.clone(),
            hubbard_options: request.hubbard_options.clone(),
            phonon_options: request.phonon_options.clone(),
            settings: request.settings.clone(),
            post: None,
            post_runs: 0,
            pid: None,
            exit_code: None,
            continued: 0,
            stop_requested: false,
            elapsed_seconds_earlier: 0.0,
            usage: None,
            displaced: 0,
        };
        let case = self.inner.dir(&job.id).join("case");
        std::fs::create_dir_all(&case).map_err(io(format!("creating {}", case.display())))?;
        let file = case.join(format!("{CASE}.struct"));
        std::fs::write(&file, &request.struct_file).map_err(io(format!("writing {}", file.display())))?;
        self.inner.save(&job)?;
        self.inner.table().jobs.insert(job.id.clone(), job.clone());
        self.inner.schedule();
        self.get(&job.id)
    }

    /// All jobs, newest first.
    #[must_use]
    pub fn list(&self) -> Vec<Job> {
        let mut jobs: Vec<Job> = self.inner.table().jobs.values().cloned().collect();
        jobs.sort_by(|a, b| b.created_at.cmp(&a.created_at).then(a.id.cmp(&b.id)));
        jobs
    }

    /// One job.
    ///
    /// # Errors
    /// If there is no such job.
    pub fn get(&self, id: &str) -> Result<Job> {
        self.inner
            .table()
            .jobs
            .get(id)
            .cloned()
            .ok_or_else(|| Error::NotFound(id.to_string()))
    }

    /// What the record of events of a job says so far.
    ///
    /// # Errors
    /// If there is no such job.
    pub fn progress(&self, id: &str) -> Result<Progress> {
        self.get(id).map(|job| progress_of(&self.inner.dir(&job.id)))
    }

    /// The end of the output of the engine, at most `limit` bytes.
    ///
    /// # Errors
    /// If there is no such job.
    pub fn log(&self, id: &str, limit: u64) -> Result<String> {
        self.get(id)
            .map(|job| tail(&self.inner.dir(&job.id).join("log.txt"), limit))
    }

    /// The files of the calculation, by name.
    ///
    /// # Errors
    /// If there is no such job or its directory cannot be read.
    pub fn files(&self, id: &str) -> Result<Vec<FileEntry>> {
        let dir = self.inner.dir(&self.get(id)?.id).join("case");
        let mut files: Vec<FileEntry> = std::fs::read_dir(&dir)
            .map_err(io(format!("reading {}", dir.display())))?
            .flatten()
            .filter_map(|e| {
                let meta = e.metadata().ok().filter(std::fs::Metadata::is_file)?;
                Some(FileEntry {
                    name: e.file_name().to_string_lossy().into_owned(),
                    size: meta.len(),
                })
            })
            .collect();
        files.sort_by(|a, b| a.name.cmp(&b.name));
        Ok(files)
    }

    /// The end of one file of the calculation as text, at most `limit` bytes.
    ///
    /// # Errors
    /// If there is no such job or no such file; names with a directory part are refused.
    pub fn file(&self, id: &str, name: &str, limit: u64) -> Result<String> {
        let dir = self.inner.dir(&self.get(id)?.id).join("case");
        if name.is_empty() || name.contains(['/', '\\']) || name == "." || name == ".." {
            return Err(Error::Invalid(format!(
                "'{name}' is not the name of a file of the calculation"
            )));
        }
        let path = dir.join(name);
        if !path.is_file() {
            return Err(Error::NotFound(format!("{id}, file {name}")));
        }
        Ok(tail(&path, limit))
    }

    /// Stop a job: a queued one leaves the queue, the process of a running one is ended. Its files stay.
    ///
    /// # Errors
    /// If there is no such job or it has ended already.
    pub fn cancel(&self, id: &str) -> Result<Job> {
        let mut table = self.inner.table();
        let state = table
            .jobs
            .get(id)
            .map(|j| j.state)
            .ok_or_else(|| Error::NotFound(id.to_string()))?;
        match state {
            State::Queued => self.inner.settle(&mut table, id, State::Cancelled, "", None),
            State::Running => {
                table.cancelled.push(id.to_string());
                if let Some(child) = table.children.get_mut(id) {
                    child.kill().map_err(io("ending the process of the job"))?;
                }
            }
            _ => return Err(Error::Invalid("the job has ended already".into())),
        }
        drop(table);
        // the watcher records the end of a running job; wait for it so that the answer shows it
        for _ in 0..50 {
            if self.get(id)?.state.is_final() {
                break;
            }
            std::thread::sleep(Duration::from_millis(50));
        }
        self.get(id)
    }

    /// Ask a running job to end after the iteration it is in, as the file `.stop` does for `run_lapw`: the
    /// engine finishes the iteration, with the density mixed and all files complete, and ends with the result
    /// `stopped`. A job that is still in its initialisation stops after its first iteration. A queued job
    /// leaves the queue, as with [`Manager::cancel`].
    ///
    /// # Errors
    /// If there is no such job, it has ended already, or the request cannot be written.
    pub fn stop(&self, id: &str) -> Result<Job> {
        let mut table = self.inner.table();
        let state = table
            .jobs
            .get(id)
            .map(|j| j.state)
            .ok_or_else(|| Error::NotFound(id.to_string()))?;
        match state {
            State::Queued => self.inner.settle(&mut table, id, State::Cancelled, "", None),
            State::Running if table.jobs.get(id).is_some_and(|j| j.post.is_some()) => {
                return Err(Error::Invalid(
                    "the job makes a band structure or densities of states: there is no iteration to end after; \
                     cancel it instead"
                        .into(),
                ));
            }
            State::Running => {
                let file = self.inner.dir(id).join("case").join(STOP);
                std::fs::write(&file, "").map_err(io(format!("writing {}", file.display())))?;
                if let Some(job) = table.jobs.get_mut(id) {
                    job.stop_requested = true;
                    let _ = self.inner.save(job);
                }
            }
            _ => return Err(Error::Invalid("the job has ended already".into())),
        }
        drop(table);
        self.get(id)
    }

    /// How many jobs run at the same time from now on (at least one). Jobs that run are not touched: a
    /// smaller number takes effect as they end, a larger one starts waiting jobs at once.
    pub fn set_limit(&self, limit: usize) {
        self.inner.limit.store(limit.max(1), Ordering::SeqCst);
        self.inner.schedule();
    }

    /// The most memory all jobs together may use, in bytes; `None`: only the memory of the machine limits
    /// them. Applies from now on: the guard looks at the running jobs within half a second.
    pub fn set_memory_limit(&self, limit: Option<u64>) {
        self.inner.memory_limit.store(limit.unwrap_or(0), Ordering::SeqCst);
        self.inner.schedule();
    }

    /// Replace the reading of the machine's memory (available and total bytes); for tests of the memory check.
    #[doc(hidden)]
    pub fn set_memory_probe(&self, probe: impl Fn() -> (u64, u64) + Send + Sync + 'static) {
        *self
            .inner
            .probe
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner) = Probe(Box::new(probe));
    }

    /// How many jobs run at the same time.
    #[must_use]
    pub fn limit(&self) -> usize {
        self.inner.limit.load(Ordering::SeqCst)
    }

    /// Put a job that ended before its time back in the queue. Its engine is started with `-continue`: an
    /// initialisation that had finished is kept, and the cycle goes on from the density of the last
    /// finished iteration, with as many iterations to go as were asked for at first.
    ///
    /// # Errors
    /// If there is no such job, there is no engine, or the job is queued, running, or has converged.
    pub fn continue_job(&self, id: &str) -> Result<Job> {
        if !self.has_engine() {
            return Err(Error::Invalid(
                "this installation has no engine to run calculations".into(),
            ));
        }
        {
            let mut table = self.inner.table();
            let job = table.jobs.get_mut(id).ok_or_else(|| Error::NotFound(id.to_string()))?;
            if !job.can_continue() {
                return Err(Error::Invalid(match job.state {
                    State::Queued | State::Running => "the job has not ended".into(),
                    _ => "the job ran to its end; there is nothing to continue".into(),
                }));
            }
            let mut next = job.clone();
            next.requeue();
            self.inner.save(&next)?;
            *job = next;
        }
        self.inner.schedule();
        self.get(id)
    }

    /// Give a calculation that has converged more to do: a band structure, densities of states or both, with
    /// the options of `wienx bands` and `wienx dos`. The job goes back in the queue; its engine is started
    /// with `-post` and does only that. Afterwards the job is `completed` again: if the step was not done
    /// (refused by the engine, cancelled, the application ended), its message says so, and what the job held
    /// before is still there.
    ///
    /// # Errors
    /// If there is no such job, there is no engine, nothing is asked for, or the job has not converged.
    pub fn post_process(&self, id: &str, post: Post) -> Result<Job> {
        if !self.has_engine() {
            return Err(Error::Invalid(
                "this installation has no engine to run calculations".into(),
            ));
        }
        if post.bands_options.is_none() && post.dos_options.is_none() && post.optics_options.is_none() {
            return Err(Error::Invalid(
                "neither a band structure nor densities of states nor optical spectra are asked for".into(),
            ));
        }
        {
            let mut table = self.inner.table();
            let job = table.jobs.get_mut(id).ok_or_else(|| Error::NotFound(id.to_string()))?;
            if !job.can_post_process() {
                return Err(Error::Invalid(match job.state {
                    State::Queued | State::Running => "the job has not ended".into(),
                    _ => "the calculation has not converged: a band structure, densities of states and optical \
                          spectra need one that has"
                        .into(),
                }));
            }
            let mut next = job.clone();
            next.post = Some(post);
            next.requeue();
            self.inner.save(&next)?;
            *job = next;
        }
        self.inner.schedule();
        self.get(id)
    }

    /// Remove a job that has ended, with all its files.
    ///
    /// # Errors
    /// If there is no such job, it has not ended, or its directory cannot be removed.
    pub fn delete(&self, id: &str) -> Result<()> {
        let mut table = self.inner.table();
        let job = table.jobs.get(id).ok_or_else(|| Error::NotFound(id.to_string()))?;
        if !job.state.is_final() {
            return Err(Error::Invalid(
                "a job that is queued or running must be cancelled first".into(),
            ));
        }
        let dir = self.inner.dir(&job.id);
        std::fs::remove_dir_all(&dir).map_err(io(format!("removing {}", dir.display())))?;
        table.jobs.remove(id);
        Ok(())
    }

    /// The directory of the files of a job's calculation.
    ///
    /// # Errors
    /// If there is no such job.
    pub fn case_dir(&self, id: &str) -> Result<PathBuf> {
        Ok(self.inner.dir(&self.get(id)?.id).join("case"))
    }
}

impl Drop for Manager {
    /// The jobs do not outlive the application: running ones are ended and recorded as interrupted, queued
    /// ones too.
    fn drop(&mut self) {
        self.inner.closing.store(true, Ordering::SeqCst);
        let mut table = self.inner.table();
        let ids: Vec<String> = table
            .jobs
            .values()
            .filter(|j| !j.state.is_final())
            .map(|j| j.id.clone())
            .collect();
        for id in ids {
            if let Some(mut child) = table.children.remove(&id) {
                let _ = child.kill();
                let _ = child.wait();
            }
            self.inner.settle(
                &mut table,
                &id,
                State::Interrupted,
                "the application ended while the job was queued or running",
                None,
            );
        }
    }
}

#[cfg(test)]
mod progress_tests {
    use super::progress_of;

    #[test]
    fn displaced_cells_of_a_phonon_calculation_are_recorded_once_and_without_their_forces() {
        let dir = std::env::temp_dir().join(format!("wienx-jobs-progress-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let events = [
            r#"{"event":"phonopy","version":"4.16.0","displacements":2,"atoms":16}"#,
            r#"{"event":"spheres","factor":2.0,"valid":true,"atoms":[{"atom":1,"rmt":2.0,"by_hand":true}]}"#,
            r#"{"event":"displacement","number":1,"of":2,"state":"started","atom":1}"#,
            r#"{"event":"displacement","number":1,"of":2,"state":"finished","energy":"-1.0","forces":[[0.1,0.0,0.0]]}"#,
            r#"{"event":"displacement","number":2,"of":2,"state":"started","atom":9}"#,
            r#"{"event":"continued"}"#,
            r#"{"event":"displacement","number":2,"of":2,"state":"started","atom":9}"#,
            r#"{"event":"displacement","number":2,"of":2,"state":"finished","energy":"-1.1","forces":[[0.2,0.0,0.0]],"phases":{"strings":[]}}"#,
            r#"{"event":"phonons","displacements":2,"imaginary":false}"#,
        ];
        std::fs::write(dir.join("events.jsonl"), events.join("\n")).unwrap();
        let progress = progress_of(&dir);
        let _ = std::fs::remove_dir_all(&dir);
        assert_eq!(
            progress.phonopy.as_ref().map(|p| p["displacements"].clone()),
            Some(2.into())
        );
        assert_eq!(
            progress.spheres.as_ref().map(|s| s["atoms"][0]["rmt"].clone()),
            Some(2.0.into())
        );
        assert_eq!(progress.displacements.len(), 2);
        assert!(progress
            .displacements
            .iter()
            .all(|d| d["state"] == "finished" && d.get("forces").is_none() && d.get("phases").is_none()));
        assert_eq!(progress.displacements[1]["energy"], "-1.1");
        assert_eq!(
            progress.phonons.as_ref().map(|p| p["imaginary"].clone()),
            Some(false.into())
        );
    }
}
