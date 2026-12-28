//! The loop over the programs, as `run_lapw` runs it for a calculation without spin polarization and
//! `runsp_lapw` for a spin-polarized one.
//!
//! One iteration: `lapw0` (potential from the density), `lapw1` (eigenvalues and eigenvectors), `lapw2`
//! (valence density), `lcore` (core density), `mixer` (density for the next iteration, total energy). Between
//! the programs the script keeps files: the potentials and the density of the iteration before get the ending
//! `_old`, and the lines that the programs print for the record (`case.scf0`, `scf1`, `scf2`, `scfc`, `scfm`)
//! are added to `case.scf`, from which the convergence tests read. All of that is done here; the programs are
//! reached through [`Programs`]. After `lapw2` the Fermi energy is worked into the first line of the input of
//! `lapw1`, as the script `x` does ([`crate::in1`]).
//!
//! In a spin-polarized calculation ([`Settings::spin_polarized`]) `lapw1`, `lapw2` and `lcore` run for spin up
//! and then for spin down; the files kept and recorded are those of both spins (`case.vspup`, `case.vspdn`,
//! ..., `case.clmsum`, `case.clmup`, `case.clmdn`; `case.scf1up`, `scf1dn`, `scf2up`, `scf2dn`, `scfcup`,
//! `scfcdn`), and the Fermi energy for the input of `lapw1` is that of `case.scf2up`, as in the original.
//!
//! With a fixed spin moment ([`Settings::fixed_moment`]) the loop is that of `runfsm_lapw`: the programs are
//! the same, and each spin gets a Fermi energy of its own through the files. `case.in2up` and `case.in2dn`
//! are `case.in2` with the number of electrons raised and lowered by the moment; `lapw2` of one spin runs with
//! its file as `case.in2` and with its eigenvalues copied over those of the other spin, so that the Fermi
//! energy it finds "for both spins" is that of this spin alone with half of the electrons of its file. The
//! order is `lapw1 -up`, `lapw2 -up`, `lapw1 -dn`, `lapw2 -dn`. The script leaves the eigenvalues of spin
//! down in `case.energyup` (those of spin up are in `case.energyUP`); here they are put back at the end of
//! the iteration, which changes no result and keeps `case.energyup` what its name says.
//!
//! For an antiferromagnet ([`Settings::antiferromagnetic`]) the loop is that of `runafm_lapw`: `lapw1` and
//! `lapw2` run for spin up only, and the density of spin down is that of spin up with the atoms of the two
//! spins exchanged (`clmcopy` with the rules of `case.inclmcopy`): the valence density after `lapw2`, and the
//! whole density once more after the mixer. `lcore` runs for both spins. The eigenvalues of spin up are copied
//! to `case.energydn`, so that `lapw2` finds the Fermi energy with both spins filled alike.
//!
//! Differences from the script, on purpose: `case.scfso`, `case.scf1s` and `case.scf2s` are not added to
//! `case.scf`, because this cycle does not produce them and a file left by an earlier calculation would end up
//! in the record; the labels at the start of `case.scf` and the day file name WienX; times are in UTC.

use crate::convergence::{self, AtomForce, ForceTest, Test};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::Path;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};
use wienx_core::{Error, Result};

/// A program of the cycle.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Step {
    /// Potential from the density.
    Lapw0,
    /// With an orbital potential (LDA+U): that potential from the density matrix of the iteration before.
    Orb,
    /// Eigenvalues and eigenvectors.
    Lapw1,
    /// Valence density.
    Lapw2,
    /// Core states and their density.
    Lcore,
    /// The core densities of all atoms superposed (`dstart -lcore`), for a case with the file `.lcore`: core
    /// charge that leaves its sphere is then kept, in the other spheres and between them.
    CoreSuperposition,
    /// Density for the next iteration and total energy.
    Mixer,
    /// In an antiferromagnet, the valence density of spin down from that of spin up (`clmcopy`).
    SpinDown,
    /// In an antiferromagnet, the whole density of spin down from that of spin up (`clmcopy -sum`).
    SpinDownTotal,
}

impl Step {
    /// The name of the program in WIEN2k.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Step::Lapw0 => "lapw0",
            Step::Orb => "orb",
            Step::Lapw1 => "lapw1",
            Step::Lapw2 => "lapw2",
            Step::Lcore => "lcore",
            Step::CoreSuperposition => "dstart",
            Step::Mixer => "mixer",
            Step::SpinDown | Step::SpinDownTotal => "clmcopy",
        }
    }
}

/// One of the two spins of a spin-polarized calculation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Spin {
    /// Spin up (`-up`).
    Up,
    /// Spin down (`-dn`).
    Down,
}

impl Spin {
    /// The ending that the files of this spin carry, `up` or `dn`.
    #[must_use]
    pub fn ending(self) -> &'static str {
        match self {
            Spin::Up => "up",
            Spin::Down => "dn",
        }
    }
}

/// What runs the programs.
pub trait Programs {
    /// Runs one program on the files of `case` (a path without ending); `complex` selects the version for
    /// structures without inversion symmetry, where there are two. `spin` is given in a spin-polarized
    /// calculation to the programs that run once for each spin (`lapw1`, `lapw2`, `lcore`, and `dstart` for the
    /// superposed core densities).
    ///
    /// # Errors
    /// Whatever stops the program; the cycle ends with that error.
    fn run(&mut self, step: Step, case: &str, complex: bool, spin: Option<Spin>) -> Result<()>;
}

/// The limits and the length of a run. The default is that of `run_lapw`: energy within 0.0001 Ry, no test of
/// the charge, 40 iterations.
#[derive(Clone, Debug)]
pub struct Settings {
    /// Limit for the total energy in Ry (`-ec`), as text; `None`: not tested.
    pub energy: Option<String>,
    /// Limit for the charge distance in electrons (`-cc`), as text; `None`: not tested.
    pub charge: Option<String>,
    /// Limit for the forces in mRy/bohr (`-fc`), as text; `None`: not tested. With it the cycle starts without
    /// the forces of the valence states; when the partial forces, the energy and the charge have settled,
    /// `case.in2` is switched to `FOR` and the cycle goes on with total forces.
    pub force: Option<String>,
    /// The largest number of iterations (`-i`).
    pub iterations: u32,
    /// The command line, for the record in `case.scf`.
    pub command: String,
    /// Name and version of the program that runs the cycle, for the record.
    pub version: String,
    /// True for a spin-polarized calculation (the cycle of `runsp_lapw`).
    pub spin_polarized: bool,
    /// The spin moment of the cell that is kept fixed, in Bohr magnetons, as given (`runfsm_lapw -m`); only
    /// with `spin_polarized`.
    pub fixed_moment: Option<String>,
    /// True for an antiferromagnet whose density of spin down follows from that of spin up (the cycle of
    /// `runafm_lapw`); only with `spin_polarized`, and not with `fixed_moment`.
    pub antiferromagnetic: bool,
    /// An orbital potential (LDA+U) as `runsp_lapw -orb` applies it: `orb` runs after `lapw0` for both spins
    /// from the density matrices of the iteration before, `lapw1` adds its potential, `lapw2` writes the new
    /// density matrices and `mixer` mixes them with the density. `case.inorb` and `case.indm` say for which
    /// shells. In the first iteration, while there is no density matrix, `orb` is left out and the mixer
    /// mixes straight; the history of the mixer starts after it.
    pub orbital: bool,
}

/// A number as `awk` prints it (`%.6g`): six significant digits, no zeros at the end, an integer without a
/// point.
fn awk_number(x: f64) -> String {
    if x == x.trunc() && x.abs() < 1.0e15 {
        return format!("{x:.0}");
    }
    let magnitude = x.abs().log10().floor() as i32;
    if !(-5..6).contains(&magnitude) {
        // the exponent form of %g; not reached by a number of electrons
        return format!("{x:e}");
    }
    let decimals = (5 - magnitude).max(0) as usize;
    let text = format!("{x:.decimals$}");
    text.trim_end_matches('0').trim_end_matches('.').to_string()
}

/// `case.in2` with the number of electrons changed by `moment`, as the `awk` line of `runfsm_lapw` writes
/// `case.in2up` and `case.in2dn`: every line that contains `NE` is put together again from its first nine
/// words, the second one with the moment added.
///
/// # Errors
/// If the number of electrons of such a line is not a number.
pub fn with_moment(in2: &str, moment: f64) -> Result<String> {
    let mut out = String::new();
    for line in in2.lines() {
        if line.contains("NE") {
            let words: Vec<&str> = line.split_whitespace().collect();
            let word = |n: usize| words.get(n).copied().unwrap_or("");
            let electrons: f64 = word(1)
                .parse()
                .map_err(|_| Error::Invalid(format!("case.in2: no number of electrons in the line {line:?}")))?;
            let _ = writeln!(
                out,
                "      {}      {}     {} {}      {} {} {} {} {} ",
                word(0),
                awk_number(electrons + moment),
                word(2),
                word(3),
                word(4),
                word(5),
                word(6),
                word(7),
                word(8)
            );
        } else {
            out.push_str(line);
            out.push('\n');
        }
    }
    Ok(out)
}

impl Default for Settings {
    fn default() -> Self {
        Settings {
            energy: Some("0.0001".into()),
            charge: None,
            force: None,
            iterations: 40,
            command: String::new(),
            version: String::new(),
            spin_polarized: false,
            fixed_moment: None,
            antiferromagnetic: false,
            orbital: false,
        }
    }
}

impl Settings {
    /// The settings that the options `-ec`, `-cc` and `-fc` of `run_lapw` give: with a limit for the charge or
    /// the forces only, the energy is not tested; with none of them, the energy is tested with 0.0001 Ry.
    #[must_use]
    pub fn with_limits(energy: Option<String>, charge: Option<String>, force: Option<String>) -> Self {
        let energy = match (&energy, &charge, &force) {
            (None, None, None) => Some("0.0001".into()),
            _ => energy,
        };
        Settings {
            energy,
            charge,
            force,
            ..Settings::default()
        }
    }
}

/// One finished iteration.
#[derive(Clone, Debug)]
pub struct Iteration {
    /// Counted from one within this run.
    pub number: u32,
    /// The total energy in Ry as printed in `case.scf`.
    pub energy: Option<String>,
    /// The charge distance as printed in `case.scf`.
    pub distance: Option<String>,
    /// The test of the energy after this iteration (with the limit 0 if it is not asked for).
    pub energy_test: Test,
    /// The test of the charge distance after this iteration (with the limit 0 if it is not asked for).
    pub charge_test: Test,
    /// If the forces are tested: the test made before this iteration, on the record of those before it.
    pub force_test: Option<ForceTest>,
    /// True if this iteration ran with the forces of the valence states (`FOR` in `case.in2`).
    pub total_forces: bool,
    /// The forces the mixer printed in this iteration.
    pub forces: Vec<AtomForce>,
    /// Time taken by each program.
    pub times: Vec<(Step, Duration)>,
}

/// How a run ended.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum End {
    /// All tests that were asked for are met.
    Converged,
    /// A file `.stop` was found next to the case after an iteration; it has been removed.
    Stopped,
    /// The iterations are used up and the energy has not settled.
    EnergyNotConverged,
    /// The iterations are used up and the charge distance is above its limit.
    ChargeNotConverged,
    /// The iterations are used up before the forces had settled and one iteration with total forces was made.
    ForceNotConverged,
}

/// What a run reports while it goes on.
#[derive(Debug)]
pub enum Event<'a> {
    /// An iteration begins; `left` counts it.
    Cycle {
        /// Counted from one within this run.
        number: u32,
        /// Iterations that the run may still take.
        left: u32,
    },
    /// A program starts; in a spin-polarized cycle the programs that run once for each spin name it.
    Started(Step, Option<Spin>),
    /// A program has ended without error after this time.
    Finished(Step, Option<Spin>, Duration),
    /// An iteration is complete and tested.
    Iteration(&'a Iteration),
}

/// The record of a run.
#[derive(Debug)]
pub struct Summary {
    /// All iterations of this run in order.
    pub iterations: Vec<Iteration>,
    /// Why the run ended.
    pub end: End,
}

/// Date and time in UTC from the system clock, `2026-12-25 03:10:22`.
fn now() -> String {
    let seconds = SystemTime::now().duration_since(UNIX_EPOCH).map_or(0, |d| d.as_secs());
    let (days, rest) = (seconds / 86_400, seconds % 86_400);
    // Days since 1970-01-01 to a date of the Gregorian calendar (the era of 400 years starts on 1 March).
    let z = days + 719_468;
    let (era, day_of_era) = (z / 146_097, z % 146_097);
    let year_of_era = (day_of_era - day_of_era / 1460 + day_of_era / 36_524 - day_of_era / 146_096) / 365;
    let day_of_year = day_of_era - (365 * year_of_era + year_of_era / 4 - year_of_era / 100);
    let m = (5 * day_of_year + 2) / 153;
    let day = day_of_year - (153 * m + 2) / 5 + 1;
    let month = if m < 10 { m + 3 } else { m - 9 };
    let year = year_of_era + era * 400 + u64::from(month <= 2);
    format!(
        "{year:04}-{month:02}-{day:02} {:02}:{:02}:{:02}",
        rest / 3600,
        rest % 3600 / 60,
        rest % 60
    )
}

fn append(path: &str, text: &str) -> Result<()> {
    let mut file = wienx_core::files::append(path)?;
    file.write_all(text.as_bytes())?;
    Ok(())
}

/// True if the first line of an input of `lapw2` starts with `mode`.
fn mode_is(in2: &str, mode: &str) -> bool {
    std::fs::read_to_string(in2).is_ok_and(|t| t.starts_with(mode))
}

/// Changes the mode in the first line of an input of `lapw2` from `from` to `to`, if it is `from`.
fn set_mode(in2: &str, from: &str, to: &str) -> Result<()> {
    let text = wienx_core::files::read_to_string(in2)?;
    if let Some(rest) = text.strip_prefix(from) {
        // old or new, never a part
        let beside = format!("{in2}.writing");
        wienx_core::files::write(&beside, format!("{to}{rest}"))?;
        wienx_core::files::rename(&beside, in2)?;
    }
    Ok(())
}

fn present(path: &str) -> bool {
    std::fs::metadata(path).is_ok_and(|m| m.is_file() && m.len() > 0)
}

/// Copies `case.name` to `case.name_old` if it exists.
fn keep(case: &str, name: &str) -> Result<()> {
    let from = format!("{case}.{name}");
    if Path::new(&from).exists() {
        wienx_core::files::copy(&from, format!("{from}_old"))?;
    }
    Ok(())
}

struct Run<'a> {
    case: &'a str,
    complex: bool,
    dayfile: String,
    spin_polarized: bool,
    orbital: bool,
    programs: &'a mut dyn Programs,
    observe: &'a mut dyn FnMut(&Event),
    times: Vec<(Step, Duration)>,
}

impl Run<'_> {
    fn step(&mut self, step: Step) -> Result<()> {
        self.step_of(step, None)
    }

    /// The programs that run for each spin: once, or for spin up and then for spin down.
    fn each_spin(&mut self, step: Step) -> Result<()> {
        if self.spin_polarized {
            self.step_of(step, Some(Spin::Up))?;
            self.step_of(step, Some(Spin::Down))
        } else {
            self.step_of(step, None)
        }
    }

    fn step_of(&mut self, step: Step, spin: Option<Spin>) -> Result<()> {
        (self.observe)(&Event::Started(step, spin));
        let mut version = String::new();
        if step == Step::CoreSuperposition {
            version.push_str(" -lcore");
        }
        if step == Step::SpinDownTotal {
            version.push_str(" -sum");
        }
        if let Some(spin) = spin {
            let _ = write!(version, " -{}", spin.ending());
        }
        if self.complex && matches!(step, Step::Lapw1 | Step::Lapw2) {
            version.push_str(" -c");
        }
        if self.orbital && matches!(step, Step::Lapw1 | Step::Lapw2 | Step::Mixer) {
            version.push_str(" -orb");
        }
        append(
            &self.dayfile,
            &format!(">   {}{version}\t({} UTC) ", step.name(), now()),
        )?;
        let start = Instant::now();
        let done = self.programs.run(step, self.case, self.complex, spin);
        let time = start.elapsed();
        if let Err(e) = done {
            append(&self.dayfile, &format!("\n\n>   stop error: {e}\n"))?;
            return Err(e);
        }
        append(&self.dayfile, &format!("{:.3} s\n", time.as_secs_f64()))?;
        self.times.push((step, time));
        (self.observe)(&Event::Finished(step, spin, time));
        Ok(())
    }
}

/// Runs the cycle on the files of `case` (a path without ending) until the tests of `settings` are met or its
/// iterations are used up. Adds to `case.scf` and writes `case.dayfile`.
///
/// # Errors
/// If there is no density to start from (`case.clmsum`, or `case.clmsum_old` in its place), if a limit is not a
/// decimal number, if a program fails, or if a file cannot be read or written.
pub fn run(
    case: &str,
    settings: &Settings,
    programs: &mut dyn Programs,
    observe: &mut dyn FnMut(&Event),
) -> Result<Summary> {
    for limit in [&settings.energy, &settings.charge, &settings.force]
        .into_iter()
        .flatten()
    {
        convergence::Decimal::parse(limit)?;
    }
    if settings.iterations == 0 {
        return Err(Error::Invalid("the number of iterations must be at least one".into()));
    }
    let path = Path::new(case);
    let name = path
        .file_name()
        .map_or_else(|| case.to_string(), |n| n.to_string_lossy().into_owned());
    let directory = match path.parent() {
        Some(p) if !p.as_os_str().is_empty() => p.to_path_buf(),
        _ => Path::new(".").to_path_buf(),
    };
    let place = std::fs::canonicalize(&directory)
        .map_err(|e| Error::Invalid(format!("the directory {}: {e}", directory.display())))?;
    let (scf, dayfile) = (format!("{case}.scf"), format!("{case}.dayfile"));

    let mut head = format!("\nCalculating {name} in {}\n", place.display());
    let _ = writeln!(head, "using {}", settings.version);
    wienx_core::files::write(&dayfile, head)?;
    let mut label = format!("\n:LABEL1: Calculations in {}\n", place.display());
    let _ = writeln!(label, ":LABEL2: at {} UTC", now());
    let _ = writeln!(label, ":LABEL3: using {}\n", settings.version);
    let _ = writeln!(label, ":LABEL4: using the command: {}\n", settings.command);
    append(&scf, &label)?;

    // lapw0 needs a density; after an interrupted run only the copy may be there.
    let density = format!("{case}.clmsum");
    if !Path::new(&density).exists() {
        let old = format!("{density}_old");
        if !Path::new(&old).exists() {
            let why = format!("no {name}.clmsum(_old) file found, which is necessary for lapw0");
            append(&dayfile, &format!("{why}\n"))?;
            return Err(Error::Invalid(why));
        }
        wienx_core::files::copy(&old, &density)?;
    }
    let complex = present(&format!("{case}.in1c"));
    let stop = directory.join(".stop");
    let superposed_core = directory.join(".lcore").exists();

    let mut left = settings.iterations;
    append(
        &dayfile,
        &format!("\n\n    start \t({} UTC) with lapw0 ({left} to go)\n", now()),
    )?;
    let mut run = Run {
        case,
        complex,
        spin_polarized: settings.spin_polarized,
        orbital: settings.orbital,
        dayfile: dayfile.clone(),
        programs,
        observe,
        times: Vec::new(),
    };
    // The files of one spin or of both, by their endings.
    let polarized = settings.spin_polarized;
    let afm = settings.antiferromagnetic;
    if afm && !polarized {
        return Err(Error::Invalid(
            "an antiferromagnetic calculation needs the densities of both spins to start from".into(),
        ));
    }
    if afm && settings.fixed_moment.is_some() {
        return Err(Error::Invalid(
            "the spin moment of an antiferromagnet is zero by symmetry: a fixed spin moment cannot be asked for \
             together with it"
                .into(),
        ));
    }
    let orbital = settings.orbital;
    if orbital {
        let refuse = |what: &str| Err(Error::Invalid(format!("an orbital potential (LDA+U) {what}")));
        if !polarized {
            return refuse("needs a spin-polarized calculation");
        }
        if afm {
            return refuse("is not available for an antiferromagnet whose spin down is copied from spin up yet");
        }
        if settings.fixed_moment.is_some() {
            return refuse("is not available together with a fixed spin moment yet");
        }
        if settings.force.is_some() {
            return refuse("is not available together with forces yet");
        }
        for ending in ["inorb", if complex { "indmc" } else { "indm" }] {
            if !present(&format!("{case}.{ending}")) {
                return Err(Error::Invalid(format!(
                    "{name}.{ending} is missing or empty: it names the shells of the orbital potential"
                )));
            }
        }
    }
    if afm && !present(&format!("{case}.inclmcopy")) {
        return Err(Error::Invalid(format!(
            "{name}.inclmcopy is missing or empty: it names the atoms that change places between the two spins"
        )));
    }
    let (potentials, parts, densities, up): (&[&str], &[&str], &[&str], &str) = if afm {
        // as runafm_lapw: the potentials are kept with the densities, and there is no record of lapw1 -dn
        (
            &[],
            &["scf0", "scf1up", "scf2up", "scf2dn", "scfcup", "scfcdn"],
            &["clmsum", "clmup", "clmdn", "vspup", "vspdn", "vnsup", "vnsdn"],
            "up",
        )
    } else if orbital {
        (
            &["vspup", "vspdn", "vnsup", "vnsdn", "r2v", "r2vdn"],
            &[
                "scf0", "scforbup", "scforbdn", "scf1up", "scf1dn", "scf2up", "scf2dn", "scfcup", "scfcdn",
            ],
            &["clmsum", "clmup", "clmdn"],
            "up",
        )
    } else if polarized {
        (
            &["vspup", "vspdn", "vnsup", "vnsdn", "r2v", "r2vdn"],
            &["scf0", "scf1up", "scf1dn", "scf2up", "scf2dn", "scfcup", "scfcdn"],
            &["clmsum", "clmup", "clmdn"],
            "up",
        )
    } else {
        (
            &["vsp", "vns", "r2v"],
            &["scf0", "scf1", "scf2", "scfc"],
            &["clmsum"],
            "",
        )
    };
    // a fixed spin moment: the inputs of lapw2 for the two spins, as runfsm_lapw writes them at its start
    let in2 = format!("{case}.in2{}", if complex { "c" } else { "" });
    let fixed = match &settings.fixed_moment {
        None => None,
        Some(text) => {
            let moment: f64 = text
                .trim()
                .parse()
                .ok()
                .filter(|m: &f64| m.is_finite())
                .ok_or_else(|| Error::Invalid(format!("the fixed spin moment must be a number, got '{text}'")))?;
            if !polarized {
                return Err(Error::Invalid(
                    "a fixed spin moment needs a spin-polarized calculation".into(),
                ));
            }
            let kept = format!("{case}.in2_fsm");
            if !present(&kept) {
                wienx_core::files::copy(&in2, &kept)?;
            }
            let given = wienx_core::files::read_to_string(&kept)?;
            wienx_core::files::write(format!("{in2}up"), with_moment(&given, moment)?)?;
            wienx_core::files::write(format!("{in2}dn"), with_moment(&given, -moment)?)?;
            Some(kept)
        }
    };
    let input = if complex {
        format!("{case}.in1c")
    } else {
        format!("{case}.in1")
    };
    // What the script x does after lapw2 -up (or lapw2 without spin): the Fermi energy goes into the input of
    // lapw1.
    let fermi_into_input = |up: &str| -> Result<()> {
        let printed = std::fs::read_to_string(format!("{case}.scf2{up}")).unwrap_or_default();
        if let Some(new) = crate::in1::update(&wienx_core::files::read_to_string(&input)?, &printed)? {
            // old or new, never a part: the file lives on into the next iteration and into a run continued
            let beside = format!("{input}.writing");
            wienx_core::files::write(&beside, new)?;
            wienx_core::files::rename(&beside, &input)?;
        }
        Ok(())
    };
    // the inputs of lapw2 that carry its mode: with a fixed spin moment those of the two spins
    let modes: Vec<String> = if fixed.is_some() {
        vec![format!("{in2}up"), format!("{in2}dn")]
    } else {
        vec![in2.clone()]
    };
    // The forces are tested (-fc): the run starts without those of the valence states, as run_lapw -I does.
    let atoms = if settings.force.is_some() {
        let structure = wienx_core::files::read_to_string(format!("{case}.struct"))?;
        let count = structure
            .lines()
            .nth(1)
            .and_then(|l| l.get(27..30))
            .and_then(|t| t.trim().parse::<usize>().ok());
        let atoms =
            count.ok_or_else(|| Error::Invalid(format!("{name}.struct: the number of atoms cannot be read")))?;
        for input in &modes {
            set_mode(input, "FOR", "TOT")?;
        }
        atoms
    } else {
        0
    };
    // whether energy and charge had settled after the iteration before, and the forces before this one
    let (mut settled, mut force_done) = (false, settings.force.is_none());
    let mut iterations: Vec<Iteration> = Vec::new();
    let end = loop {
        let number = iterations.len() as u32 + 1;
        (run.observe)(&Event::Cycle { number, left });
        append(
            &dayfile,
            &format!("\n    cycle {number} \t({} UTC) \t({left} to go)\n\n", now()),
        )?;
        for name in potentials {
            keep(case, name)?;
        }
        run.step(Step::Lapw0)?;
        // the test of the forces, where run_lapw has it: on the record of the iterations before this one
        let mut force_test = None;
        if let Some(limit) = &settings.force {
            let potential = std::fs::read_to_string(format!("{case}.scf0")).unwrap_or_default();
            if !potential.lines().any(|l| l.contains(":FHF")) {
                let why = "Force-convergence not possible. Forces not present.";
                append(&dayfile, &format!("{why}\n"))?;
                return Err(Error::Invalid(format!(
                    "{why} No atom of this structure has a free coordinate: leave the test of the forces out"
                )));
            }
            if settled {
                let record = String::from_utf8_lossy(&wienx_core::files::read(&scf)?).into_owned();
                let test = convergence::forces(&record, limit, atoms)?;
                append(&dayfile, &format!(":FORCE convergence: {}\n", test.words()))?;
                force_done = test.converged;
                if force_done {
                    for input in &modes {
                        set_mode(input, "TOT", "FOR")?;
                    }
                }
                force_test = Some(test);
            }
        }
        let total_forces = mode_is(&modes[0], "FOR");
        // The orbital potential, as runsp_lapw -orb: the mixed density matrices of the iteration before are
        // kept as the old ones, and the potential of both spins is made from them.
        let mut first_matrices = false;
        if orbital {
            let remove = |ending: &str| -> Result<()> {
                let path = format!("{case}.{ending}");
                if Path::new(&path).exists() {
                    wienx_core::files::remove(&path)?;
                }
                Ok(())
            };
            for spin in ["up", "dn"] {
                remove(&format!("dmat{spin}_old"))?;
                keep(case, &format!("dmat{spin}"))?;
                remove(&format!("scforb{spin}"))?;
            }
            if present(&format!("{case}.dmatup")) {
                run.step_of(Step::Orb, Some(Spin::Up))?;
                run.step_of(Step::Orb, Some(Spin::Down))?;
            } else {
                // no density matrix yet: this iteration runs without the potential and gives the first one.
                // (The original leaves a potential of an earlier run in place here; it is removed.)
                first_matrices = true;
                for spin in ["up", "dn"] {
                    remove(&format!("vorb{spin}"))?;
                }
                append(&dayfile, "    no density matrix yet: orb is left out in this cycle\n")?;
            }
        }
        if afm {
            let copy = |from: &str, to: &str| -> Result<()> {
                if present(&format!("{case}.{from}")) {
                    wienx_core::files::copy(format!("{case}.{from}"), format!("{case}.{to}"))?;
                }
                Ok(())
            };
            run.step_of(Step::Lapw1, Some(Spin::Up))?;
            // both spins have the same eigenvalues
            copy("energyup", "energydn")?;
            copy("nshup", "nshdn")?;
            run.step_of(Step::Lapw2, Some(Spin::Up))?;
            fermi_into_input(up)?;
            let total = format!("{case}.clmsc");
            if Path::new(&total).exists() {
                wienx_core::files::remove(&total)?;
            }
            run.step(Step::SpinDown)?;
        } else if let Some(kept) = &fixed {
            let copy = |from: &str, to: &str| wienx_core::files::copy(format!("{case}.{from}"), format!("{case}.{to}"));
            run.step_of(Step::Lapw1, Some(Spin::Up))?;
            // lapw2 -up finds the Fermi energy of "both spins": both are spin up now
            copy("energyup", "energyUP")?;
            copy("energyup", "energydn")?;
            wienx_core::files::copy(format!("{in2}up"), &in2)?;
            run.step_of(Step::Lapw2, Some(Spin::Up))?;
            fermi_into_input(up)?;
            run.step_of(Step::Lapw1, Some(Spin::Down))?;
            copy("energydn", "energyDN")?;
            copy("energydn", "energyup")?;
            wienx_core::files::copy(format!("{in2}dn"), &in2)?;
            run.step_of(Step::Lapw2, Some(Spin::Down))?;
            wienx_core::files::copy(kept, &in2)?;
            // not in the script: the eigenvalues of spin up back under their name
            copy("energyUP", "energyup")?;
        } else {
            run.each_spin(Step::Lapw1)?;
            run.each_spin(Step::Lapw2)?;
            fermi_into_input(up)?;
        }
        if present(&format!("{case}.inc")) {
            run.each_spin(Step::Lcore)?;
            if superposed_core {
                // As run_lapw: the mixer then takes the core density from case.clmsc, with its parts outside
                // the spheres of their atoms, and case.clmcor must not be added a second time.
                run.each_spin(Step::CoreSuperposition)?;
                let spins: &[&str] = if polarized { &["up", "dn"] } else { &[""] };
                for spin in spins {
                    let core = format!("{case}.clmcor{spin}");
                    if present(&core) {
                        wienx_core::files::remove(&core)?;
                    }
                }
                let density = wienx_core::files::read_to_string(format!("{case}.clmsc{up}"))?;
                let mut note = String::from(
                    ":LCORE   core superposition due to .lcore file
         First and last fourier coefficient of PW \
                     representation:
",
                );
                for line in density
                    .lines()
                    .filter(|l| l.contains(" 0    0    0"))
                    .chain(density.lines().last())
                {
                    note.push_str(line);
                    note.push('\n');
                }
                append(&format!("{case}.scfc{up}"), &note)?;
            }
        }
        for part in parts {
            if let Ok(text) = std::fs::read(format!("{case}.{part}")) {
                let mut file = wienx_core::files::append(&scf)?;
                file.write_all(&text)?;
            }
        }
        for name in densities {
            keep(case, name)?;
        }
        if afm && present(&format!("{case}.weightup")) {
            wienx_core::files::copy(format!("{case}.weightup"), format!("{case}.weightdn"))?;
        }
        if orbital {
            // what lapw2 wrote, before the mixer puts the mixed matrices in its place
            for spin in ["up", "dn"] {
                let from = format!("{case}.dmat{spin}");
                if Path::new(&from).exists() {
                    wienx_core::files::copy(&from, format!("{from}_unmixed"))?;
                }
            }
        }
        run.step(Step::Mixer)?;
        if first_matrices {
            // the history of the mixer starts with the first iteration that has the potential
            let prefix = format!("{name}.broyd");
            for entry in std::fs::read_dir(&directory)?.flatten() {
                if entry.file_name().to_string_lossy().starts_with(&prefix) {
                    wienx_core::files::remove(entry.path())?;
                }
            }
        }
        if afm {
            run.step(Step::SpinDownTotal)?;
        }
        append(&scf, &wienx_core::files::read_to_string(format!("{case}.scfm"))?)?;

        // The tests read the whole record, also what earlier runs left in it, as the original does.
        let record = String::from_utf8_lossy(&wienx_core::files::read(&scf)?).into_owned();
        let energy_test = convergence::energy(&record, settings.energy.as_deref().unwrap_or("0"))?;
        let charge_test = convergence::charge(&record, settings.charge.as_deref().unwrap_or("0.0000"))?;
        let energy_done = settings.energy.is_none() || energy_test.converged;
        let charge_done = settings.charge.is_none() || charge_test.converged;
        let mut lines = format!(":ENERGY convergence:  {}\n", energy_test.words());
        let _ = writeln!(lines, ":CHARGE convergence:  {}", charge_test.words());
        let (e, c, f) = (u8::from(energy_done), u8::from(charge_done), u8::from(force_done));
        let _ = writeln!(lines, "ec cc fc and str_conv {e} {c} {f} 1");
        settled = energy_done && charge_done;
        let scfm = wienx_core::files::read_to_string(format!("{case}.scfm"))?;
        append(&dayfile, &lines)?;
        iterations.push(Iteration {
            number,
            energy: energy_test.last.clone(),
            distance: charge_test.last.clone(),
            energy_test,
            charge_test,
            force_test,
            total_forces,
            forces: convergence::printed_forces(&scfm),
            times: std::mem::take(&mut run.times),
        });
        (run.observe)(&Event::Iteration(&iterations[iterations.len() - 1]));
        left -= 1;

        if stop.exists() {
            wienx_core::files::remove(&stop)?;
            append(&dayfile, "\n>   stop due to .stop file\n")?;
            break End::Stopped;
        }
        if energy_done && charge_done && force_done {
            break End::Converged;
        }
        if left == 0 {
            let (end, what) = if !energy_done {
                (End::EnergyNotConverged, "energy")
            } else if !charge_done {
                (End::ChargeNotConverged, "charge")
            } else {
                (End::ForceNotConverged, "forces")
            };
            append(&dayfile, &format!("\n>   {what} in SCF NOT CONVERGED\n"))?;
            break end;
        }
    };
    if end != End::Stopped {
        append(&dayfile, "\n>   stop\n")?;
    }
    Ok(Summary { iterations, end })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_clock_gives_a_date() {
        let text = now();
        assert_eq!(text.len(), 19);
        assert!(text[..4].parse::<u32>().unwrap() >= 2026, "{text}");
        let month: u32 = text[5..7].parse().unwrap();
        let day: u32 = text[8..10].parse().unwrap();
        assert!((1..=12).contains(&month) && (1..=31).contains(&day), "{text}");
    }

    #[test]
    fn the_inputs_of_lapw2_for_a_fixed_moment_are_those_of_the_awk_line() {
        let in2 = "TOT             (TOT,FOR,QTL,EFG,FERMI)\n  -12.0      16.0   0.50 0.05  1   EMIN, NE, ESEPERMIN, ESEPER0, iqtlsave\nTETRA    0.000      (GAUSS,ROOT,TEMP,TETRA,ALL      eval)\n";
        let up = with_moment(in2, 2.2).unwrap();
        assert_eq!(
            up.lines().nth(1).unwrap(),
            "      -12.0      18.2     0.50 0.05      1 EMIN, NE, ESEPERMIN, ESEPER0, "
        );
        assert_eq!(up.lines().next(), in2.lines().next());
        assert_eq!(up.lines().nth(2), in2.lines().nth(2));
        let down = with_moment(in2, -2.0).unwrap();
        assert!(down.lines().nth(1).unwrap().starts_with("      -12.0      14     0.50"));
        assert_eq!(awk_number(13.799_999_999), "13.8");
        assert_eq!(awk_number(0.25), "0.25");
        assert_eq!(awk_number(123.456_789), "123.457");
    }

    #[test]
    fn limits_follow_the_options_of_the_original() {
        assert_eq!(
            Settings::with_limits(None, None, None).energy.as_deref(),
            Some("0.0001")
        );
        let s = Settings::with_limits(None, Some("0.001".into()), None);
        assert!(s.energy.is_none() && s.charge.is_some());
        let s = Settings::with_limits(Some("0.00001".into()), Some("0.001".into()), None);
        assert!(s.energy.is_some() && s.charge.is_some());
    }
}
