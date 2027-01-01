//! Application services of WienX.
//!
//! [`App::handle`] is the single entry point: it takes a method, a path and a JSON body and
//! returns a status and a JSON body, exactly as described in `API_CONTRACTS.md`. The desktop shell
//! calls it through one Tauri command and the optional server through HTTP, so both behave the
//! same and no scientific logic lives in either.

mod features;
mod jobs;
mod verification;

use serde::Deserialize;
use serde_json::{json, Value};
use std::path::Path;
use std::sync::Mutex;
use wienx_project::{Settings, Store, Update};
use wienx_resource::Monitor;
use wienx_structure::{cif, edit, symmetry, validate, wien2k, CellParameters, Lattice, Structure};

pub use features::{Feature, FEATURES};
pub use verification::{run as run_verification, Test, Verification};
pub use wienx_jobs::Engine;

/// Version of the application.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Status and body of an answer.
#[derive(Debug, Clone, PartialEq)]
pub struct Response {
    /// HTTP-style status code.
    pub status: u16,
    /// JSON body.
    pub body: Value,
}

/// A failure with its contract code.
#[derive(Debug)]
struct Failure {
    status: u16,
    code: &'static str,
    message: String,
    details: Value,
}

impl Failure {
    fn new(status: u16, code: &'static str, message: impl Into<String>) -> Self {
        Self {
            status,
            code,
            message: message.into(),
            details: Value::Null,
        }
    }
    fn bad(message: impl Into<String>) -> Self {
        Self::new(400, "bad_request", message)
    }
    fn not_found(what: impl Into<String>) -> Self {
        Self::new(404, "not_found", what)
    }
}

impl From<wienx_project::Error> for Failure {
    fn from(e: wienx_project::Error) -> Self {
        use wienx_project::Error as E;
        match &e {
            E::NotFound(_) => Self::new(404, "not_found", e.to_string()),
            E::Invalid(_) => Self::bad(e.to_string()),
            E::Damaged(_) | E::Io { .. } | E::Database(_) => Self::new(500, "storage", e.to_string()),
        }
    }
}

impl From<wienx_jobs::Error> for Failure {
    fn from(e: wienx_jobs::Error) -> Self {
        use wienx_jobs::Error as E;
        match &e {
            E::NotFound(_) => Self::new(404, "not_found", e.to_string()),
            E::Invalid(_) => Self::bad(e.to_string()),
            E::Io { .. } => Self::new(500, "storage", e.to_string()),
        }
    }
}

impl From<wienx_structure::Error> for Failure {
    fn from(e: wienx_structure::Error) -> Self {
        match &e {
            wienx_structure::Error::Unsupported(_) => Self::new(422, "unsupported", e.to_string()),
            _ => Self::bad(e.to_string()),
        }
    }
}

type Outcome = Result<(u16, Value), Failure>;

fn to_json<T: serde::Serialize>(value: &T) -> Result<Value, Failure> {
    serde_json::to_value(value)
        .map_err(|e| Failure::new(500, "internal", format!("the answer could not be encoded: {e}")))
}

fn ok<T: serde::Serialize>(value: &T) -> Outcome {
    Ok((200, to_json(value)?))
}

fn parse<T: for<'de> Deserialize<'de>>(body: &Value, what: &str) -> Result<T, Failure> {
    T::deserialize(body).map_err(|e| Failure::bad(format!("the request body is not a valid {what}: {e}")))
}

#[derive(Deserialize)]
struct NewProject {
    name: String,
    #[serde(default)]
    material: String,
    #[serde(default)]
    description: String,
}

#[derive(Deserialize)]
struct Named {
    name: String,
}

#[derive(Deserialize)]
struct EditRequest {
    structure: Structure,
    operation: edit::Operation,
}

#[derive(Deserialize)]
struct ImportRequest {
    format: String,
    #[serde(default)]
    filename: String,
    content: String,
}

#[derive(Deserialize)]
struct ExportRequest {
    structure: Structure,
    format: String,
}

#[derive(Deserialize)]
struct LayersRequest {
    structure: Structure,
    axis: usize,
    tolerance: Option<f64>,
}

#[derive(Deserialize)]
struct SymmetryRequest {
    structure: Structure,
    tolerance: Option<f64>,
}

#[derive(Deserialize)]
struct NewStructure {
    name: String,
    cell: CellParameters,
}

/// Heights within this many ångström of a neighbour belong to one layer, unless the request says otherwise.
pub const LAYER_TOLERANCE: f64 = 0.3;

/// Largest accepted size of an imported file.
pub const IMPORT_LIMIT: usize = 32 << 20;

fn checked(structure: &Structure) -> Result<Value, Failure> {
    Ok(json!({ "structure": to_json(structure)?, "report": to_json(&validate(structure))? }))
}

/// The application: storage, measurement state and the last verification run.
#[derive(Debug)]
pub struct App {
    store: Store,
    jobs: wienx_jobs::Manager,
    monitor: Monitor,
    verification: Mutex<Option<Verification>>,
}

/// The threads of one calculation: the budget of the settings (else the logical cores of the machine)
/// shared out evenly between the calculations that may run at the same time, at least one. With one
/// calculation at a time and no budget the choice is left to the engine (`None`).
fn threads_per_job(settings: &Settings, cores: usize) -> Option<u32> {
    if settings.concurrent_jobs <= 1 {
        return settings.thread_budget;
    }
    let all = settings
        .thread_budget
        .unwrap_or(u32::try_from(cores).unwrap_or(u32::MAX));
    Some((all / settings.concurrent_jobs).max(1))
}

impl App {
    /// Open the application on a data directory, creating it if needed.
    ///
    /// # Errors
    /// If the directory or its database cannot be used.
    pub fn open(home: &Path) -> wienx_project::Result<Self> {
        Self::open_with_engine(home, None)
    }

    /// As [`App::open`], with the program that runs calculations. Without one, jobs can be read but not
    /// started. Jobs that an earlier run left unfinished are recorded as interrupted.
    ///
    /// # Errors
    /// If the directory, its database or its jobs cannot be used.
    pub fn open_with_engine(home: &Path, engine: Option<Engine>) -> wienx_project::Result<Self> {
        let store = Store::open(home)?;
        let settings = store.settings()?;
        let jobs =
            wienx_jobs::Manager::open(&home.join("jobs"), engine, settings.concurrent_jobs as usize).map_err(|e| {
                match e {
                    wienx_jobs::Error::Io { what, source } => wienx_project::Error::Io { path: what, source },
                    other => wienx_project::Error::Invalid(other.to_string()),
                }
            })?;
        jobs.set_memory_limit(settings.memory_limit_bytes);
        Ok(Self {
            store,
            jobs,
            monitor: Monitor::new(),
            verification: Mutex::new(None),
        })
    }

    /// Default data directory: `$WIENX_HOME`, else `$XDG_DATA_HOME/wienx`, else `~/.local/share/wienx`.
    pub fn default_home() -> std::path::PathBuf {
        let var = |name: &str| {
            std::env::var_os(name)
                .filter(|v| !v.is_empty())
                .map(std::path::PathBuf::from)
        };
        var("WIENX_HOME")
            .or_else(|| var("XDG_DATA_HOME").map(|d| d.join("wienx")))
            .or_else(|| var("HOME").map(|h| h.join(".local/share/wienx")))
            .unwrap_or_else(|| std::path::PathBuf::from("wienx-data"))
    }

    /// The struct file a calculation starts from: the one given, or the one written from the structure of
    /// the project (then the second value is true).
    fn struct_file_of(&self, new: &jobs::NewCalculation) -> Result<(String, bool), Failure> {
        Ok(match &new.struct_file {
            Some(text) => {
                if text.len() > IMPORT_LIMIT {
                    return Err(Failure::bad(format!(
                        "the struct file has {} bytes; the limit is {IMPORT_LIMIT}",
                        text.len()
                    )));
                }
                // The engine reads the file again; this only refuses at once what is not a struct file.
                if let Err(e) = wien2k::read_struct(text) {
                    return Err(Failure::new(
                        422,
                        "invalid_structure",
                        format!("the struct file cannot be used: {e}"),
                    ));
                }
                (text.clone(), false)
            }
            None => {
                let Some(structure) = self.store.load_structure(&new.project_id)? else {
                    return Err(Failure::new(
                        422,
                        "no_structure",
                        "the project has no structure yet: import one, or give a struct file",
                    ));
                };
                // Atoms named by their element alone are what sgroup takes as one sort; without it
                // every atom stays an atom of its own.
                let names = if jobs::finds_symmetry(new) {
                    wien2k::AtomNames::Element
                } else {
                    wien2k::AtomNames::Numbered
                };
                let export = wien2k::write_struct(&structure, names).map_err(|e| {
                    Failure::new(
                        422,
                        "invalid_structure",
                        format!("the structure of the project cannot be written as a struct file: {e}"),
                    )
                })?;
                (export.text, true)
            }
        })
    }

    /// Answer one request. Never panics on bad input; every failure becomes an error body.
    pub fn handle(&self, method: &str, path: &str, body: &Value) -> Response {
        let segments: Vec<&str> = path
            .split('?')
            .next()
            .unwrap_or("")
            .split('/')
            .filter(|s| !s.is_empty())
            .collect();
        match self.route(&method.to_ascii_uppercase(), &segments, body) {
            Ok((status, body)) => Response { status, body },
            Err(f) => {
                if f.status >= 500 {
                    tracing::error!(method, path, code = f.code, "{}", f.message);
                } else {
                    tracing::debug!(method, path, code = f.code, "{}", f.message);
                }
                Response {
                    status: f.status,
                    body: json!({ "error": { "code": f.code, "message": f.message, "details": f.details } }),
                }
            }
        }
    }

    fn route(&self, method: &str, path: &[&str], body: &Value) -> Outcome {
        match (method, path) {
            ("GET", ["system", "health"]) => {
                ok(&json!({ "status": "ok", "version": VERSION, "data_dir": self.store.home().display().to_string() }))
            }
            ("GET", ["system", "resources"]) => self.resources(),
            ("GET", ["system", "verification"]) => ok(&*self.last_verification()?),
            ("POST", ["system", "verification", "run"]) => {
                let result = verification::run();
                tracing::info!(
                    passed = result.tests.iter().filter(|t| t.status == "passed").count(),
                    total = result.tests.len(),
                    "numerical verification"
                );
                *self.last_verification()? = Some(result.clone());
                ok(&result)
            }
            ("GET", ["system", "phonopy"]) => {
                // whether phonon calculations can run here: the engine looks, nothing is assumed
                let answer = match self.jobs.phonopy() {
                    Ok(text) => serde_json::from_str::<Value>(&text).unwrap_or_else(
                        |_| json!({ "available": false, "message": format!("the engine answered '{text}'") }),
                    ),
                    Err(e) => json!({ "available": false, "message": e.to_string() }),
                };
                Ok((200, answer))
            }
            ("GET", ["features"]) => ok(&FEATURES.as_slice()),
            ("GET", ["elements"]) => ok(&wienx_structure::elements::ELEMENTS.as_slice()),
            ("GET", ["settings"]) => ok(&self.store.settings()?),
            ("PUT", ["settings"]) => {
                let settings: Settings = parse(body, "Settings object")?;
                self.store.save_settings(&settings)?;
                self.jobs.set_limit(settings.concurrent_jobs as usize);
                self.jobs.set_memory_limit(settings.memory_limit_bytes);
                ok(&settings)
            }
            ("GET", ["projects"]) => {
                let jobs = self.jobs.list();
                let mut projects = self.store.list()?;
                for project in &mut projects {
                    project.calculation_count = jobs.iter().filter(|j| j.project_id == project.id).count();
                }
                ok(&projects)
            }
            ("POST", ["projects"]) => {
                let new: NewProject = parse(body, "project description")?;
                let project = self.store.create(&new.name, &new.material, &new.description)?;
                tracing::info!(id = %project.id, "project created");
                Ok((201, to_json(&project)?))
            }
            ("GET", ["projects", id]) => {
                let mut project = self.store.get(id)?;
                project.calculation_count = self.jobs.list().iter().filter(|j| j.project_id == project.id).count();
                ok(&project)
            }
            ("PATCH", ["projects", id]) => {
                let update: Update = parse(body, "project update")?;
                ok(&self.store.update(id, &update)?)
            }
            ("DELETE", ["projects", id]) => {
                let to = self.store.delete(id)?;
                tracing::info!(id, to = %to.display(), "project moved to trash");
                ok(&json!({ "trashed_to": to.display().to_string() }))
            }
            ("POST", ["projects", id, "duplicate"]) => {
                let named: Named = parse(body, "object with a name")?;
                Ok((201, to_json(&self.store.duplicate(id, &named.name)?)?))
            }
            ("GET", ["projects", id, "structure"]) => match self.store.load_structure(id)? {
                Some(s) => Ok((200, checked(&s)?)),
                None => Err(Failure::not_found("the project has no structure yet")),
            },
            ("PUT", ["projects", id, "structure"]) => {
                let structure: Structure = parse(body, "Structure")?;
                let report = validate(&structure);
                if !report.valid {
                    return Err(Failure {
                        status: 422,
                        code: "invalid_structure",
                        message: "the structure has errors and was not saved".into(),
                        details: to_json(&report)?,
                    });
                }
                let formula = report.summary.as_ref().map(|s| s.formula.clone()).unwrap_or_default();
                self.store.save_structure(id, &structure, &formula)?;
                tracing::info!(id, sites = structure.sites.len(), "structure saved");
                Ok((
                    200,
                    json!({ "structure": to_json(&structure)?, "report": to_json(&report)? }),
                ))
            }
            ("POST", ["structures", "validate"]) => ok(&validate(&parse::<Structure>(body, "Structure")?)),
            ("POST", ["structures", "edit"]) => {
                let request: EditRequest = parse(body, "edit request")?;
                Ok((200, checked(&edit::apply(&request.structure, &request.operation)?)?))
            }
            ("POST", ["structures", "layers"]) => {
                let request: LayersRequest = parse(body, "layers request")?;
                ok(&edit::layers(
                    &request.structure,
                    request.axis,
                    request.tolerance.unwrap_or(LAYER_TOLERANCE),
                )?)
            }
            ("POST", ["structures", "new"]) => {
                let new: NewStructure = parse(body, "new-structure request")?;
                let structure = Structure {
                    name: new.name.trim().to_string(),
                    lattice: Lattice {
                        vectors: new.cell.vectors()?,
                    },
                    sites: Vec::new(),
                };
                Ok((200, checked(&structure)?))
            }
            ("POST", ["structures", "import"]) => {
                let request: ImportRequest = parse(body, "import request")?;
                if request.content.len() > IMPORT_LIMIT {
                    return Err(Failure::bad(format!(
                        "the file has {} bytes; the limit is {IMPORT_LIMIT}",
                        request.content.len()
                    )));
                }
                let mut import = match request.format.as_str() {
                    "cif" => cif::read(&request.content)?,
                    "wien2k-struct" => wien2k::read_struct(&request.content)?,
                    other => {
                        return Err(Failure::new(
                            422,
                            "unsupported",
                            format!("format \"{other}\" is not supported; use \"cif\" or \"wien2k-struct\""),
                        ))
                    }
                };
                if import.structure.name.is_empty() {
                    import.structure.name = Path::new(&request.filename)
                        .file_stem()
                        .and_then(|s| s.to_str())
                        .unwrap_or("structure")
                        .to_string();
                }
                ok(
                    &json!({ "structure": to_json(&import.structure)?, "report": to_json(&validate(&import.structure))?, "notes": import.notes }),
                )
            }
            ("POST", ["structures", "export"]) => {
                let request: ExportRequest = parse(body, "export request")?;
                if request.format != "cif" {
                    return Err(Failure::new(
                        422,
                        "unsupported",
                        format!("format \"{}\" is not supported for export; use \"cif\"", request.format),
                    ));
                }
                let stem: String = request
                    .structure
                    .name
                    .chars()
                    .map(|c| {
                        if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                            c
                        } else {
                            '_'
                        }
                    })
                    .collect();
                ok(
                    &json!({ "filename": format!("{}.cif", if stem.is_empty() { "structure" } else { &stem }), "content": cif::write(&request.structure) }),
                )
            }
            ("POST", ["structures", "symmetry"]) => {
                let request: SymmetryRequest = parse(body, "symmetry request")?;
                let tolerance = match request.tolerance {
                    Some(t) => t,
                    None => self.store.settings()?.symmetry_tolerance,
                };
                match symmetry::analyse(&request.structure, tolerance) {
                    Ok(a) => ok(&a),
                    Err(e @ symmetry::Refusal::TooLarge(_)) => Err(Failure::new(422, "unsupported", e.to_string())),
                    Err(e @ symmetry::Refusal::Invalid) => Err(Failure::new(422, "invalid_structure", e.to_string())),
                    Err(e) => Err(Failure::bad(e.to_string())),
                }
            }
            ("GET", ["jobs"]) => ok(&jobs::list(&self.jobs, None)),
            ("GET", ["projects", id, "jobs"]) => {
                self.store.get(id)?;
                ok(&jobs::list(&self.jobs, Some(id)))
            }
            ("POST", ["jobs"]) => {
                let new: jobs::NewCalculation = parse(body, "calculation request")?;
                self.store.get(&new.project_id)?;
                if !self.jobs.has_engine() {
                    return Err(Failure::new(
                        503,
                        "unavailable",
                        "this installation has no engine to run calculations",
                    ));
                }
                let (struct_file, from_structure) = self.struct_file_of(&new)?;
                let cores = std::thread::available_parallelism().map_or(1, usize::from);
                let threads = threads_per_job(&self.store.settings()?, cores);
                let mut request = jobs::request(new, struct_file, from_structure, threads).map_err(Failure::bad)?;
                // the settings as they were given (they passed the checks above), for another calculation alike
                request.settings = body.get("settings").filter(|s| s.is_object()).cloned();
                let job = self.jobs.submit(&request)?;
                tracing::info!(id = %job.id, project = %job.project_id, "calculation submitted");
                Ok((201, jobs::summary(&job, &self.jobs.progress(&job.id)?)))
            }
            ("POST", ["jobs", "kmesh"]) => {
                let new: jobs::NewCalculation = parse(body, "calculation request")?;
                self.store.get(&new.project_id)?;
                if !self.jobs.has_engine() {
                    return Err(Failure::new(
                        503,
                        "unavailable",
                        "this installation has no engine to run calculations",
                    ));
                }
                let options = jobs::kmesh_options(&new).map_err(Failure::bad)?;
                let (struct_file, _) = self.struct_file_of(&new)?;
                let answer = self.jobs.kmesh(&struct_file, &options)?;
                let value: Value = serde_json::from_str(&answer)
                    .map_err(|_| Failure::new(500, "engine", format!("the engine answered '{answer}'")))?;
                Ok((200, value))
            }
            ("POST", ["jobs", "spheres"]) => {
                let new: jobs::NewCalculation = parse(body, "calculation request")?;
                self.store.get(&new.project_id)?;
                if !self.jobs.has_engine() {
                    return Err(Failure::new(
                        503,
                        "unavailable",
                        "this installation has no engine to run calculations",
                    ));
                }
                let (struct_file, from_structure) = self.struct_file_of(&new)?;
                let options = jobs::spheres_options(&new, from_structure).map_err(Failure::bad)?;
                let answer = self.jobs.spheres(&struct_file, &options)?;
                let value: Value = serde_json::from_str(&answer)
                    .map_err(|_| Failure::new(500, "engine", format!("the engine answered '{answer}'")))?;
                Ok((200, value))
            }
            ("GET", ["jobs", id]) => {
                let (job, progress) = (self.jobs.get(id)?, self.jobs.progress(id)?);
                let mut answer = jobs::summary(&job, &progress);
                answer["iteration_records"] = to_json(&progress.iterations)?;
                answer["end"] = to_json(&progress.end)?;
                answer["volume_records"] = to_json(&progress.volumes)?;
                answer["eos"] = to_json(&progress.eos)?;
                answer["shape"] = to_json(&progress.shape)?;
                answer["surface"] = to_json(&progress.surface)?;
                answer["geometry_records"] = to_json(&progress.geometries)?;
                answer["relaxation"] = to_json(&progress.relaxation)?;
                answer["phonopy"] = to_json(&progress.phonopy)?;
                answer["spheres"] = to_json(&progress.spheres)?;
                answer["displacement_records"] = to_json(&progress.displacements)?;
                answer["phonons"] = to_json(&progress.phonons)?;
                Ok((200, answer))
            }
            ("POST", ["jobs", id, "cancel"]) => {
                let job = self.jobs.cancel(id)?;
                tracing::info!(id, "calculation cancelled");
                ok(&jobs::summary(&job, &self.jobs.progress(id)?))
            }
            ("POST", ["jobs", id, "stop"]) => {
                let job = self.jobs.stop(id)?;
                tracing::info!(id, "calculation asked to stop after its iteration");
                ok(&jobs::summary(&job, &self.jobs.progress(id)?))
            }
            ("POST", ["jobs", id, "continue"]) => {
                if !self.jobs.has_engine() {
                    return Err(Failure::new(
                        503,
                        "unavailable",
                        "this installation has no engine to run calculations",
                    ));
                }
                let job = self.jobs.continue_job(id)?;
                tracing::info!(id, times = job.continued, "calculation continued");
                ok(&jobs::summary(&job, &self.jobs.progress(id)?))
            }
            ("POST", ["jobs", id, "postprocess"]) => {
                self.jobs.get(id)?;
                if !self.jobs.has_engine() {
                    return Err(Failure::new(
                        503,
                        "unavailable",
                        "this installation has no engine to run calculations",
                    ));
                }
                let asked: jobs::PostProcessing = parse(
                    body,
                    "request for a band structure, densities of states or optical spectra",
                )?;
                let job = self.jobs.post_process(id, jobs::post(asked).map_err(Failure::bad)?)?;
                tracing::info!(
                    id,
                    "band structure or densities of states asked for a finished calculation"
                );
                ok(&jobs::summary(&job, &self.jobs.progress(id)?))
            }
            ("DELETE", ["jobs", id]) => {
                self.jobs.delete(id)?;
                tracing::info!(id, "job deleted");
                ok(&json!({ "deleted": true }))
            }
            ("GET", ["jobs", id, "bands"]) => {
                // what the engine wrote for a plot; nothing is computed here
                let file = self.jobs.case_dir(id)?.join(format!("{}.bands.json", wienx_jobs::CASE));
                let text = std::fs::read_to_string(&file)
                    .map_err(|_| Failure::not_found("this calculation has no band structure"))?;
                let bands: Value = serde_json::from_str(&text)
                    .map_err(|_| Failure::not_found("the band structure of this calculation cannot be read"))?;
                ok(&bands)
            }
            ("GET", ["jobs", id, "dos"]) => {
                let file = self.jobs.case_dir(id)?.join(format!("{}.dos.json", wienx_jobs::CASE));
                let text = std::fs::read_to_string(&file)
                    .map_err(|_| Failure::not_found("this calculation has no densities of states"))?;
                let dos: Value = serde_json::from_str(&text)
                    .map_err(|_| Failure::not_found("the densities of states of this calculation cannot be read"))?;
                ok(&dos)
            }
            ("GET", ["jobs", id, "optics"]) => {
                let file = self
                    .jobs
                    .case_dir(id)?
                    .join(format!("{}.optics.json", wienx_jobs::CASE));
                let text = std::fs::read_to_string(&file)
                    .map_err(|_| Failure::not_found("this calculation has no optical spectra"))?;
                let optics: Value = serde_json::from_str(&text)
                    .map_err(|_| Failure::not_found("the optical spectra of this calculation cannot be read"))?;
                ok(&optics)
            }
            ("GET", ["jobs", id, "phonons"]) => {
                let file = self
                    .jobs
                    .case_dir(id)?
                    .join(format!("{}.phonons.json", wienx_jobs::CASE));
                let text = std::fs::read_to_string(&file)
                    .map_err(|_| Failure::not_found("this calculation has no phonons"))?;
                let phonons: Value = serde_json::from_str(&text)
                    .map_err(|_| Failure::not_found("the phonons of this calculation cannot be read"))?;
                ok(&phonons)
            }
            ("POST", ["jobs", id, "phonons", "spectra"]) => {
                // drawn by the engine from the lines of the phonon calculation; nothing is computed here
                let asked: jobs::VibrationalSpectra = parse(body, "request for spectra")?;
                let options = jobs::spectra_options(&asked).map_err(Failure::bad)?;
                let answer = self.jobs.spectra(id, &options)?;
                let value: Value = serde_json::from_str(&answer)
                    .map_err(|_| Failure::new(500, "engine", format!("the engine answered '{answer}'")))?;
                Ok((200, value))
            }
            ("GET", ["jobs", id, "log"]) => ok(&json!({ "text": self.jobs.log(id, jobs::TEXT_LIMIT)? })),
            ("GET", ["jobs", id, "files"]) => ok(&self.jobs.files(id)?),
            ("GET", ["jobs", id, "files", name]) => {
                let size = self
                    .jobs
                    .files(id)?
                    .iter()
                    .find(|f| f.name == *name)
                    .map_or(0, |f| f.size);
                let text = self.jobs.file(id, name, jobs::TEXT_LIMIT)?;
                ok(&json!({ "name": name, "size": size, "truncated": size > jobs::TEXT_LIMIT, "text": text }))
            }
            (
                _,
                ["system", ..]
                | ["features"]
                | ["elements"]
                | ["settings"]
                | ["projects", ..]
                | ["structures", ..]
                | ["jobs", ..],
            ) => Err(Failure::new(
                405,
                "bad_request",
                format!("{method} is not available for /{}", path.join("/")),
            )),
            _ => Err(Failure::not_found(format!(
                "/{} is not part of the API",
                path.join("/")
            ))),
        }
    }

    fn last_verification(&self) -> Result<std::sync::MutexGuard<'_, Option<Verification>>, Failure> {
        self.verification.lock().map_err(|_| {
            Failure::new(
                500,
                "internal",
                "the verification record is unusable after an earlier failure",
            )
        })
    }

    fn resources(&self) -> Outcome {
        let disks: Vec<_> = [
            ("projects", self.store.projects_dir()),
            ("temporary files", std::env::temp_dir()),
        ]
        .iter()
        .filter_map(|(purpose, path)| wienx_resource::disk(purpose, path))
        .collect();
        ok(&json!({
            "cpu": wienx_resource::cpu(),
            "memory": wienx_resource::memory(),
            "numa": wienx_resource::numa(),
            "disks": disks,
            "gpus": wienx_resource::gpus(),
            "libraries": wienx_resource::libraries(),
            "usage": self.monitor.usage(),
            "measured_at": wienx_project::now(),
        }))
    }
}

#[cfg(test)]
mod thread_tests {
    use super::*;

    #[test]
    fn threads_are_shared_out_between_the_calculations_that_may_run() {
        let with = |concurrent_jobs, thread_budget| Settings {
            concurrent_jobs,
            thread_budget,
            ..Settings::default()
        };
        // one at a time: the budget as it is, or the choice of the engine
        assert_eq!(threads_per_job(&with(1, None), 16), None);
        assert_eq!(threads_per_job(&with(1, Some(6)), 16), Some(6));
        // several: an even share of the budget, else of the cores, never less than one
        assert_eq!(threads_per_job(&with(2, None), 16), Some(8));
        assert_eq!(threads_per_job(&with(3, Some(8)), 16), Some(2));
        assert_eq!(threads_per_job(&with(8, Some(4)), 16), Some(1));
    }
}
