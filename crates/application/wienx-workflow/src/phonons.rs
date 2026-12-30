//! Phonons by finite displacements, with Phonopy for everything that is lattice dynamics.
//!
//! Phonopy (an external Python package, found on the machine or not) makes the supercell and the displaced
//! supercells for the symmetry of the crystal, and from the forces on all atoms of every displaced supercell
//! the force constants, the dispersion, the density of states and the thermal properties. WienX gives it the
//! unit cell, writes every displaced supercell as a struct file with the atoms grouped that its remaining
//! symmetry makes equivalent, runs a cycle with total forces on it, and turns the forces on the inequivalent
//! atoms into forces on all atoms. What is asked of Phonopy is in `phonons.py`, which is written next to the
//! case and run there.
//!
//! Units at the border: Phonopy has angstrom, eV/angstrom and THz; the engine has bohr and mRy/bohr.

use crate::positions::{Frame, EV_ANGSTROM_PER_MRY_BOHR};
use serde_json::{json, Value};
use std::process::Command;
use wienx_core::{Error, Result};
use wienx_crystal::{Site, Structure};
use wienx_electronic_structure::bands;
use wienx_geometry::lattice::{Kind, Lattice as Bravais};

/// Bohr radius in angstrom (CODATA 2018), the one behind [`EV_ANGSTROM_PER_MRY_BOHR`].
const BOHR: f64 = 0.529_177_210_903;
/// Wave number in cm⁻¹ of a frequency of 1 THz: 10¹² / c with c in cm/s.
pub(crate) const CM_PER_THZ: f64 = 33.356_409_519_815_2;
/// A mode below this, in THz, counts as imaginary (an instability) and not as noise around zero.
pub(crate) const IMAGINARY_BELOW: f64 = -0.1;
/// What is asked of Phonopy.
const HELPER: &str = include_str!("phonons.py");
type M3 = [[f64; 3]; 3];

/// The settings of a phonon calculation.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Phonons {
    /// How many cells the supercell has along the three vectors that the positions of the struct file refer
    /// to (the conventional cell; for an R lattice the rhombohedral one).
    pub supercell: [usize; 3],
    /// The length of a displacement in angstrom.
    pub distance: f64,
    /// The q-mesh of the density of states and the thermal properties.
    pub mesh: [usize; 3],
    /// The highest temperature of the thermal properties in K.
    pub highest_temperature: f64,
    /// Born effective charges, if they are asked for.
    pub born: Option<Born>,
    /// Raman activities, if they are asked for.
    pub raman: Option<Raman>,
    /// How many displaced supercells are calculated at the same time (`-at-once N`), each in a directory of its
    /// own and with its part of the threads; 1: one after the other in the directory of the case.
    pub at_once: usize,
}

/// The settings of the Raman activities: how the dielectric tensor of the electrons of every displaced unit cell
/// is calculated.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Raman {
    /// k-points in the whole zone and the upper limit of the states.
    pub asked: crate::optics::Asked,
    /// The transitions are summed on a mesh this many times finer, with the bands between the k-points from k·p.
    pub finer: Option<u32>,
}

impl Raman {
    /// From `-raman N`, `-raman-de E` and `-raman-finer M`.
    pub(crate) fn new(kpoints: &str, above: Option<&str>, finer: Option<&str>) -> Result<Self> {
        let finer = match finer {
            None => None,
            Some(text) => Some(
                text.parse::<u32>()
                    .ok()
                    .filter(|m| (2..=15).contains(m))
                    .ok_or_else(|| {
                        Error::Invalid(format!(
                            "-raman-finer needs a whole number from 2 to 15: how many times finer the mesh of the \
                     transitions is than the k-points of -raman; got '{text}'"
                        ))
                    })?,
            ),
        };
        Ok(Self {
            asked: crate::optics::Asked::new(Some(kpoints), above)?,
            finer,
        })
    }
}

/// The settings of the Born effective charges.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Born {
    /// The k-points of the Berry phases along the three reciprocal vectors of the cell that the positions of
    /// the struct file refer to.
    pub mesh: [usize; 3],
    /// The dielectric tensor of the electrons as it was given (Cartesian, the axes of the struct file): with it
    /// the frequencies get the splitting of the longitudinal modes.
    pub dielectric: Option<M3>,
    /// The dielectric tensor of the electrons is calculated instead (`-epsilon calculated`), with these
    /// settings.
    pub calculated: Option<crate::optics::Asked>,
}

impl Born {
    /// From `-born N1,N2,N3` and `-epsilon`: one number (a cubic crystal), three (the diagonal) or the nine of
    /// the tensor, row by row; or the word `calculated`, with which `-epsilon-k` (k-points in the zone) and
    /// `-epsilon-de` (states up to so many Ry above the Fermi energy) may come.
    pub(crate) fn new(
        mesh: &str,
        dielectric: Option<&str>,
        (kpoints, above): (Option<&str>, Option<&str>),
    ) -> Result<Self> {
        let calculated = if dielectric == Some("calculated") {
            Some(crate::optics::Asked::new(kpoints, above)?)
        } else if kpoints.or(above).is_some() {
            return Err(Error::Invalid(
                "-epsilon-k and -epsilon-de belong to -epsilon calculated".into(),
            ));
        } else {
            None
        };
        let dielectric = match dielectric {
            None | Some("calculated") => None,
            Some(text) => {
                let bad = || {
                    Error::Invalid(format!(
                        "-epsilon needs the dielectric constant of the electrons: one number, the three of the \
                         diagonal or the nine of the symmetric tensor, each on the diagonal from 1 to 1000, or the \
                         word calculated; got '{text}'"
                    ))
                };
                let numbers: Vec<f64> = text
                    .split(',')
                    .map(|w| w.trim().parse::<f64>().ok().filter(|v| v.is_finite()))
                    .collect::<Option<_>>()
                    .ok_or_else(bad)?;
                let mut tensor = [[0.0; 3]; 3];
                match numbers[..] {
                    [e] => (0..3).for_each(|i| tensor[i][i] = e),
                    [x, y, z] => tensor = [[x, 0.0, 0.0], [0.0, y, 0.0], [0.0, 0.0, z]],
                    [..] if numbers.len() == 9 => {
                        tensor = std::array::from_fn(|i| std::array::from_fn(|j| numbers[3 * i + j]));
                    }
                    _ => return Err(bad()),
                }
                let symmetric = (0..3).all(|i| (0..3).all(|j| (tensor[i][j] - tensor[j][i]).abs() < 1e-9));
                if !symmetric || (0..3).any(|i| !(1.0..=1000.0).contains(&tensor[i][i])) {
                    return Err(bad());
                }
                Some(tensor)
            }
        };
        Ok(Self {
            mesh: three(mesh, "-born", 24)?,
            dielectric,
            calculated,
        })
    }
}

fn three(text: &str, option: &str, most: usize) -> Result<[usize; 3]> {
    let numbers: Vec<usize> = text
        .split([',', 'x'])
        .map(|w| w.trim().parse::<usize>().unwrap_or(0))
        .collect();
    match numbers[..] {
        [a, b, c] if numbers.iter().all(|n| (1..=most).contains(n)) => Ok([a, b, c]),
        _ => Err(Error::Invalid(format!(
            "{option} needs three whole numbers from 1 to {most}, such as 2,2,2; got '{text}'"
        ))),
    }
}

impl Phonons {
    /// From `-phonons N1,N2,N3` and what belongs to it. Defaults: displacements of 0.01 Å (that of Phonopy),
    /// a q-mesh of 16 points along every axis, temperatures up to 1000 K.
    pub(crate) fn new(
        supercell: &str,
        distance: Option<&str>,
        mesh: Option<&str>,
        highest_temperature: Option<&str>,
    ) -> Result<Self> {
        let within = |text: Option<&str>, default: f64, (low, high): (f64, f64), what: &str| -> Result<f64> {
            match text {
                None => Ok(default),
                Some(t) => t
                    .parse::<f64>()
                    .ok()
                    .filter(|v| (low..=high).contains(v))
                    .ok_or_else(|| Error::Invalid(format!("{what} between {low} and {high}, got '{t}'"))),
            }
        };
        Ok(Self {
            supercell: three(supercell, "-phonons", 6)?,
            distance: within(distance, 0.01, (0.001, 0.2), "-displacement needs a length in angstrom")?,
            mesh: match mesh {
                Some(text) => three(text, "-qmesh", 60)?,
                None => [16, 16, 16],
            },
            highest_temperature: within(
                highest_temperature,
                1000.0,
                (10.0, 5000.0),
                "-tmax needs a temperature in K",
            )?,
            born: None,
            raman: None,
            at_once: 1,
        })
    }
}

/// The Python that has Phonopy, and the version of Phonopy it has.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Found {
    pub python: String,
    pub version: String,
}

fn version_with(python: &str) -> Option<String> {
    let out = Command::new(python)
        .args(["-c", "import phonopy; print(phonopy.__version__)"])
        .output()
        .ok()?;
    let version = String::from_utf8_lossy(&out.stdout).trim().to_string();
    (out.status.success() && !version.is_empty()).then_some(version)
}

/// Looks for Phonopy: the Python named by `WIENX_PHONOPY_PYTHON`; else the one that the command `phonopy` on
/// the search path starts with; else `python3`.
///
/// # Errors
/// Where it was looked for, and how it is installed.
pub fn find() -> std::result::Result<Found, String> {
    let mut tried: Vec<String> = Vec::new();
    if let Ok(python) = std::env::var("WIENX_PHONOPY_PYTHON") {
        if !python.trim().is_empty() {
            return match version_with(&python) {
                Some(version) => Ok(Found { python, version }),
                None => Err(format!(
                    "WIENX_PHONOPY_PYTHON names {python}, which cannot import phonopy"
                )),
            };
        }
    }
    // the first line of the command phonopy names its interpreter
    let on_path = std::env::var_os("PATH")
        .into_iter()
        .flat_map(|paths| std::env::split_paths(&paths).collect::<Vec<_>>())
        .map(|dir| dir.join("phonopy"))
        .find(|p| p.is_file());
    if let Some(script) = on_path {
        let first = std::fs::read_to_string(&script)
            .ok()
            .and_then(|text| text.lines().next().map(str::to_string));
        if let Some(python) = first.as_deref().and_then(|l| l.strip_prefix("#!")).map(str::trim) {
            if let Some(version) = version_with(python) {
                return Ok(Found {
                    python: python.to_string(),
                    version,
                });
            }
            tried.push(python.to_string());
        }
    }
    if let Some(version) = version_with("python3") {
        return Ok(Found {
            python: "python3".into(),
            version,
        });
    }
    tried.push("python3".into());
    // the place that the message below proposes
    if let Some(home) = std::env::var_os("HOME") {
        let python = std::path::Path::new(&home).join(".local/phonopy-venv/bin/python");
        if let Some(python) = python.to_str() {
            if let Some(version) = version_with(python) {
                return Ok(Found {
                    python: python.to_string(),
                    version,
                });
            }
            tried.push(python.to_string());
        }
    }
    Err(format!(
        "Phonopy was not found (tried: {}). It is not part of WienX: install it, for example with \
         'python3 -m venv ~/.local/phonopy-venv && ~/.local/phonopy-venv/bin/pip install phonopy', which is \
         one of the places looked at; a Python elsewhere is named by the environment variable WIENX_PHONOPY_PYTHON",
        tried.join(", ")
    ))
}

/// Runs one task of `phonons.py` in the directory of the case and returns its answer.
pub(crate) fn ask(found: &Found, task: &str, request: &Value) -> Result<Value> {
    let (script, asked, answered) = (
        "phonons.py",
        format!("phonons_{task}.json"),
        format!("phonons_{task}_answer.json"),
    );
    wienx_core::files::write(script, HELPER)?;
    wienx_core::files::write(&asked, format!("{request}\n"))?;
    let _ = std::fs::remove_file(&answered);
    let out = Command::new(&found.python)
        .args([script, &asked, &answered])
        .output()
        .map_err(|e| Error::Invalid(format!("{} could not be started: {e}", found.python)))?;
    let answer: Option<Value> = std::fs::read_to_string(&answered)
        .ok()
        .and_then(|text| serde_json::from_str(&text).ok());
    match answer {
        Some(answer) if answer.get("error").is_none() && out.status.success() => Ok(answer),
        Some(answer) => {
            // the whole of it for the record of the calculation: a file next to the case and the output
            let log = format!("phonons_{task}_error.log");
            let report = failure_report(found, task, &asked, &answer);
            let kept = wienx_core::files::write(&log, &report).is_ok();
            eprintln!("{report}");
            Err(Error::Invalid(failure_message(
                task,
                &answer,
                kept.then_some(log.as_str()),
            )))
        }
        None => {
            let stderr = String::from_utf8_lossy(&out.stderr);
            let log = format!("phonons_{task}_error.log");
            let report = format!(
                "Phonopy ({task}) gave no answer.\nPython: {}\nRequest: {asked}\nWhat Python wrote:\n{stderr}\n",
                found.python
            );
            let kept = wienx_core::files::write(&log, &report).is_ok();
            eprintln!("{report}");
            Err(Error::Invalid(format!(
                "Phonopy ({task}) gave no answer: {}{}",
                stderr.lines().last().unwrap_or("no message"),
                if kept {
                    format!(" (what Python wrote is in {log})")
                } else {
                    String::new()
                }
            )))
        }
    }
}

/// The versions that the helper reports, in one line: "Phonopy 2.34.1, spglib 2.4.0, numpy 1.26.4, Python 3.12.3".
pub(crate) fn versions_line(versions: &Value) -> String {
    let of = |name: &str| versions[name].as_str().unwrap_or("not found").to_string();
    format!(
        "Phonopy {}, spglib {}, numpy {}, Python {}",
        of("phonopy"),
        of("spglib"),
        of("numpy"),
        of("python")
    )
}

/// One line for the user when a task of the helper failed: the task, what happened, where, and with which
/// versions.
pub(crate) fn failure_message(task: &str, answer: &Value, log: Option<&str>) -> String {
    let mut message = format!(
        "Phonopy ({task}): {}",
        answer["error"].as_str().unwrap_or("it ended with an error")
    );
    if let Some(place) = answer["where"].as_str() {
        message.push_str(&format!(" [in {place}]"));
    }
    if answer["versions"].is_object() {
        message.push_str(&format!(" [{}]", versions_line(&answer["versions"])));
    }
    if let Some(log) = log {
        message.push_str(&format!("; the traceback is in {log}"));
    }
    message
}

/// Everything that is known about a failed task, for a file and the output of the calculation.
fn failure_report(found: &Found, task: &str, request_file: &str, answer: &Value) -> String {
    let versions = &answer["versions"];
    let mut lines = vec![
        format!("Phonopy task '{task}' failed."),
        format!("Error: {}", answer["error"].as_str().unwrap_or("unknown")),
        format!("Exception: {}", answer["exception"].as_str().unwrap_or("unknown")),
        format!("In: {}", answer["where"].as_str().unwrap_or("unknown")),
        format!("Python asked: {}", found.python),
        format!(
            "Python that ran: {} ({})",
            versions["executable"].as_str().unwrap_or("unknown"),
            versions["python"].as_str().unwrap_or("unknown")
        ),
    ];
    for package in ["phonopy", "spglib", "numpy", "scipy", "h5py", "pyyaml"] {
        lines.push(format!(
            "{package}: {}",
            versions[package].as_str().unwrap_or("not installed")
        ));
    }
    lines.push(format!("Request: {request_file} (kept next to the case)"));
    lines.push(String::new());
    lines.push(
        answer["traceback"]
            .as_str()
            .unwrap_or("no traceback")
            .trim_end()
            .to_string(),
    );
    lines.join("\n") + "\n"
}

/// The versions of Python and of the packages that Phonopy needs, as the Python found reports them: one JSON
/// object (`python`, `executable`, `phonopy`, `spglib`, `numpy`, `scipy`, ...), or nothing if it cannot say.
pub fn environment(found: &Found) -> Option<Value> {
    const ASK: &str = "import json, sys\nfrom importlib import metadata\nout = {'python': sys.version.split()[0], \
                       'executable': sys.executable}\nfor p in ('phonopy', 'spglib', 'numpy', 'scipy', 'h5py', \
                       'PyYAML'):\n    try:\n        out[p.lower()] = metadata.version(p)\n    except Exception:\n        \
                       out[p.lower()] = None\nprint(json.dumps(out))";
    let out = Command::new(&found.python).args(["-c", ASK]).output().ok()?;
    out.status
        .success()
        .then(|| serde_json::from_slice(&out.stdout).ok())
        .flatten()
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The unit cell of a struct file as Phonopy needs it.
pub(crate) struct Unit {
    pub structure: Structure,
    /// The vectors that the positions refer to, one per row, bohr.
    pub vectors: M3,
    /// Every atom of that cell: the inequivalent atom it belongs to and its position.
    pub atoms: Vec<(usize, [f64; 3])>,
    /// The primitive vectors in those vectors, one per column, as Phonopy wants its primitive matrix.
    pub primitive: M3,
    /// The primitive vectors, one per row, bohr.
    primitive_vectors: M3,
}

impl Unit {
    pub(crate) fn new(text: &str) -> Result<Self> {
        let structure: Structure = text.parse()?;
        let bravais = Bravais::new(&structure)?;
        let h = 0.5;
        let centring: &[[f64; 3]] = match bravais.kind {
            Kind::FaceCentred => &[[0.0, 0.0, 0.0], [0.0, h, h], [h, 0.0, h], [h, h, 0.0]],
            Kind::BodyCentred => &[[0.0, 0.0, 0.0], [h, h, h]],
            Kind::BaseXy => &[[0.0, 0.0, 0.0], [h, h, 0.0]],
            Kind::BaseXz => &[[0.0, 0.0, 0.0], [h, 0.0, h]],
            Kind::BaseYz => &[[0.0, 0.0, 0.0], [0.0, h, h]],
            _ => &[[0.0, 0.0, 0.0]],
        };
        let mut atoms = Vec::new();
        for (number, site) in structure.sites.iter().enumerate() {
            for p in &site.positions {
                for t in centring {
                    atoms.push((number, std::array::from_fn(|d| (p[d] + t[d]).rem_euclid(1.0))));
                }
            }
        }
        let columns = [[1, 0, 0], [0, 1, 0], [0, 0, 1]].map(|n| bravais.translation(n));
        let primitive = std::array::from_fn(|row| std::array::from_fn(|column| columns[column][row]));
        Ok(Self {
            vectors: bravais.coordinate_vectors(),
            primitive_vectors: bravais.primitive_vectors(),
            structure,
            atoms,
            primitive,
        })
    }

    /// How many primitive cells the cell of the positions holds: 4 for an F lattice, 2 for B and the
    /// base-centred ones, else 1.
    pub(crate) fn centring(&self) -> usize {
        let primitive: usize = self.structure.sites.iter().map(|s| s.positions.len()).sum();
        (self.atoms.len() / primitive.max(1)).max(1)
    }

    /// The request for the displaced supercells.
    pub(crate) fn request(&self, settings: &Phonons) -> Value {
        json!({
            "task": "displacements",
            "lattice": self.vectors.map(|v| v.map(|x| x * BOHR)),
            "positions": self.atoms.iter().map(|a| a.1).collect::<Vec<_>>(),
            "numbers": self.atoms.iter().map(|a| self.structure.sites[a.0].z.round() as u32).collect::<Vec<_>>(),
            "supercell": settings.supercell,
            "primitive": self.primitive,
            "distance": settings.distance,
        })
    }

    /// The request for the displaced unit cells of the Born effective charges.
    pub(crate) fn born_request(&self, settings: &Phonons) -> Value {
        let mut request = self.request(settings);
        request["task"] = json!("born");
        request
    }

    /// The products of the vectors that the positions refer to, bohr²: what a cell with the same vectors in
    /// other axes shares with this one.
    pub(crate) fn products(&self) -> M3 {
        std::array::from_fn(|i| std::array::from_fn(|j| dot(self.vectors[i], self.vectors[j])))
    }

    /// The vectors of the supercell, one per row, bohr.
    fn supercell_vectors(&self, cells: [usize; 3]) -> M3 {
        std::array::from_fn(|i| self.vectors[i].map(|x| x * cells[i] as f64))
    }

    /// The struct file of a displaced supercell: lattice `P` (or `H` for a hexagonal cell repeated equally
    /// along a and b) with the cell of the supercell, the atoms that Phonopy found equivalent as sets, and
    /// for every atom the sphere and the radial mesh of the atom of the unit cell it is an image of.
    ///
    /// `unit_atom` names for every atom of the supercell the atom of the unit cell; `positions` and
    /// `equivalent` are those of the displaced supercell.
    pub(crate) fn displaced(
        &self,
        cells: [usize; 3],
        unit_atom: &[usize],
        positions: &[[f64; 3]],
        equivalent: &[usize],
        number: usize,
    ) -> Result<Structure> {
        if unit_atom.len() != positions.len() || equivalent.len() != positions.len() {
            return Err(Error::Invalid(
                "Phonopy's supercell and its displaced cell have different numbers of atoms".into(),
            ));
        }
        let vectors = self.supercell_vectors(cells);
        let lengths = vectors.map(|v| dot(v, v).sqrt());
        let angle = |a: usize, b: usize| {
            let degrees = (dot(vectors[a], vectors[b]) / (lengths[a] * lengths[b]))
                .acos()
                .to_degrees();
            // exactly 90 and 120 where the cell has them
            [90.0, 120.0, 60.0]
                .into_iter()
                .find(|exact| (degrees - exact).abs() < 1e-9)
                .unwrap_or(degrees)
        };
        let hexagonal = self.structure.lattice.starts_with('H') && cells[0] == cells[1];
        // a rhombohedral cell repeated equally is rhombohedral: its struct file has the hexagonal a and c
        let rhombohedral = self.structure.lattice.starts_with('R');
        if rhombohedral && !(cells[0] == cells[1] && cells[1] == cells[2]) {
            return Err(Error::Invalid(
                "for a rhombohedral lattice (R) the supercell needs the same number of cells along all three \
                 vectors, such as 2,2,2: another one is a triclinic cell with three acute angles, in which the \
                 symmetry is not found reliably"
                    .into(),
            ));
        }
        let mut sets: Vec<(usize, Vec<usize>)> = Vec::new();
        for (atom, first) in equivalent.iter().enumerate() {
            match sets.iter_mut().find(|s| s.0 == *first) {
                Some(set) => set.1.push(atom),
                None => sets.push((*first, vec![atom])),
            }
        }
        if sets.len() > 999 {
            return Err(Error::Invalid(format!(
                "displacement {number}: {} inequivalent atoms in the supercell; a struct file holds at most 999",
                sets.len()
            )));
        }
        let mut sites = Vec::with_capacity(sets.len());
        for (n, (_, members)) in sets.iter().enumerate() {
            let of = |atom: usize| -> Result<usize> {
                unit_atom
                    .get(atom)
                    .and_then(|u| self.atoms.get(*u))
                    .map(|a| a.0)
                    .ok_or_else(|| Error::Invalid("Phonopy names an atom that the unit cell does not have".into()))
            };
            let site = of(members[0])?;
            for member in members {
                if of(*member)? != site {
                    return Err(Error::Invalid(format!(
                        "displacement {number}: atoms of different inequivalent atoms of the unit cell would be \
                         equivalent in the supercell"
                    )));
                }
            }
            let given = &self.structure.sites[site];
            sites.push(Site {
                index: -(n as i32 + 1),
                positions: members.iter().map(|m| positions[*m].map(wrapped)).collect(),
                isplit: 8,
                name: given.name.clone(),
                mesh_points: given.mesh_points,
                r0: given.r0,
                rmt: given.rmt,
                z: given.z,
                local_rotation: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            });
        }
        Ok(Structure {
            title: format!("displacement {number} for phonons"),
            lattice: if hexagonal {
                "H"
            } else if rhombohedral {
                "R"
            } else {
                "P"
            }
            .to_string(),
            space_group: String::new(),
            mode: self.structure.mode.clone(),
            lengths: if rhombohedral {
                self.structure.lengths.map(|x| x * cells[0] as f64)
            } else {
                lengths
            },
            angles: if rhombohedral {
                self.structure.angles
            } else {
                [angle(1, 2), angle(0, 2), angle(0, 1)]
            },
            sites,
            operations: Vec::new(),
        })
    }

    /// The forces on all atoms of a displaced supercell in the order and the axes of Phonopy, eV/Å, from the
    /// total forces on the first atoms of the sets of the struct file the cycle ran on (in the local
    /// coordinates of those atoms, mRy/bohr, as the mixer prints them).
    pub(crate) fn forces(
        &self,
        cells: [usize; 3],
        calculated: &Structure,
        local: &[[f64; 3]],
        positions: &[[f64; 3]],
    ) -> Result<Vec<[f64; 3]>> {
        let frame = Frame::new(calculated)?;
        if local.len() != frame.sets() {
            return Err(Error::Invalid(format!(
                "{} forces for {} inequivalent atoms",
                local.len(),
                frame.sets()
            )));
        }
        let all = frame.all_forces(&frame.global(local));
        let there = frame.start_positions();
        if there.len() != positions.len() {
            return Err(Error::Invalid(format!(
                "the struct file of the cycle has {} atoms, the displaced supercell {}",
                there.len(),
                positions.len()
            )));
        }
        // the same vector in the axes of Phonopy: its products with the vectors of the cell are the same
        let ours = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|e| frame.cartesian(e));
        let theirs = wienx_mixing::cell::invert(&self.supercell_vectors(cells))?;
        let mut out = vec![[f64::NAN; 3]; positions.len()];
        for (position, force) in there.iter().zip(&all) {
            let apart = |p: &[f64; 3]| {
                (0..3)
                    .map(|d| {
                        let x = (p[d] - position[d]).rem_euclid(1.0);
                        x.min(1.0 - x)
                    })
                    .fold(0.0f64, f64::max)
            };
            let Some(atom) = positions.iter().position(|p| apart(p) < 1e-6) else {
                return Err(Error::Invalid(format!(
                    "an atom of the struct file of the cycle ({position:?}) is not an atom of the displaced supercell"
                )));
            };
            let products = ours.map(|a| dot(a, *force));
            out[atom] = std::array::from_fn(|i| dot(theirs[i], products) * EV_ANGSTROM_PER_MRY_BOHR);
        }
        if out.iter().any(|f| f[0].is_nan()) {
            return Err(Error::Invalid(
                "two atoms of the struct file of the cycle are the same atom of the displaced supercell".into(),
            ));
        }
        Ok(out)
    }

    /// The usual path of the lattice for Phonopy: lines between corners in the reciprocal vectors of the
    /// primitive cell, each with its number of points, and nothing if WienX knows no path for the lattice.
    pub(crate) fn path(&self, text: &str, points: usize) -> Result<Vec<Value>> {
        let Some(pieces) = bands::usual(text)? else {
            return Ok(Vec::new());
        };
        let tpi = 2.0 * std::f64::consts::PI;
        let mut lines = Vec::new();
        for piece in pieces {
            let cartesian = bands::cartesian_corners(text, &piece)?;
            let reduced: Vec<[f64; 3]> = cartesian
                .iter()
                .map(|q| self.primitive_vectors.map(|a| dot(a, *q) / tpi))
                .collect();
            for (n, pair) in piece.windows(2).enumerate() {
                lines.push(json!({ "from": reduced[n], "to": reduced[n + 1], "points": points,
                    "from_label": pair[0].name, "to_label": pair[1].name }));
            }
        }
        Ok(lines)
    }
}

/// The options of the initialisation for a supercell of `cells` unit cells, from those of the unit cell: a
/// number of k-points is divided by the number of primitive cells in the supercell (`centring` of them in
/// one unit cell) and divisions by the cells along their axis (rounded up), so that the mesh is as dense in
/// reciprocal space; the spheres are those of the unit cell (`-red` and `-rmt` are left out: they were applied
/// there).
pub(crate) fn supercell_options(for_init: &[&str], cells: [usize; 3], centring: usize) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    let mut words = for_init.iter();
    while let Some(word) = words.next() {
        match *word {
            // the radii are in the struct file of the supercell; the numbers of -rmt are those of the unit cell
            "-red" | "-rmt" => {
                words.next();
            }
            "-numk" => {
                out.push("-numk".into());
                match words.next().copied() {
                    Some("0") => {
                        out.push("0".into());
                        for n in cells {
                            let given = words.next().and_then(|w| w.parse::<usize>().ok()).unwrap_or(1);
                            out.push(given.div_ceil(n).max(1).to_string());
                        }
                    }
                    Some("-1") => {
                        out.push("-1".into());
                        out.extend(words.next().map(|w| (*w).to_string()));
                    }
                    Some(total) => {
                        let all = (cells.iter().product::<usize>() * centring) as f64;
                        let scaled = total.parse::<f64>().map_or(1.0, |n| (n / all).round().max(1.0));
                        out.push(format!("{scaled}"));
                    }
                    None => {}
                }
            }
            other => out.push(other.to_string()),
        }
    }
    out
}

/// The displacements that an earlier run finished, from its record of events: their numbers and the forces
/// on all atoms of the supercell (eV/Å, order of Phonopy).
pub(crate) fn finished_in(record: &str, atoms: usize) -> Vec<(usize, Vec<[f64; 3]>)> {
    record
        .lines()
        .filter_map(|line| serde_json::from_str::<Value>(line).ok())
        .filter(|e| e["event"] == "displacement" && e["state"] == "finished")
        .filter_map(|e| {
            let forces: Vec<[f64; 3]> = serde_json::from_value(e["forces"].clone()).ok()?;
            Some((usize::try_from(e["number"].as_u64()?).ok()?, forces))
        })
        .filter(|(_, forces)| forces.len() == atoms)
        .collect()
}

/// The displaced unit cells (for the Born effective charges, the Raman activities or both) that an earlier run
/// finished, from its record of events: their numbers and what was found in them, `phases` (as
/// `Polarization::kept`) and `dielectric` (as `optics::static_dielectric`), null where it was not made.
pub(crate) fn born_finished_in(record: &str) -> Vec<(usize, Value)> {
    record
        .lines()
        .filter_map(|line| serde_json::from_str::<Value>(line).ok())
        .filter(|e| {
            e["event"] == "displacement" && e["state"] == "finished" && (e["kind"] == "born" || e["kind"] == "raman")
        })
        .filter_map(|e| {
            Some((
                usize::try_from(e["number"].as_u64()?).ok()?,
                json!({ "phases": e["phases"], "dielectric": e["dielectric"] }),
            ))
        })
        .collect()
}

/// The dielectric tensor of the electrons that an earlier run calculated, from its record of events.
pub(crate) fn dielectric_finished_in(record: &str) -> Option<Value> {
    record
        .lines()
        .filter_map(|line| serde_json::from_str::<Value>(line).ok())
        .filter(|e| e["event"] == "displacement" && e["state"] == "finished" && e["kind"] == "dielectric")
        .filter_map(|e| e.get("dielectric").cloned())
        .rfind(|d| d["tensor"].is_array())
}

/// A coordinate in the cell, from 0 up to but not including 1. A coordinate that rounding left a hair below a
/// whole number (-1e-17) is that whole number, 0: written with 8 digits it would be 1.00000000, which the
/// programs that look for symmetry do not take for 0.
fn wrapped(x: f64) -> f64 {
    let w = x.rem_euclid(1.0);
    if w > 1.0 - 1e-9 {
        0.0
    } else {
        w
    }
}

/// The dispersion as one curve per branch over one axis, as the plot of the electronic bands has it: the
/// lines of the path follow each other, a tick at every corner (two names where the path jumps).
pub(crate) fn dispersion(lines: &[Value]) -> Value {
    let (mut distances, mut ticks): (Vec<f64>, Vec<Value>) = (Vec::new(), Vec::new());
    let mut branches: Vec<Vec<f64>> = Vec::new();
    let mut offset = 0.0;
    let mut before: Option<String> = None;
    for line in lines {
        let (Some(d), Some(f)) = (line["distances"].as_array(), line["frequencies"].as_array()) else {
            continue;
        };
        let start = d.first().and_then(Value::as_f64).unwrap_or(0.0);
        let from = line["from"].as_str().unwrap_or("").to_string();
        let label = match &before {
            Some(end) if *end != from => format!("{end}|{from}"),
            _ => from,
        };
        if before.is_some() {
            ticks.pop();
        }
        ticks.push(json!({ "distance": offset, "label": label }));
        for (x, row) in d.iter().zip(f) {
            distances.push(offset + x.as_f64().unwrap_or(0.0) - start);
            let row: Vec<f64> = row
                .as_array()
                .map_or(Vec::new(), |r| r.iter().filter_map(Value::as_f64).collect());
            if branches.is_empty() {
                branches = vec![Vec::new(); row.len()];
            }
            for (branch, value) in branches.iter_mut().zip(row) {
                branch.push(value);
            }
        }
        offset = distances.last().copied().unwrap_or(offset);
        let to = line["to"].as_str().unwrap_or("").to_string();
        ticks.push(json!({ "distance": offset, "label": to }));
        before = Some(to);
    }
    json!({ "distances": distances, "ticks": ticks, "branches": branches })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_dielectric_tensor_is_one_three_or_nine_numbers() {
        let of = |text: &str| Born::new("4,4,2", Some(text), (None, None)).map(|b| b.dielectric.expect("given"));
        assert_eq!(Born::new("4,4,2", None, (None, None)).expect("mesh").mesh, [4, 4, 2]);
        assert_eq!(Born::new("4,4,2", None, (None, None)).expect("mesh").dielectric, None);
        assert_eq!(of("10.9").expect("one")[1][1], 10.9);
        assert_eq!(of("3.7, 3.7,3.75").expect("three")[2], [0.0, 0.0, 3.75]);
        assert_eq!(of("5,0.1,0,0.1,6,0,0,0,7").expect("nine")[0][1], 0.1);
        for wrong in ["", "0.5", "5,6", "5,0.1,0,0.2,6,0,0,0,7", "x", "5,6,nan"] {
            assert!(of(wrong).is_err(), "{wrong}");
        }
        assert!(Born::new("4,4,25", None, (None, None)).is_err());
        // or it is calculated
        let calculated = Born::new("4,4,2", Some("calculated"), (Some("800"), None)).expect("calculated");
        assert_eq!(calculated.dielectric, None);
        assert_eq!(
            calculated.calculated,
            Some(crate::optics::Asked {
                kpoints: 800,
                above: 4.0
            })
        );
        assert!(Born::new("4,4,2", Some("calculated"), (Some("3"), None)).is_err());
        assert!(Born::new("4,4,2", Some("10.9"), (Some("800"), None)).is_err());
        assert!(Born::new("4,4,2", None, (None, Some("3.0"))).is_err());
        assert_eq!(
            Born::new("4,4,2", Some("10.9"), (None, None))
                .expect("given")
                .calculated,
            None
        );
    }

    #[test]
    fn a_calculated_dielectric_tensor_is_found_in_a_record() {
        let record = concat!(
            r#"{"event":"displacement","state":"started","number":4,"kind":"dielectric"}"#,
            "\n",
            r#"{"event":"displacement","state":"finished","number":3,"kind":"born","phases":{}}"#,
            "\n",
            r#"{"event":"displacement","state":"finished","number":4,"kind":"dielectric","dielectric":{"tensor":[[5.0,0,0],[0,5.0,0],[0,0,5.0]],"kpoints":800}}"#,
            "\n",
        );
        assert_eq!(dielectric_finished_in(record).expect("found")["kpoints"], 800);
        assert!(
            dielectric_finished_in(&record.replace("\"finished\",\"number\":4", "\"failed\",\"number\":4")).is_none()
        );
    }

    #[test]
    fn a_failure_of_phonopy_is_told_in_one_line() {
        let answer = json!({
            "error": "AttributeError: 'dict' object has no attribute 'equivalent_atoms'",
            "where": "displacements, line 50 of phonons.py",
            "versions": { "phonopy": "2.34.1", "spglib": "2.4.0", "numpy": "1.26.4", "python": "3.12.3" },
        });
        assert_eq!(
            failure_message("displacements", &answer, Some("phonons_displacements_error.log")),
            "Phonopy (displacements): AttributeError: 'dict' object has no attribute 'equivalent_atoms' [in \
             displacements, line 50 of phonons.py] [Phonopy 2.34.1, spglib 2.4.0, numpy 1.26.4, Python 3.12.3]; the \
             traceback is in phonons_displacements_error.log"
        );
        // an answer of a helper that says less
        assert_eq!(
            failure_message("results", &json!({ "error": "no forces" }), None),
            "Phonopy (results): no forces"
        );
        assert_eq!(
            versions_line(&json!({ "phonopy": "4.16.0", "spglib": null })),
            "Phonopy 4.16.0, spglib not found, numpy not found, Python not found"
        );
    }

    #[test]
    fn the_cells_of_the_born_charges_are_found_in_a_record() {
        let record = concat!(
            r#"{"event":"displacement","state":"finished","number":1,"forces":[[0.0,0.0,0.0]]}"#,
            "\n",
            r#"{"event":"displacement","state":"started","number":2,"kind":"born"}"#,
            "\n",
            r#"{"event":"displacement","state":"finished","number":2,"kind":"born","phases":{"bands":[4]}}"#,
            "\n",
        );
        let found = born_finished_in(record);
        assert_eq!(found.len(), 1);
        assert_eq!((found[0].0, &found[0].1["phases"]["bands"][0]), (2, &json!(4)));
        assert!(found[0].1["dielectric"].is_null());
        // a cell of the Raman activities alone carries its dielectric tensor
        let raman =
            r#"{"event":"displacement","state":"finished","number":3,"kind":"raman","dielectric":{"kpoints":30}}"#;
        let found = born_finished_in(raman);
        assert_eq!((found[0].0, &found[0].1["dielectric"]["kpoints"]), (3, &json!(30)));
        assert!(found[0].1["phases"].is_null());
        // and they are not taken for cells with forces
        assert_eq!(finished_in(record, 1).len(), 1);
    }

    #[test]
    fn coordinates_are_kept_below_one() {
        assert_eq!(wrapped(-1e-17), 0.0);
        assert_eq!(wrapped(1.0), 0.0);
        assert_eq!(wrapped(-0.25), 0.75);
        assert_eq!(wrapped(0.999_999_9), 0.999_999_9);
        assert_eq!(wrapped(1.001_161_8), 1.001_161_8_f64.rem_euclid(1.0));
    }

    #[test]
    fn the_settings_are_read_and_kept_within_their_ranges() {
        let p = Phonons::new("2,2,1", Some("0.02"), Some("8x8x4"), Some("600")).expect("settings");
        assert_eq!((p.supercell, p.mesh), ([2, 2, 1], [8, 8, 4]));
        assert_eq!((p.distance, p.highest_temperature), (0.02, 600.0));
        let d = Phonons::new("1x1x1", None, None, None).expect("defaults");
        assert_eq!(
            (d.distance, d.mesh, d.highest_temperature),
            (0.01, [16, 16, 16], 1000.0)
        );
        for (cells, distance, word) in [
            ("2,2", None, "three whole numbers"),
            ("0,2,2", None, "three whole numbers"),
            ("9,2,2", None, "from 1 to 6"),
            ("2,2,2", Some("1"), "angstrom"),
            ("2,2,2", Some("x"), "angstrom"),
        ] {
            let message = Phonons::new(cells, distance, None, None).expect_err(cells).to_string();
            assert!(message.contains(word), "{message}");
        }
    }

    #[test]
    fn the_k_mesh_of_a_supercell_is_as_dense_as_that_of_the_unit_cell() {
        let of = |options: &[&str]| supercell_options(options, [2, 2, 3], 1).join(" ");
        assert_eq!(
            supercell_options(&["-numk", "1000"], [1, 1, 1], 4).join(" "),
            "-numk 250"
        );
        assert_eq!(
            of(&["-sp", "-numk", "1000", "-red", "3", "-prec", "1"]),
            "-sp -numk 83 -prec 1"
        );
        assert_eq!(of(&["-numk", "0", "8", "7", "4"]), "-numk 0 4 4 2");
        assert_eq!(of(&["-numk", "5"]), "-numk 1");
        assert_eq!(of(&["-numk", "-1", "0.1", "-vxc", "PBE"]), "-numk -1 0.1 -vxc PBE");
    }

    #[test]
    fn finished_displacements_are_read_from_the_record() {
        let record = concat!(
            r#"{"event":"displacement","state":"started","number":1}"#,
            "\n",
            r#"{"event":"displacement","state":"finished","number":1,"forces":[[0.1,0,0],[-0.1,0,0]]}"#,
            "\n",
            r#"{"event":"displacement","state":"finished","number":2,"forces":[[0.1,0,0]]}"#,
            "\n",
        );
        assert_eq!(
            finished_in(record, 2),
            vec![(1, vec![[0.1, 0.0, 0.0], [-0.1, 0.0, 0.0]])]
        );
    }

    #[test]
    fn the_lines_of_a_path_become_one_axis_with_ticks() {
        let lines = [
            json!({ "from": "GAMMA", "to": "X", "distances": [0.0, 0.5, 1.0], "frequencies": [[0.0, 3.0], [1.0, 3.5], [2.0, 4.0]] }),
            json!({ "from": "X", "to": "W", "distances": [1.0, 1.5], "frequencies": [[2.0, 4.0], [2.5, 4.5]] }),
            json!({ "from": "K", "to": "GAMMA", "distances": [0.0, 2.0], "frequencies": [[2.2, 4.1], [0.0, 3.0]] }),
        ];
        let all = dispersion(&lines);
        assert_eq!(all["distances"], json!([0.0, 0.5, 1.0, 1.0, 1.5, 1.5, 3.5]));
        assert_eq!(all["branches"][0], json!([0.0, 1.0, 2.0, 2.0, 2.5, 2.2, 0.0]));
        let labels: Vec<&str> = all["ticks"]
            .as_array()
            .unwrap()
            .iter()
            .map(|t| t["label"].as_str().unwrap())
            .collect();
        assert_eq!(labels, ["GAMMA", "X", "W|K", "GAMMA"]);
        assert_eq!(all["ticks"][2]["distance"], 1.5);
    }
}
