//! The band structure of a converged calculation in one step: the path of k-points, `lapw1 -band` for every
//! spin and `spaghetti`, without losing the eigenvalues of the k-mesh that the cycle needs to continue.

use crate::programs::{self, read, write, Flags};
use serde_json::{json, Value};
use std::path::Path;
use wienx_core::{Error, Result};
use wienx_electronic_structure::bands;

/// Files of `lapw1` that a run over the path replaces; they are set aside and brought back.
const OF_THE_MESH: [&str; 5] = ["energy", "vector", "output1", "scf1", "nsh"];

fn filled(case: &str, extension: &str) -> bool {
    std::fs::metadata(format!("{case}.{extension}")).is_ok_and(|m| m.len() > 0)
}

/// The text of `case.klist_band` for the corners given, or for the usual path of the lattice.
fn path_of(structure: &str, given: Option<&str>, points: usize) -> Result<String> {
    let pieces = match given {
        Some(text) => bands::corners(text)?,
        None => bands::standard(structure)?.ok_or_else(|| {
            Error::Invalid(
                "there is no usual path for this lattice (WienX knows those of cubic F, B and P, of H and of \
                 tetragonal P): give the corners, such as 'GAMMA 0 0 0, X 1/2 0 0 | Z 0 0 1/2, GAMMA 0 0 0'"
                    .into(),
            )
        })?,
    };
    if !(2..=5000).contains(&points) {
        return Err(Error::Invalid(
            "-points: between 2 and 5000 k-points on the path".into(),
        ));
    }
    bands::klist(structure, &pieces, points)
}

fn write_path(case: &str, given: Option<&str>, points: usize) -> Result<usize> {
    let text = path_of(&read(case, "struct")?, given, points)?;
    write(case, "klist_band", &text)?;
    Ok(text.lines().count() - 1)
}

/// `kpath`: writes `CASE.klist_band`.
pub fn kpath(case: &str, options: &[&str]) -> Result<bool> {
    let mut flags = Flags(options.to_vec());
    let points: usize = flags.value("-points")?.unwrap_or(100);
    let given: Option<String> = flags.value("-corners")?;
    flags.finish()?;
    let n = write_path(case, given.as_deref(), points)?;
    println!("kpath: {n} k-points in {case}.klist_band");
    Ok(true)
}

/// `case.insp` as the template of WIEN2k, with the Fermi energy and the energy range.
fn insp(fermi: &str, low: f64, high: f64) -> String {
    format!(
        "### Figure configuration\n 5.0   3.0                         # paper offset of plot\n\
         10.0  15.0   3.0                   # xsize,ysize [cm], linebreak-parameter\n \
         1.0   4                           # major ticks, minor ticks\n \
         1.0   1    1                      # character height, font switch, header (0/1)\n \
         1.1   2    4                      # line width, line switch, color switch\n\
         ### Data configuration\n\
         {low:.3} {high:.3} 2                # energy range, energy switch (1:Ry, 2:eV)\n\
         1      {fermi}                     # Fermi switch,  Fermi-level (in Ry units)\n\
         1   999                            # number of bands for heavier plotting   1,1\n\
         0      1    0.2                    # jatom, jcol, size  of heavier plotting\n"
    )
}

/// Sets the files of the k-mesh aside and brings them back when it is dropped, also after an error.
struct Aside {
    pairs: Vec<(String, String)>,
}

impl Aside {
    fn new(case: &str, spins: &[&str]) -> Result<Self> {
        let mut pairs = Vec::new();
        for spin in spins {
            for extension in OF_THE_MESH {
                let file = format!("{case}.{extension}{spin}");
                if Path::new(&file).exists() {
                    let kept = format!("{file}.of_the_mesh");
                    std::fs::rename(&file, &kept)
                        .map_err(|e| Error::Invalid(format!("{file}: cannot be set aside: {e}")))?;
                    pairs.push((file, kept));
                }
            }
        }
        Ok(Self { pairs })
    }
}

impl Drop for Aside {
    fn drop(&mut self) {
        for (file, kept) in &self.pairs {
            if let Err(e) = std::fs::rename(kept, file) {
                eprintln!("{kept}: cannot be brought back as {file}: {e}");
            }
        }
    }
}

/// The options of `bands`.
struct Asked {
    points: usize,
    corners: Option<String>,
    keep_path: bool,
    keep_insp: bool,
    window: (f64, f64),
}

fn asked(options: &[&str]) -> Result<Asked> {
    let mut flags = Flags(options.to_vec());
    let points: usize = flags.value("-points")?.unwrap_or(100);
    let corners: Option<String> = flags.value("-corners")?;
    let keep_path = flags.switch("-klist");
    let keep_insp = flags.switch("-insp");
    let low: f64 = flags.value("-emin")?.unwrap_or(-14.0);
    let high: f64 = flags.value("-emax")?.unwrap_or(8.0);
    flags.finish()?;
    if keep_path && corners.is_some() {
        return Err(Error::Invalid(
            "-klist keeps the path of the file; do not give -corners as well".into(),
        ));
    }
    if low.is_nan() || high.is_nan() || low >= high {
        return Err(Error::Invalid(
            "-emin must be below -emax (eV relative to the Fermi energy)".into(),
        ));
    }
    if !(2..=5000).contains(&points) {
        return Err(Error::Invalid(
            "-points: between 2 and 5000 k-points on the path".into(),
        ));
    }
    Ok(Asked {
        points,
        corners,
        keep_path,
        keep_insp,
        window: (low, high),
    })
}

/// Whether `bands` with these options can make its path for the struct file of the case; nothing is written.
pub(crate) fn check(case: &str, options: &[&str]) -> Result<()> {
    let asked = asked(options)?;
    if !asked.keep_path {
        path_of(&read(case, "struct")?, asked.corners.as_deref(), asked.points)?;
    }
    Ok(())
}

/// `bands`: the band structure of a converged calculation.
pub fn bands(case: &str, options: &[&str]) -> Result<bool> {
    let Asked {
        points,
        corners: given,
        keep_path,
        keep_insp,
        window: (low, high),
    } = asked(options)?;
    let spin_polarized = filled(case, "vspup") && filled(case, "vspdn");
    if !spin_polarized && !filled(case, "vsp") {
        return Err(Error::Invalid(format!(
            "{case}.vsp is not there: the band structure needs the potential of a converged calculation"
        )));
    }
    let scf = read(case, "scf")?;
    let fermi = scf
        .lines()
        .rev()
        .find(|l| l.starts_with(":FER"))
        .and_then(|l| l.split_whitespace().last())
        .filter(|w| w.parse::<f64>().is_ok())
        .ok_or_else(|| Error::Invalid(format!("{case}.scf holds no Fermi energy (:FER): run the cycle first")))?;
    if keep_path {
        if !filled(case, "klist_band") {
            return Err(Error::Invalid(format!("-klist: {case}.klist_band is not there")));
        }
    } else {
        let n = write_path(case, given.as_deref(), points)?;
        println!("bands: {n} k-points on the path ({case}.klist_band)");
    }
    if keep_insp {
        if !filled(case, "insp") {
            return Err(Error::Invalid(format!("-insp: {case}.insp is not there")));
        }
    } else {
        write(case, "insp", &insp(fermi, low, high))?;
    }
    let complex = Path::new(&format!("{case}.in1c")).exists();
    let spins: &[&str] = if spin_polarized { &["up", "dn"] } else { &[""] };
    let mut drawn: Vec<Value> = Vec::new();
    let mut unit = "eV";
    let mut level = 0.0;
    {
        let _aside = Aside::new(case, spins)?;
        for spin in spins {
            let mut options = vec!["-band"];
            if complex {
                options.push("-c");
            }
            let of_spin = format!("-{spin}");
            if !spin.is_empty() {
                options.push(&of_spin);
            }
            programs::lapw1(case, &options)?;
            let files = programs::spaghetti_of(case, spin)?;
            // the output of lapw1 on the path stays, under a name of its own; the large file of vectors does not
            std::fs::rename(format!("{case}.output1{spin}"), format!("{case}.output1{spin}_band"))?;
            for extension in OF_THE_MESH {
                let _ = std::fs::remove_file(format!("{case}.{extension}{spin}"));
            }
            if !files.in_ev {
                unit = "Ry";
                level = files.fermi;
            }
            drawn.push(json!({
                "spin": if spin.is_empty() { Value::Null } else { json!(spin) },
                "distance": files.distance,
                "ticks": files.ticks.iter().map(|(x, name)| json!({ "distance": x, "label": name })).collect::<Vec<_>>(),
                "jumps": files.jumps,
                "first_band": files.first_band,
                "bands": files.bands,
            }));
        }
    }
    let window = bands::settings(&read(case, "insp")?)?.window;
    let all = json!({
        "unit": unit,
        "fermi_level": level,
        "fermi_energy_ry": fermi.parse::<f64>().unwrap_or(0.0),
        "window": [window.0, window.1],
        "spins": drawn,
    });
    write(case, "bands.json", &format!("{all}\n"))?;
    println!("bands: {case}.bands.json holds the bands for a plot; the files of the k-mesh are as before");
    Ok(true)
}
