//! Space group of a crystal structure and its struct file in the standard setting.
//!
//! This is the task of the program `sgroup` (B. Yanchitsky and A. Timoshevskii,
//! Comput. Phys. Commun. 139, 235 (2001)) in the form WIEN2k uses it: a struct
//! file is read, the true translations, the Bravais lattice, the operations and
//! the space group are found, and the cell is written in the conventional
//! setting with the atoms divided into sets of equivalent atoms.
//!
//! The steps are those of the original, with its tolerance comparisons, so that
//! the same decisions are taken; see `docs/NUMERICAL_ALGORITHMS.md`.

pub mod analysis;
pub mod exact;
pub mod lattice;
pub mod math;
pub mod point_group;
pub mod report;
pub mod space_group;
pub mod tables;
pub mod wien;

pub use analysis::{analyse, Analysis, Cell, Given};
pub use lattice::Lattice;

/// The tolerance WIEN2k passes to the program.
pub const WIEN2K_TOLERANCE: f64 = 0.00001;

/// Why no result was produced.
#[derive(Debug, thiserror::Error, PartialEq)]
pub enum Error {
    /// The program stops with this message of the original.
    #[error("{0}")]
    Refused(String),
}

/// The two results WIEN2k keeps.
#[derive(Debug)]
pub struct Output {
    /// The report (`case.outputsgroup`).
    pub report: String,
    /// The struct file in the standard setting (`case.struct_sgroup`).
    pub struct_file: String,
    /// Warnings the original prints on the terminal.
    pub warnings: Vec<String>,
}

/// Analyses a struct file with the tolerance given.
pub fn run(struct_text: &str, tolerance: f64) -> Result<Output, Error> {
    let (given, kept, warnings) = wien::read(struct_text, tolerance)?;
    let found = analyse(given, tolerance)?;
    Ok(Output {
        report: report::write(&kept, &found),
        struct_file: wien::write(&kept, &found)?,
        warnings,
    })
}

/// The result of [`run_exact`].
#[derive(Debug)]
pub struct Exact {
    /// Report and struct file of the structure made exact, as [`run`] with the tolerance of WIEN2k gives
    /// them for it; the warnings are those of reading the file given.
    pub output: Output,
    /// How far positions and cell were changed.
    pub change: exact::Change,
}

/// Analyses a struct file with a tolerance that allows for rounded positions, makes positions and cell exact
/// for the space group found ([`exact`]) and analyses the result again with the tolerance of WIEN2k. **Not a
/// step of the original program**; what is returned is what the original step gives for the exact structure.
///
/// # Errors
/// As [`run`]; and if the exact structure is not found, with the tolerance of WIEN2k, to have the same
/// lattice type, cell volume, space group and sizes of the sets of atoms.
pub fn run_exact(struct_text: &str, tolerance: f64) -> Result<Exact, Error> {
    let (given, kept, warnings) = wien::read(struct_text, tolerance)?;
    let mut found = analyse(given, tolerance)?;
    let change = exact::make_exact(&mut found)?;
    let made = wien::write(&kept, &found)?;
    let again = run(&made, WIEN2K_TOLERANCE).map_err(|Error::Refused(m)| {
        Error::Refused(format!(
            "the structure could not be made exact for the space group {} found with tolerance {tolerance}: \
             analysed again it gives: {m}",
            found.name
        ))
    })?;
    // The original describes the same structure again and may choose another of the equivalent origins and
    // another order of the atoms; what must be the same is the lattice type, the number of sets, the space
    // group, the cell and the sizes of the sets.
    let sizes = |text: &str| -> Vec<String> {
        let mut all: Vec<String> = text
            .lines()
            .filter(|l| l.starts_with("          MULT="))
            .map(|l| l.get(15..17).unwrap_or("").to_string())
            .collect();
        all.sort();
        all
    };
    let line = |text: &str, n: usize| text.lines().nth(n).map(|l| l.trim_end().to_string());
    // The cell may come back with equivalent axes exchanged or another choice of the monoclinic cell, and its
    // numbers go through six decimals twice: what must be the same is its volume.
    let volume = |text: &str| -> f64 {
        let l = text.lines().nth(3).unwrap_or("");
        let x: Vec<f64> = (0..6)
            .map(|k| {
                l.get(10 * k..10 * k + 10)
                    .and_then(|x| x.trim().parse().ok())
                    .unwrap_or(f64::NAN)
            })
            .collect();
        let (ca, cb, cg) = (math::rad(x[3]).cos(), math::rad(x[4]).cos(), math::rad(x[5]).cos());
        x[0] * x[1] * x[2] * (1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg).sqrt()
    };
    let (ours, theirs) = (volume(&made), volume(&again.struct_file));
    let same = line(&made, 1) == line(&again.struct_file, 1)
        && (ours - theirs).abs() < 1e-5 * ours
        && sizes(&made) == sizes(&again.struct_file);
    if !same {
        return Err(Error::Refused(format!(
            "the structure could not be made exact for the space group {} found with tolerance {tolerance}: \
             with the tolerance of WIEN2k it is found as '{}'",
            found.name,
            line(&again.struct_file, 1).unwrap_or_default()
        )));
    }
    // and the file handed on must itself be a structure the program accepts and finds the same
    let stable = run(&again.struct_file, WIEN2K_TOLERANCE)
        .is_ok_and(|third| line(&third.struct_file, 1) == line(&again.struct_file, 1));
    if !stable {
        return Err(Error::Refused(format!(
            "the structure could not be made exact for the space group {} found with tolerance {tolerance}: \
             the struct file written for it is not found the same when it is analysed again",
            found.name
        )));
    }
    Ok(Exact {
        output: Output {
            report: again.report,
            struct_file: again.struct_file,
            warnings,
        },
        change,
    })
}
