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
