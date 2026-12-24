//! Crystal structures for the WienX application layer.
//!
//! Lengths are in ångström and angles in degrees. A structure is a general (P1) periodic cell: three
//! lattice vectors and a list of sites in fractional coordinates. Nothing here assumes symmetry;
//! [`symmetry::analyse`] finds the operations that actually map the structure onto itself.

pub mod cell;
pub mod cif;
pub mod edit;
pub mod elements;
pub mod model;
pub mod symmetry;
pub mod validation;
pub mod wien2k;

pub use cell::CellParameters;
pub use model::{Lattice, Site, Structure};
pub use validation::{validate, Issue, Report, Severity};

/// Errors of structure handling.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// A file could not be read as the stated format.
    #[error("{format} line {line}: {message}")]
    Parse {
        /// Format name.
        format: &'static str,
        /// One-based line number, 0 when unknown.
        line: usize,
        /// What was wrong.
        message: String,
    },
    /// The file is well formed but uses something that is not implemented.
    #[error("not supported: {0}")]
    Unsupported(String),
    /// An edit cannot be applied.
    #[error("{0}")]
    Edit(String),
}

/// Result alias using [`Error`].
pub type Result<T> = std::result::Result<T, Error>;

/// 3×3 matrix, one inner array per row.
pub type Matrix3 = [[f64; 3]; 3];
