//! Base types shared by every crate: physical constants and the error type.
#![doc = "Energies are in Rydberg and lengths in bohr unless a name says otherwise."]

pub mod files;
pub mod fortran;
pub mod radial_file;
pub mod threads;

use std::fmt;

/// Physical constants.
///
/// WIEN2k 24.1 uses different values in different programs. [`constants::legacy`] holds those of
/// the SCF core and must be used when results are compared with the original.
pub mod constants {
    /// Values used by the WIEN2k 24.1 SCF core.
    pub mod legacy {
        /// Speed of light in Hartree atomic units (inverse fine-structure constant).
        pub const SPEED_OF_LIGHT: f64 = 137.0359895;
        /// Rydberg energy in electronvolt.
        pub const RYDBERG_EV: f64 = 13.605698;
        /// Bohr radius in angstrom, as used by `nn`.
        pub const BOHR_ANGSTROM: f64 = 0.529177210903;
    }
}

/// Errors reported by the library.
#[derive(Debug)]
pub enum Error {
    /// A file could not be parsed.
    Parse {
        /// One-based line number.
        line: usize,
        /// What was wrong.
        message: String,
    },
    /// Input was read but is not physically or numerically valid.
    Invalid(String),
    /// Operating-system error.
    Io(std::io::Error),
}

/// Result alias using [`Error`].
pub type Result<T> = std::result::Result<T, Error>;

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Parse { line, message } => write!(f, "line {line}: {message}"),
            Error::Invalid(m) => write!(f, "invalid input: {m}"),
            Error::Io(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Error::Io(e) => Some(e),
            _ => None,
        }
    }
}

impl From<std::io::Error> for Error {
    fn from(e: std::io::Error) -> Self {
        Error::Io(e)
    }
}
