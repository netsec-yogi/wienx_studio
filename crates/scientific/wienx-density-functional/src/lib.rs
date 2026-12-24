//! Exchange-correlation functionals of the electron density.
//!
//! Hartree units. The sums are evaluated in the same order as in WIEN2k (`SRC_lstart`), so results
//! agree with it to the last bit.

pub mod crystal;
pub mod gga;
pub mod lda;

use std::str::FromStr;
use wienx_core::Error;

/// Functionals available for free atoms.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Functional {
    /// Local density approximation, Perdew and Wang 1992.
    Lda,
    /// Generalized gradient approximation of Perdew, Burke and Ernzerhof 1996.
    Pbe,
    /// PBE for solids, Perdew et al. 2008.
    PbeSol,
    /// Wu and Cohen 2006.
    Wc,
}

impl Functional {
    /// Number of the functional in WIEN2k input.
    pub fn index(self) -> i64 {
        match self {
            Self::Lda => 5,
            Self::Wc => 11,
            Self::Pbe => 13,
            Self::PbeSol => 19,
        }
    }

    /// Whether the functional depends on density gradients.
    pub fn uses_gradient(self) -> bool {
        self != Self::Lda
    }
}

impl FromStr for Functional {
    type Err = Error;

    fn from_str(s: &str) -> Result<Self, Error> {
        match s.to_ascii_uppercase().as_str() {
            "LDA" | "5" => Ok(Self::Lda),
            "WC" | "11" => Ok(Self::Wc),
            "PBE" | "13" => Ok(Self::Pbe),
            "PBESOL" | "19" => Ok(Self::PbeSol),
            _ => Err(Error::Invalid(format!(
                "unknown functional '{s}': use PBE, LDA, WC or PBESOL"
            ))),
        }
    }
}

/// Exchange-correlation at one point, for spin up and down.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Xc {
    /// Energy per electron.
    pub energy: [f64; 2],
    /// Potential.
    pub potential: [f64; 2],
}
