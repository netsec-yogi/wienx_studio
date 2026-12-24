//! Crystal structures and the WIEN2k `case.struct` format.

mod structfile;
pub mod structure;

pub use structure::{Site, Structure, SymmetryOperation};
