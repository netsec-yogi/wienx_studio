//! Starting density of a crystal: the superposition of free-atom densities, expanded in lattice
//! harmonics inside the atomic spheres and in plane waves between them (`dstart` of WIEN2k).
//!
//! The arithmetic follows the original operation by operation, so the density files agree with
//! those of WIEN2k 24.1 to the last digit. See `docs/NUMERICAL_ALGORITHMS.md` for the method.

// Matrix and mesh code follows the index notation of the method.
#![allow(clippy::needless_range_loop)]

pub mod angular;
pub mod files;
pub mod lattice;
pub mod sort;
pub mod stars;
pub mod superposition;

pub use lattice::Cell;
pub use superposition::{run, Input, Mode, Start};
