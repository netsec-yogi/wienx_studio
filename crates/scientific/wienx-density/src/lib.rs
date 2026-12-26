//! Starting density of a crystal: the superposition of free-atom densities, expanded in lattice
//! harmonics inside the atomic spheres and in plane waves between them (`dstart` of WIEN2k).
//!
//! The arithmetic follows the original operation by operation, so the density files agree with
//! those of WIEN2k 24.1 to the last digit. See `docs/NUMERICAL_ALGORITHMS.md` for the method.
//!
//! [`spin_copy`] makes the density of spin down of an antiferromagnet from that of spin up (`clmcopy`), by the
//! rules that [`spin_rules`] works out from the operation between the spins (`afminput`).

// Matrix and mesh code follows the index notation of the method.
#![allow(clippy::needless_range_loop)]

pub mod angular;
pub mod files;
pub mod lattice;
pub mod sort;
pub mod spin_copy;
pub mod spin_rules;
pub mod stars;
pub mod superposition;

pub use lattice::Cell;
pub use superposition::{run, Input, Mode, Start};
