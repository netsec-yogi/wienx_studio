//! The potential of a crystal from its electron density (`lapw0` of WIEN2k).
//!
//! So far the Coulomb potential ([`coulomb`]); exchange and correlation and the output files of
//! `lapw0` are not migrated yet. The arithmetic follows the original operation by operation; see
//! `docs/NUMERICAL_ALGORITHMS.md` for the method.

// Mesh and list code follows the index notation of the method.
#![allow(clippy::needless_range_loop)]

pub mod coulomb;
pub mod density;
pub mod files;
pub mod lattice;
pub mod special;
pub mod system;

pub use coulomb::{coulomb, Coulomb, Settings};
pub use density::Density;
pub use system::System;
