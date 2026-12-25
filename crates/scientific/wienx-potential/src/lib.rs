//! The potential of a crystal from its electron density (`lapw0` of WIEN2k).
//!
//! The Coulomb potential ([`coulomb`]), exchange and correlation inside the atomic spheres ([`xc`]) and
//! between them ([`mesh`]), the energy integral ([`energy`]) and the files of `lapw0` ([`files`], [`scf`]),
//! with and without spin polarization. The arithmetic follows the original operation by operation; see
//! `docs/NUMERICAL_ALGORITHMS.md` for the method.

// Mesh and list code follows the index notation of the method.
#![allow(clippy::needless_range_loop)]

pub mod coulomb;
pub mod density;
pub mod efg;
pub mod energy;
pub mod files;
pub mod lattice;
pub mod lebedev;
mod lebedev_data;
pub mod mesh;
pub mod scf;
pub mod special;
pub mod step;
pub mod system;
pub mod total;
pub mod xc;

pub use coulomb::{coulomb, Coulomb, Settings};
pub use density::Density;
pub use system::System;
pub use total::{potential, Down, Potential, Request, Spins};
