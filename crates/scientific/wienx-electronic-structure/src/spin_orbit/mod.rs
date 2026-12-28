//! Spin-orbit coupling in second variation (`lapwso` of WIEN2k).
//!
//! The eigenstates of `lapw1` for both spins are the basis; in it the Hamiltonian is the diagonal matrix of
//! their eigenvalues plus the spin-orbit operator of every atomic sphere. Its eigenvalues and eigenvectors,
//! the latter written in the plane waves and local orbitals of `lapw1` with two spin components, are the
//! result. The arithmetic follows the original; see `docs/NUMERICAL_ALGORITHMS.md`.
//!
//! Not available yet: relativistic local orbitals (p½) and orbital potentials (`-orb`).

// The loops keep the index form of the formulas they implement.
#![allow(clippy::needless_range_loop)]

pub mod hamiltonian;
pub mod input;
pub mod matching;
pub mod radial;
pub mod rotation;
pub mod run;

/// Largest angular momentum of the energies in `case.vector`.
pub const LMAX: usize = 12;
/// Largest angular momentum of the local orbitals.
pub const LOMAX: usize = 3;
