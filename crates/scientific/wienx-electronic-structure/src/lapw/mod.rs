//! The LAPW/APW+lo basis and Hamiltonian (`lapw1` of WIEN2k).
//!
//! So far: the part that depends on the atoms only ([`atomic`], the routine `ATPAR` of the original: linearization
//! energies, radial functions, local-orbital coefficients and the radial integrals of the non-spherical potential),
//! the lattice with its rotations ([`lattice`]), the list of plane waves of a k-point ([`waves`]), the table of
//! the interstitial potential ([`warp`]) and the Hamiltonian and overlap matrices ([`hamiltonian`]), in a real and
//! a complex version ([`element`]). The eigenproblem is solved in [`run`]. The arithmetic follows the original
//! operation by operation; see `docs/NUMERICAL_ALGORITHMS.md`.

// The loops keep the index form of the formulas they implement.
#![allow(clippy::needless_range_loop)]

pub mod atomic;
pub mod element;
pub mod gaunt;
pub mod hamiltonian;
pub mod input;
pub mod lattice;
pub mod orbital;
pub mod radial;
pub mod run;
pub mod select;
pub mod special;
pub mod warp;
pub mod waves;

/// Number of angular momenta the original holds for the wave functions inside the spheres (`LMAX`).
pub const LMAX: usize = 13;
/// Largest angular momentum of a local orbital (`LOMAX`).
pub const LOMAX: usize = 3;
/// Largest size of the matrices in the original (`NMATMAX`).
pub const NMATMAX: usize = 29000;
