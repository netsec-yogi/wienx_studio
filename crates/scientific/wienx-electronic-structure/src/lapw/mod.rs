//! The LAPW/APW+lo basis and Hamiltonian (`lapw1` of WIEN2k).
//!
//! So far the part that depends on the atoms only ([`atomic`], the routine `ATPAR` of the original): linearization
//! energies, radial functions, local-orbital coefficients and the radial integrals of the non-spherical potential.
//! The plane-wave basis, the matrices and their diagonalization are not migrated yet. The arithmetic follows the
//! original operation by operation; see `docs/NUMERICAL_ALGORITHMS.md`.

pub mod atomic;
pub mod gaunt;
pub mod input;
pub mod radial;
pub mod select;

/// Number of angular momenta the original holds for the wave functions inside the spheres (`LMAX`).
pub const LMAX: usize = 13;
/// Largest angular momentum of a local orbital (`LOMAX`).
pub const LOMAX: usize = 3;
