//! Orbital potentials (`orb` of WIEN2k 24.1): the LDA+U potential of a shell from its density matrices.
//!
//! All matrices are in the basis of complex spherical harmonics `Y_lm`, `m = -l..l`, in the local coordinates
//! of the atom. A density matrix is stored as the programs write it, `n(m, m') = Σ w conj(A_m) A_m'`, a
//! potential as `V(m, m') = <l m|V|l m'>`.

pub mod coulomb;
pub mod files;
pub mod potential;
pub mod run;

/// A square matrix over `m = -l..l`, row by row.
pub type Matrix = Vec<Vec<num_complex::Complex64>>;

/// What went wrong, in words for the user.
pub type Result<T> = std::result::Result<T, String>;
