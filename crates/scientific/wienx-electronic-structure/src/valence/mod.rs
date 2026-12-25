//! The valence electrons: Fermi energy, occupation numbers and (to come) the valence density (`lapw2` of WIEN2k).
//!
//! So far: the input ([`input`]), the eigenvalues of `case.energy` ([`bands`]), the tetrahedron method of Blöchl
//! ([`tetrahedron`]) and the part of the program that ends with the Fermi energy and the weight of every state
//! ([`fermi`]). The arithmetic follows the original operation by operation; see `docs/NUMERICAL_ALGORITHMS.md`.

// The loops keep the index form of the formulas they implement.
#![allow(clippy::needless_range_loop)]

pub mod bands;
pub mod fermi;
pub mod input;
pub mod tetrahedron;
