//! The valence electrons: Fermi energy, occupation numbers and (to come) the valence density (`lapw2` of WIEN2k).
//!
//! So far: the input ([`input`]), the eigenvalues of `case.energy` ([`bands`]), the tetrahedron method of Blöchl
//! ([`tetrahedron`]) and the part of the program that ends with the Fermi energy and the weight of every state
//! ([`fermi`]). The arithmetic follows the original operation by operation; see `docs/NUMERICAL_ALGORITHMS.md`.

// The loops keep the index form of the formulas they implement.
#![allow(clippy::needless_range_loop)]

pub mod atomic;
pub mod bands;
pub mod charge;
pub mod density;
pub mod density_matrix;
pub mod fermi;
pub mod force;
pub mod input;
pub mod interstitial;
pub mod lattice;
pub mod matching;
pub mod output;
pub mod run;
pub mod tetrahedron;
pub mod vector;
