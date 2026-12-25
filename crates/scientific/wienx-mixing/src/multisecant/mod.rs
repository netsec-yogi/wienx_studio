//! The multisecant mixing scheme `MSR1` of WIEN2k, for the settings of the template `case.inm`.
//!
//! Written from `qmix9.f` and its helpers in `SRC_mixer`, which carry the GNU General Public License, version 3
//! or later (copyright L. D. Marks); see DECISIONS D-024. [`crate::run`] calls [`first`] when there is no
//! history and [`later`] when there is one; how the results compare with the original is in DECISIONS D-026.
//!
//! The unknowns of the mixing are one long vector: the plane-wave coefficients and the sphere densities, each
//! scaled so that the Euclidean norm of a change is a measure of the charge moved ([`pack`]). A step is limited
//! by bounds on that norm and on the charge it moves ([`trust`]).

pub mod blas;
pub mod dense;
pub mod elin;
pub mod first;
pub mod later;
pub mod pack;
pub mod potential;
pub mod pseudo;
pub mod state;
pub mod trust;
