//! The multisecant mixing schemes of WIEN2k (`MSR1`, `MSEC3`), in work.
//!
//! Written from `qmix9.f` and its helpers in `SRC_mixer`, which carry the GNU General Public License, version 3
//! or later (copyright L. D. Marks); see DECISIONS D-024. Nothing here is used by [`crate::run`] yet: the parts
//! are migrated and tested one by one.
//!
//! The unknowns of the mixing are one long vector: the plane-wave coefficients and the sphere densities, each
//! scaled so that the Euclidean norm of a change is a measure of the charge moved ([`pack`]). A step is limited
//! by bounds on that norm and on the charge it moves ([`trust`]).

pub mod blas;
pub mod pack;
pub mod pseudo;
pub mod state;
pub mod trust;
