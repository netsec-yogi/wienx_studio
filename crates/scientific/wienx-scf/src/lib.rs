//! The self-consistent field cycle.
//!
//! The cycle of WIEN2k is a shell script, `run_lapw`: it calls the programs in order, keeps the files that the
//! next iteration needs, collects the lines of all programs in `case.scf` and stops when the total energy and
//! the charge distance printed there have settled (`testconv`). This crate is that control, written as a
//! library, for calculations without spin polarization: [`convergence`] holds the tests, in the decimal
//! arithmetic of the original, and [`cycle`] the loop over the programs, which it reaches through the trait
//! [`cycle::Programs`], so it does not depend on how they are run. [`in1`] is the one change of an input file that
//! the scripts make between iterations. [`eos`] fits the equation of state to the energies of a series of volumes.
//! [`shape`] fits a polynomial to the energies of a series of ratios c/a.
//! [`surface`] fits a harmonic surface to the energies of a grid of volumes and ratios.

pub mod convergence;
pub mod cycle;
pub mod eos;
pub mod in1;
pub mod relax;
pub mod shape;
pub mod surface;
