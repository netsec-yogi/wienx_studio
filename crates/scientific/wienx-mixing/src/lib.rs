//! The last program of the SCF cycle (`mixer` of WIEN2k): it adds core and valence density, checks and restores
//! the normalisation, measures the distance to the density of the iteration before, mixes the two, sums the
//! total energy from the lines the other programs wrote, and writes the density for the next iteration.
//!
//! Origin and licence. `SRC_mixer` consists of two parts. The main program and the bookkeeping of densities
//! (`mixer.F`, `normal.f`, `integrn.f`, `setn.f`, `distan.f`, `scfana.f`, `stern.f`, `latgen.f`, `forcint.f`,
//! `invmat.f`) belong to WIEN2k. The treatment of the atomic positions (`SymmCor.f`, `fixprecise.f`) and the
//! multisecant methods (`qmix9.f` and its helpers) are by L. D. Marks under the GNU General Public License,
//! version 3 or later. What is derived from the second part is kept in modules of its own ([`positions`]) so that
//! it can be told apart; see DECISIONS D-024.
//!
//! Migrated so far: calculations without spin polarization with `PRATT` mixing.

// Index loops follow the formulas and the order of operations of the original.
#![allow(clippy::needless_range_loop)]

pub mod cell;
pub mod charges;
pub mod energy;
pub mod files;
pub mod input;
pub mod matrices;
pub mod multisecant;
pub mod positions;
pub mod run;
