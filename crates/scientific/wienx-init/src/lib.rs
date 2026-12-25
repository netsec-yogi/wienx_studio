//! Initialisation of a calculation, as `init_lapw` of WIEN2k does it in its batch mode: what the script
//! decides and writes between the programs it runs.
//!
//! The programs themselves (`nn`, `symmetry`, `lstart`, `kgen`, `dstart`) live in their own crates; the order
//! in which they run is in the command `wienx init`. Here are the pieces that are text and arithmetic of the
//! script: the configurations of the free atoms ([`configurations`], from `instgen_lapw`), the choice of the
//! cutoffs from the sphere sizes ([`choices`]), and the changes made to the templates of the input files
//! ([`edits`]). Text is handled as the script handles it (columns, words, first match), because the files
//! that result are compared with those of the original byte for byte.

pub mod choices;
pub mod configurations;
pub mod decimal;
pub mod edits;
pub mod radii;
mod table;
