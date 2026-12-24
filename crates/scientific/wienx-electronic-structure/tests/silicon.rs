//! The atomic part of `lapw1` for the silicon reference case, against a dump of the original program.

use wienx_core::radial_file::{read_nonspherical, read_spherical};
use wienx_electronic_structure::lapw::{atomic, input};
use wienx_potential::System;

fn reference(name: &str) -> String {
    let path = format!("{}/../../../validation/{name}", env!("CARGO_MANIFEST_DIR"));
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

/// Numbers in one notation (a zero without its sign), everything else as written.
fn tokens(text: &str) -> Vec<String> {
    text.split_whitespace()
        .map(|t| {
            t.parse::<f64>()
                .map_or_else(|_| t.to_string(), |v| format!("{:e}", v + 0.0))
        })
        .collect()
}

/// Every number that the instrumented original prints after `ATPAR` (linearization energies, boundary values,
/// local-orbital coefficients, Gaunt coefficients, radial integrals) and the lines it writes to `case.scf1`.
#[test]
fn atomic_part_is_identical_to_the_original() {
    let structure: wienx_crystal::Structure = reference("reference/si/si.struct").parse().expect("struct");
    let system = System::new(&structure).expect("system");
    let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
    let given = input::read(&reference("reference/si/si.in1"), 1).expect("in1");
    let (_, vsp) = read_spherical(&reference("reference/si/si.vsp"), &points).expect("vsp");
    let vns = read_nonspherical(&reference("reference/si/si.vns"), &points).expect("vns");
    let basis = atomic::atomic(&system, &given, true, &vsp, vns.as_deref()).expect("basis");
    // The original prints the logical flags as T and F.
    let golden = reference("golden/lapw1_si.atpar");
    let (ours, theirs) = (tokens(&atomic::dump(&basis)), tokens(&golden));
    assert_eq!(ours.len(), theirs.len());
    let mut flags = false;
    for (i, (a, b)) in ours.iter().zip(&theirs).enumerate() {
        if a == "LAPW" {
            flags = true;
        } else if a == "U" {
            flags = false;
        }
        let b = match (flags, b.as_str()) {
            (true, "T") => "1e0",
            (true, "F") => "0e0",
            _ => b,
        };
        assert_eq!(a, b, "item {i}");
    }
    assert_eq!(basis.scf, reference("golden/lapw1_si.scf1"));
    assert_eq!((basis.angular, basis.lnsmax, basis.local_orbitals), (11, 6, 8));
}
