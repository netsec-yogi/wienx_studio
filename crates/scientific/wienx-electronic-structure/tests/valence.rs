//! The Fermi-energy part of `lapw2` for the silicon reference case, against files written by the original program
//! in its mode `FERMI` (`validation/golden/lapw2_si*`).

use wienx_electronic_structure::valence::{bands, fermi, input, tetrahedron};

fn reference(name: &str) -> String {
    let path = format!("{}/../../../validation/{name}", env!("CARGO_MANIFEST_DIR"));
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

fn occupation(electrons: Option<&str>) -> fermi::Occupation {
    let mut in2 = reference("reference/si/si.in2");
    if let Some(electrons) = electrons {
        in2 = in2.replacen("     8.0 ", electrons, 1);
    }
    let input = input::read(&in2, 1).expect("in2");
    let bands = bands::read(&reference("reference/si/si.energy"), 1).expect("energy");
    let tetrahedra = tetrahedron::read(&reference("reference/si/si.kgen"), bands.points()).expect("kgen");
    fermi::occupation(&input, &bands, &tetrahedra).expect("occupation")
}

/// An insulator: the Fermi energy is moved to the highest occupied state and every weight is that of the k-point.
#[test]
fn weights_of_silicon_are_identical_to_the_original() {
    let out = occupation(None);
    assert_eq!(out.weight_file, reference("golden/lapw2_si.weight"));
    assert_eq!(out.scf, reference("golden/lapw2_si.scf2"));
    assert_eq!(out.occupied_bands, 4);
    assert!(out.gap.is_some());
}

/// With 7.3 electrons the Fermi energy lies inside the valence bands: the energy mesh is refined several times
/// and the weights carry Blöchl's correction.
#[test]
fn weights_of_a_metal_are_identical_to_the_original() {
    let out = occupation(Some("     7.3 "));
    assert_eq!(out.weight_file, reference("golden/lapw2_si_metal.weight"));
    assert_eq!(out.scf, reference("golden/lapw2_si_metal.scf2"));
    assert!(out.gap.is_none());
    let electrons: f64 = out.weights.iter().sum();
    assert!((electrons - 7.3).abs() < 1e-6, "{electrons}");
}
