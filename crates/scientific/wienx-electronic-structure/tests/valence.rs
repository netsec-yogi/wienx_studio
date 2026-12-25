//! The Fermi-energy part of `lapw2` for the silicon reference case, against files written by the original program
//! in its mode `FERMI` (`validation/golden/lapw2_si*`).

use wienx_electronic_structure::valence::{bands, fermi, input, tetrahedron};

fn reference(name: &str) -> String {
    let path = format!("{}/../../../validation/{name}", env!("CARGO_MANIFEST_DIR"));
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

fn occupation(electrons: Option<&str>) -> fermi::Occupation {
    occupation_with(electrons, None)
}

/// With another method of integration in place of `TETRA    0.000`, in the same columns.
fn occupation_with(electrons: Option<&str>, method: Option<&str>) -> fermi::Occupation {
    let mut in2 = reference("reference/si/si.in2");
    if let Some(electrons) = electrons {
        in2 = in2.replacen("     8.0 ", electrons, 1);
    }
    if let Some(method) = method {
        assert!(in2.contains("TETRA    0.000 "));
        in2 = in2.replacen("TETRA    0.000 ", method, 1);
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

/// CoS2 with a mesh of one k-point (`-numk 8`), eigenvalues of this `lapw1`: states 54 and 55 are degenerate
/// there, so no Fermi energy holds the 54 states. The original `lapw2`, given the same files, stops with the
/// numbers in `lapw2_cos2_one_k.error`; so does this one, and says what to do.
#[test]
fn a_mesh_too_coarse_for_the_fermi_energy_is_refused_as_by_the_original() {
    let input = input::read(&reference("golden/lapw2_cos2_one_k.in2"), 2).expect("in2");
    let bands = bands::read(&reference("golden/lapw2_cos2_one_k.energy"), 2).expect("energy");
    assert_eq!(bands.points(), 1);
    let tetrahedra = tetrahedron::read(&reference("golden/lapw2_cos2_one_k.kgen"), 1).expect("kgen");
    let error = fermi::occupation(&input, &bands, &tetrahedra)
        .expect_err("no Fermi energy")
        .to_string();
    let original = reference("golden/lapw2_cos2_one_k.error");
    assert!(
        original.contains("RESULT OF INTEGRATION:    53.0000000; SHOULD BE:    54.0000000"),
        "{original}"
    );
    assert!(
        error.contains("gives 53.0000000 states instead of 54.0000000"),
        "{error}"
    );
    assert!(
        error.contains("with 1 k-point no Fermi energy holds the electrons"),
        "{error}"
    );
    assert!(error.contains("use more k-points"), "{error}");
}

/// The broadening by a Fermi function, with 7.3 electrons so that the chemical potential lies in the bands:
/// chemical potential, entropy, weights and the energy up to which states count, as the original writes them.
#[test]
fn weights_with_a_fermi_function_are_identical_to_the_original() {
    let out = occupation_with(Some("     7.3 "), Some("TEMP   0.002 0"));
    assert_eq!(out.weight_file, reference("golden/lapw2_si_temp.weight"));
    assert_eq!(out.scf, reference("golden/lapw2_si_temp.scf2"));
    assert!(out.gap.is_none());
    let electrons: f64 = out.weights.iter().sum();
    assert!((electrons - 7.3).abs() < 1e-9, "{electrons}");
    // half of -TS goes to the sum of eigenvalues, as printed; states count up to thirty broadenings above
    assert!((out.entropy_term + 0.00015829).abs() < 5e-9, "{}", out.entropy_term);
    assert!((out.shifted - out.fermi - 0.06).abs() < 1e-12);
}

/// `TEMPS` takes the whole entropy term; here on the insulator, where the broadening of 0.01 Ry leaves the bands
/// full and the term almost zero.
#[test]
fn weights_with_the_whole_entropy_are_identical_to_the_original() {
    let out = occupation_with(None, Some("TEMPS  0.010 0"));
    assert_eq!(out.weight_file, reference("golden/lapw2_si_temps.weight"));
    assert_eq!(out.scf, reference("golden/lapw2_si_temps.scf2"));
    assert!(out.scf.contains("-(T*S)  "));
}

/// The other methods of the original are still refused by name.
#[test]
fn methods_that_are_not_migrated_are_refused() {
    let in2 = reference("reference/si/si.in2").replacen("TETRA    0.000 ", "GAUSS    0.002 ", 1);
    let input = input::read(&in2, 1).expect("in2");
    let bands = bands::read(&reference("reference/si/si.energy"), 1).expect("energy");
    let tetrahedra = tetrahedron::read(&reference("reference/si/si.kgen"), bands.points()).expect("kgen");
    let error = fermi::occupation(&input, &bands, &tetrahedra)
        .expect_err("GAUSS")
        .to_string();
    assert!(
        error.contains("GAUSS is not available yet, only TETRA, TEMP and TEMPS"),
        "{error}"
    );
}

/// Spin-polarized bcc iron (`init_lapw -sp`, `x lapw1 -up/-dn` and `x lapw2 -up/-dn` of the original): one Fermi
/// energy from the eigenvalues of both spins, the weights and the lines of `case.scf2up` and `case.scf2dn` up to
/// the charges, with the tetrahedron method and with a Fermi function of 0.004 Ry.
#[test]
fn weights_of_both_spins_are_identical_to_the_original() {
    let in2 = reference("golden/lapw2_fe_sp.in2");
    let energies =
        |spin: &str| bands::read(&reference(&format!("golden/lapw2_fe_sp.energy{spin}")), 1).expect("energy");
    let (up, down) = (energies("up"), energies("dn"));
    assert_ne!(up.width, down.width);
    let tetrahedra = tetrahedron::read(&reference("golden/lapw2_fe_sp.kgen"), up.points()).expect("kgen");
    for (method, files) in [(None, "lapw2_fe_sp"), (Some("TEMP     0.004 "), "lapw2_fe_sp_temp")] {
        let mut text = in2.clone();
        if let Some(method) = method {
            assert!(text.contains("TETRA    0.000 "));
            text = text.replacen("TETRA    0.000 ", method, 1);
        }
        let input = input::read(&text, 1).expect("in2");
        let mut fermi_energies = Vec::new();
        for (spin, this, other) in [("up", &up, &down), ("dn", &down, &up)] {
            let out = fermi::occupation_of_spin(&input, this, Some(other), &tetrahedra).expect("occupation");
            assert_eq!(
                out.weight_file,
                reference(&format!("golden/{files}.weight{spin}")),
                "{files} {spin}"
            );
            assert_eq!(
                out.scf,
                reference(&format!("golden/{files}.scf2{spin}")),
                "{files} {spin}"
            );
            // a state holds one electron
            assert!(out.weights.iter().all(|w| *w < 1.0 + 1e-12));
            fermi_energies.push((out.fermi, out.weights.iter().sum::<f64>()));
        }
        // the same Fermi energy for both spins, 14 electrons together, more of them with spin up
        assert_eq!(fermi_energies[0].0, fermi_energies[1].0);
        assert!((fermi_energies[0].1 + fermi_energies[1].1 - 14.0).abs() < 1e-6);
        assert!(fermi_energies[0].1 > fermi_energies[1].1 + 2.0);
    }
    // the two spins must have the same k-points
    let mut fewer = down.clone();
    fewer.counts.pop();
    fewer.weights.pop();
    fewer.energies.truncate(fewer.counts.len() * fewer.width);
    let input = input::read(&in2, 1).expect("in2");
    assert!(fermi::occupation_of_spin(&input, &up, Some(&fewer), &tetrahedra).is_err());
}
