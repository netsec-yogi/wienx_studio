//! The complete `lapw2` (mode `TOT`) for the silicon reference case, against the files the original program
//! wrote from the eigenvectors of this `lapw1` (`validation/golden/lapw2_si_tot.*`).

use wienx_electronic_structure::lapw::run::{run, Request};
use wienx_electronic_structure::valence::output::Linearization;
use wienx_electronic_structure::valence::{input, run as valence};

fn reference(name: &str) -> String {
    let path = format!("{}/../../../validation/{name}", env!("CARGO_MANIFEST_DIR"));
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

/// The numbers of a line that is not identical: every other token must be.
fn numbers(ours: &str, theirs: &str) -> Vec<(f64, f64)> {
    let (a, b): (Vec<&str>, Vec<&str>) = (ours.split_whitespace().collect(), theirs.split_whitespace().collect());
    assert_eq!(a.len(), b.len(), "{ours}\n{theirs}");
    let mut list = Vec::new();
    for (x, y) in a.iter().zip(&b) {
        if x != y {
            let p: f64 = x.parse().unwrap_or_else(|_| panic!("{ours}\n{theirs}"));
            let q: f64 = y.parse().unwrap_or_else(|_| panic!("{ours}\n{theirs}"));
            list.push((p, q));
        }
    }
    list
}

/// The eigenvectors come from the eigensolver, whose rounding may differ between machines; so numbers may differ
/// by a unit of their last printed digit in `case.scf2` and by 1e-9 of the largest number of the file in
/// `case.clmval`. On the machine the golden files were made on, `case.scf2` is identical.
#[test]
fn valence_density_of_silicon_agrees_with_the_original() {
    let structure: wienx_crystal::Structure = reference("reference/si/si.struct").parse().expect("struct");
    let in1 = reference("reference/si/si.in1");
    let vsp = reference("reference/si/si.vsp");
    let request = Request {
        structure: &structure,
        in1: &in1,
        vsp: &vsp,
        vns: &reference("reference/si/si.vns"),
        klist: &reference("reference/si/si.klist"),
        nohns: false,
        above: None,
        at_once: wienx_electronic_structure::lapw::run::AtOnce::ONE,
        vorb: None,
    };
    let bands = run(&request, false).expect("lapw1");
    let input = input::read(&reference("reference/si/si.in2"), 1).expect("in2");
    let files = valence::Files {
        in1: &in1,
        energy: &bands.energy,
        energy_other: None,
        kgen: &reference("reference/si/si.kgen"),
        vsp: &vsp,
        vector: (&bands.vector).into(),
        complex: false,
        threads: 1,
        forces: None,
        spin_orbit: None,
        density_matrix: None,
        orbital: None,
    };
    let out = valence::total(&structure, &input, &files).expect("lapw2");

    assert!((out.electrons - 8.0).abs() < 1e-9, "{} electrons", out.electrons);
    assert_eq!(out.linearization, Linearization::Good);
    assert_eq!(out.occupation.occupied_bands, 4);

    let golden = reference("golden/lapw2_si_tot.scf2");
    assert_eq!(out.scf.lines().count(), golden.lines().count());
    for (a, b) in out.scf.lines().zip(golden.lines()) {
        if a != b {
            // Charges have four or five decimals, energies of this file up to ten.
            let unit = if a.starts_with(":FER") || a.starts_with(":SUM") {
                2e-9
            } else {
                1.5e-4
            };
            for (p, q) in numbers(a, b) {
                assert!((p - q).abs() <= unit, "{a}\n{b}");
            }
        }
    }

    let golden = reference("golden/lapw2_si_tot.clmval");
    assert_eq!(out.density.lines().count(), golden.lines().count());
    // Lines of the radial mesh are (3X,4ES19.12), whose numbers touch when they are negative.
    let fields = |line: &str| -> Option<Vec<f64>> {
        let body = line.strip_prefix("   ")?;
        if body.is_empty() || !body.len().is_multiple_of(19) || !body.contains('E') {
            return None;
        }
        body.as_bytes()
            .chunks(19)
            .map(|c| std::str::from_utf8(c).ok()?.trim().parse().ok())
            .collect()
    };
    let largest = golden
        .lines()
        .filter_map(fields)
        .flatten()
        .fold(0.0, |m: f64, v| m.max(v.abs()));
    assert!(largest > 0.1, "largest number {largest}");
    let mut compared = 0;
    for (a, b) in out.density.lines().zip(golden.lines()) {
        if a.len() == 56 && b.len() == 56 && fields(b).is_none() && b[18..].contains("E-") {
            // A star of the interstitial: three indices in fifteen columns, then the coefficient.
            assert_eq!(a[..18], b[..18]);
            for range in [18..37, 37..56] {
                let (p, q): (f64, f64) = (
                    a[range.clone()].trim().parse().expect("ours"),
                    b[range].trim().parse().expect("theirs"),
                );
                assert!((p - q).abs() <= 1e-9 * largest, "{a}\n{b}");
                compared += 1;
            }
        } else if a != b {
            let (x, y) = (
                fields(a).unwrap_or_else(|| panic!("{a}\n{b}")),
                fields(b).expect("theirs"),
            );
            assert_eq!(x.len(), y.len());
            for (p, q) in x.iter().zip(&y) {
                assert!((p - q).abs() <= 1e-9 * largest, "{a}\n{b}");
            }
        }
        compared += fields(b).map_or(0, |v| v.len());
    }
    assert!(compared > 1000, "{compared} numbers compared");
}

/// What is not available is refused instead of being computed differently.
#[test]
fn other_modes_are_refused() {
    let structure: wienx_crystal::Structure = reference("reference/si/si.struct").parse().expect("struct");
    let in2 = reference("reference/si/si.in2").replacen("TOT", "QTL", 1);
    let input = input::read(&in2, 1).expect("in2");
    let files = valence::Files {
        in1: "",
        energy: "",
        energy_other: None,
        kgen: "",
        vsp: "",
        vector: wienx_electronic_structure::valence::vector::Source::Bytes(&[]),
        complex: false,
        threads: 1,
        forces: None,
        spin_orbit: None,
        density_matrix: None,
        orbital: None,
    };
    let error = valence::total(&structure, &input, &files).expect_err("refused");
    assert!(error.to_string().contains("QTL"), "{error}");
}
