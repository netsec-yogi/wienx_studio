//! Silicon: the density file must be the one the original `dstart` writes for the same input
//! (`validation/golden/dstart_si.clmsum`, from the reference build described in
//! `validation/compare_dstart.py`).

use wienx_crystal::Structure;
use wienx_density::{files, run, Mode};

fn case(extension: &str) -> String {
    let path = format!(
        "{}/../../../validation/reference/si/si.{extension}",
        env!("CARGO_MANIFEST_DIR")
    );
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

fn input() -> wienx_density::Input {
    let structure: Structure = case("struct").parse().expect("struct file");
    files::input(&structure, &case("in0"), &case("in1"), &case("in2"), &case("rsp"), "").expect("input files")
}

#[test]
fn density_file_is_that_of_the_original() {
    let start = run(&input(), Mode::default()).expect("dstart");
    let golden = format!(
        "{}/../../../validation/golden/dstart_si.clmsum",
        env!("CARGO_MANIFEST_DIR")
    );
    let expected = std::fs::read_to_string(golden).expect("golden file");
    assert!(
        start.density.as_deref() == Some(expected.as_str()),
        "density file differs from the original"
    );
    assert_eq!(start.fft, [54, 54, 54]);
    assert_eq!((start.waves.vectors.len(), start.waves.used), (529, 57));
    // Charges of the original run: 12.007994 per sphere, 3.985715 between them, scale 0.99957248581380.
    assert!((start.sphere_charges[0] - 12.007994).abs() < 5e-7);
    assert!((start.interstitial_charge.unwrap() - 3.985715).abs() < 5e-7);
    assert!((start.normalisation.unwrap() - 0.999_572_485_813_80).abs() < 1e-13);
    // After scaling the cell is neutral: 2 spheres and the interstitial hold 28 electrons.
    let total = 2.0 * start.sphere_charges[0] + start.interstitial_charge.unwrap() * start.normalisation.unwrap();
    assert!((total - 28.0).abs() < 1e-10, "{total}");
}

#[test]
fn mesh_only_run_gives_the_same_mesh_and_no_density() {
    let start = run(
        &input(),
        Mode {
            fft_only: true,
            core: false,
        },
    )
    .expect("dstart");
    assert!(start.density.is_none());
    assert!(start
        .in0_std
        .ends_with("   54   54   54    2.00  1 NCON 9  # min IFFT-parameters, enhancement factor, iprint, NCON n\n"));
}

#[test]
fn unusable_input_is_refused() {
    let mut smoothing = input();
    smoothing.smoothing = 2;
    assert!(run(&smoothing, Mode::default()).is_err());
    // An atom moved away from the position its symmetry partner implies.
    let mut moved = input();
    moved.positions[1][0] += 0.01;
    let message = run(&moved, Mode::default()).unwrap_err().to_string();
    assert!(message.contains("no symmetry operation"), "{message}");
    // A cubic site with a list that is not one of cubic harmonics.
    let mut list = input();
    list.atoms[0].lm = vec![(0, 0), (2, 0)];
    assert!(run(&list, Mode::default()).is_err());
}
