//! `mixer` for the silicon reference case, against the files of the original program (its copy that is linked
//! with the BLAS of WIEN2k, see `validation/compare_mixer.py`): `validation/golden/mixer_si.*`.

use wienx_mixing::run::{run, Files};

fn reference(name: &str) -> String {
    let path = format!("{}/../../../validation/{name}", env!("CARGO_MANIFEST_DIR"));
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

const INM: &str =
    "PRATT   0.0   YES  (BROYD/PRATT, BG charge (-1 for core hole), norm)\n0.30            mixing FACTOR\n";

struct Inputs {
    structure: String,
    inc: String,
    scf: String,
    valence: String,
    core: String,
    old: String,
}

fn inputs() -> Inputs {
    Inputs {
        structure: reference("reference/si/si.struct"),
        inc: reference("reference/si/si.inc"),
        scf: reference("golden/mixer_si.scf"),
        valence: reference("golden/lapw2_si_tot.clmval"),
        core: reference("golden/mixer_si.clmcor"),
        old: reference("reference/si/si.clmsum"),
    }
}

fn files<'a>(i: &'a Inputs, inm: &'a str) -> Files<'a> {
    Files {
        structure: &i.structure,
        inm,
        inc: &i.inc,
        scf: &i.scf,
        valence: &i.valence,
        core: Some(&i.core),
        semicore: Some(""),
        superposed_core: false,
        old: Some(&i.old),
        history: None,
        histories: None,
        steps: &|_| None,
        in1c: None,
        restart_mark: false,
        step_limit: None,
        down: None,
        matrices: None,
        inc_of_spins: None,
        in1: Some("WFFIL  EF= 0.50000       (WFFIL, WFPRI, ENFIL, SUPWF)\n"),
    }
}

#[test]
fn files_of_silicon_are_identical_to_the_original() {
    let i = inputs();
    let out = run(&files(&i, INM)).expect("mixer");
    assert_eq!(out.scf, reference("golden/mixer_si.scfm"));
    assert!(
        out.density == reference("golden/mixer_si.clmsum"),
        "case.clmsum differs"
    );
    // The file has its positions with all digits already.
    assert!(out.structure.is_none());
    assert_eq!(out.iteration, 11);
    assert_eq!(out.factor, 0.3);
}

/// The mixed density holds the electrons of the cell, and mixing with the factor 1 returns the new density.
#[test]
fn charge_is_conserved_and_full_mixing_returns_the_new_density() {
    let i = inputs();
    let out = run(&files(&i, INM)).expect("mixer");
    let electrons = out.charges.interstitial + 2.0 * out.charges.spheres[0];
    assert!((electrons - 28.0).abs() < 1e-9, "{electrons} electrons");
    assert!(out.distance.expect("distance") < 1e-4);

    let full = run(&files(&i, &INM.replace("0.30", "1.00"))).expect("mixer");
    let alone = run(&Files {
        old: None,
        ..files(&i, INM)
    })
    .expect("mixer");
    assert_eq!(alone.factor, 1.0);
    assert!(alone.distance.is_none());
    // Without an old density the last columns of the plane waves (change and residue) differ, the density not.
    let body = |text: &str| -> Vec<String> { text.lines().map(|l| l.chars().take(56).collect()).collect() };
    assert_eq!(body(&full.density), body(&alone.density));
}

/// A file without the block of precise positions gets it, as the original writes it, and nothing else changes.
#[test]
fn precise_positions_are_added_to_the_structure() {
    let mut i = inputs();
    let complete = i.structure.clone();
    let at = complete.find("Precise positions").expect("block");
    i.structure = complete[..at].to_string();
    let out = run(&files(&i, INM)).expect("mixer");
    assert!(
        out.structure.as_deref() == Some(complete.as_str()),
        "case.struct is not rewritten as expected"
    );
    assert_eq!(out.scf, reference("golden/mixer_si.scfm"));
}

#[test]
fn what_is_not_available_is_refused() {
    let i = inputs();
    let error = run(&files(&i, &INM.replace("PRATT", "MSEC3"))).expect_err("refused");
    assert!(error.to_string().contains("MSEC3"), "{error}");
    let msr1 = "MSR1   0.0   YES\n0.20\n1.00  1.00\n9999  8\nSTIFFER\n";
    let error = run(&files(&i, msr1)).expect_err("refused");
    assert!(error.to_string().contains("STIFF"), "{error}");
    let error = run(&Files {
        semicore: Some(&i.core),
        ..files(&i, INM)
    })
    .expect_err("refused");
    assert!(error.to_string().contains("clmsc"), "{error}");
}

/// The converged density of the golden files is so close to the old one that MSR1 starts in its restart mode.
#[test]
fn a_history_that_starts_from_a_converged_density_is_a_restart() {
    let i = inputs();
    let msr1 = "MSR1   0.0   YES\n0.20\n1.00  1.00\n9999  8\n";
    let out = run(&files(&i, msr1)).expect("mixer");
    assert!(out.scf.contains(":NOTE :  Forcing a restart\n"), "{}", out.scf);
    let state = out.state.expect("state");
    let names: Vec<&str> = state.marks.iter().map(|m| m.0).collect();
    assert_eq!(names, [".BLim", ".Restart"]);
    assert!(!state.used_step_limit);
}
