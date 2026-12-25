//! The files of the original program for a few structures (`validation/golden/sgroup/cases`,
//! kept by `validation/compare_sgroup.py`): the report and the struct file must be the same
//! byte for byte, and where the original stops, its message must be the error.

use std::path::Path;
use wienx_sgroup::{run, Error, WIEN2K_TOLERANCE};

fn cases() -> Vec<std::path::PathBuf> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../validation/golden/sgroup/cases");
    let mut found: Vec<_> = std::fs::read_dir(root).unwrap().map(|e| e.unwrap().path()).collect();
    found.sort();
    found
}

#[test]
fn reports_and_struct_files_are_those_of_the_original() {
    let mut compared = 0;
    for case in cases() {
        let Ok(report) = std::fs::read_to_string(case.join("c.outputsgroup")) else {
            continue;
        };
        let text = std::fs::read_to_string(case.join("c.struct")).unwrap();
        let found = run(&text, WIEN2K_TOLERANCE).unwrap_or_else(|e| panic!("{}: {e}", case.display()));
        assert!(found.report == report, "{}: report differs", case.display());
        let struct_file = std::fs::read_to_string(case.join("c.struct_sgroup")).unwrap();
        assert!(
            found.struct_file == struct_file,
            "{}: struct file differs",
            case.display()
        );
        compared += 1;
    }
    assert_eq!(compared, 7);
}

#[test]
fn the_conventional_cell_of_silicon_is_found_from_eight_separate_atoms() {
    let case = cases().into_iter().find(|c| c.ends_with("si_expanded_merged")).unwrap();
    let text = std::fs::read_to_string(case.join("c.struct")).unwrap();
    assert!(text
        .lines()
        .nth(1)
        .unwrap()
        .starts_with("P   LATTICE,NONEQUIV.ATOMS:  8"));
    let found = run(&text, WIEN2K_TOLERANCE).unwrap();
    let header = found.struct_file.lines().nth(1).unwrap();
    assert_eq!(header, "F   LATTICE,NONEQUIV.ATOMS:  1 227 Fd-3m");
    assert!(found.struct_file.contains("          MULT= 2          ISPLIT="));
    assert!(found.struct_file.contains("  48      NUMBER OF SYMMETRY OPERATIONS"));
    assert!(found.report.contains("warning: !!! Bravais lattice has changed."));
}

#[test]
fn a_structure_without_a_space_group_within_the_tolerance_is_refused_as_by_the_original() {
    let case = cases().into_iter().find(|c| c.ends_with("x_yfe2_noise")).unwrap();
    let text = std::fs::read_to_string(case.join("c.struct")).unwrap();
    let message = std::fs::read_to_string(case.join("c.error")).unwrap();
    // the message of the original, followed by the reason: here four operations that are no group
    let Error::Refused(ours) = run(&text, WIEN2K_TOLERANCE).unwrap_err();
    assert!(ours.starts_with(message.trim_end()), "{ours}");
    assert!(ours.contains("The 4 operations found are not a point group"), "{ours}");
}

/// Not as the original: it takes the two operations found here (the identity and one more, which are no
/// group) as point group 1, reads past the table of that group and writes P1 with two operations.
#[test]
fn operations_that_are_not_a_group_are_refused() {
    let case = cases()
        .into_iter()
        .find(|c| c.ends_with("gc97_48b_noise_not_a_group"))
        .unwrap();
    let text = std::fs::read_to_string(case.join("c.struct")).unwrap();
    let Error::Refused(message) = run(&text, WIEN2K_TOLERANCE).unwrap_err();
    assert!(
        message.starts_with("Error in find_space_group(), space group not found. The 2 operations found are not"),
        "{message}"
    );
}

/// Not in the original: silicon with its two atoms moved by up to 3e-5 is found as P-1 with the tolerance
/// of WIEN2k; with a tolerance that covers the damage the atoms are put back on their sites.
#[test]
fn rounded_positions_are_made_exact_for_the_group_found() {
    let case = cases().into_iter().find(|c| c.ends_with("si_noise")).unwrap();
    let text = std::fs::read_to_string(case.join("c.struct")).unwrap();
    assert!(run(&text, WIEN2K_TOLERANCE).unwrap().struct_file.contains(" 2 P-1"));
    let made = wienx_sgroup::run_exact(&text, 0.0002).unwrap();
    let file = &made.output.struct_file;
    assert_eq!(file.lines().nth(1).unwrap(), "F   LATTICE,NONEQUIV.ATOMS:  1 227 Fd-3m");
    assert!(
        file.contains("ATOM   1: X=0.12500000 Y=0.12500000 Z=0.12500000"),
        "{file}"
    );
    assert!(file.contains("  48      NUMBER OF SYMMETRY OPERATIONS"));
    assert!(
        made.change.position > 1e-6 && made.change.position < 1e-4,
        "{:?}",
        made.change
    );
    // an exact structure stays as it is
    let exact = run(file, WIEN2K_TOLERANCE).unwrap();
    assert_eq!(&exact.struct_file, file);
    assert!(wienx_sgroup::run_exact(file, 0.0002).unwrap().change.position < 1e-12);
    // and a tolerance too small for the damage finds less
    let strict = wienx_sgroup::run_exact(&text, WIEN2K_TOLERANCE).unwrap();
    assert!(strict.output.struct_file.contains(" 2 P-1"));
}
