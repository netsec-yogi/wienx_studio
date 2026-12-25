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
    assert_eq!(
        run(&text, WIEN2K_TOLERANCE).unwrap_err(),
        Error::Refused(message.trim_end().to_string())
    );
}
