//! The density and the record of spin down of an antiferromagnet from those of spin up: the files must be
//! those of the original `clmcopy` for the same input (`validation/golden/clmcopy`, written by
//! `validation/compare_clmcopy.sh -golden`: NiO with a short radial mesh and the first plane waves).

use wienx_crystal::Structure;
use wienx_density::spin_copy::{check_positions, density, record, Rules};

fn golden(name: &str) -> String {
    let path = format!(
        "{}/../../../validation/golden/clmcopy/{name}",
        env!("CARGO_MANIFEST_DIR")
    );
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

fn lines_that_differ(a: &str, b: &str) -> Vec<String> {
    a.lines()
        .zip(b.lines())
        .enumerate()
        .filter(|(_, (x, y))| x != y)
        .map(|(i, (x, y))| format!("line {}: '{x}' and '{y}'", i + 1))
        .take(5)
        .collect()
}

/// The rules of the test case of the original: the two nickel atoms change places, the oxygen atom stays and
/// its odd harmonics change sign.
#[test]
fn the_rules_are_read_as_lists() {
    let rules: Rules = golden("small.inclmcopy").parse().expect("rules");
    assert_eq!(rules.pairs.len(), 2);
    assert_eq!((rules.pairs[0].first, rules.pairs[0].second), (1, 2));
    assert_eq!((rules.pairs[1].first, rules.pairs[1].second), (3, 3));
    assert!(rules.pairs[0].changes.is_empty() && rules.pairs[0].lattice.is_none());
    assert_eq!(rules.pairs[1].changes.len(), 5);
    assert_eq!(rules.pairs[1].changes[2].from, (3, 3));
    assert_eq!(rules.pairs[1].changes[2].factor, -1.0);
    assert!((rules.pairs[1].matrix[0][1] + 0.866_025_403_78).abs() < 1e-12);
    assert_eq!(rules.rotation, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]);
    assert_eq!(rules.translation, [0.5, 0.5, 0.5]);

    // the file of afminput 24.1 has the operation in lattice coordinates after each line of the matrix
    let rules: Rules = golden("pair.inclmcopy").parse().expect("rules");
    assert_eq!(
        rules.pairs[0].lattice,
        Some(([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0, 0.0, 0.0]))
    );
    assert_eq!(rules.pairs[0].changes[2].to, (4, 3));

    let cut = "   1\n   1   2\n 1.0 0.0 0.0\n";
    assert!(cut.parse::<Rules>().unwrap_err().to_string().contains("the file ends"));
    let words = "   1\n   1   two\n";
    assert!(words.parse::<Rules>().unwrap_err().to_string().contains("'two'"));
}

#[test]
fn the_density_of_spin_down_is_that_of_the_original() {
    for name in ["small", "pair"] {
        let structure: Structure = golden(&format!("{name}.struct")).parse().expect("struct file");
        let rules: Rules = golden(&format!("{name}.inclmcopy")).parse().expect("rules");
        let made = density(&rules, &structure, &golden(&format!("{name}.clmvalup"))).expect("density");
        let expected = golden(&format!("{name}.clmvaldn"));
        assert!(made == expected, "{name}: {:?}", lines_that_differ(&made, &expected));
    }
}

/// With the rules of the test case the last atom takes its own lines, which stand last in the file, and the
/// original then leaves out the sums of the cell and the forces; with a single pair they are there, and the
/// forces are exchanged and turned.
#[test]
fn the_record_of_spin_down_is_that_of_the_original() {
    for name in ["small", "pair"] {
        let rules: Rules = golden(&format!("{name}.inclmcopy")).parse().expect("rules");
        let made = record(&rules, 3, &golden(&format!("{name}.scf2up")));
        let expected = golden(&format!("{name}.scf2dn"));
        assert!(made == expected, "{name}: {:?}", lines_that_differ(&made, &expected));
    }
    let with_sums = golden("pair.scf2dn");
    assert!(with_sums.contains(":SUM  :") && with_sums.contains(":FVA001:   1.ATOM      2.250000000000"));
    assert!(!golden("small.scf2dn").contains(":SUM  :"));
}

#[test]
fn a_density_of_another_structure_is_refused() {
    let structure: Structure = golden("small.struct").parse().expect("struct file");
    let rules: Rules = golden("small.inclmcopy").parse().expect("rules");
    let text = golden("small.clmvalup");
    let cut: String = text.lines().take(100).map(|l| format!("{l}\n")).collect();
    assert!(density(&rules, &structure, &cut)
        .unwrap_err()
        .to_string()
        .contains("the density file ends"));
    // an operation that does not belong to the lattice: a plane wave turns into one that is not there
    let mut wrong = rules.clone();
    wrong.rotation = [[2, 0, 0], [0, 1, 0], [0, 0, 1]];
    assert!(density(&wrong, &structure, &text)
        .unwrap_err()
        .to_string()
        .contains("does not fit the symmetry"));
    let mut far = rules;
    far.pairs[0].second = 7;
    assert!(density(&far, &structure, &text)
        .unwrap_err()
        .to_string()
        .contains("the structure has 3"));
}

/// `struct_afm_check`: the second atom of a pair must be where the operation puts the first one.
#[test]
fn positions_that_do_not_fit_are_put_right() {
    let text = golden("pair.struct");
    let rules: Rules = golden("pair.inclmcopy").parse().expect("rules");
    let structure: Structure = text.parse().expect("struct file");
    let found = check_positions(&rules, &structure, &text).expect("check");
    assert_eq!(found.report, "Case   1: atom   1   interchanged with   2\n");
    assert!(found.adapted.is_none());

    let moved = text.replace(
        "X=0.50000000 Y=0.50000000 Z=0.50000000",
        "X=0.50010000 Y=0.50000000 Z=0.49990000",
    );
    assert_ne!(moved, text);
    let structure: Structure = moved.parse().expect("struct file");
    let found = check_positions(&rules, &structure, &moved).expect("check");
    assert_eq!(
        found.report,
        "Case   1: atom   1   interchanged with   2\n Position not stricktly AFM by symmetry. Symmetry enforced \
         and positions changed\n from 0.50010000 0.50000000 0.49990000 to 0.50000000 0.50000000 0.50000000\n"
    );
    // the positions are back, and the precise ones follow the file
    let block = "Precise positions\n   0.000000000000000   0.000000000000000   0.000000000000000\n   \
                 0.500000000000000   0.500000000000000   0.500000000000000\n   0.250000000000000   \
                 0.250000000000000   0.250000000000000\n   0.750000000000000   0.750000000000000   \
                 0.750000000000000\n";
    assert_eq!(found.adapted, Some(format!("{text}{block}")));
    // a block that is there already is replaced
    let again: Structure = format!("{moved}{block}").parse().expect("struct file");
    let found = check_positions(&rules, &again, &format!("{moved}{block}")).expect("check");
    assert_eq!(found.adapted, Some(format!("{text}{block}")));

    // rules of an older afminput have no operation in lattice coordinates
    let old: Rules = golden("small.inclmcopy").parse().expect("rules");
    let refused = check_positions(&old, &structure, &moved).unwrap_err();
    assert!(refused.to_string().contains("has to be made anew"), "{refused}");
}
