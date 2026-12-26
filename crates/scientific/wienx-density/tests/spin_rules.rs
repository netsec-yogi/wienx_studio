//! The rules of an antiferromagnet (`afminput`): the text of `case.inclmcopy` for four structures
//! (`validation/golden/afminput`, written by `validation/compare_afminput.sh -golden`, which also tests every
//! one of them on the densities of `dstart`).
//!
//! - `mnte_afm`: hexagonal MnTe; identical to the file of the original.
//! - `cuoaf`: the CuO test case of the original; identical to the file of the original once its translations
//!   move with its rotations (D-33).
//! - `rutile_afm`: FeF2, primitive tetragonal cell. The F atoms have turned local axes, which the original
//!   ignores (D-34): its file has 8 changes for them and fails on the densities, this one has 6.
//! - `fef2_afm`: the same crystal in the base-centred cell of the WIEN2k example, where the original stops.

use wienx_crystal::Structure;
use wienx_density::spin_copy::{check_positions, Rules};
use wienx_density::spin_rules::{find, from_supergroup, harmonics, rules, spherical, FromSupergroup, Operation};

fn golden(name: &str) -> String {
    let path = format!(
        "{}/../../../validation/golden/afminput/{name}",
        env!("CARGO_MANIFEST_DIR")
    );
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

fn structure(name: &str) -> Structure {
    golden(&format!("{name}.struct")).parse().expect("struct file")
}

fn lists(name: &str) -> Vec<Vec<(i32, i32)>> {
    golden(&format!("{name}.lm"))
        .lines()
        .map(|line| {
            let numbers: Vec<i32> = line.split_whitespace().map(|x| x.parse().expect("L or M")).collect();
            numbers.chunks(2).map(|lm| (lm[0], lm[1])).collect()
        })
        .collect()
}

fn operation(name: &str) -> Operation {
    let mut rotation = [[0; 3]; 3];
    let mut translation = [0.0; 3];
    for (i, line) in golden(&format!("{name}.op")).lines().enumerate() {
        let fields: Vec<&str> = line.split_whitespace().collect();
        for j in 0..3 {
            rotation[i][j] = fields[j].parse().expect("rotation");
        }
        translation[i] = fields[3].parse().expect("translation");
    }
    Operation { rotation, translation }
}

fn made(name: &str) -> String {
    rules(&structure(name), &lists(name), &operation(name)).expect("rules")
}

#[test]
fn the_rules_are_the_files_that_pass_on_the_densities() {
    for name in ["mnte_afm", "cuoaf", "rutile_afm", "fef2_afm"] {
        assert_eq!(made(name), golden(&format!("{name}.inclmcopy")), "{name}");
    }
}

/// The F atoms of rutile: their local z axis lies in the plane, and the operation (a fourfold screw axis along
/// c) turns it. The original, which takes the axes of the crystal for all atoms, names (2,2), (4,2), (6,2) and
/// (6,6) where (3,2) and (5,2) change sign.
#[test]
fn turned_local_axes_are_taken_into_account() {
    let text = made("rutile_afm");
    let read: Rules = text.parse().expect("the text is a rules file");
    assert_eq!((read.pairs[1].first, read.pairs[1].second), (3, 4));
    let changed: Vec<(i32, i32)> = read.pairs[1].changes.iter().map(|c| c.from).collect();
    assert_eq!(changed, [(1, 0), (3, 0), (3, 2), (5, 0), (5, 2), (5, 4)]);
    assert!(read.pairs[1].changes.iter().all(|c| c.from == c.to && c.factor == -1.0));
    // the iron atoms: local axes turned about c, which the operation keeps; as the original
    let iron: Vec<(i32, i32)> = read.pairs[0].changes.iter().map(|c| c.from).collect();
    assert_eq!(iron, [(2, 2), (4, 2), (6, 2), (6, 6)]);
}

/// The primitive and the base-centred cell describe one crystal: the same harmonics change.
#[test]
fn a_base_centred_cell_gives_the_rules_of_the_primitive_one() {
    let a: Rules = made("rutile_afm").parse().expect("rules");
    let b: Rules = made("fef2_afm").parse().expect("rules");
    for (x, y) in a.pairs.iter().zip(&b.pairs) {
        assert_eq!((x.first, x.second), (y.first, y.second));
        assert_eq!(x.changes, y.changes);
    }
}

#[test]
fn an_operation_that_is_none_of_the_crystal_is_refused() {
    let wrong = Operation::shift([0.25, 0.0, 0.0]);
    let error = rules(&structure("rutile_afm"), &lists("rutile_afm"), &wrong).expect_err("no atom there");
    assert!(error.to_string().contains("where the structure has no atom"), "{error}");
    let lists = lists("mnte_afm");
    let error =
        rules(&structure("mnte_afm"), &lists[..2], &operation("mnte_afm")).expect_err("two lists for three atoms");
    assert!(error.to_string().contains("lattice harmonics of 2 atoms"), "{error}");
}

#[test]
fn the_lists_of_harmonics_are_read_from_a_density_file() {
    let text = "\n\n\n   ATOMNUMBER=  1\n   NUMBER OF LM  2\n\n\n   CLM(R) FOR L  0   M= 0\n\n   1.0\n\n\n   CLM(R) FOR L -3   M= 2\n\n   1.0\n\n\n\n\n\n\n   ATOMNUMBER=  2\n   NUMBER OF LM  1\n\n\n   CLM(R) FOR L  0   M= 0\n\n   1.0\n";
    assert_eq!(
        harmonics(text, 2).expect("lists"),
        [vec![(0, 0), (-3, 2)], vec![(0, 0)]]
    );
    assert!(harmonics(text, 3).is_err());
}

#[test]
fn the_operation_is_looked_for_in_the_supergroup() {
    let magnetic = structure("rutile_afm");
    // the same structure: as many operations, so a translation has to be given
    assert_eq!(
        from_supergroup(&magnetic, &magnetic).expect("same"),
        FromSupergroup::TranslationNeeded
    );
    // a supergroup with one more operation, the one between the spins
    let mut more = magnetic.clone();
    let mut extra = more.operations[0].clone();
    extra.rotation = [[0, -1, 0], [1, 0, 0], [0, 0, 1]];
    extra.translation = [0.5, 0.5, 0.5];
    more.operations.push(extra);
    match from_supergroup(&magnetic, &more).expect("found") {
        FromSupergroup::Found(op) => assert_eq!(op, operation("rutile_afm")),
        FromSupergroup::TranslationNeeded => panic!("the extra operation was not found"),
    }
}

/// The positions of every structure fit the rules made for it: nothing is adapted. For the fourfold screw
/// axis of rutile the original `struct_afm_check`, which turns positions with the transposed rotation, exchanges
/// the two positions of the second F atom (D-35).
#[test]
fn the_positions_fit_the_rules_made_for_them() {
    for name in ["mnte_afm", "cuoaf", "rutile_afm", "fef2_afm"] {
        let rules: Rules = made(name).parse().expect("rules");
        let text = golden(&format!("{name}.struct"));
        let checked = check_positions(&rules, &structure(name), &text).expect("check");
        assert!(checked.adapted.is_none(), "{name}: {}", checked.report);
    }
    // and positions that do not fit are still put right: the second F atom of rutile, moved a little
    let text = golden("rutile_afm.struct").replace("X=0.80123000 Y=0.19877000", "X=0.80100000 Y=0.19877000");
    let moved: Structure = text.parse().expect("struct file");
    let rules: Rules = made("rutile_afm").parse().expect("rules");
    let checked = check_positions(&rules, &moved, &text).expect("check");
    assert!(
        checked
            .report
            .contains("from 0.80100000 0.19877000 0.50000000 to 0.80123000 0.19877000 0.50000000"),
        "{}",
        checked.report
    );
    assert!(checked
        .adapted
        .expect("adapted")
        .contains("X=0.80123000 Y=0.19877000 Z=0.50000000"));
}

/// Spherical densities of two spins for atoms with the moments of `letters` (u, d or n): enough to tell the
/// atoms apart as the search does.
fn densities(letters: &str) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let one = |c: char, spin: char| match (c, spin) {
        ('n', _) => vec![3.0, 1.5],
        (a, b) if a == b => vec![4.0, 2.0],
        _ => vec![2.0, 1.0],
    };
    (
        letters.chars().map(|c| one(c, 'u')).collect(),
        letters.chars().map(|c| one(c, 'd')).collect(),
    )
}

/// The operation between the spins is found from the structure and the densities alone. It need not be the
/// one that a person would name (any operation of its set will do), but it gives the same changes of the
/// harmonics and leaves the positions as they are.
#[test]
fn the_operation_is_found_without_being_told() {
    for (name, letters) in [
        ("cuoaf", "udnn"),
        ("rutile_afm", "udnn"),
        ("fef2_afm", "udnn"),
        ("mnte_afm", "udn"),
    ] {
        let (up, dn) = densities(letters);
        let (operation, text) =
            find(&structure(name), &lists(name), &up, &dn).unwrap_or_else(|e| panic!("{name}: {e}"));
        let found: Rules = text.parse().expect("rules");
        let given: Rules = made(name).parse().expect("rules");
        assert_eq!(found.pairs.len(), given.pairs.len(), "{name}");
        for (x, y) in found.pairs.iter().zip(&given.pairs) {
            assert_eq!((x.first, x.second), (y.first, y.second), "{name}");
            assert_eq!(x.changes, y.changes, "{name}");
        }
        assert_eq!(
            (found.rotation, found.translation),
            (operation.rotation, operation.translation)
        );
        let checked = check_positions(&found, &structure(name), &golden(&format!("{name}.struct"))).expect("check");
        assert!(checked.adapted.is_none(), "{name}: {}", checked.report);
    }
    // a translation where there is one: CuO, as the person who made the test case of the original gave it
    let (up, dn) = densities("udnn");
    let (found, _) = find(&structure("cuoaf"), &lists("cuoaf"), &up, &dn).expect("CuO");
    assert_eq!(found, operation("cuoaf"));
}

#[test]
fn a_structure_without_such_an_operation_is_told_apart() {
    let (structure, lists) = (structure("rutile_afm"), lists("rutile_afm"));
    // both iron atoms up: a ferromagnet
    let (up, dn) = densities("uunn");
    let error = find(&structure, &lists, &up, &dn).expect_err("ferromagnet");
    assert!(
        error.to_string().contains("both spins have to be calculated"),
        "{error}"
    );
    // no moments at all
    let (up, dn) = densities("nnnn");
    let error = find(&structure, &lists, &up, &dn).expect_err("no moments");
    assert!(error.to_string().contains("there are no moments"), "{error}");
    // the two fluorine atoms with moments that no operation of the crystal exchanges together with the iron atoms
    let (up, dn) = densities("uduu");
    assert!(find(&structure, &lists, &up, &dn).is_err());
    // one iron atom carries a larger moment than the other: a ferrimagnet
    let (mut up, dn) = densities("udnn");
    up[0][0] += 0.1;
    assert!(find(&structure, &lists, &up, &dn).is_err());
}

#[test]
fn the_spherical_density_is_read_from_a_density_file() {
    let mut two = structure("cuoaf");
    two.sites.truncate(2);
    two.sites[0].mesh_points = 5;
    two.sites[1].mesh_points = 2;
    let row = |values: &[f64]| values.iter().map(|v| format!("{v:19.12E}")).collect::<String>();
    let text = format!(
        "\n\n\n   ATOMNUMBER=  1\n   NUMBER OF LM  2\n\n\n   CLM(R) FOR L  0   M= 0\n\n   {}\n   {}\n\n\n   CLM(R) FOR L  2   M= 0\n\n   {}\n   {}\n\n\n\n\n\n\n   ATOMNUMBER=  2\n   NUMBER OF LM  1\n\n\n   CLM(R) FOR L  0   M= 0\n\n   {}\n",
        row(&[1.0, 2.0, 3.0, 4.0]),
        row(&[5.0]),
        row(&[9.0, 9.0, 9.0, 9.0]),
        row(&[9.0]),
        row(&[7.0, 8.0]),
    );
    assert_eq!(
        spherical(&text, &two).expect("densities"),
        [vec![1.0, 2.0, 3.0, 4.0, 5.0], vec![7.0, 8.0]]
    );
    two.sites[1].mesh_points = 3;
    assert!(spherical(&text, &two).is_err());
}
