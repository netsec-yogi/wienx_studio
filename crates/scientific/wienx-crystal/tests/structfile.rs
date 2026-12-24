//! Struct-file tests. The bundled WIEN2k examples are used when the source tree is present.

use wienx_core::Error;
use wienx_crystal::Structure;

const GAAS: &str = "\
GaAs
F   LATTICE,NONEQUIV.ATOMS:  2 216_F-43m
MODE OF CALC=RELA unit=bohr
 10.684000 10.684000 10.684000 90.000000 90.000000
ATOM   1: X=0.00000000 Y=0.00000000 Z=0.00000000
          MULT= 1          ISPLIT= 2
Ga         NPT=  781  R0=0.00005000 RMT=    2.2000   Z: 31.0
LOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000
                     0.0000000 1.0000000 0.0000000
                     0.0000000 0.0000000 1.0000000
ATOM  -2: X=0.25000000 Y=0.25000000 Z=0.33333333
          MULT= 1          ISPLIT= 2
As         NPT=  781  R0=0.00005000 RMT=    2.2000   Z: 33.0
LOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000
                     0.0000000 1.0000000 0.0000000
                     0.0000000 0.0000000 1.0000000
   1      NUMBER OF SYMMETRY OPERATIONS
 1 0 0 0.00000000
 0 1 0 0.00000000
 0 0-1 0.50000000
       1
";

#[test]
fn reads_fields_and_round_trips() {
    let s: Structure = GAAS.parse().unwrap();
    s.validate().unwrap();
    assert_eq!(
        (s.lattice.as_str(), s.space_group.as_str(), s.atom_count()),
        ("F", "216_F-43m", 2)
    );
    assert_eq!(s.angles, [90.0; 3]);
    assert_eq!(
        (s.sites[1].index, s.sites[1].name.as_str(), s.sites[1].z, s.sites[1].r0),
        (-2, "As", 33.0, 5e-5)
    );
    assert_eq!(s.operations[0].rotation[2], [0, 0, -1]);
    assert_eq!(s.operations[0].translation, [0.0, 0.0, 0.5]);
    assert!(!s.has_inversion());
    let text = s.to_struct_file().unwrap();
    assert!(!text.contains("Precise"));
    assert_eq!(text.parse::<Structure>().unwrap(), s);
}

#[test]
fn full_precision_positions_survive_and_stale_ones_are_ignored() {
    let mut s: Structure = GAAS.parse().unwrap();
    s.sites[1].positions[0] = [0.25, 1.0 / 3.0, 2.0 / 3.0];
    let text = s.to_struct_file().unwrap();
    assert_eq!(text.parse::<Structure>().unwrap(), s);
    let edited = text.replace("ATOM  -2: X=0.25000000", "ATOM  -2: X=0.26000000");
    assert_eq!(
        edited.parse::<Structure>().unwrap().sites[1].positions[0],
        [0.26, 0.33333333, 0.66666667]
    );
}

#[test]
fn errors_name_the_line() {
    let line_of = |text: &str| match text.parse::<Structure>() {
        Err(Error::Parse { line, .. }) => line,
        other => panic!("expected a parse error, got {other:?}"),
    };
    assert_eq!(line_of(&GAAS.replace("X=0.25000000", "X=0.2x000000")), 11);
    assert_eq!(line_of(&GAAS.replace("ATOMS:  2", "ATOMS:  0")), 2);
    assert_eq!(line_of(GAAS.split_once("As  ").unwrap().0), 13);
    let mut s: Structure = GAAS.parse().unwrap();
    s.sites[0].rmt = 0.0;
    assert!(s.validate().is_err());
}

#[test]
fn bundled_examples_round_trip() {
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../../../wien2k-src/example_struct_files"
    );
    let Ok(entries) = std::fs::read_dir(dir) else {
        eprintln!("SKIPPED: {dir} not found");
        return;
    };
    let mut count = 0;
    for path in entries
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|x| x == "struct"))
    {
        let s: Structure = std::fs::read_to_string(&path)
            .unwrap()
            .parse()
            .unwrap_or_else(|e| panic!("{path:?}: {e}"));
        s.validate().unwrap_or_else(|e| panic!("{path:?}: {e}"));
        let again: Structure = s.to_struct_file().unwrap().parse().unwrap();
        assert_eq!(again, s, "{path:?}");
        count += 1;
    }
    assert_eq!(count, 24);
}
