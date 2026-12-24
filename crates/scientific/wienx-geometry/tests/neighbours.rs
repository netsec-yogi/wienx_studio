//! Neighbour search on the silicon reference, where all distances are known exactly.

use wienx_crystal::Structure;
use wienx_geometry::neighbours::{analyse, angle, Options};
use wienx_geometry::Lattice;

fn silicon() -> Structure {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../../validation/reference/si/si.struct"
    );
    std::fs::read_to_string(path).unwrap().parse().unwrap()
}

#[test]
fn diamond_shells_and_angles() {
    let s = silicon();
    let a = analyse(&s, &Options::default()).unwrap();
    let cell = s.lengths[0];
    for atom in &a.atoms {
        for (shell, (squared, count)) in atom.shells.iter().zip([(3.0, 4), (8.0, 12), (11.0, 12), (16.0, 6)]) {
            assert!((shell.distance - f64::sqrt(squared) / 4.0 * cell).abs() < 1e-10);
            assert_eq!(shell.members, [(count, 14.0)]);
        }
        let x = s.sites[0].positions[atom.member];
        let tetrahedral = angle(&Lattice::new(&s).unwrap(), x, &atom.neighbours[0], &atom.neighbours[1]);
        assert!((tetrahedral - f64::acos(-1.0 / 3.0).to_degrees()).abs() < 1e-9);
    }
    assert!(a.regrouped.is_none() && a.overlaps().is_empty());
}

#[test]
fn wrongly_split_atoms_are_joined() {
    let mut s = silicon();
    let mut second = s.sites[0].clone();
    second.positions = vec![s.sites[0].positions.pop().unwrap()];
    s.sites.push(second);
    let new = analyse(&s, &Options::default()).unwrap().regrouped.unwrap();
    assert_eq!((new.sites.len(), new.sites[0].positions.len()), (1, 2));
}

#[test]
fn bad_input_is_reported() {
    let mut s = silicon();
    s.sites[0].rmt = 3.0;
    assert_eq!(analyse(&s, &Options::default()).unwrap().overlaps().len(), 1);
    s.sites[0].positions[1] = s.sites[0].positions[0];
    let far = Options {
        max_distance: Some(1.0),
        ..Default::default()
    };
    assert!(analyse(&s, &far).unwrap_err().to_string().contains("no neighbour"));
    let mut twin = s.sites[0].clone();
    twin.name = "Ge".into();
    s.sites.push(twin);
    assert!(analyse(&s, &Options::default())
        .unwrap_err()
        .to_string()
        .contains("identical"));
}
