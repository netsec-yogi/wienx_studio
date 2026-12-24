//! Checks that do not depend on the original program, and the reference cases.

use wien2k_crystal::Structure;
use wien2k_geometry::lattice::{apply, mul, transpose, Matrix3};
use wien2k_geometry::Lattice;
use wien2k_math::harmonics::{lm_index, spherical_harmonics};
use wien2k_symmetry::point_group::SiteSymmetry;
use wien2k_symmetry::site_operations::{candidates, SiteOperation};

fn cell(lattice: &str, gamma: f64) -> Lattice {
    let text = format!(
        "t\n{lattice:<4}LATTICE,NONEQUIV.ATOMS:  1\nMODE OF CALC=RELA\n{:10.6}{:10.6}{:10.6}{:10.6}{:10.6}{gamma:10.6}\n\
         ATOM  -1: X=0.00000000 Y=0.00000000 Z=0.00000000\n          MULT= 1          ISPLIT= 8\n\
         Si         NPT=  781  R0=0.00010000 RMT=    2.0000   Z: 14.0\nLOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000\n\
         {:20} 0.0000000 1.0000000 0.0000000\n{:20} 0.0000000 0.0000000 1.0000000\n   0\n",
        10.0, 10.0, 10.0, 90.0, 90.0, "", ""
    );
    Lattice::new(&text.parse::<Structure>().unwrap()).unwrap()
}

fn equal(a: &Matrix3, b: &Matrix3) -> bool {
    a.iter()
        .flatten()
        .zip(b.iter().flatten())
        .all(|(x, y)| (x - y).abs() < 1e-9)
}

/// All subgroups of a list of operations, as sorted index lists.
fn subgroups(all: &[SiteOperation]) -> Vec<Vec<usize>> {
    let table: Vec<Vec<usize>> = (all.iter())
        .map(|a| {
            let index = |b: &SiteOperation| {
                let m = mul(&a.rotation, &b.rotation);
                all.iter().position(|o| equal(&o.rotation, &m)).unwrap()
            };
            all.iter().map(index).collect()
        })
        .collect();
    let close = |generators: &[usize]| {
        let mut group = vec![0];
        let mut k = 0;
        while k < group.len() {
            for g in generators {
                let p = table[group[k]][*g];
                if !group.contains(&p) {
                    group.push(p);
                }
            }
            k += 1;
        }
        group.sort_unstable();
        group
    };
    let mut found = vec![vec![0]];
    let mut k = 0;
    while k < found.len() {
        for x in 0..all.len() {
            if !found[k].contains(&x) {
                let mut generators = found[k].clone();
                generators.push(x);
                let g = close(&generators);
                if !found.contains(&g) {
                    found.push(g);
                }
            }
        }
        k += 1;
    }
    found
}

/// Number of independent invariant functions of angular momentum `l`, from the group characters.
fn invariants(operations: &[SiteOperation], l: usize) -> usize {
    let sum: f64 = operations
        .iter()
        .map(|o| {
            let [a, b, c] = o.rotation;
            let det = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0]);
            let angle = ((det * (a[0] + b[1] + c[2]) - 1.0) / 2.0).clamp(-1.0, 1.0).acos();
            let turns: f64 = (1..=l).map(|m| 2.0 * (m as f64 * angle).cos()).sum();
            det.powi(l as i32) * (1.0 + turns)
        })
        .sum();
    (sum / operations.len() as f64).round() as usize
}

#[test]
fn harmonics_are_exactly_the_invariant_ones() {
    let points = [[0.3, -0.8, 0.5], [-0.62, 0.21, 0.74], [0.11, 0.47, -0.9]];
    for (lattice, gamma, expected) in [("P", 90.0, 98), ("H", 120.0, 54)] {
        let lattice = cell(lattice, gamma);
        let all = candidates(&lattice);
        let groups = subgroups(&all);
        assert_eq!(groups.len(), expected);
        for g in groups {
            let operations: Vec<SiteOperation> = g.iter().map(|&i| all[i].clone()).collect();
            let s = SiteSymmetry::classify(operations.clone(), &lattice).unwrap();
            let name = format!("{} from operations {g:?}", s.group.symbol());
            let axes = s.local_rotation;
            let unit = mul(&transpose(&axes), &axes);
            assert!(
                equal(&unit, &[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
                "{name}: axes"
            );
            for l in 0..=6 {
                let here: Vec<_> = s
                    .harmonics
                    .iter()
                    .filter(|h| h.0.unsigned_abs() as usize == l)
                    .collect();
                // In cubic groups two harmonics each combine into one invariant for l = 4 and 6.
                let count = if s.group.is_cubic() && l > 3 {
                    here.len() / 2
                } else {
                    here.len()
                };
                assert_eq!(
                    count,
                    invariants(&operations, l),
                    "{name}: number of harmonics for l = {l}"
                );
            }
            if s.group.is_cubic() {
                continue;
            }
            for &(l, m) in &s.harmonics {
                let value = |v: [f64; 3]| {
                    let y = spherical_harmonics(v, 6)[lm_index(l.unsigned_abs() as usize, m)];
                    if l < 0 {
                        y.im
                    } else {
                        y.re
                    }
                };
                for o in &operations {
                    let local = mul(&mul(&transpose(&axes), &o.rotation), &axes);
                    for p in points {
                        let change = value(apply(&local, p)) - value(p);
                        assert!(change.abs() < 1e-12, "{name}: ({l},{m}) changes under {}", o.name);
                    }
                }
            }
        }
    }
}

#[test]
fn reference_cases_reproduce_the_converged_struct_files() {
    for case in ["si", "gaas"] {
        let path = format!(
            "{}/../../validation/reference/{case}/{case}.struct",
            env!("CARGO_MANIFEST_DIR")
        );
        let reference: Structure = std::fs::read_to_string(path).unwrap().parse().unwrap();
        let bare = Structure {
            operations: Vec::new(),
            ..reference.clone()
        };
        let a = wien2k_symmetry::analyse(&bare).unwrap();
        assert!(a.inconsistent_sites().is_empty());
        assert_eq!(a.space_group.operations.len(), reference.operations.len());
        // Both crystals are face centred, so translations may differ by half a cell in two directions.
        // The order differs, because these operations come from sgroup.
        for x in &a.structure.operations {
            let y = reference
                .operations
                .iter()
                .find(|y| y.rotation == x.rotation)
                .expect("missing rotation");
            let twice: [f64; 3] = std::array::from_fn(|i| 2.0 * (x.translation[i] - y.translation[i]));
            assert!(twice.iter().all(|t| (t - t.round()).abs() < 1e-6));
            assert_eq!(twice.iter().map(|t| t.round() as i32).sum::<i32>() % 2, 0);
        }
        for (x, y) in a.structure.sites.iter().zip(&reference.sites) {
            assert_eq!((x.index, x.isplit), (y.index, y.isplit));
        }
    }
}
