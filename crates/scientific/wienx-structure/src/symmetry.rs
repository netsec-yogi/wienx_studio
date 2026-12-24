//! Symmetry operations of a structure, found from the structure itself.
//!
//! An operation is a pair (W, t) acting on fractional coordinates, x' = W x + t, with an integer
//! matrix W. The search has two steps:
//!
//! 1. All integer matrices with entries −2…2 that leave the metric tensor unchanged (WᵀGW = G)
//!    are the candidates for the rotation part. For a reduced cell every lattice symmetry has
//!    entries −1, 0, 1; the wider range covers moderately skewed cells.
//! 2. For each candidate, translations that could map the first atom of the rarest element onto
//!    another atom of that element are tried; the operation is accepted if every atom lands on an
//!    atom of the same element within the tolerance.
//!
//! No space-group tables are used, so the result is a list of operations, not a space-group name.

use crate::{edit::wrap, elements, Structure};
use serde::Serialize;

/// One symmetry operation.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Operation {
    /// Rotation part W, acting on fractional coordinates as a column vector.
    pub rotation: [[i32; 3]; 3],
    /// Translation part in [0, 1).
    pub translation: [f64; 3],
    /// The operation in the notation of the International Tables, for example `-x+1/2,y,z`.
    pub xyz: String,
}

/// Result of [`analyse`].
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Analysis {
    /// Largest distance in Å by which an image may miss an atom.
    pub tolerance: f64,
    /// Number of operations.
    pub operation_count: usize,
    /// Number of distinct rotation parts.
    pub point_group_order: usize,
    /// Number of operations with identity rotation; 1 for a primitive cell.
    pub translation_count: usize,
    /// True if the inversion is among the rotation parts.
    pub centrosymmetric: bool,
    /// The operations, identity first.
    pub operations: Vec<Operation>,
    /// Sets of sites that the operations map onto each other.
    pub orbits: Vec<Vec<usize>>,
    /// Remarks on the reliability of the result.
    pub notes: Vec<String>,
}

/// Above this number of sites the search is not attempted.
pub const SITE_LIMIT: usize = 600;

/// Why a structure could not be analysed.
#[derive(Debug, thiserror::Error, PartialEq)]
pub enum Refusal {
    /// The structure failed validation.
    #[error("the structure has errors; correct them first")]
    Invalid,
    /// Too many atoms for the direct search.
    #[error("the structure has {0} sites; the symmetry search is limited to {SITE_LIMIT}")]
    TooLarge(usize),
    /// The tolerance is not a positive number.
    #[error("the tolerance must be a positive number of ångström")]
    Tolerance,
}

type W = [[i32; 3]; 3];

fn apply(w: &W, x: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| f64::from(w[i][0]) * x[0] + f64::from(w[i][1]) * x[1] + f64::from(w[i][2]) * x[2])
}

/// Integer matrices that preserve the metric within `slack` (Å²).
fn lattice_rotations(g: &[[f64; 3]; 3], slack: f64) -> Vec<W> {
    let form = |u: [i32; 3], v: [i32; 3]| -> f64 {
        (0..3)
            .map(|i| (0..3).map(|j| f64::from(u[i]) * g[i][j] * f64::from(v[j])).sum::<f64>())
            .sum()
    };
    let range = -2..=2;
    let mut columns: [Vec<[i32; 3]>; 3] = Default::default();
    for a in range.clone() {
        for b in range.clone() {
            for c in range.clone() {
                let v = [a, b, c];
                for (j, list) in columns.iter_mut().enumerate() {
                    if (form(v, v) - g[j][j]).abs() <= slack {
                        list.push(v);
                    }
                }
            }
        }
    }
    let mut found = Vec::new();
    for &c0 in &columns[0] {
        for &c1 in &columns[1] {
            if (form(c0, c1) - g[0][1]).abs() > slack {
                continue;
            }
            for &c2 in &columns[2] {
                if (form(c0, c2) - g[0][2]).abs() <= slack && (form(c1, c2) - g[1][2]).abs() <= slack {
                    found.push(std::array::from_fn(|i| [c0[i], c1[i], c2[i]]));
                }
            }
        }
    }
    found
}

fn term(value: f64) -> String {
    for d in [1, 2, 3, 4, 6, 8, 12] {
        let n = value * f64::from(d);
        if (n - n.round()).abs() < 1e-6 {
            let n = n.round() as i64;
            return if d == 1 { format!("{n}") } else { format!("{n}/{d}") };
        }
    }
    format!("{value:.6}")
}

/// The operation in International Tables notation.
pub fn xyz(rotation: &W, translation: &[f64; 3]) -> String {
    let mut rows = Vec::new();
    for (row, &t) in rotation.iter().zip(translation) {
        let mut text = String::new();
        for (&k, axis) in row.iter().zip(["x", "y", "z"]) {
            if k != 0 {
                text += if k < 0 {
                    "-"
                } else if text.is_empty() {
                    ""
                } else {
                    "+"
                };
                if k.abs() != 1 {
                    text += &k.abs().to_string();
                }
                text += axis;
            }
        }
        if t.abs() > 1e-9 {
            text += "+";
            text += &term(t);
        }
        rows.push(if text.is_empty() { "0".into() } else { text });
    }
    rows.join(",")
}

/// Find the symmetry operations of a structure.
///
/// # Errors
/// See [`Refusal`].
pub fn analyse(s: &Structure, tolerance: f64) -> Result<Analysis, Refusal> {
    if !(tolerance.is_finite() && tolerance > 0.0) {
        return Err(Refusal::Tolerance);
    }
    if !crate::validate(s).valid {
        return Err(Refusal::Invalid);
    }
    let n = s.sites.len();
    if n > SITE_LIMIT {
        return Err(Refusal::TooLarge(n));
    }
    let lattice = &s.lattice;
    let longest = lattice.lengths().into_iter().fold(0.0, f64::max);
    let rotations = lattice_rotations(&lattice.metric(), 2.0 * longest * tolerance + tolerance * tolerance);
    let mut notes = Vec::new();
    if rotations.iter().flatten().flatten().any(|k| k.abs() == 2) {
        notes.push("The cell is skewed: some lattice symmetries have matrix entries of 2. Symmetries with larger entries would be missed; a reduced cell avoids this.".to_string());
    }

    let kind: Vec<u32> = s
        .sites
        .iter()
        .map(|x| elements::by_symbol(x.element.trim()).map_or(0, |e| e.atomic_number))
        .collect();
    let image_of = |w: &W, t: [f64; 3], i: usize| -> Option<usize> {
        let x = apply(w, s.sites[i].fractional);
        (0..n).find(|&j| {
            let y = s.sites[j].fractional;
            kind[j] == kind[i]
                && lattice.shortest_image([x[0] + t[0] - y[0], x[1] + t[1] - y[1], x[2] + t[2] - y[2]]) <= tolerance
        })
    };
    let mut operations: Vec<(W, [f64; 3])> = Vec::new();
    let mut parent: Vec<usize> = (0..n).collect();
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    if n == 0 {
        operations = rotations.iter().map(|w| (*w, [0.0; 3])).collect();
        notes.push("The cell is empty, so these are the symmetries of the lattice alone.".to_string());
    } else {
        // The rarest element gives the fewest candidate translations.
        let rarest = (0..n)
            .min_by_key(|&i| kind.iter().filter(|&&k| k == kind[i]).count())
            .unwrap_or(0);
        let x0 = s.sites[rarest].fractional;
        for w in &rotations {
            let wx = apply(w, x0);
            for target in (0..n).filter(|&j| kind[j] == kind[rarest]) {
                let y = s.sites[target].fractional;
                let t: [f64; 3] = std::array::from_fn(|d| wrap(y[d] - wx[d]));
                if operations.iter().any(|(v, u)| {
                    v == w && lattice.shortest_image([u[0] - t[0], u[1] - t[1], u[2] - t[2]]) <= tolerance
                }) {
                    continue;
                }
                let images: Option<Vec<usize>> = (0..n).map(|i| image_of(w, t, i)).collect();
                if let Some(images) = images {
                    for (i, j) in images.into_iter().enumerate() {
                        let (a, b) = (root(&mut parent, i), root(&mut parent, j));
                        parent[a.max(b)] = a.min(b);
                    }
                    operations.push((*w, t));
                }
            }
        }
    }
    const IDENTITY: W = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    operations.sort_by(|a, b| {
        let key = |o: &(W, [f64; 3])| (o.0 != IDENTITY, o.1.iter().any(|t| *t != 0.0));
        key(a).cmp(&key(b))
    });
    let mut distinct: Vec<W> = operations.iter().map(|o| o.0).collect();
    distinct.sort_unstable();
    distinct.dedup();
    let mut orbits: Vec<Vec<usize>> = Vec::new();
    for i in 0..n {
        let r = root(&mut parent, i);
        match orbits.iter_mut().find(|o| o[0] == r) {
            Some(o) => o.push(i),
            None => orbits.push(vec![i]),
        }
    }
    let translation_count = operations.iter().filter(|o| o.0 == IDENTITY).count();
    if translation_count > 1 {
        notes.push(format!(
            "The cell is not primitive: it contains {translation_count} lattice points."
        ));
    }
    Ok(Analysis {
        tolerance,
        operation_count: operations.len(),
        point_group_order: distinct.len(),
        translation_count,
        centrosymmetric: distinct.contains(&IDENTITY.map(|r| r.map(|k| -k))),
        operations: operations
            .iter()
            .map(|(w, t)| Operation {
                rotation: *w,
                translation: *t,
                xyz: xyz(w, t),
            })
            .collect(),
        orbits,
        notes,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CellParameters, Lattice, Site};

    fn build(cell: [f64; 6], atoms: &[(&str, [f64; 3])]) -> Structure {
        let c = CellParameters {
            a: cell[0],
            b: cell[1],
            c: cell[2],
            alpha: cell[3],
            beta: cell[4],
            gamma: cell[5],
        };
        Structure {
            name: "t".into(),
            lattice: Lattice {
                vectors: c.vectors().unwrap(),
            },
            sites: atoms
                .iter()
                .map(|(e, f)| Site {
                    label: (*e).into(),
                    element: (*e).into(),
                    fractional: *f,
                })
                .collect(),
        }
    }

    const FCC: [[f64; 3]; 4] = [[0.0, 0.0, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]];

    fn counts(a: &Analysis) -> (usize, usize, usize, bool) {
        (
            a.operation_count,
            a.point_group_order,
            a.translation_count,
            a.centrosymmetric,
        )
    }

    #[test]
    fn diamond_has_the_full_cubic_group() {
        // Fd-3m: 48 point operations times 4 lattice points of the conventional cell.
        let mut atoms = Vec::new();
        for t in FCC {
            atoms.push(("Si", t));
            atoms.push(("Si", t.map(|x| x + 0.25)));
        }
        let a = analyse(&build([5.43, 5.43, 5.43, 90.0, 90.0, 90.0], &atoms), 1e-4).unwrap();
        assert_eq!(counts(&a), (192, 48, 4, true));
        assert_eq!(a.orbits, vec![(0..8).collect::<Vec<_>>()]);
        assert_eq!(a.operations[0].xyz, "x,y,z");
    }

    #[test]
    fn zinc_blende_loses_the_inversion() {
        // F-43m: point group of order 24.
        let mut atoms = Vec::new();
        for t in FCC {
            atoms.push(("Ga", t));
            atoms.push(("As", t.map(|x| x + 0.25)));
        }
        let a = analyse(&build([5.65, 5.65, 5.65, 90.0, 90.0, 90.0], &atoms), 1e-4).unwrap();
        assert_eq!(counts(&a), (96, 24, 4, false));
        assert_eq!(a.orbits.len(), 2);
    }

    #[test]
    fn hexagonal_close_packing_has_24_operations() {
        // P6_3/mmc.
        let a = analyse(
            &build(
                [3.21, 3.21, 5.21, 90.0, 90.0, 120.0],
                &[
                    ("Mg", [1.0 / 3.0, 2.0 / 3.0, 0.25]),
                    ("Mg", [2.0 / 3.0, 1.0 / 3.0, 0.75]),
                ],
            ),
            1e-4,
        )
        .unwrap();
        assert_eq!(counts(&a), (24, 24, 1, true));
        assert!(
            a.operations.iter().any(|o| o.xyz.contains("1/2")),
            "screw axis or glide expected"
        );
    }

    #[test]
    fn primitive_rhombohedral_cell_of_fcc_is_recognised() {
        // The 60 degree rhombohedron is the primitive cell of fcc: all 48 operations, one lattice point.
        let a = analyse(&build([2.5, 2.5, 2.5, 60.0, 60.0, 60.0], &[("Cu", [0.0; 3])]), 1e-4).unwrap();
        assert_eq!(counts(&a), (48, 48, 1, true));
    }

    #[test]
    fn a_displaced_atom_breaks_the_symmetry() {
        let a = analyse(
            &build(
                [4.0, 4.0, 4.0, 90.0, 90.0, 90.0],
                &[("Ba", [0.0; 3]), ("Ti", [0.5, 0.5, 0.53])],
            ),
            1e-4,
        )
        .unwrap();
        assert_eq!(counts(&a), (8, 8, 1, false)); // 4mm
        let loose = analyse(
            &build(
                [4.0, 4.0, 4.0, 90.0, 90.0, 90.0],
                &[("Ba", [0.0; 3]), ("Ti", [0.5, 0.5, 0.53])],
            ),
            0.3,
        )
        .unwrap();
        assert_eq!(counts(&loose), (48, 48, 1, true));
    }

    #[test]
    fn triclinic_cell_has_only_what_is_there() {
        let cell = [4.1, 5.2, 6.3, 71.0, 83.0, 102.5];
        let a = analyse(&build(cell, &[("O", [0.1, 0.2, 0.3]), ("O", [0.9, 0.8, 0.7])]), 1e-4).unwrap();
        assert_eq!(counts(&a), (2, 2, 1, true));
        assert_eq!(a.operations[1].xyz, "-x,-y,-z");
        let b = analyse(&build(cell, &[("O", [0.1, 0.2, 0.3]), ("N", [0.9, 0.8, 0.7])]), 1e-4).unwrap();
        assert_eq!(counts(&b), (1, 1, 1, false));
    }

    #[test]
    fn operations_form_a_group_and_map_the_structure() {
        let a = analyse(
            &build(
                [3.21, 3.21, 5.21, 90.0, 90.0, 120.0],
                &[
                    ("Mg", [1.0 / 3.0, 2.0 / 3.0, 0.25]),
                    ("Mg", [2.0 / 3.0, 1.0 / 3.0, 0.75]),
                ],
            ),
            1e-4,
        )
        .unwrap();
        let close = |p: [f64; 3], q: [f64; 3]| {
            (0..3).all(|d| {
                let x = p[d] - q[d];
                (x - x.round()).abs() < 1e-6
            })
        };
        for p in &a.operations {
            for q in &a.operations {
                let w: W = std::array::from_fn(|i| {
                    std::array::from_fn(|j| (0..3).map(|k| p.rotation[i][k] * q.rotation[k][j]).sum())
                });
                let pt = apply(&p.rotation, q.translation);
                let t = [
                    pt[0] + p.translation[0],
                    pt[1] + p.translation[1],
                    pt[2] + p.translation[2],
                ];
                assert!(
                    a.operations.iter().any(|o| o.rotation == w && close(o.translation, t)),
                    "product missing"
                );
            }
        }
    }

    #[test]
    fn refusals() {
        let s = build([4.0, 4.0, 4.0, 90.0, 90.0, 90.0], &[("Ba", [0.0; 3]), ("Ba", [0.0; 3])]);
        assert_eq!(analyse(&s, 1e-4), Err(Refusal::Invalid));
        assert_eq!(analyse(&s, 0.0), Err(Refusal::Tolerance));
    }
}
