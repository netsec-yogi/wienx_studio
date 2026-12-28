//! Lattice and rotations as `lapw2` sets them up (`LATGEN`, `ROTDEF`).
//!
//! The formulas are those of the other programs, but the rounding is not: `lapw2` has its own order of operations
//! for the Bravais matrices, and of the symmetry operations that map the first atom of a set onto another it
//! keeps the last one, where `lapw1` keeps the first.

use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_potential::System;

/// 3×3 matrix, indexed `[i][j]` like the Fortran `(i+1, j+1)`.
pub type M3 = [[f64; 3]; 3];

/// Lattice data of `lapw2`.
#[derive(Debug, Clone, PartialEq)]
pub struct Geometry {
    /// Turns a vector given in the units of the plane-wave lists into Cartesian coordinates (`BR1`), bohr⁻¹.
    pub br1: M3,
    /// Reciprocal vectors of the primitive cell (`BR2`), bohr⁻¹.
    pub br2: M3,
    /// Volume of the primitive cell, bohr³.
    pub volume: f64,
    /// 2π divided by the lattice constants.
    pub pia: [f64; 3],
    /// True if the lists of plane waves use the indices of an orthogonal conventional cell (`ORTHO`).
    pub ortho: bool,
    /// For every atom of the cell the rotation that makes it from the first atom of its set (`ROTIJ`).
    pub rotij: Vec<M3>,
    /// The translation that belongs to it (`TAUIJ`).
    pub tauij: Vec<[f64; 3]>,
    /// For every inequivalent atom the symmetry operations that leave the first atom of its set in place:
    /// their numbers from zero, and whether they are without a translation (`ITR` with the values 1 and -1).
    pub fixing: Vec<Vec<(usize, bool)>>,
}

/// `ROTATE`: `out(i) = Σ v(j) m(i,j)`.
pub fn rotate(v: [f64; 3], m: &M3) -> [f64; 3] {
    let mut out = [0.0; 3];
    for (o, row) in out.iter_mut().zip(m) {
        let mut dot = 0.0;
        for j in 0..3 {
            dot += v[j] * row[j];
        }
        *o = dot;
    }
    out
}

impl Geometry {
    /// From a struct file and the atoms taken from it.
    ///
    /// # Errors
    /// If the lattice type is unknown or an atom is not the image of the first atom of its set under any
    /// symmetry operation.
    pub fn new(structure: &Structure, system: &System) -> Result<Self> {
        let pi = std::f64::consts::PI;
        let lattice = structure.lattice.as_str();
        let kind = lattice.chars().next().unwrap_or(' ');
        let centring = lattice.get(1..3).unwrap_or("");
        let [aa, bb, cc] = structure.lengths;
        let mut alpha = structure.angles;
        for a in &mut alpha {
            if a.abs() < 1.0e-12 {
                *a = 90.0;
            }
            *a = *a * pi / 180.0;
        }
        let pia = [2.0 * pi / aa, 2.0 * pi / bb, 2.0 * pi / cc];
        let diagonal = [[pia[0], 0.0, 0.0], [0.0, pia[1], 0.0], [0.0, 0.0, pia[2]]];
        let sqrt3 = 3.0f64.sqrt();
        let (br1, br2, rvfac): (M3, M3, f64) = match kind {
            'H' => {
                let b = [
                    [2.0 / sqrt3 * pia[0], 1.0 / sqrt3 * pia[0], 0.0],
                    [0.0, pia[1], 0.0],
                    [0.0, 0.0, pia[2]],
                ];
                (b, b, 2.0 / sqrt3)
            }
            'R' => {
                let b = [
                    [1.0 / sqrt3 * pia[0], 1.0 / sqrt3 * pia[0], -2.0 / sqrt3 * pia[0]],
                    [-pia[1], pia[1], 0.0],
                    [pia[2], pia[2], pia[2]],
                ];
                (b, b, 6.0 / sqrt3)
            }
            'S' | 'P' => {
                let sinbc = alpha[0].sin();
                let cosab = alpha[2].cos();
                let cosac = alpha[1].cos();
                let cosbc = alpha[0].cos();
                let wurzel = (sinbc.powi(2) - cosac.powi(2) - cosab.powi(2) + 2.0 * cosbc * cosac * cosab).sqrt();
                let b = [
                    [
                        sinbc / wurzel * pia[0],
                        (-cosab + cosbc * cosac) / (sinbc * wurzel) * pia[1],
                        (cosbc * cosab - cosac) / (sinbc * wurzel) * pia[2],
                    ],
                    [0.0, pia[1] / sinbc, -pia[2] * cosbc / sinbc],
                    [0.0, 0.0, pia[2]],
                ];
                (b, b, 1.0 / wurzel)
            }
            'F' => (
                diagonal,
                [
                    [-pia[0], pia[0], pia[0]],
                    [pia[1], -pia[1], pia[1]],
                    [pia[2], pia[2], -pia[2]],
                ],
                4.0,
            ),
            'B' => (
                diagonal,
                [[0.0, pia[0], pia[0]], [pia[1], 0.0, pia[1]], [pia[2], pia[2], 0.0]],
                2.0,
            ),
            'C' if centring == "XZ" => {
                if (alpha[2] - pi / 2.0).abs() < 0.0001 {
                    (
                        diagonal,
                        [[pia[0], 0.0, pia[0]], [0.0, pia[1], 0.0], [-pia[2], 0.0, pia[2]]],
                        2.0,
                    )
                } else {
                    let (sinab, cosab) = (alpha[2].sin(), alpha[2].cos());
                    (
                        [
                            [pia[0] / sinab, -pia[1] * cosab / sinab, 0.0],
                            [0.0, pia[1], 0.0],
                            [0.0, 0.0, pia[2]],
                        ],
                        [
                            [pia[0] / sinab, -pia[1] * cosab / sinab, pia[0] / sinab],
                            [0.0, pia[1], 0.0],
                            [-pia[2], 0.0, pia[2]],
                        ],
                        2.0 / sinab,
                    )
                }
            }
            'C' if centring == "YZ" => (
                diagonal,
                [[pia[0], 0.0, 0.0], [0.0, pia[1], pia[1]], [0.0, -pia[2], pia[2]]],
                2.0,
            ),
            'C' => (
                diagonal,
                [[pia[0], pia[0], 0.0], [-pia[1], pia[1], 0.0], [0.0, 0.0, pia[2]]],
                2.0,
            ),
            _ => {
                return Err(Error::Invalid(format!(
                    "lattice type '{lattice}' is not known to lapw2"
                )))
            }
        };
        let volume = aa * bb * cc / rvfac;
        let right = |a: f64| (a - pi / 2.0).abs() <= 0.0001;
        let ortho = match kind {
            'H' | 'R' => false,
            'S' | 'P' => alpha.iter().all(|a| right(*a)),
            'C' if centring == "XZ" => (alpha[2] - pi / 2.0).abs() < 0.0001,
            _ => true,
        };

        // ROTDEF: every operation is tried and the last one that fits is kept.
        let (toler, toler2) = (1.0e-7, 1.5 * 1.0e-7);
        let shifts: &[&[usize]] = match (kind, centring) {
            ('B', _) => &[&[0, 1, 2]],
            ('F', _) => &[&[0, 1], &[0, 2], &[1, 2]],
            ('C', "XY") => &[&[0, 1]],
            ('C', "XZ") => &[&[0, 2]],
            ('C', "YZ") => &[&[1, 2]],
            _ => &[],
        };
        let small = |v: &[f64; 3]| v.iter().fold(0.0f64, |m, y| m.max(y.abs())) < toler2;
        let (mut rotij, mut tauij) = (Vec::new(), Vec::new());
        let mut fixing = vec![Vec::new(); system.atoms.len()];
        for (jatom, atom) in system.atoms.iter().enumerate() {
            let first = system.positions[atom.first];
            for index in atom.first..atom.first + atom.multiplicity {
                let mut found = None;
                for (number, op) in structure.operations.iter().enumerate() {
                    let before = found.map(std::ptr::from_ref);
                    let mut x = [0.0; 3];
                    for (a, xa) in x.iter_mut().enumerate() {
                        let mut sum = 0.0;
                        for b in 0..3 {
                            sum += f64::from(op.rotation[a][b]) * first[b];
                        }
                        *xa = sum + op.translation[a];
                    }
                    let mut x1 = [0.0; 3];
                    for a in 0..3 {
                        x1[a] = ((x[a] - system.positions[index][a]).abs() + toler) % 1.0 - toler;
                    }
                    if small(&x1) {
                        found = Some(op);
                    }
                    for components in shifts {
                        let mut y = x1;
                        for &c in *components {
                            y[c] = (y[c] + 0.5 + toler) % 1.0 - toler;
                        }
                        if small(&y) {
                            found = Some(op);
                        }
                    }
                    if index == atom.first && found.map(std::ptr::from_ref) != before {
                        let plain = op.translation.iter().all(|t| t.abs() < 1.0e-5);
                        fixing[jatom].push((number, plain));
                    }
                }
                let Some(op) = found else {
                    return Err(Error::Invalid(format!(
                        "no symmetry operation maps the first atom of set {} onto atom {} of the cell",
                        jatom + 1,
                        index + 1
                    )));
                };
                let mut r = [[0.0; 3]; 3];
                for a in 0..3 {
                    for b in 0..3 {
                        r[a][b] = f64::from(op.rotation[b][a]);
                    }
                }
                rotij.push(r);
                tauij.push(op.translation);
            }
        }
        Ok(Self {
            br1,
            br2,
            volume,
            pia,
            ortho,
            rotij,
            tauij,
            fixing,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rotate_multiplies_from_the_right_side_of_the_rows() {
        let m = [[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
        assert_eq!(rotate([1.0, 2.0, 3.0], &m), [2.0, -1.0, 3.0]);
    }
}
