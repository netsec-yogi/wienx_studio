//! Lattice of `mixer` (`latgen.f`, `forcint.f`, `invmat.f`) and stars with their phases (`stern.f`).

use std::f64::consts::PI;
use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_math::Complex64;

/// A 3×3 matrix, `m[i][j]` being the element `(i+1, j+1)` of the Fortran array.
pub type M3 = [[f64; 3]; 3];

/// The lattice as `mixer` sets it up.
#[derive(Debug, Clone, PartialEq)]
pub struct Cell {
    /// Reciprocal basis of the conventional cell (`BR1`).
    pub br1: M3,
    /// Volume of the primitive cell, bohr³ (`VI`).
    pub volume: f64,
    /// True for lattices with right angles.
    pub ortho: bool,
    /// Angles in radians.
    pub alpha: [f64; 3],
    /// Lattice parameters, bohr.
    pub lengths: [f64; 3],
    /// Lattice type as in `case.struct`.
    pub lattice: String,
}

impl Cell {
    /// `LATGEN` of `mixer`. Its test for right angles is 1e-4, wider than in the other programs.
    ///
    /// # Errors
    /// For an unknown lattice type.
    pub fn new(structure: &Structure) -> Result<Self> {
        let alat = structure.lengths;
        let mut alpha = structure.angles;
        for a in &mut alpha {
            if a.abs() < 1e-5 {
                *a = 90.0;
            }
            *a = *a * PI / 180.0;
        }
        let pia = [2.0 * PI / alat[0], 2.0 * PI / alat[1], 2.0 * PI / alat[2]];
        let diagonal = [[pia[0], 0.0, 0.0], [0.0, pia[1], 0.0], [0.0, 0.0, pia[2]]];
        let sqrt3 = 3.0_f64.sqrt();
        let lattice = structure.lattice.trim().to_string();
        let kind = lattice.chars().next().unwrap_or(' ');
        let (br1, rvfac, ortho) = match kind {
            'H' => (
                [
                    [2.0 / sqrt3 * pia[0], 1.0 / sqrt3 * pia[1], 0.0],
                    [0.0, pia[1], 0.0],
                    [0.0, 0.0, pia[2]],
                ],
                2.0 / sqrt3,
                false,
            ),
            'R' => (
                [
                    [1.0 / sqrt3 * pia[0], 1.0 / sqrt3 * pia[0], -2.0 / sqrt3 * pia[0]],
                    [-pia[1], pia[1], 0.0],
                    [pia[2], pia[2], pia[2]],
                ],
                6.0 / sqrt3,
                false,
            ),
            'F' => (diagonal, 4.0, true),
            'B' => (diagonal, 2.0, true),
            'C' if lattice.get(1..3) == Some("XZ") && (alpha[2] - PI / 2.0).abs() >= 0.0001 => {
                let (sinab, cosab) = (alpha[2].sin(), alpha[2].cos());
                (
                    [
                        [pia[0] / sinab, -pia[1] * cosab / sinab, 0.0],
                        [0.0, pia[1], 0.0],
                        [0.0, 0.0, pia[2]],
                    ],
                    2.0 / sinab,
                    false,
                )
            }
            'C' => (diagonal, 2.0, true),
            'S' | 'P' => {
                let sinbc = alpha[0].sin();
                let (cosab, cosac, cosbc) = (alpha[2].cos(), alpha[1].cos(), alpha[0].cos());
                let wurzel = (sinbc.powi(2) - cosac.powi(2) - cosab.powi(2) + 2.0 * cosbc * cosac * cosab).sqrt();
                let ortho = alpha.iter().all(|a| (a - PI / 2.0).abs() <= 0.0001);
                (
                    [
                        [
                            sinbc / wurzel * pia[0],
                            (-cosab + cosbc * cosac) / (sinbc * wurzel) * pia[1],
                            (cosbc * cosab - cosac) / (sinbc * wurzel) * pia[2],
                        ],
                        [0.0, pia[1] / sinbc, -pia[2] * cosbc / sinbc],
                        [0.0, 0.0, pia[2]],
                    ],
                    1.0 / wurzel,
                    ortho,
                )
            }
            _ => {
                return Err(Error::Invalid(format!(
                    "case.struct: lattice type '{lattice}' is not known"
                )))
            }
        };
        Ok(Self {
            br1,
            volume: alat[0] * alat[1] * alat[2] / rvfac,
            ortho,
            alpha,
            lengths: alat,
            lattice,
        })
    }

    /// `FORCINT`: the matrix that takes a force from Cartesian coordinates to the axes of the lattice.
    pub fn force_matrix(&self) -> M3 {
        let identity = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        if self.ortho {
            return identity;
        }
        let kind = self.lattice.chars().next().unwrap_or(' ');
        let sqrt3 = 3.0_f64.sqrt();
        match kind {
            'R' => [
                [1.0 / sqrt3, 1.0 / sqrt3, -2.0 / sqrt3],
                [-1.0, 1.0, 0.0],
                [1.0, 1.0, 1.0],
            ],
            'H' => [[2.0 / sqrt3, 1.0 / sqrt3, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            'C' if (PI / 2.0 - self.alpha[2]).abs() > 1e-6 => {
                let (sin, cos) = (self.alpha[2].sin(), self.alpha[2].cos());
                [[1.0 / sin, -cos / sin, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
            }
            _ => {
                // The second reciprocal basis equals the first one for the lattices that arrive here.
                let mut m = [[0.0; 3]; 3];
                for (row, source) in m.iter_mut().zip(&self.br1) {
                    for j in 0..3 {
                        row[j] = source[j] * self.lengths[j] * 0.5 / PI;
                    }
                }
                m
            }
        }
    }
}

/// `INVMAT`: the inverse of a 3×3 matrix by cofactors.
///
/// # Errors
/// If the determinant is below 1e-5 in magnitude.
pub fn invert(a: &M3) -> Result<M3> {
    let det = a[0][0] * a[1][1] * a[2][2] + a[0][1] * a[1][2] * a[2][0] + a[0][2] * a[1][0] * a[2][1]
        - a[2][0] * a[1][1] * a[0][2]
        - a[0][0] * a[2][1] * a[1][2]
        - a[1][0] * a[0][1] * a[2][2];
    if det.abs() < 1e-5 {
        return Err(Error::Invalid(
            "case.struct: a local rotation matrix cannot be inverted".into(),
        ));
    }
    Ok([
        [
            (a[1][1] * a[2][2] - a[1][2] * a[2][1]) / det,
            (-a[0][1] * a[2][2] + a[0][2] * a[2][1]) / det,
            (a[0][1] * a[1][2] - a[0][2] * a[1][1]) / det,
        ],
        [
            (-a[1][0] * a[2][2] + a[1][2] * a[2][0]) / det,
            (a[0][0] * a[2][2] - a[0][2] * a[2][0]) / det,
            (-a[0][0] * a[1][2] + a[0][2] * a[1][0]) / det,
        ],
        [
            (a[1][0] * a[2][1] - a[1][1] * a[2][0]) / det,
            (-a[0][0] * a[2][1] + a[0][1] * a[2][0]) / det,
            (a[0][0] * a[1][1] - a[0][1] * a[1][0]) / det,
        ],
    ])
}

/// For every atom of the cell the rotation of the first symmetry operation that takes the first atom of its set
/// to it (`ROTDEF` of `mixer`), as the lines of the struct file give it.
///
/// # Errors
/// If no operation does so for an atom.
pub fn equivalent_rotations(structure: &Structure) -> Result<Vec<[[i32; 3]; 3]>> {
    const TOLER: f64 = 1.0e-7;
    let lattice = structure.lattice.trim();
    let face = lattice.starts_with('F');
    // the components that a centring translation shifts by one half
    let mut shifts: Vec<&[usize]> = Vec::new();
    if lattice.starts_with('B') {
        shifts.push(&[0, 1, 2]);
    }
    if face || lattice.starts_with("CXY") {
        shifts.push(&[0, 1]);
    }
    if face || lattice.starts_with("CXZ") {
        shifts.push(&[0, 2]);
    }
    if face || lattice.starts_with("CYZ") {
        shifts.push(&[1, 2]);
    }
    let small = |v: &[f64; 3]| v.iter().fold(0.0f64, |m, y| m.max(y.abs())) < 1.5 * TOLER;
    let mut all = Vec::new();
    for (jatom, site) in structure.sites.iter().enumerate() {
        let Some(first) = site.positions.first() else { continue };
        for (m, position) in site.positions.iter().enumerate() {
            let found = structure.operations.iter().find(|op| {
                let mut x = [0.0; 3];
                for a in 0..3 {
                    let image: f64 = (0..3).map(|b| f64::from(op.rotation[a][b]) * first[b]).sum();
                    x[a] = ((image + op.translation[a] - position[a]).abs() + TOLER) % 1.0 - TOLER;
                }
                small(&x)
                    || shifts.iter().any(|components| {
                        let mut y = x;
                        for &c in *components {
                            y[c] = (y[c] + 0.5 + TOLER) % 1.0 - TOLER;
                        }
                        small(&y)
                    })
            });
            let Some(op) = found else {
                return Err(Error::Invalid(format!(
                    "no symmetry operation maps the first atom of set {} onto its atom {}",
                    jatom + 1,
                    m + 1
                )));
            };
            all.push(op.rotation);
        }
    }
    Ok(all)
}

/// True if one of the operations is the inversion without translation (the test of `mixer`).
pub fn inversion(structure: &Structure) -> bool {
    structure
        .operations
        .iter()
        .any(|o| o.rotation == [[-1, 0, 0], [0, -1, 0], [0, 0, -1]] && o.translation.iter().all(|t| t.abs() < 1e-5))
}

/// `STERNC`: the members of the star of `g` and the phase of each, in the order the operations give them.
pub fn star(structure: &Structure, g: [i32; 3]) -> (Vec<[i32; 3]>, Vec<Complex64>) {
    let tpi = 8.0 * 1.0_f64.atan();
    let (mut members, mut phases): (Vec<[i32; 3]>, Vec<Complex64>) = (Vec::new(), Vec::new());
    for op in &structure.operations {
        let mut tk = 0.0;
        let mut image = [0; 3];
        for j in 0..3 {
            tk += op.translation[j] * f64::from(g[j]);
            // IZ(J,L) is the element of line L and column J of the file.
            image[j] = (0..3).map(|l| op.rotation[l][j] * g[l]).sum();
        }
        if members.contains(&image) {
            continue;
        }
        let tk = tk * tpi;
        members.push(image);
        phases.push(Complex64::new(tk.cos(), tk.sin()));
    }
    (members, phases)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inverse_times_matrix_is_one() {
        let a = [[0.0, 1.0, 0.0], [-0.5, 0.0, 2.0], [1.0, 0.0, 1.0]];
        let b = invert(&a).expect("inverse");
        for i in 0..3 {
            for j in 0..3 {
                let v: f64 = (0..3).map(|k| a[i][k] * b[k][j]).sum();
                assert!((v - f64::from(u8::from(i == j))).abs() < 1e-14);
            }
        }
        assert!(invert(&[[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 1.0]]).is_err());
    }
}
