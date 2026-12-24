//! Direct and reciprocal lattice matrices as set up by `latgen_struct` of `dstart`.
//!
//! Matrices are indexed `[i][j]` like the Fortran `(i+1, j+1)`.

use wienx_core::{Error, Result};

/// 3×3 matrix.
pub type M3 = [[f64; 3]; 3];

/// Lattice data of a structure.
#[derive(Debug, Clone, PartialEq)]
pub struct Cell {
    /// Lattice type as in the struct file, trimmed.
    pub lattice: String,
    /// Lattice constants, bohr.
    pub lengths: [f64; 3],
    /// 2π divided by the lattice constants.
    pub pia: [f64; 3],
    /// Reciprocal vectors of the conventional cell (`BR1_REC`).
    pub br1_rec: M3,
    /// Reciprocal vectors of the primitive cell (`BR2_REC`).
    pub br2_rec: M3,
    /// Direct vectors of the conventional cell (`BR1_DIR`).
    pub br1_dir: M3,
    /// Direct vectors of the primitive cell (`BR2_DIR`).
    pub br2_dir: M3,
    /// Volume of the primitive cell, bohr³.
    pub volume: f64,
    /// True if plane-wave indices refer to the orthogonal conventional cell.
    pub ortho: bool,
}

/// Matrix of cofactors, as `invert_struct`.
fn cofactors(m: &M3) -> M3 {
    let mut c = [[0.0; 3]; 3];
    c[0][0] = m[1][1] * m[2][2] - m[2][1] * m[1][2];
    c[1][0] = m[2][1] * m[0][2] - m[0][1] * m[2][2];
    c[2][0] = m[0][1] * m[1][2] - m[1][1] * m[0][2];
    c[0][1] = m[1][2] * m[2][0] - m[2][2] * m[1][0];
    c[1][1] = m[2][2] * m[0][0] - m[0][2] * m[2][0];
    c[2][1] = m[0][2] * m[1][0] - m[1][2] * m[0][0];
    c[0][2] = m[1][0] * m[2][1] - m[2][0] * m[1][1];
    c[1][2] = m[2][0] * m[0][1] - m[0][0] * m[2][1];
    c[2][2] = m[0][0] * m[1][1] - m[1][0] * m[0][1];
    c
}

fn direct(rec: &M3) -> M3 {
    let mut d = cofactors(rec);
    let mut det = 0.0;
    for i in 0..3 {
        det += d[i][0] * rec[i][0];
    }
    for row in &mut d {
        for x in row.iter_mut() {
            *x = *x * 2.0 * std::f64::consts::PI / det;
        }
    }
    d
}

/// `matmul(m, v)`.
pub fn apply(m: &M3, v: [f64; 3]) -> [f64; 3] {
    let mut out = [0.0; 3];
    for j in 0..3 {
        for i in 0..3 {
            out[i] += m[i][j] * v[j];
        }
    }
    out
}

impl Cell {
    /// Lattice of a struct file: type, lattice constants in bohr and angles in degrees.
    ///
    /// # Errors
    /// For an unknown lattice type.
    pub fn new(lattice: &str, lengths: [f64; 3], angles: [f64; 3]) -> Result<Self> {
        use std::f64::consts::PI;
        const TEST: f64 = 1e-12;
        let lattice = lattice.trim().to_string();
        // An angle of zero in the file stands for 90 degrees.
        let alpha = angles
            .map(|a| if a.abs() < 1e-5 { 90.0 } else { a })
            .map(|a| a * PI / 180.0);
        let [aa, bb, cc] = lengths;
        let pia = [2.0 * PI / aa, 2.0 * PI / bb, 2.0 * PI / cc];
        let (cosab, cosac, cosbc) = (alpha[2].cos(), alpha[1].cos(), alpha[0].cos());
        let (sinab, sinbc) = (alpha[2].sin(), alpha[0].sin());
        let sqrt3 = 3f64.sqrt();
        let mut br1 = [[0.0; 3]; 3];
        let br2;
        let diagonal = |m: &mut M3| {
            m[0][0] = pia[0];
            m[1][1] = pia[1];
            m[2][2] = pia[2];
        };
        let first = lattice.chars().next().unwrap_or(' ');
        let (rvfac, ortho) = match first {
            'H' => {
                br1[0][0] = 2.0 / sqrt3 * pia[0];
                br1[0][1] = 1.0 / sqrt3 * pia[0];
                br1[1][1] = pia[1];
                br1[2][2] = pia[2];
                br2 = br1;
                (2.0 / sqrt3, false)
            }
            'S' | 'P' => {
                let wurzel = (sinbc * sinbc - cosac * cosac - cosab * cosab + 2.0 * cosbc * cosac * cosab).sqrt();
                br1[0][0] = sinbc / wurzel * pia[0];
                br1[0][1] = (-cosab + cosbc * cosac) / (sinbc * wurzel) * pia[1];
                br1[0][2] = (cosbc * cosab - cosac) / (sinbc * wurzel) * pia[2];
                br1[1][1] = pia[1] / sinbc;
                br1[1][2] = -pia[2] * cosbc / sinbc;
                br1[2][2] = pia[2];
                br2 = br1;
                (1.0 / wurzel, alpha.iter().all(|a| (a - PI / 2.0).abs() <= TEST))
            }
            'F' => {
                diagonal(&mut br1);
                br2 = [
                    [-pia[0], pia[0], pia[0]],
                    [pia[1], -pia[1], pia[1]],
                    [pia[2], pia[2], -pia[2]],
                ];
                (4.0, true)
            }
            'B' => {
                diagonal(&mut br1);
                br2 = [[0.0, pia[0], pia[0]], [pia[1], 0.0, pia[1]], [pia[2], pia[2], 0.0]];
                (2.0, true)
            }
            'C' => match lattice.get(1..).unwrap_or("") {
                "XY" => {
                    diagonal(&mut br1);
                    br2 = [[pia[0], pia[0], 0.0], [-pia[1], pia[1], 0.0], [0.0, 0.0, pia[2]]];
                    (2.0, true)
                }
                "XZ" if (alpha[2] - PI / 2.0).abs() < 0.0001 => {
                    diagonal(&mut br1);
                    br2 = [[pia[0], 0.0, pia[0]], [0.0, pia[1], 0.0], [-pia[2], 0.0, pia[2]]];
                    (2.0, true)
                }
                "XZ" => {
                    br1[0][0] = pia[0] / sinab;
                    br1[0][1] = -pia[1] * cosab / sinab;
                    br1[1][1] = pia[1];
                    br1[2][2] = pia[2];
                    br2 = [
                        [pia[0] / sinab, -pia[1] * cosab / sinab, pia[0] / sinab],
                        [0.0, pia[1], 0.0],
                        [-pia[2], 0.0, pia[2]],
                    ];
                    (2.0 / sinab, false)
                }
                "YZ" => {
                    diagonal(&mut br1);
                    br2 = [[pia[0], 0.0, 0.0], [0.0, pia[1], pia[1]], [0.0, -pia[2], pia[2]]];
                    (2.0, true)
                }
                other => return Err(Error::Invalid(format!("lattice type C{other} is not known"))),
            },
            'R' => {
                br1 = [
                    [1.0 / sqrt3 * pia[0], 1.0 / sqrt3 * pia[0], -2.0 / sqrt3 * pia[0]],
                    [-pia[1], pia[1], 0.0],
                    [pia[2], pia[2], pia[2]],
                ];
                br2 = br1;
                (6.0 / sqrt3, false)
            }
            _ => return Err(Error::Invalid(format!("lattice type \"{lattice}\" is not known"))),
        };
        Ok(Self {
            volume: aa * bb * cc / rvfac,
            br1_dir: direct(&br1),
            br2_dir: direct(&br2),
            br1_rec: br1,
            br2_rec: br2,
            pia,
            lengths,
            lattice,
            ortho,
        })
    }

    /// Largest plane-wave indices to consider for vectors up to `gmax` (`init` and `deter`).
    pub fn index_limits(&self, gmax: f64) -> [i32; 3] {
        let api = (-1f64).acos();
        let [aa, bb, cc] = self.lengths;
        let rhombohedral = self.lattice.starts_with('R');
        let mut k = if self.ortho || rhombohedral {
            self.deter(gmax)
        } else {
            [
                (gmax * aa / 2.0 / api + 1.0) as i32,
                (gmax * bb / 2.0 / api + 1.0) as i32,
                (gmax * cc / 2.0 / api + 1.0) as i32,
            ]
        };
        if rhombohedral {
            k[0] = k[0].max((gmax * aa / 2.0 / api + 1.0) as i32);
            k[1] = k[1].max((gmax * bb / 2.0 / api + 1.0) as i32);
            k[2] = k[2].max((gmax * cc / 6.0 / api + 1.0) as i32);
        }
        k
    }

    /// `deter.f`: limits from the primitive reciprocal vectors. Intermediate values are integers,
    /// as the implicit typing of the original makes them.
    fn deter(&self, gmax: f64) -> [i32; 3] {
        let r = &self.br2_rec;
        let g = cofactors(r);
        let mut det = 0.0;
        for i in 0..3 {
            det += g[i][0] * r[i][0];
        }
        let mut k0 = [0i32; 3];
        for (j, k) in k0.iter_mut().enumerate() {
            *k = (g[0][j] / det * gmax).abs() as i32;
            for i in 1..3 {
                let test = (g[i][j] / det * gmax).abs();
                if test > f64::from(*k) {
                    *k = test as i32;
                }
            }
        }
        let p = &self.pia;
        let pair = |a: usize, b: usize| (gmax / (p[a] * p[a] + p[b] * p[b]).sqrt()) as i32;
        let k = match self.lattice.as_str() {
            l if l.starts_with('B') => {
                let (xy, xz, yz) = (pair(0, 1), pair(0, 2), pair(1, 2));
                [k0[0].max(xy).max(xz), k0[1].max(xy).max(yz), k0[2].max(xz).max(yz)]
            }
            l if l.starts_with('F') => {
                let all = (gmax / (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt()) as i32;
                [k0[0].max(all), k0[1].max(all), k0[2].max(all)]
            }
            "CXY" => [k0[0].max(pair(0, 1)) + 1, k0[1].max(pair(0, 1)) + 1, k0[2].max(1)],
            "CXZ" => [k0[0].max(pair(0, 2)) + 1, k0[1].max(1), k0[2].max(pair(0, 2)) + 1],
            "CYZ" => [k0[0].max(1), k0[1].max(pair(1, 2)) + 1, k0[2].max(pair(1, 2)) + 1],
            _ => [k0[0].max(1), k0[1].max(1), k0[2].max(1)],
        };
        k.map(|x| x + 1)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn direct_and_reciprocal_vectors_are_dual() {
        for (lattice, angles) in [
            ("F", [90.0; 3]),
            ("B", [90.0; 3]),
            ("H", [90.0, 90.0, 120.0]),
            ("R", [90.0, 90.0, 120.0]),
            ("P", [80.0, 95.0, 105.0]),
            ("CXY", [90.0; 3]),
            ("CXZ", [90.0, 90.0, 100.0]),
            ("CYZ", [90.0; 3]),
        ] {
            let c = Cell::new(lattice, [7.0, 8.0, 9.5], angles).unwrap();
            for (rec, dir) in [(&c.br1_rec, &c.br1_dir), (&c.br2_rec, &c.br2_dir)] {
                for a in 0..3 {
                    for b in 0..3 {
                        let dot: f64 = (0..3).map(|i| rec[i][a] * dir[i][b]).sum();
                        let expected = if a == b { 2.0 * std::f64::consts::PI } else { 0.0 };
                        assert!((dot - expected).abs() < 1e-12, "{lattice} {a} {b} {dot}");
                    }
                }
            }
            // The volume is that of the primitive direct vectors.
            let d = &c.br2_dir;
            let det = d[0][0] * (d[1][1] * d[2][2] - d[1][2] * d[2][1])
                - d[0][1] * (d[1][0] * d[2][2] - d[1][2] * d[2][0])
                + d[0][2] * (d[1][0] * d[2][1] - d[1][1] * d[2][0]);
            assert!((det.abs() / c.volume - 1.0).abs() < 1e-12, "{lattice}");
        }
        assert!(Cell::new("Q", [1.0; 3], [90.0; 3]).is_err());
    }
}
