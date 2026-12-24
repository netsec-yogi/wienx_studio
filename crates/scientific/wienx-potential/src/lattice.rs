//! Reciprocal lattice vectors as `latgen.f` of `lapw0` sets them up.
//!
//! `dstart` derives the same matrices by inverting the direct lattice, which differs in the last
//! digit, so `lapw0` needs its own.

use wienx_core::{Error, Result};

/// 3×3 matrix, indexed `[i][j]` like the Fortran `(i+1, j+1)`.
pub type M3 = [[f64; 3]; 3];

/// Lattice data of `lapw0`.
#[derive(Debug, Clone, PartialEq)]
pub struct Lattice {
    /// Reciprocal vectors of the conventional cell (`BR1`), bohr⁻¹.
    pub br1: M3,
    /// Reciprocal vectors of the primitive cell (`BR2`), bohr⁻¹.
    pub br2: M3,
    /// Volume of the primitive cell, bohr³.
    pub volume: f64,
    /// True for primitive lattices with three right angles.
    pub ortho: bool,
    /// Direct lattice vectors as columns (`AVEC`), bohr: those of the cell that the indices of the
    /// plane waves refer to. The FFT mesh divides these three vectors.
    pub avec: M3,
    /// Lattice constants, bohr.
    pub lengths: [f64; 3],
    /// True for the hexagonal lattice type `H`.
    pub hexagonal: bool,
}

/// `GBASS`: the vectors reciprocal to the columns of `rbas`, as columns, with `a·b = 2π`.
fn gbass(rbas: &M3) -> M3 {
    let pi = 4.0 * 1.0f64.atan();
    let r = rbas;
    let mut g = [
        [
            r[1][1] * r[2][2] - r[2][1] * r[1][2],
            r[1][2] * r[2][0] - r[2][2] * r[1][0],
            r[1][0] * r[2][1] - r[2][0] * r[1][1],
        ],
        [
            r[2][1] * r[0][2] - r[0][1] * r[2][2],
            r[2][2] * r[0][0] - r[0][2] * r[2][0],
            r[2][0] * r[0][1] - r[0][0] * r[2][1],
        ],
        [
            r[0][1] * r[1][2] - r[1][1] * r[0][2],
            r[0][2] * r[1][0] - r[1][2] * r[0][0],
            r[0][0] * r[1][1] - r[1][0] * r[0][1],
        ],
    ];
    let mut det = 0.0;
    for i in 0..3 {
        det += g[i][0] * r[i][0];
    }
    for row in &mut g {
        for x in row {
            *x = *x * 2.0 * pi / det;
        }
    }
    g
}

impl Lattice {
    /// Lattice of a struct file: type, lattice constants in bohr and angles in degrees.
    ///
    /// # Errors
    /// If the lattice type is not one of H, S, P, F, B, C or R.
    pub fn new(lattice: &str, lengths: [f64; 3], angles: [f64; 3]) -> Result<Self> {
        let pi = std::f64::consts::PI;
        let sqrt3 = 3.0f64.sqrt();
        let alpha = angles.map(|a| a * pi / 180.0);
        let pia = lengths.map(|a| 2.0 * pi / a);
        let diagonal = [[pia[0], 0.0, 0.0], [0.0, pia[1], 0.0], [0.0, 0.0, pia[2]]];
        let kind = lattice.as_bytes().first().copied().unwrap_or(b' ');
        let centring = lattice.get(1..3).unwrap_or("");
        let (br1, br2, rvfac, ortho);
        match kind {
            b'H' => {
                br1 = [
                    [2.0 / sqrt3 * pia[0], 1.0 / sqrt3 * pia[1], 0.0],
                    [0.0, pia[1], 0.0],
                    [0.0, 0.0, pia[2]],
                ];
                br2 = br1;
                rvfac = 2.0 / sqrt3;
                ortho = false;
            }
            b'R' => {
                br1 = [
                    [1.0 / sqrt3 * pia[0], 1.0 / sqrt3 * pia[0], -2.0 / sqrt3 * pia[0]],
                    [-pia[1], pia[1], 0.0],
                    [pia[2], pia[2], pia[2]],
                ];
                br2 = br1;
                rvfac = 6.0 / sqrt3;
                ortho = false;
            }
            b'F' => {
                br1 = diagonal;
                br2 = [
                    [-pia[0], pia[0], pia[0]],
                    [pia[1], -pia[1], pia[1]],
                    [pia[2], pia[2], -pia[2]],
                ];
                rvfac = 4.0;
                ortho = false;
            }
            b'B' => {
                br1 = diagonal;
                br2 = [[0.0, pia[0], pia[0]], [pia[1], 0.0, pia[1]], [pia[2], pia[2], 0.0]];
                rvfac = 2.0;
                ortho = false;
            }
            b'C' if centring == "XZ" => {
                if (alpha[2] - pi / 2.0).abs() < 0.0001 {
                    br1 = diagonal;
                    br2 = [[pia[0], 0.0, pia[0]], [0.0, pia[1], 0.0], [-pia[2], 0.0, pia[2]]];
                    rvfac = 2.0;
                } else {
                    let (sinab, cosab) = (alpha[2].sin(), alpha[2].cos());
                    br1 = [
                        [pia[0] / sinab, -pia[1] * cosab / sinab, 0.0],
                        [0.0, pia[1], 0.0],
                        [0.0, 0.0, pia[2]],
                    ];
                    br2 = [
                        [pia[0] / sinab, -pia[1] * cosab / sinab, pia[0] / sinab],
                        [0.0, pia[1], 0.0],
                        [-pia[2], 0.0, pia[2]],
                    ];
                    rvfac = 2.0 / sinab;
                }
                ortho = false;
            }
            b'C' if centring == "YZ" => {
                br1 = diagonal;
                br2 = [[pia[0], 0.0, 0.0], [0.0, pia[1], pia[1]], [0.0, -pia[2], pia[2]]];
                rvfac = 2.0;
                ortho = false;
            }
            b'C' => {
                br1 = diagonal;
                br2 = [[pia[0], pia[0], 0.0], [-pia[1], pia[1], 0.0], [0.0, 0.0, pia[2]]];
                rvfac = 2.0;
                ortho = false;
            }
            b'S' | b'P' => {
                let sinbc = alpha[0].sin();
                let cosab = alpha[2].cos();
                let cosac = alpha[1].cos();
                let cosbc = alpha[0].cos();
                let wurzel = (sinbc * sinbc - cosac * cosac - cosab * cosab + 2.0 * cosbc * cosac * cosab).sqrt();
                br2 = [
                    [
                        sinbc / wurzel * pia[0],
                        (-cosab + cosbc * cosac) / (sinbc * wurzel) * pia[1],
                        (cosbc * cosab - cosac) / (sinbc * wurzel) * pia[2],
                    ],
                    [0.0, pia[1] / sinbc, -pia[2] * cosbc / sinbc],
                    [0.0, 0.0, pia[2]],
                ];
                br1 = br2;
                rvfac = 1.0 / wurzel;
                ortho = alpha.iter().all(|a| (a - pi / 2.0).abs() <= 0.0001);
            }
            _ => return Err(Error::Invalid(format!("lattice type '{lattice}' is not known"))),
        }
        Ok(Self {
            br1,
            br2,
            volume: lengths[0] * lengths[1] * lengths[2] / rvfac,
            ortho,
            avec: gbass(if ortho { &br2 } else { &br1 }),
            lengths,
            hexagonal: kind == b'H',
        })
    }

    /// Cartesian components of the vector with integer indices `k` in the conventional basis.
    pub fn cartesian(&self, k: [i32; 3]) -> [f64; 3] {
        let b = &self.br1;
        let [x, y, z] = k.map(f64::from);
        [
            b[0][0] * x + b[0][1] * y + b[0][2] * z,
            b[1][0] * x + b[1][1] * y + b[1][2] * z,
            b[2][0] * x + b[2][1] * y + b[2][2] * z,
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn volumes_of_the_lattice_types() {
        let l = [7.0, 8.0, 9.5];
        let v = 7.0 * 8.0 * 9.5;
        for (name, factor) in [
            ("P", 1.0),
            ("F", 0.25),
            ("B", 0.5),
            ("CXY", 0.5),
            ("CYZ", 0.5),
            ("CXZ", 0.5),
        ] {
            let c = Lattice::new(name, l, [90.0; 3]).unwrap();
            assert!((c.volume - v * factor).abs() < 1e-9, "{name}");
            assert_eq!(c.ortho, name == "P");
        }
        let h = Lattice::new("H", [6.0, 6.0, 10.0], [90.0, 90.0, 120.0]).unwrap();
        assert!((h.volume - 360.0 * 0.75f64.sqrt()).abs() < 1e-9);
        let r = Lattice::new("R", [6.0, 6.0, 10.0], [90.0, 90.0, 120.0]).unwrap();
        assert!((r.volume - 120.0 * 0.75f64.sqrt()).abs() < 1e-9);
        assert!(Lattice::new("X", l, [90.0; 3]).is_err());
    }

    #[test]
    fn triclinic_volume_and_reciprocal_lengths() {
        let c = Lattice::new("P", [5.0, 6.0, 7.0], [80.0, 95.0, 105.0]).unwrap();
        let (ca, cb, cg) = (
            80f64.to_radians().cos(),
            95f64.to_radians().cos(),
            105f64.to_radians().cos(),
        );
        let v = 210.0 * (1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg).sqrt();
        assert!((c.volume - v).abs() < 1e-9);
        assert!(!c.ortho);
        // |c*| = 2π a b sin(γ) / V
        let k = c.cartesian([0, 0, 1]);
        let len = (k[0] * k[0] + k[1] * k[1] + k[2] * k[2]).sqrt();
        assert!((len - 2.0 * std::f64::consts::PI * 30.0 * 105f64.to_radians().sin() / v).abs() < 1e-12);
    }
}
