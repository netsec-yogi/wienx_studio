//! The direction of the magnetization and what it does to the spin-orbit operator at every atom (`angle.f`,
//! `symop.f`, `euler.f`, `couple.f` and `rotdef.f` of `lapwso`).
//!
//! The wave functions inside a sphere are written in the local frame of the atom, the spins along the
//! magnetization. The matrix elements of `l·s` between the spherical harmonics and the two spin states are
//! therefore turned by the rotation that leads from one frame to the other.

use crate::valence::lattice::M3;
use num_complex::Complex64;
use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_potential::System;

fn determinant(a: &M3) -> f64 {
    a[0][0] * a[1][1] * a[2][2] + a[0][1] * a[1][2] * a[2][0] + a[0][2] * a[1][0] * a[2][1]
        - a[2][0] * a[1][1] * a[0][2]
        - a[0][0] * a[2][1] * a[1][2]
        - a[1][0] * a[0][1] * a[2][2]
}

/// `INVERSSYMDEF`.
fn inverse(a: &M3) -> M3 {
    let det = determinant(a);
    [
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
    ]
}

fn product(a: &M3, b: &M3) -> M3 {
    let mut c = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                c[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    c
}

/// The angles of a direction given in units of the lattice vectors (`ANGLE`): the angle to the z axis and the
/// angle of its projection to the x axis, in radians. The third value is true where the original remarks that
/// the triclinic case was never tested.
pub fn angles(structure: &Structure, ortho: bool, xms: [f64; 3]) -> (f64, f64, bool) {
    let pi = (-1.0f64).acos();
    let [aa, bb, cc] = structure.lengths;
    let mut alpha = structure.angles;
    for a in &mut alpha {
        if a.abs() < 1.0e-5 {
            *a = 90.0;
        }
        *a = *a * pi / 180.0;
    }
    let kind = structure.lattice.chars().next().unwrap_or(' ');
    let mut untested = false;
    let (xa, xb, xc) = if ortho {
        (aa * xms[0], bb * xms[1], cc * xms[2])
    } else if kind == 'H' {
        (
            xms[0] * aa * 3.0f64.sqrt() / 2.0,
            aa * (xms[1] - xms[0] / 2.0),
            cc * xms[2],
        )
    } else if kind == 'R' {
        (
            (xms[0] + xms[1] - 2.0 * xms[2]) * aa / (2.0 * 3.0f64.sqrt()),
            (-xms[0] + xms[1]) * aa / 2.0,
            (xms[0] + xms[1] + xms[2]) * cc / 3.0,
        )
    } else if (alpha[2] - pi / 2.0).abs() > 1.0e-4 {
        (
            xms[0] * aa * alpha[2].sin(),
            xms[0] * aa * alpha[2].cos() + bb * xms[1],
            cc * xms[2],
        )
    } else if (alpha[1] - pi / 2.0).abs() > 1.0e-4 {
        (
            xms[0] * aa * alpha[1].sin(),
            xms[1] * bb,
            xms[0] * aa * alpha[1].cos() + cc * xms[2],
        )
    } else {
        untested = true;
        let cosg1 = (alpha[2].cos() - alpha[0].cos() * alpha[1].cos()) / alpha[0].sin() / alpha[1].sin();
        let gamma0 = cosg1.acos();
        (
            xms[0] * gamma0.sin() * alpha[1].sin() * aa,
            xms[0] * gamma0.cos() * alpha[1].sin() * aa + xms[1] * alpha[0].sin() * bb,
            xms[0] * alpha[1].cos() * aa + xms[1] * alpha[0].cos() * bb + xms[2] * cc,
        )
    };
    let xx = (xa * xa + xb * xb + xc * xc).sqrt();
    let theta = (xc / xx).acos();
    let xx = (xa * xa + xb * xb).sqrt();
    let phi = if xx < 1.0e-5 {
        0.0
    } else {
        let phi = (xa / xx).acos();
        if xb.abs() > 1.0e-5 {
            phi * xb / xb.abs()
        } else {
            phi
        }
    };
    (theta, phi, untested)
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    let mut d = 0.0;
    for i in 0..3 {
        d += a[i] * b[i];
    }
    d
}

/// The angle between two vectors (`ang`): from the sine where the cosine is close to ±1.
fn between(a: [f64; 3], b: [f64; 3]) -> f64 {
    let pi = (-1.0f64).acos();
    let (aa, bb) = (dot(a, a).sqrt(), dot(b, b).sqrt());
    let e = dot(a, b) / (aa * bb);
    if e.abs() > 0.8 {
        let c = cross(a, b);
        let angle = (dot(c, c).sqrt() / (aa * bb)).asin();
        if e < 0.0 {
            pi - angle
        } else {
            angle
        }
    } else {
        e.acos()
    }
}

/// The Euler angles of a rotation matrix (`Euler`).
pub fn euler(rotation: &M3) -> (f64, f64, f64) {
    let pi = (-1.0f64).acos();
    let (y, z) = ([0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let yyy = [rotation[0][1], rotation[1][1], rotation[2][1]];
    let zz = [rotation[0][2], rotation[1][2], rotation[2][2]];
    let mut yy = cross(z, zz);
    let norm = dot(yy, yy).sqrt();
    if norm < 1.0e-10 {
        let a = between(y, yyy);
        if dot(z, zz) > 0.0 {
            (if yyy[0] > 0.0 { 2.0 * pi - a } else { a }, 0.0, 0.0)
        } else {
            (0.0, pi, if yyy[0] < 0.0 { 2.0 * pi - a } else { a })
        }
    } else {
        for v in &mut yy {
            *v /= norm;
        }
        let mut a = between(y, yy);
        let b = between(z, zz);
        let mut c = between(yy, yyy);
        if yy[0] > 0.0 {
            a = 2.0 * pi - a;
        }
        if dot(cross(yy, yyy), zz) < 0.0 {
            c = 2.0 * pi - c;
        }
        (a, b, c)
    }
}

/// The matrix elements of `l·s` between `|l m, spin>` for one atom of the cell, the spin along the
/// magnetization and the orbital part in the frame of the atom (`couplo`).
#[derive(Debug, Clone, PartialEq)]
pub struct Coupling {
    lmax: usize,
    values: Vec<Complex64>,
}

impl Coupling {
    fn index(&self, l: usize, mf: i32, mi: i32, sf: usize, si: usize) -> usize {
        let width = 2 * self.lmax + 1;
        let m = |m: i32| (m + self.lmax as i32) as usize;
        ((((l - 1) * width + m(mf)) * width + m(mi)) * 2 + sf) * 2 + si
    }

    /// `couplo(l, mf, mi, sf, si)`: spins 0 (down) and 1 (up), `l` from 1.
    pub fn get(&self, l: usize, mf: i32, mi: i32, sf: usize, si: usize) -> Complex64 {
        self.values[self.index(l, mf, mi, sf, si)]
    }

    /// From the Euler angles that turn the spin frame into the frame of the atom (`couple`).
    ///
    /// The original fills the same places more than once; what stays at the end is: `-m/2` and `m/2` on the
    /// diagonal, and `sqrt((l+m)(l-m+1))/2` between `m` and `m-1` with the spin going the other way, each
    /// transformed with the spin rotation.
    pub fn new(lmax: usize, a: f64, b: f64, c: f64) -> Self {
        let i = Complex64::new(0.0, 1.0);
        let t11 = (i * (a + c) / 2.0).exp() * (b / 2.0).cos();
        let t12 = (i * (a - c) / 2.0).exp() * (b / 2.0).sin();
        let t = [[t11, t12], [-t12.conj(), t11.conj()]];
        let width = 2 * lmax + 1;
        let mut out = Self {
            lmax,
            values: vec![Complex64::new(0.0, 0.0); lmax * width * width * 4],
        };
        let turned = |x: &[[f64; 2]; 2]| {
            let mut y = [[Complex64::new(0.0, 0.0); 2]; 2];
            for s1 in 0..2 {
                for s2 in 0..2 {
                    let mut sum = Complex64::new(0.0, 0.0);
                    for p in 0..2 {
                        for q in 0..2 {
                            sum += t[p][s1].conj() * t[q][s2] * x[p][q];
                        }
                    }
                    y[s1][s2] = sum;
                }
            }
            y
        };
        for l in 1..=lmax {
            let li = l as i32;
            for mf in -li..=li {
                let m = f64::from(mf);
                let mut put = |m1: i32, m2: i32, x: [[f64; 2]; 2]| {
                    let y = turned(&x);
                    for s1 in 0..2 {
                        for s2 in 0..2 {
                            let at = out.index(l, m1, m2, s1, s2);
                            out.values[at] = y[s1][s2];
                        }
                    }
                };
                put(mf, mf, [[-m / 2.0, 0.0], [0.0, m / 2.0]]);
                if mf > -li {
                    let s = f64::from((li + mf) * (li - mf + 1)).sqrt() / 2.0;
                    put(mf, mf - 1, [[0.0, s], [0.0, 0.0]]);
                    put(mf - 1, mf, [[0.0, 0.0], [s, 0.0]]);
                }
            }
        }
        out
    }
}

/// For every atom of the cell the symmetry operation that makes it from the first atom of its set: rotation
/// (`ROTIJ`) and translation (`TAUIJ`). `lapwso` keeps the first operation that fits (`ROTDEF`).
///
/// # Errors
/// If no operation fits an atom.
pub fn operations(structure: &Structure, system: &System) -> Result<(Vec<M3>, Vec<[f64; 3]>)> {
    let (toler, toler2) = (1.0e-7, 1.5 * 1.0e-7);
    let kind = structure.lattice.chars().next().unwrap_or(' ');
    let centring = structure.lattice.get(..3).unwrap_or("");
    let small = |v: &[f64; 3]| v.iter().fold(0.0f64, |m, y| m.max(y.abs())) < toler2;
    let (mut rotij, mut tauij) = (Vec::new(), Vec::new());
    for (jatom, atom) in system.atoms.iter().enumerate() {
        let first = system.positions[atom.first];
        for index in atom.first..atom.first + atom.multiplicity {
            let found = structure.operations.iter().find(|op| {
                let mut x1 = [0.0; 3];
                for a in 0..3 {
                    let mut x = 0.0;
                    for b in 0..3 {
                        x += f64::from(op.rotation[a][b]) * first[b];
                    }
                    x += op.translation[a];
                    x1[a] = ((x - system.positions[index][a]).abs() + toler) % 1.0 - toler;
                }
                if small(&x1) {
                    return true;
                }
                if kind == 'B' {
                    for v in &mut x1 {
                        *v = (*v + 0.5 + toler) % 1.0 - toler;
                    }
                    if small(&x1) {
                        return true;
                    }
                }
                let pairs: [(&str, [usize; 2], bool); 3] =
                    [("CXY", [0, 1], true), ("CXZ", [0, 2], true), ("CYZ", [1, 2], false)];
                for (name, pair, back) in pairs {
                    if kind == 'F' || centring == name {
                        for &c in &pair {
                            x1[c] = (x1[c] + 0.5 + toler) % 1.0 - toler;
                        }
                        if small(&x1) {
                            return true;
                        }
                        if back {
                            for &c in &pair {
                                x1[c] = (x1[c] + 0.5) % 1.0;
                            }
                        }
                    }
                }
                false
            });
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
    Ok((rotij, tauij))
}

/// The coupling matrices of an atom of the cell (`SYMOP`), and the determinant of the upper left part of its
/// operation seen from the spin frame: its size is 1 if the operation keeps the magnetization along its axis.
///
/// `rotij` is the operation of the atom, `rotloc` the local rotation of its set, `br1` what turns the units of
/// the lattice into Cartesian coordinates.
pub fn coupling(lmax: usize, theta: f64, phi: f64, br1: &M3, rotij: &M3, rotloc: &M3) -> (Coupling, f64) {
    let (ct, cf, st, sf) = (theta.cos(), phi.cos(), theta.sin(), phi.sin());
    let sglo = [[cf * ct, -sf, cf * st], [sf * ct, cf, sf * st], [-st, 0.0, ct]];
    let operation = product(&product(br1, rotij), &inverse(br1));
    let seen = product(&product(&inverse(&sglo), &operation), &sglo);
    let rloc = product(rotloc, &operation);
    let tt = determinant(&rloc);
    let mut sloc = product(&rloc, &sglo);
    for row in &mut sloc {
        for v in row {
            *v *= tt;
        }
    }
    let (a, b, c) = euler(&sloc);
    let det = seen[0][0] * seen[1][1] - seen[0][1] * seen[1][0];
    (Coupling::new(lmax, a, b, c), det)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: Complex64, b: Complex64) -> bool {
        (a - b).norm() < 1.0e-12
    }

    #[test]
    fn without_rotation_the_coupling_is_l_times_s() {
        let c = Coupling::new(3, 0.0, 0.0, 0.0);
        let re = |x: f64| Complex64::new(x, 0.0);
        // l_z s_z on the diagonal: spin 0 is down
        assert!(close(c.get(2, 1, 1, 0, 0), re(-0.5)));
        assert!(close(c.get(2, 1, 1, 1, 1), re(0.5)));
        // l_+ s_- / 2 and l_- s_+ / 2 beside it
        assert!(close(c.get(2, 1, 0, 0, 1), re(6.0f64.sqrt() / 2.0)));
        assert!(close(c.get(2, 0, 1, 1, 0), re(6.0f64.sqrt() / 2.0)));
        assert!(close(c.get(2, 1, 0, 1, 0), re(0.0)));
        assert!(close(c.get(2, 2, 0, 0, 1), re(0.0)));
    }

    #[test]
    fn the_coupling_is_hermitian_and_keeps_its_trace_for_any_rotation() {
        let c = Coupling::new(2, 0.3, 1.1, -0.7);
        for l in 1..=2usize {
            let li = l as i32;
            let mut trace = Complex64::new(0.0, 0.0);
            for mf in -li..=li {
                for mi in -li..=li {
                    for sf in 0..2 {
                        for si in 0..2 {
                            assert!(close(c.get(l, mf, mi, sf, si), c.get(l, mi, mf, si, sf).conj()));
                        }
                    }
                }
                trace += c.get(l, mf, mf, 0, 0) + c.get(l, mf, mf, 1, 1);
            }
            assert!(close(trace, Complex64::new(0.0, 0.0)));
        }
    }

    #[test]
    fn euler_angles_of_simple_rotations() {
        let pi = std::f64::consts::PI;
        let identity = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        assert_eq!(euler(&identity), (0.0, 0.0, 0.0));
        // the z axis turned to x
        let (_, b, _) = euler(&[[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]]);
        assert!((b - pi / 2.0).abs() < 1.0e-12);
        // z turned over
        let (a, b, _) = euler(&[[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]]);
        assert_eq!((a, b), (0.0, pi));
    }

    #[test]
    fn inverse_and_determinant() {
        let m = [[2.0, 1.0, 0.0], [0.0, 1.0, 3.0], [1.0, 0.0, 1.0]];
        assert!((determinant(&m) - 5.0).abs() < 1.0e-12);
        let p = product(&m, &inverse(&m));
        for i in 0..3 {
            for j in 0..3 {
                assert!((p[i][j] - if i == j { 1.0 } else { 0.0 }).abs() < 1.0e-12);
            }
        }
    }
}
