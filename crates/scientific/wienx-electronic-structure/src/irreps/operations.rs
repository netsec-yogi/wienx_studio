//! What `irrep` of WIEN2k works out for every symmetry operation of the crystal before it looks at a k-point
//! (`latgen2.f`, `rmprop.f`, `raxis.f`, `su2op.f`, `eulang.f`): which operation another one turns it into, the
//! kind of rotation, its axis and sense, and the matrix that acts on a spinor.
//!
//! The steps and their order are those of the original, also where single precision enters (constants and the
//! phases of the spin matrices), because the printed digits depend on them.

use num_complex::Complex64;
use wienx_core::{Error, Result};

pub(super) type M3 = [[f64; 3]; 3];

use std::f64::consts::PI;

fn stop(message: &str) -> Error {
    Error::Invalid(format!("irrep: {message}"))
}

/// A constant that the original writes in single precision.
pub(super) fn single(v: f32) -> f64 {
    f64::from(v)
}

/// The matrices of `latgen2.f` for a lattice whose three lengths are 1: from the units of `case.klist` to
/// Cartesian axes (first), and from the primitive reciprocal vectors to Cartesian axes (second).
pub(super) fn lattice(kind: &str, angles: [f64; 3]) -> Result<(M3, M3)> {
    let pi = (-1.0f64).acos();
    let sqrt3 = 3.0f64.sqrt();
    let alpha = [angles[0] * pi / 180.0, angles[1] * pi / 180.0, angles[2] * pi / 180.0];
    let unit = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let first = kind.as_bytes().first().copied().unwrap_or(b' ');
    Ok(match first {
        b'H' => {
            let m = [[2.0 / sqrt3, 1.0 / sqrt3, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
            (m, m)
        }
        b'R' => {
            let m = [
                [1.0 / 3.0f64.sqrt(), 1.0 / 3.0f64.sqrt(), -2.0 / 3.0f64.sqrt()],
                [-1.0, 1.0, 0.0],
                [1.0, 1.0, 1.0],
            ];
            (m, m)
        }
        b'S' | b'P' => {
            let sinbc = alpha[0].sin();
            let cosab = alpha[2].cos();
            let cosac = alpha[1].cos();
            let cosbc = alpha[0].cos();
            let wurzel = (sinbc.powi(2) - cosac.powi(2) - cosab.powi(2) + 2.0 * cosbc * cosac * cosab).sqrt();
            let m = [
                [
                    sinbc / wurzel,
                    (-cosab + cosbc * cosac) / (sinbc * wurzel),
                    (cosbc * cosab - cosac) / (sinbc * wurzel),
                ],
                [0.0, 1.0 / sinbc, -cosbc / sinbc],
                [0.0, 0.0, 1.0],
            ];
            (m, m)
        }
        b'F' => (unit, [[-1.0, 1.0, 1.0], [1.0, -1.0, 1.0], [1.0, 1.0, -1.0]]),
        b'B' => (unit, [[0.0, 1.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 0.0]]),
        b'C' => match kind.get(1..3) {
            Some("XZ") => {
                if (alpha[2] - pi / 2.0).abs() < single(0.0001) {
                    (unit, [[1.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 1.0]])
                } else {
                    let (sinab, cosab) = (alpha[2].sin(), alpha[2].cos());
                    (
                        [[1.0 / sinab, -cosab / sinab, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                        [
                            [1.0 / sinab, -cosab / sinab, 1.0 / sinab],
                            [0.0, 1.0, 0.0],
                            [-1.0, 0.0, 1.0],
                        ],
                    )
                }
            }
            Some("YZ") => (unit, [[1.0, 0.0, 0.0], [0.0, 1.0, 1.0], [0.0, -1.0, 1.0]]),
            _ => (unit, [[1.0, 1.0, 0.0], [-1.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
        },
        _ => return Err(stop(&format!("the lattice {kind} is not known"))),
    })
}

/// The determinant in the order of the original.
fn determinant(m: &M3) -> f64 {
    m[0][0] * m[1][1] * m[2][2] + m[0][1] * m[1][2] * m[2][0] + m[0][2] * m[1][0] * m[2][1]
        - m[0][0] * m[1][2] * m[2][1]
        - m[0][1] * m[1][0] * m[2][2]
        - m[0][2] * m[1][1] * m[2][0]
}

/// `invmat.f`.
pub(super) fn inverse(m: &M3) -> Result<M3> {
    let det = determinant(m);
    if det.abs() < single(1.0e-4) {
        return Err(stop("the matrix of the lattice cannot be inverted"));
    }
    let t = [
        [
            m[1][1] * m[2][2] - m[1][2] * m[2][1],
            -(m[1][0] * m[2][2] - m[1][2] * m[2][0]),
            m[1][0] * m[2][1] - m[1][1] * m[2][0],
        ],
        [
            -(m[0][1] * m[2][2] - m[0][2] * m[2][1]),
            m[0][0] * m[2][2] - m[0][2] * m[2][0],
            -(m[0][0] * m[2][1] - m[0][1] * m[2][0]),
        ],
        [
            m[0][1] * m[1][2] - m[0][2] * m[1][1],
            -(m[0][0] * m[1][2] - m[0][2] * m[1][0]),
            m[0][0] * m[1][1] - m[0][1] * m[1][0],
        ],
    ];
    let mut inv = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            inv[i][j] = t[j][i] / det;
        }
    }
    Ok(inv)
}

/// `matmm2.f`.
pub(super) fn product(a: &M3, b: &M3) -> M3 {
    let mut c = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            c[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    c
}

/// The inverse of a matrix of integers (`invmati.f`).
pub(super) fn inverse_int(m: &[[i32; 3]; 3]) -> Result<[[i32; 3]; 3]> {
    let det = m[0][0] * m[1][1] * m[2][2] + m[0][1] * m[1][2] * m[2][0] + m[0][2] * m[1][0] * m[2][1]
        - m[0][0] * m[1][2] * m[2][1]
        - m[0][1] * m[1][0] * m[2][2]
        - m[0][2] * m[1][1] * m[2][0];
    if det == 0 {
        return Err(stop("a symmetry operation has the determinant 0"));
    }
    let t = [
        [
            m[1][1] * m[2][2] - m[1][2] * m[2][1],
            -(m[1][0] * m[2][2] - m[1][2] * m[2][0]),
            m[1][0] * m[2][1] - m[1][1] * m[2][0],
        ],
        [
            -(m[0][1] * m[2][2] - m[0][2] * m[2][1]),
            m[0][0] * m[2][2] - m[0][2] * m[2][0],
            -(m[0][0] * m[2][1] - m[0][1] * m[2][0]),
        ],
        [
            m[0][1] * m[1][2] - m[0][2] * m[1][1],
            -(m[0][0] * m[1][2] - m[0][2] * m[1][0]),
            m[0][0] * m[1][1] - m[0][1] * m[1][0],
        ],
    ];
    let mut inv = [[0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            if t[j][i] % det != 0 {
                return Err(stop("the inverse of a symmetry operation is not made of integers"));
            }
            inv[i][j] = t[j][i] / det;
        }
    }
    Ok(inv)
}

/// The symmetry operations of the crystal and what follows from their matrices alone.
#[derive(Debug, Clone)]
pub struct Operations {
    /// The matrices of `case.struct`.
    pub rotation: Vec<[[i32; 3]; 3]>,
    /// Their inverses.
    pub inverse: Vec<[[i32; 3]; 3]>,
    /// The translations of `case.struct`.
    pub translation: Vec<[f64; 3]>,
    /// `conjugate[i][j]` is the operation that `j` turns `i` into, `Rj Ri inv(Rj)`.
    pub conjugate: Vec<Vec<usize>>,
    /// The kind: 1 identity, 2, 3, 4, 6 a rotation by 360 degrees over that number, negative the same times the
    /// inversion.
    pub kind: Vec<i32>,
    /// The name of the operation, six characters (`"  C3  "`, `" IC4  "`).
    pub(super) name: Vec<[u8; 6]>,
    /// The axis of the rotation in Cartesian coordinates, and in the fourth place its sense for rotations of
    /// order 3 and more: 1 counterclockwise, -1 clockwise.
    pub axis: Vec<[f64; 4]>,
    /// The matrix that acts on a spinor.
    pub spin: Vec<[[Complex64; 2]; 2]>,
    cartesian: Vec<M3>,
    euler: Vec<[f64; 3]>,
}

fn mul2(a: &[[Complex64; 2]; 2], b: &[[Complex64; 2]; 2]) -> [[Complex64; 2]; 2] {
    let z = Complex64::new(0.0, 0.0);
    let mut c = [[z; 2]; 2];
    for i in 0..2 {
        for j in 0..2 {
            c[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j];
        }
    }
    c
}

impl Operations {
    /// `rmprop.f`. `br1` is the first matrix of [`lattice`], `dr1` its inverse.
    ///
    /// # Errors
    /// If the operations are not a group of rotations of a lattice, as the original stops then.
    pub(super) fn new(rotation: Vec<[[i32; 3]; 3]>, translation: Vec<[f64; 3]>, br1: &M3, dr1: &M3) -> Result<Self> {
        let n = rotation.len();
        let inverse = rotation.iter().map(inverse_int).collect::<Result<Vec<_>>>()?;
        let mul = |a: &[[i32; 3]; 3], b: &[[i32; 3]; 3]| {
            let mut c = [[0; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    c[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
                }
            }
            c
        };
        let mut conjugate = vec![vec![0; n]; n];
        for i in 0..n {
            for j in 0..n {
                let turned = mul(&rotation[j], &mul(&rotation[i], &inverse[j]));
                conjugate[i][j] = rotation.iter().position(|r| *r == turned).ok_or_else(|| {
                    stop("the symmetry operations are not a group (rmprop: cannot find Rj*Ri*inv(Rj))")
                })?;
            }
        }
        let tolm = single(1e-6);
        let unit = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let (mut kind, mut name, mut cartesian, mut axis, mut spin, mut euler) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for r in &rotation {
            let idet = r[0][0] * r[1][1] * r[2][2] + r[0][1] * r[1][2] * r[2][0] + r[0][2] * r[1][0] * r[2][1]
                - r[0][0] * r[1][2] * r[2][1]
                - r[0][1] * r[1][0] * r[2][2]
                - r[0][2] * r[1][1] * r[2][0];
            if idet != 1 && idet != -1 {
                return Err(stop("a symmetry operation has a determinant other than 1 and -1"));
            }
            // the order of the proper rotation
            let proper = r.map(|row| row.map(|v| idet * v));
            let (mut power, mut ip) = (proper, 1);
            while ip <= 6 && power != unit {
                ip += 1;
                power = mul(&proper, &power);
            }
            if power != unit || ip == 5 {
                return Err(stop("a symmetry operation is no rotation of order 1, 2, 3, 4 or 6"));
            }
            let ip = ip * idet;
            name.push(match ip {
                1 => *b"   E  ",
                -1 => *b"   I  ",
                _ if ip > 1 => [b' ', b' ', b'C', b'0' + ip as u8, b' ', b' '],
                _ => [b' ', b'I', b'C', b'0' + (-ip) as u8, b' ', b' '],
            });
            kind.push(ip);
            // the rotation in Cartesian coordinates
            let mut tmp = [[0.0; 3]; 3];
            for i1 in 0..3 {
                for i2 in 0..3 {
                    tmp[i1][i2] = f64::from(r[i1][0]) * br1[i2][0]
                        + f64::from(r[i1][1]) * br1[i2][1]
                        + f64::from(r[i1][2]) * br1[i2][2];
                }
            }
            let mut dz = [[0.0; 3]; 3];
            for i1 in 0..3 {
                for i2 in 0..3 {
                    dz[i1][i2] = dr1[0][i1] * tmp[0][i2] + dr1[1][i1] * tmp[1][i2] + dr1[2][i1] * tmp[2][i2];
                }
            }
            let det = determinant(&dz);
            if (det - f64::from(idet)).abs() > tolm {
                return Err(stop(
                    "a symmetry operation is no rotation in Cartesian coordinates (rmprop: wrong DETERM)",
                ));
            }
            axis.push(rotation_axis(ip, det, &dz)?);
            let (u, angles) = spin_matrix(&dz, det)?;
            spin.push(u);
            euler.push(angles);
            cartesian.push(dz);
        }
        // the trace of a spin matrix is not negative
        for u in &mut spin {
            let negate = |u: &mut [[Complex64; 2]; 2]| {
                for row in u.iter_mut() {
                    for v in row.iter_mut() {
                        *v = -*v;
                    }
                }
            };
            let mut sx = u[0][0] + u[1][1];
            if sx.re < 0.0 {
                negate(u);
                sx = -sx;
            }
            if sx.re < tolm && u[0][0].re < tolm {
                let yy1 = u[0][0].re.abs() + u[0][0].im.abs();
                let yy2 = u[0][1].re.abs() + yy1;
                let turn = u[0][0].re < -tolm
                    || u[0][0].im < -tolm
                    || (yy1 < tolm && u[0][1].re < -tolm)
                    || (yy2 < tolm && u[0][1].im < -tolm);
                if turn {
                    negate(u);
                }
            }
        }
        // the operations of a class get spin matrices that are turned into each other
        for i in 0..n {
            let sx = spin[i][0][0] + spin[i][1][1];
            let sdet = spin[i][0][0] * spin[i][1][1] - spin[i][1][0] * spin[i][0][1];
            if sx.im.abs() > tolm || sdet.im.abs() > tolm {
                return Err(stop("a spin matrix has a trace or a determinant that is not real"));
            }
            for j in 0..n {
                let k = conjugate[i][j];
                if k < i {
                    let uj = spin[j];
                    let d = uj[0][0] * uj[1][1] - uj[1][0] * uj[0][1];
                    let inv = [[uj[1][1] / d, -uj[0][1] / d], [-uj[1][0] / d, uj[0][0] / d]];
                    let turned = mul2(&uj, &mul2(&spin[i], &inv));
                    let (mut dfp, mut dfm) = (0.0, 0.0);
                    for i1 in 0..2 {
                        for i2 in 0..2 {
                            dfp += (turned[i1][i2] + spin[k][i1][i2]).norm();
                            dfm += (turned[i1][i2] - spin[k][i1][i2]).norm();
                        }
                    }
                    if dfp > tolm && dfm > tolm {
                        return Err(stop(
                            "the spin matrices do not follow the classes (rmprop: not correct un=uj*ui*inv(uj))",
                        ));
                    }
                    if dfp < tolm {
                        for row in &mut spin[i] {
                            for v in row.iter_mut() {
                                *v = -*v;
                            }
                        }
                    }
                    let dk = spin[k][0][0] * spin[k][1][1] - spin[k][1][0] * spin[k][0][1];
                    let di = spin[i][0][0] * spin[i][1][1] - spin[i][1][0] * spin[i][0][1];
                    if (Complex64::new(dk.re, 0.0) - di).norm() > tolm {
                        return Err(stop("two spin matrices of one class have different determinants"));
                    }
                }
            }
        }
        Ok(Self {
            rotation,
            inverse,
            translation,
            conjugate,
            kind,
            name,
            axis,
            spin,
            cartesian,
            euler,
        })
    }

    /// The list of the operations in `case.outputir`.
    pub(super) fn print(&self) -> String {
        let f = |v: f64, w: usize, d: usize| fixed(v, w, d);
        let mut out = String::from(
            "\n\nSYMMETRY OPERATIONS Pi={Ri|taui+tm}\n  Ri     taui   inv(Ri) Ri(Cartesian coord)  Eulers angles  spin transf.\n\n",
        );
        for i in 0..self.rotation.len() {
            for row in 0..3 {
                let ints = |m: &[[i32; 3]; 3]| m[row].iter().map(|v| format!("{v:2}")).collect::<String>();
                out += &format!(
                    "{}{}  {}  {}{}{}  {}",
                    ints(&self.rotation[i]),
                    f(self.translation[i][row], 8, 3),
                    ints(&self.inverse[i]),
                    f(self.cartesian[i][row][0], 6, 3),
                    f(self.cartesian[i][row][1], 6, 3),
                    f(self.cartesian[i][row][2], 6, 3),
                    f(self.euler[i][row], 6, 3),
                );
                if row > 0 {
                    out += "  ";
                    for z in &self.spin[i][row - 1] {
                        out += &format!("({}{})", f(z.re, 6, 3), f(z.im, 6, 3));
                    }
                }
                out.push('\n');
            }
            out += &format!("{:4}", i + 1);
            let (k, order) = (self.kind[i], self.kind[i].abs());
            let degrees = 360 / order;
            out += &match k {
                1 => " (E)\nunity op.   \n".to_string(),
                -1 => " (I)\ninverse op. \n".to_string(),
                _ if k > 0 => format!(" (C{order})\n{degrees}-degree rotation\n"),
                _ => format!(" (IC{order})\n{degrees}-degree rotation times inversion\n"),
            };
            if self.axis[i][3] < -0.5 {
                out += "clockwise ";
            }
            if self.axis[i][3] > 0.5 {
                out += "counterclockwise ";
            }
            out += &format!(
                "rotation through ({},{},{})\n\n",
                f(self.axis[i][0], 6, 3),
                f(self.axis[i][1], 6, 3),
                f(self.axis[i][2], 6, 3)
            );
        }
        out
    }
}

/// `Fw.d` as Fortran prints it, also for what is not a number.
pub(super) fn fixed(v: f64, width: usize, decimals: usize) -> String {
    if v.is_nan() {
        return format!("{:>width$}", "NaN");
    }
    wienx_core::fortran::fixed_or_stars(v, width, decimals)
}

/// The axis of a rotation and its sense (`raxis.f`): directions are tried, first those with simple components.
fn rotation_axis(ip: i32, det: f64, r: &M3) -> Result<[f64; 4]> {
    // the numbers as the original writes them, in single precision
    #[allow(clippy::excessive_precision, clippy::approx_constant)]
    let dang = [
        single(0.33333333),
        single(0.57735027),
        single(0.66666667),
        single(0.70710678),
        single(0.8660254),
    ];
    let tol = single(5e-5);
    let turn = |x: f64, y: f64, z: f64| {
        (
            det * r[0][0] * x + det * r[0][1] * y + det * r[0][2] * z,
            det * r[1][0] * x + det * r[1][1] * y + det * r[1][2] * z,
            det * r[2][0] * x + det * r[2][1] * y + det * r[2][2] * z,
        )
    };
    let mut ran = [0.0; 4];
    let found = 'search: {
        for ix in -2..=2 {
            for iy in -2..=2 {
                let (x, y) = (f64::from(ix) * 0.5, f64::from(iy) * 0.5);
                if (x * x + y * y).abs() <= 1.0 {
                    let z = (1.0 - x * x - y * y).sqrt();
                    let (rx, ry, rz) = turn(x, y, z);
                    let an = (rx * x + ry * y + rz * z).acos();
                    if an.abs() < tol {
                        ran[..3].copy_from_slice(&[x, y, z]);
                        break 'search true;
                    }
                }
            }
        }
        for ix in -5i32..=5 {
            for iy in -5i32..=5 {
                if iy != 0 && ix != 0 {
                    let x = f64::from(ix.signum()) * dang[ix.unsigned_abs() as usize - 1];
                    let y = f64::from(iy.signum()) * dang[iy.unsigned_abs() as usize - 1];
                    if (x * x + y * y).abs() <= 1.0 {
                        let z = (1.0 - x * x - y * y).sqrt();
                        let (rx, ry, rz) = turn(x, y, z);
                        let an = (rx * x + ry * y + rz * z).acos();
                        if an.abs() < tol {
                            ran[..3].copy_from_slice(&[x, y, z]);
                            break 'search true;
                        }
                    }
                }
            }
        }
        false
    };
    if !found {
        let mut dmin = PI;
        for i1 in 0..=200 {
            let te = (PI / 2.0) * f64::from(i1) / 200.0;
            for i2 in 0..=800 {
                let ph = 2.0 * PI * f64::from(i2) / 800.0;
                let (x, y, z) = (te.sin() * ph.cos(), te.sin() * ph.sin(), te.cos());
                let (rx, ry, rz) = turn(x, y, z);
                let mut delt = single(1e-8);
                if rx * x + ry * y + rz * z < 0.0 {
                    delt = -delt;
                }
                let an = (rx * x + ry * y + rz * z - delt).acos();
                if an.abs() < dmin {
                    ran[..3].copy_from_slice(&[x, y, z]);
                    dmin = an;
                }
            }
        }
    }
    // the axis points up, or to the front, or to the right
    if ran[2] < tol {
        if ran[2] <= -tol {
            return Err(stop("the axis of a rotation points down (raxis: Z < 0)"));
        }
        ran[2] = 0.0;
        if ran[0] <= -tol {
            ran[0] = -ran[0];
            ran[1] = -ran[1];
        }
        if ran[0].abs() < tol && ran[1] <= -tol {
            ran[0] = -ran[0];
            ran[1] = -ran[1];
        }
    }
    // the sense of the rotation
    if ip.abs() >= 3 {
        let (x, y, z) = if ran[2].abs() >= tol {
            (1.0, 0.0, 0.0)
        } else {
            (0.0, 0.0, 1.0)
        };
        let (rx, ry, rz) = turn(x, y, z);
        let an = ran[0] * (y * rz - z * ry) + ran[1] * (z * rx - x * rz) + ran[2] * (x * ry - y * rx);
        ran[3] = 1.0;
        if an.abs() < tol {
            return Err(stop("the sense of a rotation cannot be told (raxis: volume=0)"));
        }
        if an > 0.0 {
            ran[3] = -1.0;
        }
    }
    Ok(ran)
}

/// The matrix of SU(2) of a rotation from its Euler angles (`su2op.f`, `eulang.f`).
fn spin_matrix(dz: &M3, det: f64) -> Result<([[Complex64; 2]; 2], [f64; 3])> {
    let is = if det < 0.0 { -1.0 } else { 1.0 };
    let rm = dz.map(|row| row.map(|v| is * v));
    let a = euler_angles(&rm)?;
    let (sip, cop) = ((a[0] / 2.0).sin(), (a[0] / 2.0).cos());
    let (epp, enn) = ((a[1] + a[2]) / 2.0, (a[1] - a[2]) / 2.0);
    // the phases are single precision in the original
    let phase = |x: f64| Complex64::new(f64::from(x.cos() as f32), f64::from(x.sin() as f32));
    // a real number times a complex one is the product of two complex numbers in the original: the signs of
    // zeros differ from the product part by part
    let times = |r: f64, z: Complex64| Complex64::new(r, 0.0) * z;
    Ok((
        [
            [times(cop, phase(epp)), times(sip, phase(enn))],
            [-times(sip, phase(-enn)), times(cop, phase(-epp))],
        ],
        a,
    ))
}

fn euler_angles(rm: &M3) -> Result<[f64; 3]> {
    let (tol, tolp) = (single(5.0e-5), single(5.0e-6));
    let pi = (-1.0f64).acos();
    let mut a = [0.0; 3];
    a[0] = rm[2][2].acos();
    while a[0] > pi {
        a[0] -= pi;
    }
    while a[0] < 0.0 {
        a[0] += pi;
    }
    if (rm[2][2].abs() - 1.0).abs() < tol {
        a[1] = (rm[2][2] * rm[0][0]).acos();
        if rm[0][1] < 0.0 {
            a[1] = 2.0 * pi - a[1];
        }
        a[2] = 0.0;
    } else {
        a[1] = (-rm[0][2] / a[0].sin()).acos();
        if rm[1][2] / a[0].sin() < 0.0 {
            a[1] = 2.0 * pi - a[1];
        }
        a[2] = (rm[2][0] / a[0].sin()).acos();
        if rm[2][1] / a[0].sin() < 0.0 {
            a[2] = 2.0 * pi - a[2];
        }
    }
    for (i1, angle) in a.iter_mut().enumerate() {
        for i2 in -4..=4 {
            if (*angle - f64::from(i2) * pi).abs() < single(1e-6) {
                *angle = f64::from(i2) * pi;
            }
        }
        let amax = if i1 >= 1 { 2.0 * pi } else { pi };
        while *angle < 0.0 {
            *angle += amax;
        }
        while *angle > amax {
            *angle -= amax;
        }
        if angle.abs() < tolp {
            *angle = single(1e-12);
        }
        if (*angle - amax).abs() < tolp {
            *angle = amax;
        }
    }
    // the angles must give the matrix back
    let (s, c) = (
        [a[0].sin(), a[1].sin(), a[2].sin()],
        [a[0].cos(), a[1].cos(), a[2].cos()],
    );
    let back = [
        [
            -s[2] * s[1] + c[0] * c[2] * c[1],
            c[2] * s[1] + c[0] * s[2] * c[1],
            -s[0] * c[1],
        ],
        [
            -s[2] * c[1] - c[0] * c[2] * s[1],
            c[2] * c[1] - c[0] * s[2] * s[1],
            s[0] * s[1],
        ],
        [s[0] * c[2], s[0] * s[2], c[0]],
    ];
    let mut sum = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            sum += (back[i][j] - rm[i][j]).abs();
        }
    }
    if sum > 9.0 * tol {
        return Err(stop(
            "the Euler angles of a rotation do not give it back (eulang: Wrong angles)",
        ));
    }
    Ok(a)
}
