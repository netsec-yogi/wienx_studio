//! The density matrix of chosen shells, `n(m, m') = Σ w conj(A_m) A_m'` with the radial overlaps, as `lapw2 -orb`
//! writes it to `case.dmatup` and `case.dmatdn` for the orbital potential (`p3splt.f`, `d5splt.f`, `f7splt.f`,
//! `psplit.f`, `symmetrization.f`, `locmat.f`, `rotmat_angular.f`, `rotmat_dmft.f`, `addtinv.f`, `OutputQ.f`).
//!
//! The matrix is summed in the local coordinates of the atom, turned to the global ones, averaged over the
//! symmetry operations that leave the first atom of the set in place, turned back, and averaged with its
//! time-reversed image, so that it carries no orbital moment.
//!
//! Kept as the original has it: the products of two local orbitals enter without the overlap of their radial
//! functions (the partial charges of the same routine have it), and for `l = 1` only operations without a
//! translation are used in the average.

use super::atomic::Sphere;
use super::lattice::{Geometry, M3};
use super::matching::Coefficients;
use num_complex::Complex64;
use std::fmt::Write as _;
use wienx_core::fortran::{fixed_or_stars, scientific};
use wienx_core::{Error, Result};
use wienx_crystal::Structure;

/// A matrix `[m][m']`, both from `-l` to `l`.
pub type Matrix = Vec<Vec<Complex64>>;

fn zero(l: usize) -> Matrix {
    vec![vec![Complex64::default(); 2 * l + 1]; 2 * l + 1]
}

/// `case.indm`: for every inequivalent atom the angular momenta whose density matrix is wanted, in rising
/// order. The first line (a lower energy limit) is not used by `lapw2`.
///
/// # Errors
/// If the file is cut off or names an atom or angular momentum that cannot be.
pub fn shells(indm: &str, atoms: usize) -> Result<Vec<Vec<usize>>> {
    let wrong = |what: String| Error::Invalid(format!("case.indm: {what}"));
    let integers = |line: Option<&str>| -> Vec<i64> {
        line.unwrap_or("")
            .split(|c: char| c.is_whitespace() || c == ',')
            .filter(|w| !w.is_empty())
            .map_while(|w| w.parse().ok())
            .collect()
    };
    let mut lines = indm.lines().skip(1);
    let count = *integers(lines.next())
        .first()
        .ok_or_else(|| wrong("the second line must hold the number of atoms".into()))?;
    let mut out = vec![Vec::new(); atoms];
    for _ in 0..count {
        let v = integers(lines.next());
        if v.len() < 2 || v.len() < 2 + usize::try_from(v[1]).unwrap_or(usize::MAX) {
            return Err(wrong(
                "a line with an atom, the number of its shells and their l expected".into(),
            ));
        }
        let atom = usize::try_from(v[0]).ok().filter(|a| (1..=atoms).contains(a));
        let Some(atom) = atom else {
            return Err(wrong(format!(
                "atom {} is not among the {atoms} atoms of the structure",
                v[0]
            )));
        };
        if v[1] > 3 {
            return Err(wrong(format!("atom {atom}: at most 3 shells are possible")));
        }
        for &l in &v[2..2 + usize::try_from(v[1]).unwrap_or(0)] {
            let Some(l) = usize::try_from(l).ok().filter(|l| (1..=3).contains(l)) else {
                return Err(wrong(format!("atom {atom}: l = {l}, only 1, 2 and 3 are possible")));
            };
            if !out[atom - 1].contains(&l) {
                out[atom - 1].push(l);
            }
        }
        out[atom - 1].sort_unstable();
    }
    Ok(out)
}

/// The sums of one inequivalent atom.
#[derive(Debug, Clone, PartialEq)]
pub struct Sums {
    shells: Vec<usize>,
    multiplicity: usize,
    isplit: i32,
    bands: Vec<Vec<Matrix>>,
    total: Vec<Matrix>,
}

impl Sums {
    /// For the shells `shells` of an atom with `multiplicity` equivalent atoms.
    pub fn new(shells: &[usize], multiplicity: usize, isplit: i32) -> Self {
        Self {
            shells: shells.to_vec(),
            multiplicity,
            isplit,
            bands: Vec::new(),
            total: shells.iter().map(|&l| zero(l)).collect(),
        }
    }

    /// Adds equivalent atom `mu` (from zero) of a k-point; `c` holds the coefficients of the bands summed.
    pub fn add(&mut self, mu: usize, sphere: &Sphere, c: &Coefficients) {
        let bands = c.alm.len();
        if mu == 0 {
            self.bands = self.shells.iter().map(|&l| vec![zero(l); bands]).collect();
        }
        let mult = self.multiplicity as f64;
        for (shell, &l) in self.shells.iter().enumerate() {
            // the original has the matrix of the p states only where it splits them
            if l == 1 && self.isplit == 2 {
                continue;
            }
            let local = &sphere.local[l];
            let uenorm = sphere.pei[l];
            let first = l * l;
            for num in 0..bands {
                let (alm, blm) = (&c.alm[num], &c.blm[num]);
                let dmat = &mut self.bands[shell][num];
                for i in 0..=2 * l {
                    for j in 0..=2 * l {
                        let (ii, jj) = (first + i, first + j);
                        dmat[i][j] += (alm[jj] * alm[ii].conj() + blm[jj] * blm[ii].conj() * uenorm) / mult;
                        for (jlo, lo) in local.iter().enumerate() {
                            let clm = &c.clm[jlo][num];
                            dmat[i][j] += (alm[jj] * clm[ii].conj() * lo.pi12
                                + clm[jj] * alm[ii].conj() * lo.pi12
                                + blm[jj] * clm[ii].conj() * lo.pe12
                                + clm[jj] * blm[ii].conj() * lo.pe12)
                                / mult;
                            for jlop in 0..local.len() {
                                dmat[i][j] += (c.clm[jlop][num][jj] * clm[ii].conj()) / mult;
                            }
                        }
                    }
                }
            }
        }
    }

    /// After the last equivalent atom of a k-point: adds the bands with their weights.
    pub fn finish_point(&mut self, weights: &[f64]) {
        for (shell, total) in self.total.iter_mut().enumerate() {
            for (num, w) in weights.iter().enumerate() {
                let Some(band) = self.bands[shell].get(num) else {
                    break;
                };
                for (row, of_band) in total.iter_mut().zip(band) {
                    for (t, b) in row.iter_mut().zip(of_band) {
                        *t += *b * *w;
                    }
                }
            }
        }
    }

    /// The matrices after the last k-point, with their angular momenta.
    pub fn finish(self) -> Vec<(usize, Matrix)> {
        self.shells.into_iter().zip(self.total).collect()
    }
}

fn factorial(n: i32) -> i32 {
    (1..=n).product()
}

/// `d_matrix`: the element `d^l_{m n}(β)` of Wigner's matrix.
fn small_d(l: i32, m: i32, n: i32, b: f64) -> f64 {
    let mut sum = 0.0;
    let f1 = f64::from(factorial(l + m) * factorial(l - m)) / f64::from(factorial(l + n) * factorial(l - n));
    for t in 0..=2 * l {
        if l - m - t >= 0 && l - n - t >= 0 && t + n + m >= 0 {
            let f2 = f64::from(factorial(l + n) * factorial(l - n))
                / f64::from(factorial(l - m - t) * factorial(m + n + t) * factorial(l - n - t) * factorial(t));
            let f3 = if 2 * l - m - n - 2 * t == 0 {
                1.0
            } else {
                (b / 2.0).sin().powi(2 * l - m - n - 2 * t)
            };
            let f4 = if 2 * t + n + m == 0 {
                1.0
            } else {
                (b / 2.0).cos().powi(2 * t + n + m)
            };
            let sign = if (l - m - t) % 2 == 0 { 1.0 } else { -1.0 };
            sum += sign * f2 * f3 * f4;
        }
    }
    f1.sqrt() * sum
}

/// `dmat`: the matrix of a rotation with the Euler angles `a`, `b`, `c` among the harmonics of `l`; with
/// `improper` the factor of the inversion.
fn wigner(l: usize, a: f64, b: f64, c: f64, improper: bool) -> Matrix {
    let li = i32::try_from(l).unwrap_or(0);
    let mut dd = zero(l);
    for m in -li..=li {
        for n in -li..=li {
            let dm = small_d(li, m, n, b);
            let phases = Complex64::new(0.0, f64::from(n) * a).exp() * Complex64::new(0.0, f64::from(m) * c).exp();
            let sign = if improper && l % 2 == 1 { -1.0 } else { 1.0 };
            dd[(li + m).unsigned_abs() as usize][(li + n).unsigned_abs() as usize] = phases * sign * dm;
        }
    }
    dd
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// `Euler`: the Euler angles of a proper rotation, from the images of the y and the z axis (its second and
/// third column).
fn euler(r: &M3) -> (f64, f64, f64) {
    let pi = (-1.0f64).acos();
    let (y, z) = ([0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let yyy = [r[0][1], r[1][1], r[2][1]];
    let zz = [r[0][2], r[1][2], r[2][2]];
    let mut yy = cross(z, zz);
    let norm = dot(yy, yy).sqrt();
    let (mut a, b, mut c);
    if norm < 1.0e-10 {
        let d = dot(y, yyy);
        a = if d.abs() > 1.0 { (d / d.abs()).acos() } else { d.acos() };
        if dot(z, zz) > 0.0 {
            c = 0.0;
            b = 0.0;
            if yyy[0] > 0.0 {
                a = 2.0 * pi - a;
            }
        } else {
            c = a;
            a = 0.0;
            b = pi;
            if yyy[0] < 0.0 {
                c = 2.0 * pi - c;
            }
        }
    } else {
        for v in &mut yy {
            *v /= norm;
        }
        let clamp = |x: f64| if x.abs() > 1.0 { x / x.abs() } else { x };
        let (aa, bb, cc) = (clamp(dot(y, yy)), clamp(dot(z, zz)), clamp(dot(yy, yyy)));
        b = bb.acos();
        a = aa.acos();
        c = cc.acos();
        if yy[0] > 0.0 {
            a = 2.0 * pi - a;
        }
        if dot(cross(yy, yyy), zz) < 0.0 {
            c = 2.0 * pi - c;
        }
    }
    (a, b, c)
}

/// `INVERSSYMDEF`.
fn inverse(a: &M3) -> M3 {
    let det = a[0][0] * a[1][1] * a[2][2] + a[0][1] * a[1][2] * a[2][0] + a[0][2] * a[1][0] * a[2][1]
        - a[2][0] * a[1][1] * a[0][2]
        - a[0][0] * a[2][1] * a[1][2]
        - a[1][0] * a[0][1] * a[2][2];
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
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut sum = 0.0;
            for k in 0..3 {
                sum += a[i][k] * b[k][j];
            }
            out[i][j] = sum;
        }
    }
    out
}

/// `Tᵀ X T*`.
fn transformed(t: &Matrix, x: &Matrix) -> Matrix {
    let n = x.len();
    let mut out = vec![vec![Complex64::default(); n]; n];
    for i in 0..n {
        for j in 0..n {
            let mut sum = Complex64::default();
            for k in 0..n {
                for l in 0..n {
                    sum += t[k][i] * x[k][l] * t[l][j].conj();
                }
            }
            out[i][j] = sum;
        }
    }
    out
}

/// The matrices of the symmetry operations among the harmonics of `l = 1, 2, 3` (`rotmat_angular`).
#[derive(Debug, Clone, PartialEq)]
pub struct Rotations {
    /// `[l - 1][operation]`.
    matrices: [Vec<Matrix>; 3],
}

impl Rotations {
    /// From the operations of the struct file and the lattice.
    pub fn new(structure: &Structure, geometry: &Geometry) -> Self {
        let back = inverse(&geometry.br1);
        let mut matrices = [Vec::new(), Vec::new(), Vec::new()];
        for op in &structure.operations {
            let mut sym = [[0.0; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    sym[i][j] = f64::from(op.rotation[j][i]);
                }
            }
            sym = product(&sym, &back);
            sym = product(&geometry.br1, &sym);
            let dd = sym[0][0] * (sym[1][1] * sym[2][2] - sym[2][1] * sym[1][2])
                - sym[0][1] * (sym[1][0] * sym[2][2] - sym[2][0] * sym[1][2])
                + sym[0][2] * (sym[1][0] * sym[2][1] - sym[1][1] * sym[2][0]);
            if dd < 0.0 {
                for row in &mut sym {
                    for v in row.iter_mut() {
                        *v = -*v;
                    }
                }
            }
            let (a, b, c) = euler(&sym);
            for l in 1..=3 {
                matrices[l - 1].push(wigner(l, a, b, c, dd < -0.5));
            }
        }
        Self { matrices }
    }

    /// `SYMMETRIZATION` and `ADDTINV`: the matrix `raw` of the shell `l`, summed in the local coordinates given
    /// by `rotloc`, averaged over the operations `fixing` (their numbers from zero, and whether they are
    /// without a translation) and with its time-reversed image.
    pub fn symmetrized(&self, l: usize, raw: &Matrix, rotloc: &M3, fixing: &[(usize, bool)]) -> Matrix {
        let n = 2 * l + 1;
        // local to global
        let (a, b, c) = euler(&inverse(rotloc));
        let global = transformed(&wigner(l, a, b, c, false), raw);
        let mut sum = zero(l);
        let mut used = 0u32;
        for &(op, plain) in fixing {
            if l == 1 && !plain {
                continue;
            }
            used += 1;
            let mat = &self.matrices[l - 1][op];
            for i in 0..n {
                for j in 0..n {
                    let mut s = Complex64::default();
                    for k in 0..n {
                        for m in 0..n {
                            let ss = mat[k][i] * mat[m][j].conj();
                            s += ss * global[k][m];
                        }
                    }
                    sum[i][j] += s;
                }
            }
        }
        for row in &mut sum {
            for v in row.iter_mut() {
                *v /= f64::from(used);
            }
        }
        // global to local
        let (a, b, c) = euler(rotloc);
        let mut local = transformed(&wigner(l, a, b, c, false), &sum);
        // time inversion: (-1)^(m + m') conj(n(-m, -m'))
        let mut reversed = zero(l);
        for i in 0..n {
            for j in 0..n {
                let sign = if (i + j) % 2 == 0 { 1.0 } else { -1.0 };
                reversed[i][j] = local[n - 1 - i][n - 1 - j].conj() * sign;
            }
        }
        for i in 0..n {
            for j in 0..n {
                local[i][j] = (local[i][j] + reversed[i][j]) / 2.0;
            }
        }
        local
    }
}

/// The lines of `case.scf2` for one matrix.
pub fn record(l: usize, m: &Matrix) -> String {
    let mut w = format!("\n Density matrix      block, real part.  L={l:2}\n");
    let rows = |part: fn(&Complex64) -> f64, w: &mut String| {
        for row in m {
            w.push_str("       ");
            for v in row {
                w.push_str(&fixed_or_stars(part(v), 9, 5));
            }
            w.push('\n');
        }
    };
    rows(|v| v.re, &mut w);
    w.push_str(" Density matrix, imag part\n");
    rows(|v| v.im, &mut w);
    w
}

/// The part of `case.dmatup` or `case.dmatdn` for one matrix of inequivalent atom `number` (from one).
pub fn file(number: usize, l: usize, m: &Matrix) -> String {
    let mut w = format!("{number:5} atom density matrix\n");
    let _ = writeln!(
        w,
        "{l:5}{}{}{} L, Lx,Ly,Lz in global orthogonal system",
        fixed_or_stars(0.0, 10, 6),
        fixed_or_stars(0.0, 10, 6),
        fixed_or_stars(0.0, 10, 6)
    );
    for row in m {
        for (k, v) in row.iter().enumerate() {
            let _ = write!(w, "{}{}  ", scientific(v.re, 20, 12), scientific(v.im, 20, 12));
            if k % 2 == 1 || k + 1 == row.len() {
                w.truncate(w.trim_end_matches(' ').len());
                w.push('\n');
            }
        }
    }
    w
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_shells_are_read_from_the_second_line_on() {
        let text = "-12.      Emin\n 2   atoms\n 1  1  2   atom, number of L, L\n 3  2  3 1\n 0 0\n";
        assert_eq!(shells(text, 3).expect("file"), vec![vec![2], vec![], vec![1, 3]]);
        assert!(shells(text, 2).is_err());
        assert!(shells("-12.\n 1\n 1 1 0\n", 1).is_err());
        assert!(shells("-12.\n 1\n 1 2 2\n", 1).is_err());
    }

    #[test]
    fn the_rotation_matrices_are_unitary_and_the_identity_is_one() {
        let one = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        assert_eq!(euler(&one), (0.0, 0.0, 0.0));
        for l in 1..=3 {
            let d = wigner(l, 0.0, 0.0, 0.0, false);
            for (i, row) in d.iter().enumerate() {
                for (j, v) in row.iter().enumerate() {
                    assert!((v - Complex64::new(f64::from(u8::from(i == j)), 0.0)).norm() < 1e-15);
                }
            }
            // a rotation about a tilted axis
            let (s, c) = (0.3f64.sin(), 0.3f64.cos());
            let r = product(
                &[[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]],
                &[[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]],
            );
            let (a, b, g) = euler(&r);
            let d = wigner(l, a, b, g, false);
            let n = 2 * l + 1;
            for i in 0..n {
                for j in 0..n {
                    let sum: Complex64 = (0..n).map(|k| d[i][k] * d[j][k].conj()).sum();
                    assert!(
                        (sum - Complex64::new(f64::from(u8::from(i == j)), 0.0)).norm() < 1e-13,
                        "{l} {i} {j}"
                    );
                }
            }
        }
    }

    #[test]
    fn the_time_reversed_average_removes_the_orbital_moment_and_keeps_the_trace() {
        let rotations = Rotations {
            matrices: [vec![wigner(1, 0.0, 0.0, 0.0, false)], Vec::new(), Vec::new()],
        };
        let one = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let mut raw = zero(1);
        raw[0][0] = Complex64::new(0.2, 0.0);
        raw[1][1] = Complex64::new(0.5, 0.0);
        raw[2][2] = Complex64::new(0.8, 0.0);
        let m = rotations.symmetrized(1, &raw, &one, &[(0, true)]);
        assert!(
            (m[0][0].re - 0.5).abs() < 1e-15 && (m[2][2].re - 0.5).abs() < 1e-15 && (m[1][1].re - 0.5).abs() < 1e-15
        );
        let text = file(2, 1, &m);
        assert!(
            text.starts_with("    2 atom density matrix\n    1  0.000000  0.000000  0.000000 L, Lx,Ly,Lz in global")
        );
        assert_eq!(text.lines().count(), 2 + 3 * 2);
        assert!(record(1, &m).contains(" Density matrix      block, real part.  L= 1\n         0.50000"));
    }
}
