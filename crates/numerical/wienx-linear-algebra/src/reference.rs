//! Reference backend: textbook algorithms without external libraries.
//!
//! * Hermitian eigenproblem: cyclic Jacobi rotations (Golub and Van Loan, *Matrix Computations*,
//!   section 8.5, complex form). Slow, O(n³) per sweep, but accurate to rounding for every
//!   eigenvalue and with orthogonal vectors by construction.
//! * Generalized problem: Cholesky factor of S, reduction to standard form, back-substitution.
//! * Linear systems: LU decomposition with partial pivoting.

use crate::{Backend, Complex64, Eigen, Error, Matrix, Result};

/// The dependency-free reference backend.
#[derive(Debug, Clone, Copy, Default)]
pub struct Reference;

/// Relative deviation from Hermiticity that is still accepted as rounding.
const HERMITIAN_TOLERANCE: f64 = 1e-12;
const MAX_SWEEPS: usize = 80;

/// Error unless `a` is square and Hermitian to rounding. Backends share this check so that they
/// accept the same input.
pub fn check_hermitian(a: &Matrix) -> Result<()> {
    if a.rows() != a.columns() {
        return Err(Error::Shape(format!(
            "a {}×{} matrix is not square",
            a.rows(),
            a.columns()
        )));
    }
    let defect = a.hermiticity_defect();
    if defect > HERMITIAN_TOLERANCE * a.max_abs().max(f64::MIN_POSITIVE) {
        return Err(Error::NotHermitian(defect));
    }
    Ok(())
}

/// Solve `L Y = B` for lower triangular `L`.
fn forward(l: &Matrix, b: &Matrix) -> Matrix {
    let mut y = b.clone();
    for j in 0..b.columns() {
        for i in 0..l.rows() {
            let mut sum = y[(i, j)];
            for k in 0..i {
                sum -= l[(i, k)] * y[(k, j)];
            }
            y[(i, j)] = sum / l[(i, i)];
        }
    }
    y
}

/// Solve `Lᴴ X = B` for lower triangular `L`.
fn backward_adjoint(l: &Matrix, b: &Matrix) -> Matrix {
    let mut x = b.clone();
    for j in 0..b.columns() {
        for i in (0..l.rows()).rev() {
            let mut sum = x[(i, j)];
            for k in i + 1..l.rows() {
                sum -= l[(k, i)].conj() * x[(k, j)];
            }
            x[(i, j)] = sum / l[(i, i)].conj();
        }
    }
    x
}

impl Backend for Reference {
    fn name(&self) -> &'static str {
        "WienX reference (pure Rust, Jacobi)"
    }

    fn hermitian_eigen(&self, a: &Matrix) -> Result<Eigen> {
        check_hermitian(a)?;
        let n = a.rows();
        // Work on the exactly Hermitian part.
        let mut m = Matrix::from_fn(n, n, |i, j| (a[(i, j)] + a[(j, i)].conj()) * 0.5);
        let mut v = Matrix::identity(n);
        let scale = m.max_abs();
        let off_norm = |m: &Matrix| -> f64 {
            let mut s = 0.0;
            for j in 0..n {
                for i in 0..j {
                    s += m[(i, j)].norm_sqr();
                }
            }
            s.sqrt()
        };
        let mut sweeps = 0;
        loop {
            let off = off_norm(&m);
            if off <= f64::EPSILON * scale {
                break;
            }
            if sweeps == MAX_SWEEPS {
                return Err(Error::NoConvergence { sweeps, off });
            }
            sweeps += 1;
            for p in 0..n {
                for q in p + 1..n {
                    let apq = m[(p, q)];
                    let size = apq.norm();
                    if size <= f64::MIN_POSITIVE {
                        continue;
                    }
                    // Rotation that zeroes element (p, q): columns p, q are combined with
                    // cos, sin·phase, where phase removes the complex argument of a_pq.
                    let phase = apq / size;
                    let theta = (m[(q, q)].re - m[(p, p)].re) / (2.0 * size);
                    let t = theta.signum() / (theta.abs() + theta.hypot(1.0));
                    let t = if theta == 0.0 { 1.0 } else { t };
                    let c = 1.0 / t.hypot(1.0);
                    let s = t * c;
                    for k in 0..n {
                        let (kp, kq) = (m[(k, p)], m[(k, q)]);
                        m[(k, p)] = kp * c - kq * phase.conj() * s;
                        m[(k, q)] = kp * phase * s + kq * c;
                        let (vp, vq) = (v[(k, p)], v[(k, q)]);
                        v[(k, p)] = vp * c - vq * phase.conj() * s;
                        v[(k, q)] = vp * phase * s + vq * c;
                    }
                    for k in 0..n {
                        let (pk, qk) = (m[(p, k)], m[(q, k)]);
                        m[(p, k)] = pk * c - qk * phase * s;
                        m[(q, k)] = pk * phase.conj() * s + qk * c;
                    }
                    m[(p, q)] = Complex64::new(0.0, 0.0);
                    m[(q, p)] = Complex64::new(0.0, 0.0);
                }
            }
        }
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&i, &j| m[(i, i)].re.total_cmp(&m[(j, j)].re));
        Ok(Eigen {
            values: order.iter().map(|&i| m[(i, i)].re).collect(),
            vectors: Matrix::from_fn(n, n, |i, j| v[(i, order[j])]),
        })
    }

    fn generalized_hermitian_eigen(&self, h: &Matrix, s: &Matrix) -> Result<Eigen> {
        check_hermitian(h)?;
        if h.rows() != s.rows() || h.columns() != s.columns() {
            return Err(Error::Shape(format!(
                "H is {}×{} but S is {}×{}",
                h.rows(),
                h.columns(),
                s.rows(),
                s.columns()
            )));
        }
        let l = self.cholesky(s)?;
        // A = L⁻¹ H L⁻ᴴ; then A y = λ y and C = L⁻ᴴ Y.
        let half = forward(&l, h);
        let a = forward(&l, &half.adjoint());
        let standard = self.hermitian_eigen(&Matrix::from_fn(a.rows(), a.columns(), |i, j| {
            (a[(i, j)] + a[(j, i)].conj()) * 0.5
        }))?;
        Ok(Eigen {
            values: standard.values,
            vectors: backward_adjoint(&l, &standard.vectors),
        })
    }

    fn cholesky(&self, a: &Matrix) -> Result<Matrix> {
        check_hermitian(a)?;
        let n = a.rows();
        let mut l = Matrix::zeros(n, n);
        for j in 0..n {
            let mut d = a[(j, j)].re;
            for k in 0..j {
                d -= l[(j, k)].norm_sqr();
            }
            if d.is_nan() || d <= 0.0 {
                return Err(Error::NotPositiveDefinite { column: j, pivot: d });
            }
            let d = d.sqrt();
            l[(j, j)] = Complex64::new(d, 0.0);
            for i in j + 1..n {
                let mut sum = a[(i, j)];
                for k in 0..j {
                    sum -= l[(i, k)] * l[(j, k)].conj();
                }
                l[(i, j)] = sum / d;
            }
        }
        Ok(l)
    }

    fn solve(&self, a: &Matrix, b: &Matrix) -> Result<Matrix> {
        let n = a.rows();
        if a.columns() != n || b.rows() != n {
            return Err(Error::Shape(format!(
                "cannot solve with a {}×{} matrix and a right-hand side of {} rows",
                a.rows(),
                a.columns(),
                b.rows()
            )));
        }
        let (mut lu, mut x) = (a.clone(), b.clone());
        let scale = a.max_abs();
        for k in 0..n {
            let pivot = (k..n)
                .max_by(|&i, &j| lu[(i, k)].norm().total_cmp(&lu[(j, k)].norm()))
                .unwrap_or(k);
            if lu[(pivot, k)].norm() <= f64::EPSILON * scale || scale == 0.0 {
                return Err(Error::Singular(k));
            }
            if pivot != k {
                for j in 0..n {
                    let t = lu[(k, j)];
                    lu[(k, j)] = lu[(pivot, j)];
                    lu[(pivot, j)] = t;
                }
                for j in 0..x.columns() {
                    let t = x[(k, j)];
                    x[(k, j)] = x[(pivot, j)];
                    x[(pivot, j)] = t;
                }
            }
            for i in k + 1..n {
                let f = lu[(i, k)] / lu[(k, k)];
                lu[(i, k)] = f;
                for j in k + 1..n {
                    let u = lu[(k, j)];
                    lu[(i, j)] -= f * u;
                }
                for j in 0..x.columns() {
                    let u = x[(k, j)];
                    x[(i, j)] -= f * u;
                }
            }
        }
        for j in 0..x.columns() {
            for i in (0..n).rev() {
                let mut sum = x[(i, j)];
                for k in i + 1..n {
                    sum -= lu[(i, k)] * x[(k, j)];
                }
                x[(i, j)] = sum / lu[(i, i)];
            }
        }
        Ok(x)
    }
}
