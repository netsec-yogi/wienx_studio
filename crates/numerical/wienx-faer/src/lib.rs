//! Linear-algebra backend built on [faer](https://crates.io/crates/faer), a pure-Rust library.
//!
//! It needs nothing from the system, so a build that uses it is self-contained. The generalized
//! problem is reduced with the Cholesky factor of `S`, as LAPACK does.

pub mod interval;

pub use faer::Par;

use faer::linalg::solvers::Solve;
use faer::{c64, Mat, MatRef, Side};
use wienx_linear_algebra::reference::check_hermitian;
use wienx_linear_algebra::{Backend, Complex64, Eigen, Error, Matrix, Result};

/// The backend. faer uses the global thread pool of rayon.
#[derive(Debug, Clone, Copy, Default)]
pub struct Faer;

fn to_faer(m: &Matrix) -> Mat<c64> {
    Mat::from_fn(m.rows(), m.columns(), |i, j| m[(i, j)])
}

fn from_faer(m: MatRef<'_, c64>) -> Matrix {
    Matrix::from_fn(m.nrows(), m.ncols(), |i, j| m[(i, j)])
}

fn factor(s: &Matrix) -> Result<Mat<c64>> {
    check_hermitian(s)?;
    let llt = to_faer(s).llt(Side::Lower).map_err(|e| match e {
        faer::linalg::cholesky::llt::factor::LltError::NonPositivePivot { index } => Error::NotPositiveDefinite {
            column: index,
            pivot: 0.0,
        },
    })?;
    let l = llt.L();
    Ok(Mat::from_fn(l.nrows(), l.ncols(), |i, j| {
        if i >= j {
            l[(i, j)]
        } else {
            Complex64::new(0.0, 0.0)
        }
    }))
}

fn eigen(a: MatRef<'_, c64>) -> Result<(Vec<f64>, Mat<c64>)> {
    let e = a.self_adjoint_eigen(Side::Lower).map_err(|_| Error::NoConvergence {
        sweeps: 0,
        off: f64::NAN,
    })?;
    let s = e.S().column_vector();
    Ok(((0..s.nrows()).map(|i| s[i].re).collect(), e.U().to_owned()))
}

impl Backend for Faer {
    fn name(&self) -> &'static str {
        "faer (pure Rust)"
    }

    fn hermitian_eigen(&self, a: &Matrix) -> Result<Eigen> {
        check_hermitian(a)?;
        let (values, vectors) = eigen(to_faer(a).as_ref())?;
        Ok(Eigen {
            values,
            vectors: from_faer(vectors.as_ref()),
        })
    }

    fn generalized_hermitian_eigen(&self, h: &Matrix, s: &Matrix) -> Result<Eigen> {
        check_hermitian(h)?;
        if s.rows() != h.rows() {
            return Err(Error::Shape(format!(
                "H is {0}×{0} but S is {1}×{1}",
                h.rows(),
                s.rows()
            )));
        }
        let l = factor(s)?;
        // L⁻¹ H, its adjoint H L⁻ᴴ, and L⁻¹ of that.
        let mut x = to_faer(h);
        l.solve_lower_triangular_in_place(x.as_mut());
        let mut reduced = x.adjoint().to_owned();
        l.solve_lower_triangular_in_place(reduced.as_mut());
        let (values, mut vectors) = eigen(reduced.as_ref())?;
        l.adjoint().solve_upper_triangular_in_place(vectors.as_mut());
        Ok(Eigen {
            values,
            vectors: from_faer(vectors.as_ref()),
        })
    }

    fn cholesky(&self, a: &Matrix) -> Result<Matrix> {
        Ok(from_faer(factor(a)?.as_ref()))
    }

    fn solve(&self, a: &Matrix, b: &Matrix) -> Result<Matrix> {
        let n = a.rows();
        if a.columns() != n || b.rows() != n {
            return Err(Error::Shape(format!(
                "A is {}×{}, B is {}×{}",
                a.rows(),
                a.columns(),
                b.rows(),
                b.columns()
            )));
        }
        let lu = to_faer(a).partial_piv_lu();
        // Same rule as the reference backend: a pivot at rounding level means singular.
        let scale = a.max_abs();
        let u = lu.U();
        if let Some(k) = (0..n).find(|&k| u[(k, k)].norm() <= f64::EPSILON * scale || scale == 0.0) {
            return Err(Error::Singular(k));
        }
        Ok(from_faer(lu.solve(to_faer(b)).as_ref()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use wienx_linear_algebra::verify;

    #[test]
    fn passes_the_checks_every_backend_must_pass() {
        for check in verify::run(&Faer) {
            assert!(
                check.passed(),
                "{}: {:e} > {:e}",
                check.id,
                check.measured,
                check.tolerance
            );
        }
    }

    #[test]
    fn reports_bad_input() {
        let indefinite = Matrix::from_fn(2, 2, |i, j| Complex64::new(if i == j { -1.0 } else { 0.0 }, 0.0));
        assert!(matches!(
            Faer.cholesky(&indefinite),
            Err(Error::NotPositiveDefinite { column: 0, .. })
        ));
        assert!(matches!(
            Faer.generalized_hermitian_eigen(&Matrix::identity(2), &indefinite),
            Err(Error::NotPositiveDefinite { .. })
        ));
        assert!(matches!(
            Faer.solve(&Matrix::zeros(2, 2), &Matrix::identity(2)),
            Err(Error::Singular(_))
        ));
        assert!(matches!(
            Faer.hermitian_eigen(&Matrix::zeros(2, 3)),
            Err(Error::Shape(_))
        ));
    }
}
