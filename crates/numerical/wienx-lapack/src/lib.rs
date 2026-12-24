//! LAPACK backend: the divide-and-conquer drivers of the OpenBLAS installed on the system.
//!
//! This is the only crate of the workspace with `unsafe` code. Each call passes pointers to
//! buffers whose sizes are computed from the same `n` that LAPACK is given, with workspace sizes
//! obtained from LAPACK's own query; that is the whole safety argument, repeated at each block.

use std::ffi::{c_char, c_int};
use wienx_linear_algebra::reference::check_hermitian;
use wienx_linear_algebra::{Backend, Complex64, Eigen, Error, Matrix, Result};

// Fortran calling convention of gfortran: every argument by reference, and the length of each
// character argument appended by value.
extern "C" {
    fn zheevd_(
        jobz: *const c_char,
        uplo: *const c_char,
        n: *const c_int,
        a: *mut Complex64,
        lda: *const c_int,
        w: *mut f64,
        work: *mut Complex64,
        lwork: *const c_int,
        rwork: *mut f64,
        lrwork: *const c_int,
        iwork: *mut c_int,
        liwork: *const c_int,
        info: *mut c_int,
        jobz_len: usize,
        uplo_len: usize,
    );
    fn zhegvd_(
        itype: *const c_int,
        jobz: *const c_char,
        uplo: *const c_char,
        n: *const c_int,
        a: *mut Complex64,
        lda: *const c_int,
        b: *mut Complex64,
        ldb: *const c_int,
        w: *mut f64,
        work: *mut Complex64,
        lwork: *const c_int,
        rwork: *mut f64,
        lrwork: *const c_int,
        iwork: *mut c_int,
        liwork: *const c_int,
        info: *mut c_int,
        jobz_len: usize,
        uplo_len: usize,
    );
    fn zpotrf_(
        uplo: *const c_char,
        n: *const c_int,
        a: *mut Complex64,
        lda: *const c_int,
        info: *mut c_int,
        uplo_len: usize,
    );
    fn zgesv_(
        n: *const c_int,
        nrhs: *const c_int,
        a: *mut Complex64,
        lda: *const c_int,
        ipiv: *mut c_int,
        b: *mut Complex64,
        ldb: *const c_int,
        info: *mut c_int,
    );
}

const VECTORS: c_char = b'V' as c_char;
const LOWER: c_char = b'L' as c_char;

/// The backend. It has no state; OpenBLAS decides the number of threads (`OPENBLAS_NUM_THREADS`).
#[derive(Debug, Clone, Copy, Default)]
pub struct Lapack;

fn dimension(n: usize) -> Result<c_int> {
    c_int::try_from(n).map_err(|_| Error::Shape(format!("dimension {n} is too large for LAPACK with 32-bit integers")))
}

fn failed(routine: &str, info: c_int) -> Error {
    Error::Shape(format!("{routine} reports info = {info}"))
}

/// Workspace sizes for the eigenvalue drivers, as their queries returned them.
fn workspaces(work: Complex64, rwork: f64, iwork: c_int) -> (Vec<Complex64>, Vec<f64>, Vec<c_int>) {
    let zero = Complex64::new(0.0, 0.0);
    (
        vec![zero; (work.re as usize).max(1)],
        vec![0.0; (rwork as usize).max(1)],
        vec![0; (iwork.max(1)) as usize],
    )
}

impl Lapack {
    /// `ZHEEVD` or, with `s`, `ZHEGVD` of type 1.
    fn eigen(a: &Matrix, s: Option<&Matrix>) -> Result<Eigen> {
        check_hermitian(a)?;
        let n = a.rows();
        if let Some(s) = s {
            check_hermitian(s)?;
            if s.rows() != n {
                return Err(Error::Shape(format!(
                    "H is {n}×{n} but S is {}×{}",
                    s.rows(),
                    s.columns()
                )));
            }
        }
        if n == 0 {
            return Ok(Eigen {
                values: Vec::new(),
                vectors: Matrix::zeros(0, 0),
            });
        }
        let ni = dimension(n)?;
        let mut av = a.as_slice().to_vec();
        let mut bv = s.map(|s| s.as_slice().to_vec());
        let mut w = vec![0.0; n];
        let (itype, query): (c_int, c_int) = (1, -1);
        let mut info: c_int = 0;
        let mut call =
            |work: &mut [Complex64], rwork: &mut [f64], iwork: &mut [c_int], sizes: Option<(c_int, c_int, c_int)>| {
                let (lwork, lrwork, liwork) = sizes.unwrap_or((query, query, query));
                // SAFETY: `av` (and `bv`) hold n·n elements and `w` n, as LAPACK is told through `ni`.
                // In a query (sizes -1) LAPACK writes only the first element of each workspace, and
                // each has at least one; otherwise the lengths passed are the lengths of the slices.
                unsafe {
                    match bv.as_mut() {
                        Some(b) => zhegvd_(
                            &itype,
                            &VECTORS,
                            &LOWER,
                            &ni,
                            av.as_mut_ptr(),
                            &ni,
                            b.as_mut_ptr(),
                            &ni,
                            w.as_mut_ptr(),
                            work.as_mut_ptr(),
                            &lwork,
                            rwork.as_mut_ptr(),
                            &lrwork,
                            iwork.as_mut_ptr(),
                            &liwork,
                            &mut info,
                            1,
                            1,
                        ),
                        None => zheevd_(
                            &VECTORS,
                            &LOWER,
                            &ni,
                            av.as_mut_ptr(),
                            &ni,
                            w.as_mut_ptr(),
                            work.as_mut_ptr(),
                            &lwork,
                            rwork.as_mut_ptr(),
                            &lrwork,
                            iwork.as_mut_ptr(),
                            &liwork,
                            &mut info,
                            1,
                            1,
                        ),
                    }
                }
            };
        let (mut work1, mut rwork1, mut iwork1) = ([Complex64::new(0.0, 0.0)], [0.0], [0]);
        call(&mut work1, &mut rwork1, &mut iwork1, None);
        let (mut work, mut rwork, mut iwork) = workspaces(work1[0], rwork1[0], iwork1[0]);
        let sizes = (dimension(work.len())?, dimension(rwork.len())?, dimension(iwork.len())?);
        call(&mut work, &mut rwork, &mut iwork, Some(sizes));
        let routine = if s.is_some() { "ZHEGVD" } else { "ZHEEVD" };
        match info {
            0 => Ok(Eigen {
                values: w,
                vectors: Matrix::from_column_major(n, n, av)?,
            }),
            i if i > ni => Err(Error::NotPositiveDefinite {
                column: (i - ni - 1) as usize,
                pivot: 0.0,
            }),
            i if i > 0 => Err(Error::NoConvergence {
                sweeps: 0,
                off: f64::from(i),
            }),
            i => Err(failed(routine, i)),
        }
    }
}

impl Backend for Lapack {
    fn name(&self) -> &'static str {
        "LAPACK (OpenBLAS)"
    }

    fn hermitian_eigen(&self, a: &Matrix) -> Result<Eigen> {
        Self::eigen(a, None)
    }

    fn generalized_hermitian_eigen(&self, h: &Matrix, s: &Matrix) -> Result<Eigen> {
        Self::eigen(h, Some(s))
    }

    fn cholesky(&self, a: &Matrix) -> Result<Matrix> {
        check_hermitian(a)?;
        let n = a.rows();
        let ni = dimension(n)?;
        let mut l = a.as_slice().to_vec();
        let mut info: c_int = 0;
        if n > 0 {
            // SAFETY: `l` holds n·n elements with leading dimension n.
            unsafe { zpotrf_(&LOWER, &ni, l.as_mut_ptr(), &ni, &mut info, 1) };
        }
        match info {
            0 => {
                // LAPACK leaves the upper triangle as it was.
                for j in 1..n {
                    l[j * n..j * n + j].fill(Complex64::new(0.0, 0.0));
                }
                Matrix::from_column_major(n, n, l)
            }
            i if i > 0 => Err(Error::NotPositiveDefinite {
                column: (i - 1) as usize,
                pivot: 0.0,
            }),
            i => Err(failed("ZPOTRF", i)),
        }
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
        if n == 0 || b.columns() == 0 {
            return Ok(b.clone());
        }
        let (ni, nrhs) = (dimension(n)?, dimension(b.columns())?);
        let (mut lu, mut x) = (a.as_slice().to_vec(), b.as_slice().to_vec());
        let mut pivots = vec![0 as c_int; n];
        let mut info: c_int = 0;
        // SAFETY: `lu` holds n·n elements, `x` n·nrhs, `pivots` n, all with leading dimension n.
        unsafe {
            zgesv_(
                &ni,
                &nrhs,
                lu.as_mut_ptr(),
                &ni,
                pivots.as_mut_ptr(),
                x.as_mut_ptr(),
                &ni,
                &mut info,
            )
        };
        match info {
            0 => Matrix::from_column_major(n, b.columns(), x),
            i if i > 0 => Err(Error::Singular((i - 1) as usize)),
            i => Err(failed("ZGESV", i)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use wienx_linear_algebra::verify;

    #[test]
    fn passes_the_checks_every_backend_must_pass() {
        for check in verify::run(&Lapack) {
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
            Lapack.cholesky(&indefinite),
            Err(Error::NotPositiveDefinite { column: 0, .. })
        ));
        assert!(matches!(
            Lapack.generalized_hermitian_eigen(&Matrix::identity(2), &indefinite),
            Err(Error::NotPositiveDefinite { .. })
        ));
        assert!(matches!(
            Lapack.solve(&Matrix::zeros(2, 2), &Matrix::identity(2)),
            Err(Error::Singular(_))
        ));
        assert!(matches!(
            Lapack.hermitian_eigen(&Matrix::zeros(2, 3)),
            Err(Error::Shape(_))
        ));
    }
}
