//! Dense complex linear algebra behind one contract.
//!
//! Scientific code calls the [`Backend`] trait and never a library directly, so the library can
//! be exchanged. [`Reference`] is a small, dependency-free implementation meant to be obviously
//! correct rather than fast; it is the yardstick for optimised backends (LAPACK and others),
//! which live in their own crates (`wienx-faer`, `wienx-lapack`).
//!
//! [`interval`] is a second dependency-free solver, for the eigenvalues in an energy window only and for real as
//! well as complex matrices: the method `lapw1` of WIEN2k uses (bisection and inverse iteration).
//!
//! Matrices are stored column by column, as LAPACK expects.

pub mod interval;
pub mod reference;
pub mod verify;

pub use num_complex::Complex64;
pub use reference::Reference;

/// Dense matrix in column-major order.
#[derive(Debug, Clone, PartialEq)]
pub struct Matrix {
    rows: usize,
    columns: usize,
    data: Vec<Complex64>,
}

impl Matrix {
    /// Matrix of zeros.
    pub fn zeros(rows: usize, columns: usize) -> Self {
        Self {
            rows,
            columns,
            data: vec![Complex64::new(0.0, 0.0); rows * columns],
        }
    }

    /// Identity matrix.
    pub fn identity(n: usize) -> Self {
        Self::from_fn(n, n, |i, j| Complex64::new(if i == j { 1.0 } else { 0.0 }, 0.0))
    }

    /// Matrix with elements `f(row, column)`.
    pub fn from_fn(rows: usize, columns: usize, f: impl Fn(usize, usize) -> Complex64) -> Self {
        let mut m = Self::zeros(rows, columns);
        for j in 0..columns {
            for i in 0..rows {
                m.data[i + j * rows] = f(i, j);
            }
        }
        m
    }

    /// Matrix from its elements in column-major order.
    ///
    /// # Errors
    /// If the number of elements is not `rows * columns`.
    pub fn from_column_major(rows: usize, columns: usize, data: Vec<Complex64>) -> Result<Self> {
        if data.len() != rows * columns {
            return Err(Error::Shape(format!(
                "{} elements for a {rows}×{columns} matrix",
                data.len()
            )));
        }
        Ok(Self { rows, columns, data })
    }

    /// Elements in column-major order.
    pub fn as_slice(&self) -> &[Complex64] {
        &self.data
    }

    /// The elements in column-major order, giving up the matrix.
    pub fn into_column_major(self) -> Vec<Complex64> {
        self.data
    }

    /// Number of rows.
    pub fn rows(&self) -> usize {
        self.rows
    }

    /// Number of columns.
    pub fn columns(&self) -> usize {
        self.columns
    }

    /// Conjugate transpose.
    pub fn adjoint(&self) -> Self {
        Self::from_fn(self.columns, self.rows, |i, j| self[(j, i)].conj())
    }

    /// Product `self · other`.
    ///
    /// # Errors
    /// If the shapes do not fit.
    pub fn multiply(&self, other: &Self) -> Result<Self> {
        if self.columns != other.rows {
            return Err(Error::Shape(format!(
                "cannot multiply {}×{} by {}×{}",
                self.rows, self.columns, other.rows, other.columns
            )));
        }
        let mut out = Self::zeros(self.rows, other.columns);
        for j in 0..other.columns {
            for k in 0..self.columns {
                let b = other[(k, j)];
                for i in 0..self.rows {
                    out.data[i + j * self.rows] += self[(i, k)] * b;
                }
            }
        }
        Ok(out)
    }

    /// Largest absolute value of an element.
    pub fn max_abs(&self) -> f64 {
        self.data.iter().map(|x| x.norm()).fold(0.0, f64::max)
    }

    /// Largest absolute value of an element of `self − other`.
    ///
    /// # Panics
    /// If the shapes differ.
    pub fn max_difference(&self, other: &Self) -> f64 {
        assert_eq!((self.rows, self.columns), (other.rows, other.columns), "shapes differ");
        self.data
            .iter()
            .zip(&other.data)
            .map(|(a, b)| (a - b).norm())
            .fold(0.0, f64::max)
    }

    /// Largest deviation from being Hermitian, `max |a_ij − conj(a_ji)|`.
    pub fn hermiticity_defect(&self) -> f64 {
        if self.rows != self.columns {
            return f64::INFINITY;
        }
        self.max_difference(&self.adjoint())
    }
}

impl std::ops::Index<(usize, usize)> for Matrix {
    type Output = Complex64;
    fn index(&self, (i, j): (usize, usize)) -> &Complex64 {
        assert!(
            i < self.rows && j < self.columns,
            "index ({i}, {j}) outside {}×{}",
            self.rows,
            self.columns
        );
        &self.data[i + j * self.rows]
    }
}

impl std::ops::IndexMut<(usize, usize)> for Matrix {
    fn index_mut(&mut self, (i, j): (usize, usize)) -> &mut Complex64 {
        assert!(
            i < self.rows && j < self.columns,
            "index ({i}, {j}) outside {}×{}",
            self.rows,
            self.columns
        );
        &mut self.data[i + j * self.rows]
    }
}

/// Eigenvalues in ascending order with their eigenvectors as columns.
#[derive(Debug, Clone, PartialEq)]
pub struct Eigen {
    /// Eigenvalues, ascending.
    pub values: Vec<f64>,
    /// Column `k` belongs to `values[k]`.
    pub vectors: Matrix,
}

/// Failures of a linear-algebra operation.
#[derive(Debug, Clone, thiserror::Error, PartialEq)]
pub enum Error {
    /// Shapes do not fit the operation.
    #[error("shape mismatch: {0}")]
    Shape(String),
    /// A matrix that must be Hermitian is not.
    #[error("matrix is not Hermitian: largest deviation {0:e}")]
    NotHermitian(f64),
    /// A matrix that must be positive definite is not; the pivot of the given column failed.
    #[error("matrix is not positive definite (pivot {pivot:e} in column {column})")]
    NotPositiveDefinite {
        /// Zero-based column.
        column: usize,
        /// The pivot that was not positive.
        pivot: f64,
    },
    /// A matrix that must be regular is singular to working precision.
    #[error("matrix is singular to working precision (column {0})")]
    Singular(usize),
    /// An iteration did not converge.
    #[error("no convergence after {sweeps} sweeps; remaining off-diagonal norm {off:e}")]
    NoConvergence {
        /// Sweeps done.
        sweeps: usize,
        /// Remaining off-diagonal norm.
        off: f64,
    },
}

/// Result alias using [`Error`].
pub type Result<T> = std::result::Result<T, Error>;

/// The operations scientific code may ask of a linear-algebra library.
pub trait Backend: Send + Sync {
    /// Name shown in reports.
    fn name(&self) -> &'static str;

    /// Eigen-decomposition of a Hermitian matrix: `A V = V Λ`, `Vᴴ V = 1`.
    ///
    /// # Errors
    /// If `a` is not square or not Hermitian, or the method does not converge.
    fn hermitian_eigen(&self, a: &Matrix) -> Result<Eigen>;

    /// Generalized problem `H C = S C Λ` with Hermitian `H` and Hermitian positive definite `S`;
    /// the vectors satisfy `Cᴴ S C = 1`.
    ///
    /// # Errors
    /// As [`Backend::hermitian_eigen`], and if `s` is not positive definite.
    fn generalized_hermitian_eigen(&self, h: &Matrix, s: &Matrix) -> Result<Eigen>;

    /// Lower triangular `L` with `A = L Lᴴ`.
    ///
    /// # Errors
    /// If `a` is not Hermitian positive definite.
    fn cholesky(&self, a: &Matrix) -> Result<Matrix>;

    /// Solution `X` of `A X = B`.
    ///
    /// # Errors
    /// If the shapes do not fit or `a` is singular.
    fn solve(&self, a: &Matrix, b: &Matrix) -> Result<Matrix>;
}
