//! Checks every backend must pass, with the measured error of each.
//!
//! The checks rest on mathematical identities, not on another library: residuals of the
//! eigen-equations, orthonormality of eigenvectors, reconstruction of factorised matrices and a
//! matrix whose eigenvalues are known in closed form.

use crate::{Backend, Complex64, Matrix, Result};

/// One check with its outcome.
#[derive(Debug, Clone, PartialEq)]
pub struct Check {
    /// Stable identifier.
    pub id: &'static str,
    /// Short name.
    pub name: &'static str,
    /// What is checked.
    pub description: &'static str,
    /// The quantity that was measured.
    pub quantity: &'static str,
    /// Measured value; infinite if the backend reported a failure.
    pub measured: f64,
    /// Largest value that counts as passed.
    pub tolerance: f64,
}

impl Check {
    /// True if the measured value is within the tolerance.
    pub fn passed(&self) -> bool {
        self.measured <= self.tolerance
    }
}

/// Deterministic pseudo-random numbers in [−1, 1) (64-bit linear congruential generator of
/// Knuth's MMIX), so that every run checks the same matrices.
pub struct Sequence(u64);

impl Sequence {
    /// Generator with the given seed.
    pub fn new(seed: u64) -> Self {
        Self(seed)
    }

    /// Next number.
    pub fn sample(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }

    /// General complex matrix.
    pub fn matrix(&mut self, rows: usize, columns: usize) -> Matrix {
        let mut m = Matrix::zeros(rows, columns);
        for j in 0..columns {
            for i in 0..rows {
                m[(i, j)] = Complex64::new(self.sample(), self.sample());
            }
        }
        m
    }

    /// Hermitian matrix.
    pub fn hermitian(&mut self, n: usize) -> Matrix {
        let a = self.matrix(n, n);
        Matrix::from_fn(n, n, |i, j| (a[(i, j)] + a[(j, i)].conj()) * 0.5)
    }

    /// Hermitian positive definite matrix `AᴴA + 1`.
    pub fn positive_definite(&mut self, n: usize) -> Result<Matrix> {
        let a = self.matrix(n, n);
        let mut s = a.adjoint().multiply(&a)?;
        for i in 0..n {
            s[(i, i)] += 1.0;
        }
        Ok(s)
    }
}

fn scaled(vectors: &Matrix, values: &[f64]) -> Matrix {
    Matrix::from_fn(vectors.rows(), vectors.columns(), |i, j| vectors[(i, j)] * values[j])
}

/// Size of the random test matrices.
pub const SIZE: usize = 60;

/// Run all checks on a backend.
pub fn run(backend: &dyn Backend) -> Vec<Check> {
    let n = SIZE;
    let mut random = Sequence::new(2024);
    let mut checks = Vec::new();
    let mut add = |id, name, description, quantity, tolerance: f64, measured: Result<f64>| {
        let measured = measured.map_or(f64::INFINITY, |m| if m.is_nan() { f64::INFINITY } else { m });
        checks.push(Check {
            id,
            name,
            description,
            quantity,
            measured,
            tolerance,
        });
    };

    let a = random.hermitian(n);
    let eigen = backend.hermitian_eigen(&a);
    add(
        "eigen.residual",
        "Hermitian eigenproblem: residual",
        "A V = V Λ for a random 60×60 Hermitian matrix.",
        "max |A V − V Λ| / max |A|",
        1e-13,
        eigen
            .clone()
            .and_then(|e| Ok(a.multiply(&e.vectors)?.max_difference(&scaled(&e.vectors, &e.values)) / a.max_abs())),
    );
    add(
        "eigen.orthonormality",
        "Hermitian eigenproblem: orthonormal vectors",
        "The eigenvectors of the same matrix form a unitary matrix.",
        "max |Vᴴ V − 1|",
        1e-13,
        eigen.clone().and_then(|e| {
            Ok(e.vectors
                .adjoint()
                .multiply(&e.vectors)?
                .max_difference(&Matrix::identity(n)))
        }),
    );
    add(
        "eigen.trace",
        "Hermitian eigenproblem: trace",
        "The eigenvalues add up to the trace of the matrix and are in ascending order.",
        "|Σλ − tr A| (infinite if not ascending)",
        1e-12,
        eigen.map(|e| {
            if e.values.windows(2).all(|w| w[0] <= w[1]) {
                (e.values.iter().sum::<f64>() - (0..n).map(|i| a[(i, i)].re).sum::<f64>()).abs()
            } else {
                f64::INFINITY
            }
        }),
    );

    // Second difference matrix: eigenvalues 2 − 2 cos(kπ/(n+1)), k = 1…n.
    let m = 40;
    let chain = Matrix::from_fn(m, m, |i, j| {
        Complex64::new(
            if i == j {
                2.0
            } else if i.abs_diff(j) == 1 {
                -1.0
            } else {
                0.0
            },
            0.0,
        )
    });
    add(
        "eigen.analytic",
        "Known eigenvalues",
        "Eigenvalues of the 40×40 second-difference matrix against the closed form 2 − 2 cos(kπ/41).",
        "max |λ_k − exact|",
        1e-13,
        backend.hermitian_eigen(&chain).map(|e| {
            e.values
                .iter()
                .enumerate()
                .map(|(k, v)| (v - (2.0 - 2.0 * ((k + 1) as f64 * std::f64::consts::PI / (m + 1) as f64).cos())).abs())
                .fold(0.0, f64::max)
        }),
    );

    let h = random.hermitian(n);
    let s = random.positive_definite(n);
    let general = s
        .clone()
        .and_then(|s| Ok((backend.generalized_hermitian_eigen(&h, &s)?, s)));
    add(
        "generalized.residual",
        "Generalized eigenproblem: residual",
        "H C = S C Λ for random Hermitian H and positive definite S (60×60), the form of the LAPW secular equation.",
        "max |H C − S C Λ| / max |H|",
        1e-12,
        general.clone().and_then(|(e, s)| {
            Ok(h.multiply(&e.vectors)?
                .max_difference(&s.multiply(&scaled(&e.vectors, &e.values))?)
                / h.max_abs())
        }),
    );
    add(
        "generalized.orthonormality",
        "Generalized eigenproblem: S-orthonormal vectors",
        "The eigenvectors satisfy Cᴴ S C = 1.",
        "max |Cᴴ S C − 1|",
        1e-12,
        general.and_then(|(e, s)| {
            Ok(e.vectors
                .adjoint()
                .multiply(&s)?
                .multiply(&e.vectors)?
                .max_difference(&Matrix::identity(n)))
        }),
    );

    add(
        "cholesky.reconstruction",
        "Cholesky factorisation",
        "L Lᴴ reproduces a random positive definite matrix and L is lower triangular.",
        "max |L Lᴴ − S| / max |S| (infinite if L is not lower triangular)",
        1e-14,
        s.clone().and_then(|s| {
            let l = backend.cholesky(&s)?;
            let lower = (0..n).all(|j| (0..j).all(|i| l[(i, j)].norm() == 0.0));
            Ok(if lower {
                l.multiply(&l.adjoint())?.max_difference(&s) / s.max_abs()
            } else {
                f64::INFINITY
            })
        }),
    );
    let indefinite = Matrix::from_fn(3, 3, |i, j| {
        Complex64::new(if i == j { [1.0, -1.0, 1.0][i] } else { 0.0 }, 0.0)
    });
    add(
        "cholesky.refusal",
        "Indefinite matrix is refused",
        "A matrix with a negative eigenvalue must be reported as not positive definite, not factorised.",
        "0 if refused, infinite if accepted",
        0.0,
        Ok(
            if matches!(
                backend.cholesky(&indefinite),
                Err(crate::Error::NotPositiveDefinite { .. })
            ) {
                0.0
            } else {
                f64::INFINITY
            },
        ),
    );

    let (g, b) = (random.matrix(n, n), random.matrix(n, 3));
    add(
        "solve.residual",
        "Linear system",
        "A X = B for a random general 60×60 matrix and three right-hand sides.",
        "max |A X − B| / (max |A| · max |X|)",
        1e-14,
        backend
            .solve(&g, &b)
            .and_then(|x| Ok(g.multiply(&x)?.max_difference(&b) / (g.max_abs() * x.max_abs()))),
    );
    let singular = Matrix::from_fn(4, 4, |i, j| Complex64::new((i + j) as f64, 0.0));
    add(
        "solve.refusal",
        "Singular matrix is refused",
        "A rank-2 matrix must be reported as singular instead of producing numbers.",
        "0 if refused, infinite if accepted",
        0.0,
        Ok(
            if matches!(
                backend.solve(&singular, &Matrix::identity(4)),
                Err(crate::Error::Singular(_))
            ) {
                0.0
            } else {
                f64::INFINITY
            },
        ),
    );
    checks
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Error, Reference};

    #[test]
    fn reference_backend_passes_every_check() {
        let checks = run(&Reference);
        assert_eq!(checks.len(), 10);
        for c in &checks {
            assert!(c.passed(), "{}: {:e} > {:e}", c.id, c.measured, c.tolerance);
        }
    }

    #[test]
    fn degenerate_and_small_cases() {
        let b = Reference;
        // Pauli matrix σ_y: eigenvalues −1, 1.
        let i = Complex64::new(0.0, 1.0);
        let mut y = Matrix::zeros(2, 2);
        y[(0, 1)] = -i;
        y[(1, 0)] = i;
        let pauli = b.hermitian_eigen(&y).unwrap().values;
        assert!((pauli[0] + 1.0).abs() < 1e-15 && (pauli[1] - 1.0).abs() < 1e-15);
        // Fully degenerate: identity.
        let e = b.hermitian_eigen(&Matrix::identity(5)).unwrap();
        assert_eq!(e.values, vec![1.0; 5]);
        assert_eq!(
            b.hermitian_eigen(&Matrix::zeros(0, 0)).unwrap().values,
            Vec::<f64>::new()
        );
        assert!(matches!(b.hermitian_eigen(&Matrix::zeros(2, 3)), Err(Error::Shape(_))));
        let mut n = Matrix::identity(2);
        n[(0, 1)] = Complex64::new(1.0, 0.0);
        assert!(matches!(b.hermitian_eigen(&n), Err(Error::NotHermitian(_))));
        assert!(matches!(
            b.generalized_hermitian_eigen(&y, &y),
            Err(Error::NotPositiveDefinite { .. })
        ));
        assert!(matches!(
            Matrix::identity(2).multiply(&Matrix::identity(3)),
            Err(Error::Shape(_))
        ));
    }

    #[test]
    fn a_wrong_backend_is_caught() {
        /// Returns eigenvalues that are slightly off.
        struct Sloppy;
        impl Backend for Sloppy {
            fn name(&self) -> &'static str {
                "sloppy"
            }
            fn hermitian_eigen(&self, a: &Matrix) -> Result<crate::Eigen> {
                let mut e = Reference.hermitian_eigen(a)?;
                e.values.iter_mut().for_each(|v| *v *= 1.0 + 1e-9);
                Ok(e)
            }
            fn generalized_hermitian_eigen(&self, h: &Matrix, s: &Matrix) -> Result<crate::Eigen> {
                Reference.generalized_hermitian_eigen(h, s)
            }
            fn cholesky(&self, a: &Matrix) -> Result<Matrix> {
                Ok(a.clone())
            }
            fn solve(&self, a: &Matrix, b: &Matrix) -> Result<Matrix> {
                Reference.solve(a, b)
            }
        }
        let failed: Vec<&str> = run(&Sloppy).iter().filter(|c| !c.passed()).map(|c| c.id).collect();
        assert_eq!(
            failed,
            [
                "eigen.residual",
                "eigen.trace",
                "eigen.analytic",
                "cholesky.reconstruction",
                "cholesky.refusal"
            ]
        );
    }
}
