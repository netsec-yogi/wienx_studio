//! Eigenvalues in an interval for the generalized problem `H x = e S x`, with the steps that cost `n³` operations
//! on the kernels of faer.
//!
//! The method is that of [`wienx_linear_algebra::interval`], which is the reference for this module: Cholesky
//! factorization of the overlap, reduction to a standard problem, tridiagonalization, eigenvalues by bisection and
//! eigenvectors by inverse iteration (both taken from the reference module), back-transformation. Factorization,
//! triangular solves, tridiagonalization and the application of the reflections are blocked and use the vector
//! instructions of the processor, chosen when the program runs.

use faer::dyn_stack::{MemBuffer, MemStack, StackReq};
use faer::linalg::cholesky::llt::factor::{cholesky_in_place, cholesky_in_place_scratch, LltError};
use faer::linalg::evd::tridiag::{tridiag_in_place, tridiag_in_place_scratch};
use faer::linalg::householder::{
    apply_block_householder_sequence_on_the_left_in_place_scratch,
    apply_block_householder_sequence_on_the_left_in_place_with_conj,
};
use faer::linalg::qr::no_pivoting::factor::recommended_block_size;
use faer::linalg::triangular_solve::{solve_lower_triangular_in_place, solve_upper_triangular_in_place};
use faer::traits::ComplexField;
use faer::{Conj, Mat, Par};
use wienx_linear_algebra::interval::{self as reference, Scalar};
pub use wienx_linear_algebra::interval::{Eigen, Failure};
use wienx_linear_algebra::Complex64;

/// The scalars of the solver: real and complex double precision.
pub trait Field: Scalar + ComplexField {}

impl Field for f64 {}
impl Field for Complex64 {}

/// Below this order the reference solver is used directly.
const SMALL: usize = 8;

/// Solves `H x = e S x` for the eigenvalues in `(lower, upper]`.
///
/// `h` holds the Hermitian matrix in its lower triangle, `s` the positive definite one in its upper triangle, both
/// of order `n` and stored by columns; both are overwritten. The eigenvectors satisfy `xᴴ S x = 1`. `par` chooses
/// between one thread and the thread pool; with one thread the result is the same in every run.
///
/// # Errors
/// If `s` is not positive definite or inverse iteration fails.
pub fn generalized<T: Field>(
    n: usize,
    h: &mut [T],
    s: &mut [T],
    lower: f64,
    upper: f64,
    par: Par,
) -> Result<Eigen<T>, Failure> {
    if n < SMALL {
        return reference::generalized(n, h, s, lower, upper);
    }
    let zero = T::from_parts(0.0, 0.0);
    // The lower triangle of S is the conjugate of the stored upper one.
    let l = Mat::<T>::from_fn(n, n, |i, j| if i >= j { s[i * n + j].conjugate() } else { zero });
    let x = hermitian(n, h);
    solve(n, l, x, lower, upper, par)
}

/// The same for both matrices in one array, as `lapw1` sets them up, which is given away so that no more than
/// three matrices of order `n` exist at any time (two but for the moment the array is copied).
///
/// `hs` holds, by columns, the Hermitian matrix in its lower triangle with the diagonal and above the diagonal
/// the lower triangle of the positive definite one, mirrored: its element of row `i` and column `j < i` is at
/// row `j` of column `i`. `diagonal` is the diagonal of the positive definite matrix.
///
/// # Errors
/// As [`generalized`].
pub fn generalized_packed<T: Field>(
    n: usize,
    hs: Vec<T>,
    diagonal: &[T],
    lower: f64,
    upper: f64,
    par: Par,
) -> Result<Eigen<T>, Failure> {
    let zero = T::from_parts(0.0, 0.0);
    if n < SMALL {
        let (mut h, mut s) = (vec![zero; n * n], vec![zero; n * n]);
        for j in 0..n {
            for i in j..n {
                h[j * n + i] = hs[j * n + i];
                s[i * n + j] = if i == j { diagonal[i] } else { hs[i * n + j] }.conjugate();
            }
        }
        return reference::generalized(n, &mut h, &mut s, lower, upper);
    }
    let l = Mat::<T>::from_fn(n, n, |i, j| match i.cmp(&j) {
        std::cmp::Ordering::Greater => hs[i * n + j],
        std::cmp::Ordering::Equal => diagonal[i],
        std::cmp::Ordering::Less => zero,
    });
    let x = hermitian(n, &hs);
    drop(hs);
    solve(n, l, x, lower, upper, par)
}

/// The full Hermitian matrix whose lower triangle is in `h`.
fn hermitian<T: Field>(n: usize, h: &[T]) -> Mat<T> {
    Mat::<T>::from_fn(
        n,
        n,
        |i, j| if i >= j { h[j * n + i] } else { h[i * n + j].conjugate() },
    )
}

/// The eigenvalues in `(lower, upper]` for the positive definite matrix whose lower triangle is in `l` and the
/// Hermitian matrix `x`.
fn solve<T: Field>(n: usize, mut l: Mat<T>, x: Mat<T>, lower: f64, upper: f64, par: Par) -> Result<Eigen<T>, Failure> {
    let block = recommended_block_size::<T>(n, n);
    let mut buffer = MemBuffer::new(StackReq::any_of(&[
        cholesky_in_place_scratch::<T>(n, par, Default::default()),
        tridiag_in_place_scratch::<T>(n, par, Default::default()),
        apply_block_householder_sequence_on_the_left_in_place_scratch::<T>(n - 1, block, n),
    ]));
    let stack = MemStack::new(&mut buffer);

    // S = L Lᴴ
    match cholesky_in_place(l.as_mut(), Default::default(), par, stack, Default::default()) {
        Ok(_) => {}
        Err(LltError::NonPositivePivot { index }) => return Err(Failure::NotPositiveDefinite(index + 1)),
    }
    let mut c = reduced(n, x, &l, par);

    // C = Q T Qᴴ with T Hermitian and tridiagonal; a diagonal matrix of phases makes T real.
    let mut factors = Mat::<T>::zeros(block, n - 1);
    tridiag_in_place(c.as_mut(), factors.as_mut(), par, stack, Default::default());
    let d: Vec<f64> = (0..n).map(|i| Scalar::real(c[(i, i)])).collect();
    let mut e = Vec::with_capacity(n - 1);
    let mut phases = Vec::with_capacity(n);
    phases.push(T::from_parts(1.0, 0.0));
    for i in 1..n {
        let below = c[(i, i - 1)];
        if Scalar::imaginary(below) == 0.0 {
            // Real (always so for real matrices): the sign stays in the off-diagonal element.
            e.push(Scalar::real(below));
            phases.push(phases[i - 1]);
        } else {
            let modulus = below.modulus_squared().sqrt();
            e.push(modulus);
            phases.push(below * phases[i - 1] * (1.0 / modulus));
        }
    }
    let real = reference::tridiagonal(&d, &e, lower, upper)?;
    let count = real.values.len();
    if count == 0 {
        return Ok(Eigen {
            values: real.values,
            vectors: Vec::new(),
            below: real.below,
        });
    }
    let mut z = Mat::<T>::from_fn(n, count, |i, k| phases[i] * real.vectors[k * n + i]);
    apply_block_householder_sequence_on_the_left_in_place_with_conj(
        c.as_ref().submatrix(1, 0, n - 1, n - 1),
        factors.as_ref(),
        Conj::No,
        z.as_mut().subrows_mut(1, n - 1),
        par,
        stack,
    );
    // x = L⁻ᴴ y
    solve_upper_triangular_in_place(l.as_ref().adjoint(), z.as_mut(), par);
    let mut vectors = Vec::with_capacity(count * n);
    for k in 0..count {
        vectors.extend((0..n).map(|i| z[(i, k)]));
    }
    Ok(Eigen {
        values: real.values,
        vectors,
        below: real.below,
    })
}

/// `C = L⁻¹ H L⁻ᴴ` for the Hermitian matrix `x`: `X = L⁻¹ H`, then `C = L⁻¹ Xᴴ` because `C` is Hermitian. All in
/// the place of `x`.
fn reduced<T: Field>(n: usize, mut x: Mat<T>, l: &Mat<T>, par: Par) -> Mat<T> {
    solve_lower_triangular_in_place(l.as_ref(), x.as_mut(), par);
    // Xᴴ in the place of X
    for j in 0..n {
        x[(j, j)] = x[(j, j)].conjugate();
        for i in j + 1..n {
            let (below, above) = (x[(i, j)], x[(j, i)]);
            x[(i, j)] = above.conjugate();
            x[(j, i)] = below.conjugate();
        }
    }
    let mut c = x;
    solve_lower_triangular_in_place(l.as_ref(), c.as_mut(), par);
    // The diagonal of a Hermitian matrix is real. The two solves leave imaginary parts of the size of the rounding
    // errors, which grow with the condition of the overlap, and the tridiagonalization below does not ignore them
    // (eigenvalues wrong by 1e-11 Ry were seen with them).
    for i in 0..n {
        c[(i, i)] = T::from_parts(Scalar::real(c[(i, i)]), 0.0);
    }
    c
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A deterministic source of numbers in (-1, 1).
    struct Random(u64);

    impl Random {
        fn next(&mut self) -> f64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            2.0 * ((self.0.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11) as f64 / (1u64 << 53) as f64) - 1.0
        }
    }

    /// A random Hermitian `H` (lower triangle) and positive definite `S` (upper triangle), and both in full.
    fn problem<T: Field>(n: usize, seed: u64) -> (Vec<T>, Vec<T>, Vec<T>, Vec<T>) {
        let mut r = Random(seed);
        let a: Vec<T> = (0..n * n).map(|_| T::from_parts(r.next(), r.next())).collect();
        let b: Vec<T> = (0..n * n).map(|_| T::from_parts(r.next(), r.next())).collect();
        let mut h = vec![T::default(); n * n];
        let mut s = vec![T::default(); n * n];
        for j in 0..n {
            for i in 0..n {
                h[j * n + i] = b[j * n + i] + b[i * n + j].conjugate();
                let mut sum = if i == j {
                    T::from_parts(0.5 * n as f64, 0.0)
                } else {
                    T::default()
                };
                for k in 0..n {
                    sum += a[i * n + k].conjugate() * a[j * n + k];
                }
                s[j * n + i] = sum;
            }
        }
        let (mut lower, mut upper) = (h.clone(), s.clone());
        for j in 0..n {
            for i in 0..n {
                if i < j {
                    lower[j * n + i] = T::default();
                } else if i > j {
                    upper[j * n + i] = T::default();
                }
            }
        }
        (lower, upper, h, s)
    }

    /// Both matrices in one array, as `lapw1` stores them, give the same numbers bit for bit.
    fn packed_is_the_same<T: Field + PartialEq + std::fmt::Debug>(n: usize, seed: u64) {
        let (lower, upper, ..) = problem::<T>(n, seed);
        let mut hs = lower.clone();
        let mut diagonal = Vec::with_capacity(n);
        for i in 0..n {
            diagonal.push(upper[i * n + i].conjugate());
            for j in 0..i {
                hs[i * n + j] = upper[i * n + j].conjugate();
            }
        }
        let (mut h, mut s) = (lower, upper);
        let apart = generalized(n, &mut h, &mut s, -1.5, 0.5, Par::Seq).expect("apart");
        let packed = generalized_packed(n, hs, &diagonal, -1.5, 0.5, Par::Seq).expect("packed");
        assert!(apart.values.len() > 3);
        assert_eq!(packed.values, apart.values);
        assert_eq!(packed.vectors, apart.vectors);
        assert_eq!(packed.below, apart.below);
    }

    #[test]
    fn the_packed_form_changes_nothing() {
        // below and above the order at which the reference solver is used directly
        for n in [6, 40, 133] {
            packed_is_the_same::<f64>(n, 11 + n as u64);
            packed_is_the_same::<Complex64>(n, 12 + n as u64);
        }
    }

    fn agrees_with_the_reference<T: Field>(n: usize, seed: u64) {
        let (lower, upper, h, s) = problem::<T>(n, seed);
        let (mut h1, mut s1) = (lower.clone(), upper.clone());
        let expected = reference::generalized(n, &mut h1, &mut s1, -1.5, 0.5).expect("reference");
        let (mut h2, mut s2) = (lower, upper);
        let found = generalized(n, &mut h2, &mut s2, -1.5, 0.5, Par::Seq).expect("faer");
        assert!(
            expected.values.len() > 3,
            "the test interval holds {} eigenvalues",
            expected.values.len()
        );
        assert_eq!(found.values.len(), expected.values.len());
        assert_eq!(found.below, expected.below);
        for (a, b) in found.values.iter().zip(&expected.values) {
            assert!((a - b).abs() < 1e-11, "{a} against {b}");
        }
        for (k, e) in found.values.iter().enumerate() {
            let z = &found.vectors[k * n..(k + 1) * n];
            let mut norm = T::default();
            for i in 0..n {
                let (mut hz, mut sz) = (T::default(), T::default());
                for j in 0..n {
                    hz += h[j * n + i] * z[j];
                    sz += s[j * n + i] * z[j];
                }
                let r = hz - sz * *e;
                assert!(r.modulus_squared().sqrt() < 1e-9, "residual of vector {k}");
                norm += z[i].conjugate() * sz;
            }
            assert!((Scalar::real(norm) - 1.0).abs() < 1e-11 && Scalar::imaginary(norm).abs() < 1e-11);
        }
    }

    #[test]
    fn real_problems_agree_with_the_reference_solver() {
        agrees_with_the_reference::<f64>(60, 7);
        agrees_with_the_reference::<f64>(131, 8);
    }

    #[test]
    fn complex_problems_agree_with_the_reference_solver() {
        agrees_with_the_reference::<Complex64>(60, 9);
        agrees_with_the_reference::<Complex64>(131, 10);
    }

    /// The triangular solves leave an imaginary part on the diagonal of the reduced matrix; with a nearly singular
    /// overlap it is far above the rounding of the eigenvalues (1e-10 was seen in `lapw1`, and eigenvalues wrong
    /// by 1e-11 Ry), so it must be removed before the tridiagonalization.
    #[test]
    fn the_reduced_matrix_has_a_real_diagonal() {
        let n = 40;
        let (h, s, _, _) = problem::<Complex64>(n, 13);
        let mut l = Mat::<Complex64>::from_fn(n, n, |i, j| if i >= j { s[i * n + j].conj() } else { 0.0.into() });
        let mut buffer = MemBuffer::new(cholesky_in_place_scratch::<Complex64>(n, Par::Seq, Default::default()));
        cholesky_in_place(
            l.as_mut(),
            Default::default(),
            Par::Seq,
            MemStack::new(&mut buffer),
            Default::default(),
        )
        .expect("factor");
        let c = reduced(n, hermitian(n, &h), &l, Par::Seq);
        assert!((0..n).all(|i| c[(i, i)].im == 0.0));
        assert!((0..n).any(|i| c[(i, i)].re != 0.0));
    }

    #[test]
    fn an_overlap_that_is_not_positive_definite_is_reported() {
        let n = 20;
        let (mut h, mut s, _, _) = problem::<f64>(n, 11);
        s[5 * n + 5] = -1.0;
        assert!(matches!(
            generalized(n, &mut h, &mut s, -1.0, 1.0, Par::Seq),
            Err(Failure::NotPositiveDefinite(_))
        ));
    }
}
