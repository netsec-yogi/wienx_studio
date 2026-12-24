//! Eigenvalues in an interval, and their eigenvectors, of the generalized problem `H x = e S x` with a symmetric
//! (or Hermitian) `H` and a positive definite `S`.
//!
//! The steps are those of the dense solvers that `lapw1` calls: Cholesky factorization of the overlap, reduction
//! to an ordinary problem, Householder reduction to a real tridiagonal matrix, bisection for the eigenvalues in
//! the interval, inverse iteration for the eigenvectors (with reorthogonalization inside clusters of close
//! eigenvalues), and the two back-transformations. All matrices are square and stored by columns.
//!
//! The results agree with LAPACK to rounding; eigenvectors of degenerate eigenvalues are an orthonormal basis of
//! the eigenspace, but not the same basis as another solver returns.

use num_complex::Complex64;
use std::fmt::Debug;
use std::ops::{Add, AddAssign, Mul, Neg, Sub, SubAssign};

/// A real or complex matrix element.
pub trait Scalar:
    Copy
    + Debug
    + Default
    + PartialEq
    + Send
    + Sync
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Neg<Output = Self>
    + AddAssign
    + SubAssign
    + Mul<f64, Output = Self>
    + 'static
{
    /// Complex conjugate.
    fn conjugate(self) -> Self;
    /// Real part.
    fn real(self) -> f64;
    /// Imaginary part.
    fn imaginary(self) -> f64;
    /// The number with these parts; a real scalar drops the imaginary part.
    fn from_parts(re: f64, im: f64) -> Self;
    /// Squared modulus.
    fn modulus_squared(self) -> f64 {
        self.real() * self.real() + self.imaginary() * self.imaginary()
    }
}

impl Scalar for f64 {
    fn conjugate(self) -> Self {
        self
    }
    fn real(self) -> f64 {
        self
    }
    fn imaginary(self) -> f64 {
        0.0
    }
    fn from_parts(re: f64, _im: f64) -> Self {
        re
    }
}

impl Scalar for Complex64 {
    fn conjugate(self) -> Self {
        self.conj()
    }
    fn real(self) -> f64 {
        self.re
    }
    fn imaginary(self) -> f64 {
        self.im
    }
    fn from_parts(re: f64, im: f64) -> Self {
        Complex64::new(re, im)
    }
}

/// Why a problem could not be solved.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Failure {
    /// The overlap matrix is not positive definite: the leading minor of this order (counted from one) is not.
    NotPositiveDefinite(usize),
    /// Inverse iteration did not converge for this many eigenvectors.
    NoConvergence(usize),
}

impl std::fmt::Display for Failure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Failure::NotPositiveDefinite(k) => {
                write!(
                    f,
                    "the overlap matrix is not positive definite (leading minor of order {k})"
                )
            }
            Failure::NoConvergence(k) => write!(f, "inverse iteration failed for {k} eigenvectors"),
        }
    }
}

impl std::error::Error for Failure {}

/// Eigenvalues in an interval and their eigenvectors.
#[derive(Debug, Clone, PartialEq)]
pub struct Eigen<T> {
    /// Eigenvalues in ascending order.
    pub values: Vec<f64>,
    /// Eigenvectors, one after the other, each of the size of the matrix; normalised with the overlap.
    pub vectors: Vec<T>,
    /// Number of eigenvalues at or below the lower end of the interval.
    pub below: usize,
}

/// Cholesky factorization `S = Uᴴ U` of a positive definite matrix given by its upper triangle; `U` replaces it.
///
/// # Errors
/// If the matrix is not positive definite.
pub fn cholesky_upper<T: Scalar>(n: usize, s: &mut [T]) -> Result<(), Failure> {
    for j in 0..n {
        for i in 0..j {
            let mut sum = s[j * n + i];
            let (ci, cj) = (&s[i * n..i * n + i], &s[j * n..j * n + i]);
            for (a, b) in ci.iter().zip(cj) {
                sum -= a.conjugate() * *b;
            }
            s[j * n + i] = sum * (1.0 / s[i * n + i].real());
        }
        let mut d = s[j * n + j].real();
        for v in &s[j * n..j * n + j] {
            d -= v.modulus_squared();
        }
        if d.is_nan() || d <= 0.0 {
            return Err(Failure::NotPositiveDefinite(j + 1));
        }
        s[j * n + j] = T::from_parts(d.sqrt(), 0.0);
    }
    Ok(())
}

/// Replaces the Hermitian matrix `h`, given by its lower triangle, with `U⁻ᴴ H U⁻¹` (all of it), where `u` holds
/// the Cholesky factor of the overlap in its upper triangle.
pub fn reduce<T: Scalar>(n: usize, h: &mut [T], u: &[T]) {
    for j in 0..n {
        for i in 0..j {
            h[j * n + i] = h[i * n + j].conjugate();
        }
    }
    // X = U⁻ᴴ H, column by column.
    for c in 0..n {
        let x = &mut h[c * n..(c + 1) * n];
        for i in 0..n {
            let mut sum = x[i];
            for (a, b) in u[i * n..i * n + i].iter().zip(&x[..i]) {
                sum -= a.conjugate() * *b;
            }
            x[i] = sum * (1.0 / u[i * n + i].real());
        }
    }
    // C = X U⁻¹: column j of C is (x_j - sum_{k<j} c_k u_kj) / u_jj.
    for j in 0..n {
        let (done, rest) = h.split_at_mut(j * n);
        let column = &mut rest[..n];
        for k in 0..j {
            let f = u[j * n + k];
            if f != T::default() {
                for (c, d) in column.iter_mut().zip(&done[k * n..(k + 1) * n]) {
                    *c -= *d * f;
                }
            }
        }
        let scale = 1.0 / u[j * n + j].real();
        for c in column.iter_mut() {
            *c = *c * scale;
        }
    }
}

/// A Hermitian matrix reduced to a real symmetric tridiagonal one by Householder reflections.
#[derive(Debug, Clone, PartialEq)]
pub struct Tridiagonal<T> {
    /// Diagonal.
    pub d: Vec<f64>,
    /// Off-diagonal, one element less.
    pub e: Vec<f64>,
    /// Factors of the reflections; their vectors are below the first sub-diagonal of the reduced matrix.
    tau: Vec<T>,
}

/// Reduces the Hermitian matrix in the lower triangle of `a` to tridiagonal form `Qᴴ A Q`; the reflections that
/// make up `Q` are left in `a`.
pub fn tridiagonalize<T: Scalar>(n: usize, a: &mut [T]) -> Tridiagonal<T> {
    let mut d = vec![0.0; n];
    let mut e = vec![0.0; n.saturating_sub(1)];
    let mut tau = vec![T::default(); n.saturating_sub(1)];
    let mut w = vec![T::default(); n];
    for i in 0..n.saturating_sub(1) {
        let m = n - i - 1; // order of the trailing matrix and length of the reflection vector
        let alpha = a[i * n + i + 1];
        let xnorm = a[i * n + i + 2..(i + 1) * n]
            .iter()
            .map(|v| v.modulus_squared())
            .sum::<f64>()
            .sqrt();
        let (alphr, alphi) = (alpha.real(), alpha.imaginary());
        let taui;
        if xnorm == 0.0 && alphi == 0.0 {
            taui = T::default();
            e[i] = alphr;
        } else {
            let beta = -(alphr.hypot(alphi).hypot(xnorm)).copysign(alphr);
            taui = T::from_parts((beta - alphr) / beta, -alphi / beta);
            // 1 / (alpha - beta)
            let (pr, pi) = (alphr - beta, alphi);
            let den = pr * pr + pi * pi;
            let inverse = T::from_parts(pr / den, -pi / den);
            for v in &mut a[i * n + i + 2..(i + 1) * n] {
                *v = *v * inverse;
            }
            e[i] = beta;
        }
        d[i] = a[i * n + i].real();
        if taui != T::default() {
            a[i * n + i + 1] = T::from_parts(1.0, 0.0);
            // w = tau A v with the trailing matrix A given by its lower triangle.
            for x in &mut w[..m] {
                *x = T::default();
            }
            for c in 0..m {
                let col = (i + 1 + c) * n + i + 1;
                let vc = a[i * n + i + 1 + c];
                let mut sum = a[col + c] * vc;
                // Below the diagonal: column c contributes to the rows below, and by symmetry to row c.
                for r in c + 1..m {
                    let arc = a[col + r];
                    w[r] += arc * vc;
                    sum += arc.conjugate() * a[i * n + i + 1 + r];
                }
                w[c] += sum;
            }
            let mut dot = T::default();
            for r in 0..m {
                w[r] = w[r] * taui;
                dot += w[r].conjugate() * a[i * n + i + 1 + r];
            }
            let half = -(taui * dot) * 0.5;
            for r in 0..m {
                w[r] += half * a[i * n + i + 1 + r];
            }
            // A -= v wᴴ + w vᴴ, lower triangle.
            for c in 0..m {
                let col = (i + 1 + c) * n + i + 1;
                let (vc, wc) = (a[i * n + i + 1 + c].conjugate(), w[c].conjugate());
                for r in c..m {
                    let v = a[i * n + i + 1 + r];
                    a[col + r] -= v * wc + w[r] * vc;
                }
                // The diagonal stays real.
                a[col + c] = T::from_parts(a[col + c].real(), 0.0);
            }
        }
        a[i * n + i + 1] = T::from_parts(e[i], 0.0);
        tau[i] = taui;
    }
    if n > 0 {
        d[n - 1] = a[n * n - 1].real();
    }
    Tridiagonal { d, e, tau }
}

/// Replaces the vector `z` with `Q z`, where `Q` is the product of the reflections that [`tridiagonalize`] left
/// in `a`.
pub fn apply_reflections<T: Scalar>(n: usize, a: &[T], t: &Tridiagonal<T>, z: &mut [T]) {
    for i in (0..n.saturating_sub(1)).rev() {
        let taui = t.tau[i];
        if taui == T::default() {
            continue;
        }
        // v = (1, a[i+2.., i]) acts on z[i+1..].
        let v = &a[i * n + i + 2..(i + 1) * n];
        let mut dot = z[i + 1];
        for (x, y) in v.iter().zip(&z[i + 2..n]) {
            dot += x.conjugate() * *y;
        }
        let f = taui * dot;
        z[i + 1] -= f;
        for (x, y) in v.iter().zip(&mut z[i + 2..n]) {
            *y -= *x * f;
        }
    }
}

/// Number of eigenvalues of the tridiagonal block that are not above `x`.
fn count(d: &[f64], e2: &[f64], pivmin: f64, x: f64) -> usize {
    let mut n = 0;
    let mut q = d[0] - x;
    if q.abs() < pivmin {
        q = -pivmin;
    }
    if q <= 0.0 {
        n += 1;
    }
    for j in 1..d.len() {
        q = d[j] - e2[j - 1] / q - x;
        if q.abs() < pivmin {
            q = -pivmin;
        }
        if q <= 0.0 {
            n += 1;
        }
    }
    n
}

/// A deterministic source of start vectors: uniform numbers in (-1, 1).
struct Random(u64);

impl Random {
    fn next(&mut self) -> f64 {
        // xorshift64*
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        let bits = self.0.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11;
        2.0 * (bits as f64 / (1u64 << 53) as f64) - 1.0
    }
}

/// Eigenvalues in `(lower, upper]` of the symmetric tridiagonal matrix with diagonal `d` and off-diagonal `e`,
/// with eigenvectors (one after the other, each of the size of the matrix), and the number of eigenvalues at or
/// below `lower`.
///
/// # Errors
/// If inverse iteration fails for an eigenvector.
pub fn tridiagonal(d: &[f64], e: &[f64], lower: f64, upper: f64) -> Result<Eigen<f64>, Failure> {
    let n = d.len();
    let eps = f64::EPSILON / 2.0;
    let ulp = f64::EPSILON;
    let safmin = f64::MIN_POSITIVE;
    let mut below = 0;
    let mut found: Vec<(f64, Vec<f64>)> = Vec::new();
    let mut failed = 0;
    if n == 0 {
        return Ok(Eigen {
            values: Vec::new(),
            vectors: Vec::new(),
            below,
        });
    }
    let pivmin = safmin * e.iter().map(|x| x * x).fold(1.0, f64::max);
    // The matrix falls into blocks where an off-diagonal element is negligible.
    let mut start = 0;
    let mut random = Random(0x9E37_79B9_7F4A_7C15);
    while start < n {
        let mut end = start;
        while end + 1 < n && e[end] * e[end] > (d[end] * d[end + 1]).abs() * ulp * ulp + safmin {
            end += 1;
        }
        let (bd, be) = (&d[start..=end], &e[start..end]);
        let bn = bd.len();
        let e2: Vec<f64> = be.iter().map(|x| x * x).collect();
        // Gershgorin interval, widened.
        let (mut gl, mut gu) = (f64::INFINITY, f64::NEG_INFINITY);
        for j in 0..bn {
            let r = if j > 0 { be[j - 1].abs() } else { 0.0 } + if j + 1 < bn { be[j].abs() } else { 0.0 };
            gl = gl.min(bd[j] - r);
            gu = gu.max(bd[j] + r);
        }
        let bnorm = gl.abs().max(gu.abs());
        gl -= 2.1 * bnorm * ulp * bn as f64 + 2.1 * pivmin;
        gu += 2.1 * bnorm * ulp * bn as f64 + 2.1 * pivmin;
        let nl = count(bd, &e2, pivmin, lower);
        let nu = count(bd, &e2, pivmin, upper);
        below += nl;
        let mut values = Vec::with_capacity(nu.saturating_sub(nl));
        for k in nl..nu {
            // The eigenvalue number k of the block (from zero): count(x) > k just above it.
            let (mut lo, mut hi) = (gl.max(lower), gu.min(upper));
            if count(bd, &e2, pivmin, lo) > k {
                lo = gl;
            }
            if count(bd, &e2, pivmin, hi) <= k {
                hi = gu;
            }
            for _ in 0..200 {
                let mid = 0.5 * (lo + hi);
                if mid <= lo || mid >= hi || hi - lo <= 2.0 * eps * lo.abs().max(hi.abs()) + pivmin {
                    break;
                }
                if count(bd, &e2, pivmin, mid) > k {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            values.push(0.5 * (lo + hi));
        }
        // Inverse iteration.
        if bn == 1 {
            for &v in &values {
                let mut z = vec![0.0; n];
                z[start] = 1.0;
                found.push((v, z));
            }
        } else if !values.is_empty() {
            let mut onenrm = (bd[0].abs() + be[0].abs()).max(bd[bn - 1].abs() + be[bn - 2].abs());
            for j in 1..bn - 1 {
                onenrm = onenrm.max(bd[j].abs() + be[j - 1].abs() + be[j].abs());
            }
            let ortol = 1.0e-3 * onenrm;
            let dtpcrt = (0.1 / bn as f64).sqrt();
            let first = found.len();
            let mut group = 0; // first vector of the current cluster, counted within the block
            let mut previous = 0.0;
            for (j, &value) in values.iter().enumerate() {
                let mut xj = value;
                if j > 0 {
                    let pertol = 10.0 * (eps * xj).abs();
                    if xj - previous < pertol {
                        xj = previous + pertol;
                    }
                }
                let mut x: Vec<f64> = (0..bn).map(|_| random.next()).collect();
                // LU factorization of T - xj with partial pivoting.
                let mut a: Vec<f64> = bd.iter().map(|v| v - xj).collect();
                let mut b = be.to_vec();
                let mut c = be.to_vec();
                let mut d2 = vec![0.0; bn.saturating_sub(2)];
                let mut swapped = vec![false; bn];
                let mut scale1 = a[0].abs() + b[0].abs();
                for k in 0..bn - 1 {
                    let mut scale2 = c[k].abs() + a[k + 1].abs();
                    if k + 2 < bn {
                        scale2 += b[k + 1].abs();
                    }
                    let piv1 = if a[k] == 0.0 { 0.0 } else { a[k].abs() / scale1 };
                    if c[k] == 0.0 {
                        scale1 = scale2;
                    } else {
                        let piv2 = c[k].abs() / scale2;
                        if piv2 <= piv1 {
                            scale1 = scale2;
                            c[k] /= a[k];
                            a[k + 1] -= c[k] * b[k];
                        } else {
                            swapped[k] = true;
                            let mult = a[k] / c[k];
                            a[k] = c[k];
                            let temp = a[k + 1];
                            a[k + 1] = b[k] - mult * temp;
                            if k + 2 < bn {
                                d2[k] = b[k + 1];
                                b[k + 1] = -mult * d2[k];
                            }
                            b[k] = temp;
                            c[k] = mult;
                        }
                    }
                }
                let mut tol = a[0].abs().max(a[1].abs()).max(b[0].abs());
                for k in 2..bn {
                    tol = tol.max(a[k].abs()).max(b[k - 1].abs()).max(d2[k - 2].abs());
                }
                tol *= eps;
                if tol == 0.0 {
                    tol = eps;
                }
                if j > 0 && (xj - previous).abs() > ortol {
                    group = j;
                }
                let mut good = 0;
                let mut converged = false;
                for _ in 0..5 {
                    let jmax = (0..bn).fold(0, |m, i| if x[i].abs() > x[m].abs() { i } else { m });
                    let scl = bn as f64 * onenrm * eps.max(a[bn - 1].abs()) / x[jmax].abs();
                    for v in &mut x {
                        *v *= scl;
                    }
                    // Forward elimination.
                    for k in 1..bn {
                        if swapped[k - 1] {
                            let temp = x[k - 1];
                            x[k - 1] = x[k];
                            x[k] = temp - c[k - 1] * x[k];
                        } else {
                            x[k] -= c[k - 1] * x[k - 1];
                        }
                    }
                    // Back substitution; pivots that are too small are perturbed.
                    let bignum = 1.0 / safmin;
                    for k in (0..bn).rev() {
                        let mut temp = x[k];
                        if k + 1 < bn {
                            temp -= b[k] * x[k + 1];
                        }
                        if k + 2 < bn {
                            temp -= d2[k] * x[k + 2];
                        }
                        let mut ak = a[k];
                        let mut pert = tol.copysign(ak);
                        loop {
                            let absak = ak.abs();
                            if absak < 1.0 {
                                if absak < safmin {
                                    if absak == 0.0 || temp.abs() * safmin > absak {
                                        ak += pert;
                                        pert *= 2.0;
                                        continue;
                                    }
                                    temp *= bignum;
                                    ak *= bignum;
                                } else if temp.abs() > absak * bignum {
                                    ak += pert;
                                    pert *= 2.0;
                                    continue;
                                }
                            }
                            break;
                        }
                        x[k] = temp / ak;
                    }
                    // Keep the vector orthogonal to the others of its cluster.
                    for other in &found[first + group..first + j] {
                        let z = &other.1[start..=end];
                        let dot: f64 = z.iter().zip(&x).map(|(p, q)| p * q).sum();
                        for (q, p) in x.iter_mut().zip(z) {
                            *q -= dot * p;
                        }
                    }
                    let nrm = x.iter().fold(0.0f64, |m, v| m.max(v.abs()));
                    if nrm >= dtpcrt {
                        good += 1;
                        if good > 2 {
                            converged = true;
                            break;
                        }
                    }
                }
                if !converged {
                    failed += 1;
                }
                let jmax = (0..bn).fold(0, |m, i| if x[i].abs() > x[m].abs() { i } else { m });
                let mut scl = 1.0 / x.iter().map(|v| v * v).sum::<f64>().sqrt();
                if x[jmax] < 0.0 {
                    scl = -scl;
                }
                let mut z = vec![0.0; n];
                for (out, v) in z[start..=end].iter_mut().zip(&x) {
                    *out = v * scl;
                }
                found.push((value, z));
                previous = xj;
            }
        }
        start = end + 1;
    }
    if failed > 0 {
        return Err(Failure::NoConvergence(failed));
    }
    found.sort_by(|p, q| p.0.total_cmp(&q.0));
    let mut values = Vec::with_capacity(found.len());
    let mut vectors = Vec::with_capacity(found.len() * n);
    for (v, z) in found {
        values.push(v);
        vectors.extend(z);
    }
    Ok(Eigen { values, vectors, below })
}

/// Solves `H x = e S x` for the eigenvalues in `(lower, upper]`.
///
/// `h` holds the Hermitian matrix in its lower triangle, `s` the positive definite one in its upper triangle, both
/// of order `n` and stored by columns; both are overwritten. The eigenvectors satisfy `xᴴ S x = 1`.
///
/// # Errors
/// If `s` is not positive definite or inverse iteration fails.
pub fn generalized<T: Scalar>(n: usize, h: &mut [T], s: &mut [T], lower: f64, upper: f64) -> Result<Eigen<T>, Failure> {
    cholesky_upper(n, s)?;
    reduce(n, h, s);
    let t = tridiagonalize(n, h);
    let real = tridiagonal(&t.d, &t.e, lower, upper)?;
    let count = real.values.len();
    let mut vectors = vec![T::default(); count * n];
    for (z, y) in vectors
        .chunks_exact_mut(n.max(1))
        .zip(real.vectors.chunks_exact(n.max(1)))
    {
        for (a, b) in z.iter_mut().zip(y) {
            *a = T::from_parts(*b, 0.0);
        }
        apply_reflections(n, h, &t, z);
        // x = U⁻¹ y
        for i in (0..n).rev() {
            let mut sum = z[i];
            for k in i + 1..n {
                sum -= s[k * n + i] * z[k];
            }
            z[i] = sum * (1.0 / s[i * n + i].real());
        }
    }
    Ok(Eigen {
        values: real.values,
        vectors,
        below: real.below,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random_matrix<T: Scalar>(n: usize, seed: u64) -> Vec<T> {
        let mut r = Random(seed);
        (0..n * n).map(|_| T::from_parts(r.next(), r.next())).collect()
    }

    /// `Aᴴ A + shift` and a Hermitian matrix with the given eigenvalues in a random basis.
    fn problem<T: Scalar>(n: usize, seed: u64, spectrum: &[f64]) -> (Vec<T>, Vec<T>) {
        let a: Vec<T> = random_matrix(n, seed);
        let b: Vec<T> = random_matrix(n, seed + 1);
        let mut s = vec![T::default(); n * n];
        let mut h = vec![T::default(); n * n];
        for i in 0..n {
            for j in 0..n {
                let mut sum = T::default();
                let mut sum_h = T::default();
                for k in 0..n {
                    sum += a[i * n + k].conjugate() * a[j * n + k];
                    sum_h += b[i * n + k].conjugate() * b[j * n + k] * spectrum[k];
                }
                s[j * n + i] = sum + T::from_parts(if i == j { 0.5 } else { 0.0 }, 0.0);
                h[j * n + i] = sum_h;
            }
        }
        (h, s)
    }

    fn check<T: Scalar>(n: usize, seed: u64, spectrum: &[f64], lower: f64, upper: f64) -> Eigen<T> {
        let (h, s) = problem::<T>(n, seed, spectrum);
        let (mut hw, mut sw) = (h.clone(), s.clone());
        let result = generalized(n, &mut hw, &mut sw, lower, upper).expect("solution");
        let scale = h.iter().map(|v| v.modulus_squared().sqrt()).fold(0.0, f64::max);
        let multiply = |m: &[T], x: &[T]| -> Vec<T> {
            (0..n)
                .map(|i| {
                    let mut sum = T::default();
                    for k in 0..n {
                        sum += m[k * n + i] * x[k];
                    }
                    sum
                })
                .collect()
        };
        let vectors: Vec<&[T]> = result.vectors.chunks_exact(n).collect();
        assert_eq!(vectors.len(), result.values.len());
        for (i, (x, &e)) in vectors.iter().zip(&result.values).enumerate() {
            assert!(e > lower && e <= upper);
            if i > 0 {
                assert!(e >= result.values[i - 1]);
            }
            let (hx, sx) = (multiply(&h, x), multiply(&s, x));
            let residual = hx
                .iter()
                .zip(&sx)
                .map(|(p, q)| (*p - *q * e).modulus_squared())
                .sum::<f64>()
                .sqrt();
            assert!(
                residual < 1e-11 * scale * n as f64,
                "residual {residual:e} of eigenvalue {i}"
            );
            for (j, y) in vectors.iter().enumerate().take(i + 1) {
                let mut dot = T::default();
                for k in 0..n {
                    dot += y[k].conjugate() * sx[k];
                }
                let expected = if i == j { 1.0 } else { 0.0 };
                assert!(
                    (dot.real() - expected).abs() < 1e-10 && dot.imaginary().abs() < 1e-10,
                    "overlap of {j} and {i}: {dot:?}"
                );
            }
        }
        result
    }

    #[test]
    fn whole_spectrum_and_windows() {
        for n in [1usize, 2, 3, 8, 40] {
            let spectrum: Vec<f64> = (0..n).map(|k| k as f64 - 3.0).collect();
            let all = check::<f64>(n, 7 + n as u64, &spectrum, -1e30, 1e30);
            assert_eq!(all.values.len(), n);
            assert_eq!(all.below, 0);
            let all_c = check::<Complex64>(n, 11 + n as u64, &spectrum, -1e30, 1e30);
            assert_eq!(all_c.values.len(), n);
            // A window: the same eigenvalues as in the whole spectrum, and the count below it.
            if n >= 8 {
                let (lower, upper) = (
                    0.5 * (all.values[1] + all.values[2]),
                    0.5 * (all.values[5] + all.values[6]),
                );
                let part = check::<f64>(n, 7 + n as u64, &spectrum, lower, upper);
                assert_eq!(part.below, 2);
                assert_eq!(part.values.len(), 4);
                for (a, b) in part.values.iter().zip(&all.values[2..6]) {
                    assert!((a - b).abs() < 1e-12 * (1.0 + b.abs()));
                }
            }
        }
    }

    #[test]
    fn degenerate_and_clustered_eigenvalues() {
        // With S = B⁻¹-like mixing the eigenvalues are not the spectrum itself, so build exact degeneracy from a
        // block structure instead: H = diag(H1, H1) and S = diag(S1, S1) has every eigenvalue twice.
        let n1 = 12;
        let spectrum: Vec<f64> = (0..n1).map(|k| (k as f64).sin()).collect();
        let (h1, s1) = problem::<Complex64>(n1, 99, &spectrum);
        let n = 2 * n1;
        let mut h = vec![Complex64::default(); n * n];
        let mut s = vec![Complex64::default(); n * n];
        // Interleave the two copies so that the matrices are not block diagonal as stored.
        for i in 0..n1 {
            for j in 0..n1 {
                for c in 0..2 {
                    h[(2 * j + c) * n + 2 * i + c] = h1[j * n1 + i];
                    s[(2 * j + c) * n + 2 * i + c] = s1[j * n1 + i];
                }
            }
        }
        let (mut hw, mut sw) = (h.clone(), s.clone());
        let result = generalized(n, &mut hw, &mut sw, -1e30, 1e30).expect("solution");
        assert_eq!(result.values.len(), n);
        for pair in result.values.as_chunks::<2>().0 {
            assert!((pair[0] - pair[1]).abs() < 1e-12 * (1.0 + pair[0].abs()));
        }
        // Orthonormal with the overlap although the eigenvalues coincide.
        for (i, x) in result.vectors.chunks_exact(n).enumerate() {
            for (j, y) in result.vectors.chunks_exact(n).enumerate().take(i + 1) {
                let mut dot = Complex64::default();
                for r in 0..n {
                    for c in 0..n {
                        dot += y[r].conj() * s[c * n + r] * x[c];
                    }
                }
                let expected = if i == j { 1.0 } else { 0.0 };
                assert!((dot.re - expected).abs() < 1e-9 && dot.im.abs() < 1e-9, "{i} {j} {dot}");
            }
        }
        // Clusters of very close eigenvalues in a real problem.
        let spectrum: Vec<f64> = (0..30).map(|k| (k / 3) as f64 + 1e-9 * (k % 3) as f64).collect();
        check::<f64>(30, 5, &spectrum, -1e30, 1e30);
    }

    #[test]
    fn an_indefinite_overlap_is_refused() {
        let mut s = vec![1.0, 2.0, 2.0, 1.0];
        let mut h = vec![1.0, 0.0, 0.0, 1.0];
        assert_eq!(
            generalized(2, &mut h, &mut s, -1.0, 1.0),
            Err(Failure::NotPositiveDefinite(2))
        );
    }

    #[test]
    fn tridiagonal_matrix_with_known_spectrum() {
        // The second-difference matrix: eigenvalues 2 - 2 cos(k pi / (n + 1)).
        let n = 50;
        let d = vec![2.0; n];
        let e = vec![-1.0; n - 1];
        let all = tridiagonal(&d, &e, -1.0, 5.0).expect("solution");
        assert_eq!(all.values.len(), n);
        for (k, v) in all.values.iter().enumerate() {
            let exact = 2.0 - 2.0 * ((k + 1) as f64 * std::f64::consts::PI / (n + 1) as f64).cos();
            assert!((v - exact).abs() < 1e-14, "{k}: {v} {exact}");
        }
        // A matrix that falls apart into blocks.
        let d = [1.0, 2.0, 3.0, 4.0];
        let e = [0.5, 0.0, 0.25];
        let split = tridiagonal(&d, &e, 1.5, 10.0).expect("solution");
        assert_eq!(split.below, 1);
        assert_eq!(split.values.len(), 3);
        for (z, &v) in split.vectors.as_chunks::<4>().0.iter().zip(&split.values) {
            for i in 0..4 {
                let mut r = (d[i] - v) * z[i];
                if i > 0 {
                    r += e[i - 1] * z[i - 1];
                }
                if i < 3 {
                    r += e[i] * z[i + 1];
                }
                assert!(r.abs() < 1e-14);
            }
        }
    }
}
