//! Small dense matrices for the multisecant schemes: singular values and vectors, and the eigenvalues of a
//! matrix without symmetry. The matrices have the size of the memory (some tens at most).
//!
//! The original calls LAPACK here (`DGESVD`, `DGEEV`). These are other algorithms for the same quantities
//! (one-sided Jacobi rotations; reduction to Hessenberg form and shifted QR steps), so results agree with
//! LAPACK's to rounding, not bit for bit; the order of eigenvalues and the signs of singular vectors, which
//! are not defined by the mathematics, may differ.

use wienx_core::{Error, Result};

/// A square matrix, stored by columns.
#[derive(Clone, Debug, PartialEq)]
pub struct Matrix {
    /// Its order.
    pub n: usize,
    values: Vec<f64>,
}

impl std::ops::Index<(usize, usize)> for Matrix {
    type Output = f64;
    fn index(&self, (row, column): (usize, usize)) -> &f64 {
        &self.values[row + self.n * column]
    }
}

impl std::ops::IndexMut<(usize, usize)> for Matrix {
    fn index_mut(&mut self, (row, column): (usize, usize)) -> &mut f64 {
        &mut self.values[row + self.n * column]
    }
}

impl Matrix {
    /// A matrix of zeros.
    #[must_use]
    pub fn zeros(n: usize) -> Self {
        Matrix {
            n,
            values: vec![0.0; n * n],
        }
    }

    /// The matrix with the elements `f(row, column)`.
    #[must_use]
    pub fn from_fn(n: usize, f: impl Fn(usize, usize) -> f64) -> Self {
        let mut m = Matrix::zeros(n);
        for column in 0..n {
            for row in 0..n {
                m[(row, column)] = f(row, column);
            }
        }
        m
    }

    /// The transposed matrix.
    #[must_use]
    pub fn transposed(&self) -> Self {
        Matrix::from_fn(self.n, |i, j| self[(j, i)])
    }

    /// The product with another matrix.
    #[must_use]
    pub fn times(&self, other: &Matrix) -> Self {
        let n = self.n;
        let mut c = Matrix::zeros(n);
        for j in 0..n {
            for l in 0..n {
                let t = other[(l, j)];
                for i in 0..n {
                    c[(i, j)] += t * self[(i, l)];
                }
            }
        }
        c
    }

    /// The product with a vector.
    #[must_use]
    pub fn apply(&self, x: &[f64]) -> Vec<f64> {
        let mut y = vec![0.0; self.n];
        for j in 0..self.n {
            let t = x[j];
            for i in 0..self.n {
                y[i] += t * self[(i, j)];
            }
        }
        y
    }

    /// The product of the transposed matrix with a vector.
    #[must_use]
    pub fn apply_transposed(&self, x: &[f64]) -> Vec<f64> {
        (0..self.n)
            .map(|j| (0..self.n).map(|i| self[(i, j)] * x[i]).sum())
            .collect()
    }

    /// The Frobenius norm.
    #[must_use]
    pub fn frobenius(&self) -> f64 {
        super::blas::nrm2(&self.values)
    }

    /// The elements on the diagonal.
    pub fn diagonal(&self) -> impl Iterator<Item = f64> + '_ {
        (0..self.n).map(|j| self[(j, j)])
    }
}

/// A singular value decomposition `A = U diag(s) V^T`, the values in falling order.
#[derive(Clone, Debug)]
pub struct Svd {
    /// The left vectors, as columns. Columns of singular values that are zero are zero.
    pub u: Matrix,
    /// The singular values.
    pub values: Vec<f64>,
    /// The right vectors, as columns.
    pub v: Matrix,
}

/// The singular value decomposition by one-sided Jacobi rotations.
#[must_use]
pub fn svd(a: &Matrix) -> Svd {
    let n = a.n;
    let mut w = a.clone();
    let mut v = Matrix::from_fn(n, |i, j| f64::from(u8::from(i == j)));
    for _sweep in 0..60 {
        let mut rotated = false;
        for p in 0..n {
            for q in p + 1..n {
                let (mut alpha, mut beta, mut gamma) = (0.0_f64, 0.0_f64, 0.0_f64);
                for i in 0..n {
                    alpha += w[(i, p)] * w[(i, p)];
                    beta += w[(i, q)] * w[(i, q)];
                    gamma += w[(i, p)] * w[(i, q)];
                }
                if gamma == 0.0 || gamma.abs() <= 1e-15 * (alpha * beta).sqrt() {
                    continue;
                }
                rotated = true;
                let zeta = (beta - alpha) / (2.0 * gamma);
                let t = zeta.signum() / (zeta.abs() + (1.0 + zeta * zeta).sqrt());
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = c * t;
                for m in [&mut w, &mut v] {
                    for i in 0..n {
                        let (x, y) = (m[(i, p)], m[(i, q)]);
                        m[(i, p)] = c * x - s * y;
                        m[(i, q)] = s * x + c * y;
                    }
                }
            }
        }
        if !rotated {
            break;
        }
    }
    let norms: Vec<f64> = (0..n)
        .map(|j| (0..n).map(|i| w[(i, j)] * w[(i, j)]).sum::<f64>().sqrt())
        .collect();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| norms[b].total_cmp(&norms[a]));
    let values: Vec<f64> = order.iter().map(|&j| norms[j]).collect();
    let u = Matrix::from_fn(n, |i, j| {
        if values[j] > 0.0 {
            w[(i, order[j])] / values[j]
        } else {
            0.0
        }
    });
    let v = Matrix::from_fn(n, |i, j| v[(i, order[j])]);
    Svd { u, values, v }
}

/// The singular values, in falling order.
#[must_use]
pub fn singular_values(a: &Matrix) -> Vec<f64> {
    svd(a).values
}

/// The eigenvalues (real and imaginary parts) of a real matrix without symmetry. Of a conjugate pair the value
/// with the positive imaginary part comes first.
///
/// # Errors
/// If the iteration does not converge.
pub fn eigenvalues(matrix: &Matrix) -> Result<Vec<(f64, f64)>> {
    let n = matrix.n;
    let mut a = matrix.clone();
    // Reduction to Hessenberg form by eliminations with pivoting.
    for m in 1..n.saturating_sub(1) {
        let (mut x, mut pivot) = (0.0_f64, m);
        for j in m..n {
            if a[(j, m - 1)].abs() > x.abs() {
                x = a[(j, m - 1)];
                pivot = j;
            }
        }
        if pivot != m {
            for j in m - 1..n {
                let t = a[(pivot, j)];
                a[(pivot, j)] = a[(m, j)];
                a[(m, j)] = t;
            }
            for j in 0..n {
                let t = a[(j, pivot)];
                a[(j, pivot)] = a[(j, m)];
                a[(j, m)] = t;
            }
        }
        if x != 0.0 {
            for i in m + 1..n {
                let mut y = a[(i, m - 1)];
                if y != 0.0 {
                    y /= x;
                    a[(i, m - 1)] = y;
                    for j in m..n {
                        let t = a[(m, j)];
                        a[(i, j)] -= y * t;
                    }
                    for j in 0..n {
                        let t = a[(j, i)];
                        a[(j, m)] += y * t;
                    }
                }
            }
        }
    }
    for i in 2..n {
        for j in 0..i - 1 {
            a[(i, j)] = 0.0;
        }
    }
    // Shifted QR steps on the Hessenberg matrix, deflating from the bottom.
    let mut values = vec![(0.0_f64, 0.0_f64); n];
    let mut norm = 0.0_f64;
    for i in 0..n {
        for j in i.saturating_sub(1)..n {
            norm += a[(i, j)].abs();
        }
    }
    let sign = |a: f64, b: f64| if b >= 0.0 { a.abs() } else { -a.abs() };
    let mut end = n as isize - 1;
    let mut shift = 0.0_f64;
    while end >= 0 {
        let nn = end as usize;
        let mut iterations = 0;
        loop {
            let mut l = nn;
            while l >= 1 {
                let mut s = a[(l - 1, l - 1)].abs() + a[(l, l)].abs();
                if s == 0.0 {
                    s = norm;
                }
                if a[(l, l - 1)].abs() + s == s {
                    a[(l, l - 1)] = 0.0;
                    break;
                }
                l -= 1;
            }
            let mut x = a[(nn, nn)];
            if l == nn {
                values[nn] = (x + shift, 0.0);
                end -= 1;
                break;
            }
            let mut y = a[(nn - 1, nn - 1)];
            let mut w = a[(nn, nn - 1)] * a[(nn - 1, nn)];
            if l == nn - 1 {
                let p = 0.5 * (y - x);
                let q = p * p + w;
                let mut z = q.abs().sqrt();
                x += shift;
                if q >= 0.0 {
                    z = p + sign(z, p);
                    values[nn - 1] = (x + z, 0.0);
                    values[nn] = (if z == 0.0 { x + z } else { x - w / z }, 0.0);
                } else {
                    values[nn - 1] = (x + p, z);
                    values[nn] = (x + p, -z);
                }
                end -= 2;
                break;
            }
            if iterations == 60 {
                return Err(Error::Invalid(
                    "multisecant mixing: the eigenvalues of a small matrix did not converge".into(),
                ));
            }
            if iterations == 10 || iterations == 20 {
                shift += x;
                for i in 0..=nn {
                    a[(i, i)] -= x;
                }
                let s = a[(nn, nn - 1)].abs() + a[(nn - 1, nn - 2)].abs();
                x = 0.75 * s;
                y = x;
                w = -0.4375 * s * s;
            }
            iterations += 1;
            let (mut p, mut q, mut r, mut z);
            let mut m = nn - 2;
            loop {
                z = a[(m, m)];
                let rr = x - z;
                let ss = y - z;
                p = (rr * ss - w) / a[(m + 1, m)] + a[(m, m + 1)];
                q = a[(m + 1, m + 1)] - z - rr - ss;
                r = a[(m + 2, m + 1)];
                let s = p.abs() + q.abs() + r.abs();
                p /= s;
                q /= s;
                r /= s;
                if m == l {
                    break;
                }
                let u = a[(m, m - 1)].abs() * (q.abs() + r.abs());
                let v = p.abs() * (a[(m - 1, m - 1)].abs() + z.abs() + a[(m + 1, m + 1)].abs());
                if u + v == v {
                    break;
                }
                m -= 1;
            }
            for i in m + 2..=nn {
                a[(i, i - 2)] = 0.0;
                if i != m + 2 {
                    a[(i, i - 3)] = 0.0;
                }
            }
            for k in m..nn {
                if k != m {
                    p = a[(k, k - 1)];
                    q = a[(k + 1, k - 1)];
                    r = if k == nn - 1 { 0.0 } else { a[(k + 2, k - 1)] };
                    x = p.abs() + q.abs() + r.abs();
                    if x != 0.0 {
                        p /= x;
                        q /= x;
                        r /= x;
                    }
                }
                let s = sign((p * p + q * q + r * r).sqrt(), p);
                if s != 0.0 {
                    if k == m {
                        if l != m {
                            a[(k, k - 1)] = -a[(k, k - 1)];
                        }
                    } else {
                        a[(k, k - 1)] = -s * x;
                    }
                    p += s;
                    x = p / s;
                    y = q / s;
                    z = r / s;
                    q /= p;
                    r /= p;
                    for j in k..=nn {
                        let mut t = a[(k, j)] + q * a[(k + 1, j)];
                        if k != nn - 1 {
                            t += r * a[(k + 2, j)];
                            a[(k + 2, j)] -= t * z;
                        }
                        a[(k + 1, j)] -= t * y;
                        a[(k, j)] -= t * x;
                    }
                    let last = if nn < k + 3 { nn } else { k + 3 };
                    for i in l..=last {
                        let mut t = x * a[(i, k)] + y * a[(i, k + 1)];
                        if k != nn - 1 {
                            t += z * a[(i, k + 2)];
                            a[(i, k + 2)] -= t * r;
                        }
                        a[(i, k + 1)] -= t * q;
                        a[(i, k)] -= t;
                    }
                }
            }
        }
    }
    Ok(values)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample(n: usize) -> Matrix {
        // Not symmetric, no special structure.
        Matrix::from_fn(n, |i, j| {
            ((i * 7 + j * 13 + 3) % 11) as f64 / 11.0 - 0.4 + if i == j { 1.5 } else { 0.0 }
        })
    }

    #[test]
    fn singular_value_decomposition_restores_the_matrix() {
        for n in [1, 2, 3, 5, 8] {
            let a = sample(n);
            let d = svd(&a);
            for j in 1..n {
                assert!(d.values[j - 1] >= d.values[j]);
            }
            let scaled = Matrix::from_fn(n, |i, j| d.u[(i, j)] * d.values[j]);
            let back = scaled.times(&d.v.transposed());
            let unit = d.v.transposed().times(&d.v);
            for i in 0..n {
                for j in 0..n {
                    assert!((back[(i, j)] - a[(i, j)]).abs() < 1e-14, "{n} {i} {j}");
                    assert!((unit[(i, j)] - f64::from(u8::from(i == j))).abs() < 1e-14);
                }
            }
        }
        // A matrix of rank one: one singular value, the others zero to rounding.
        let a = Matrix::from_fn(3, |i, j| (i as f64 + 1.0) * (j as f64 + 2.0));
        let s = singular_values(&a);
        assert!(
            (s[0] - (14.0_f64 * 29.0).sqrt()).abs() < 1e-13 && s[1] < 1e-14 && s[2] < 1e-14,
            "{s:?}"
        );
    }

    #[test]
    fn eigenvalues_of_matrices_with_known_spectrum() {
        // The companion matrix of (x - 1)(x - 2)(x^2 + 1)(x + 3) = x^5 - 6x^3 + 6x^2 - 7x + 6.
        let coefficients = [6.0, -7.0, 6.0, -6.0, 0.0];
        let mut a = Matrix::zeros(5);
        for i in 1..5 {
            a[(i, i - 1)] = 1.0;
        }
        for i in 0..5 {
            a[(i, 4)] = -coefficients[i];
        }
        let mut found = eigenvalues(&a).expect("converges");
        found.sort_by(|a, b| a.0.total_cmp(&b.0).then(b.1.total_cmp(&a.1)));
        let expected = [(-3.0, 0.0), (0.0, 1.0), (0.0, -1.0), (1.0, 0.0), (2.0, 0.0)];
        for (f, e) in found.iter().zip(expected) {
            assert!((f.0 - e.0).abs() < 1e-13 && (f.1 - e.1).abs() < 1e-13, "{found:?}");
        }
        // The pair comes with the positive imaginary part first.
        let pair = eigenvalues(&Matrix::from_fn(2, |i, j| [[0.0, -2.0], [2.0, 0.0]][i][j])).expect("converges");
        assert_eq!(pair, vec![(0.0, 2.0), (0.0, -2.0)]);
        // Trace and determinant of a general matrix; a symmetric one has the squares of its singular values.
        for n in [1, 2, 4, 7, 12] {
            let a = sample(n);
            let e = eigenvalues(&a).expect("converges");
            let trace: f64 = a.diagonal().sum();
            assert!((e.iter().map(|v| v.0).sum::<f64>() - trace).abs() < 1e-12, "{n}");
            assert!(e.iter().map(|v| v.1).sum::<f64>().abs() < 1e-12);
            let gram = a.transposed().times(&a);
            let mut squares: Vec<f64> = eigenvalues(&gram).expect("converges").iter().map(|v| v.0).collect();
            squares.sort_by(|a, b| b.total_cmp(a));
            for (q, s) in squares.iter().zip(singular_values(&a)) {
                assert!((q - s * s).abs() < 1e-12 * squares[0], "{n}: {q} {}", s * s);
            }
        }
    }
}
