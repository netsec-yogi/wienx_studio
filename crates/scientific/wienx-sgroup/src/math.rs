//! Vectors and 3×3 matrices with the tolerance comparisons of the original program.
//!
//! The order of the floating-point operations is that of the original, so that
//! comparisons against the tolerance fall the same way.

/// A vector of three components.
pub type V3 = [f64; 3];
/// A 3×3 matrix, row by row.
pub type M3 = [[f64; 3]; 3];

/// The unit matrix.
pub const ONE: M3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// Degrees to radians, as the original writes it (`PI/180.*x`).
pub fn rad(degrees: f64) -> f64 {
    std::f64::consts::PI / 180. * degrees
}

/// Radians to degrees, as the original writes it (`180./PI*x`).
pub fn deg(radians: f64) -> f64 {
    180. / std::f64::consts::PI * radians
}

/// `|x - y| < tol`
pub fn eq(x: f64, y: f64, tol: f64) -> bool {
    (x - y).abs() < tol
}

/// `x < y` by more than the tolerance.
pub fn lt(x: f64, y: f64, tol: f64) -> bool {
    x < y && (x - y).abs() > tol
}

/// `x > y` by more than the tolerance.
pub fn gt(x: f64, y: f64, tol: f64) -> bool {
    x > y && (x - y).abs() > tol
}

/// `x < y` or equal within the tolerance.
pub fn le(x: f64, y: f64, tol: f64) -> bool {
    x < y || (x - y).abs() < tol
}

/// `|x - y| > tol`
pub fn ne(x: f64, y: f64, tol: f64) -> bool {
    (x - y).abs() > tol
}

/// Matrix times vector.
pub fn mul_mv(a: &M3, r: &V3) -> V3 {
    let mut p = [0.0; 3];
    for i in 0..3 {
        for j in 0..3 {
            p[i] += a[i][j] * r[j];
        }
    }
    p
}

/// Matrix times matrix.
pub fn mul_mm(a: &M3, b: &M3) -> M3 {
    let mut c = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                c[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    c
}

/// Transposed matrix.
pub fn transp(a: &M3) -> M3 {
    let mut b = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            b[i][j] = a[j][i];
        }
    }
    b
}

/// Column `n` of a matrix.
pub fn column(a: &M3, n: usize) -> V3 {
    [a[0][n], a[1][n], a[2][n]]
}

/// Length of a vector.
pub fn norm(r: &V3) -> f64 {
    (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt()
}

/// Distance between two points.
pub fn dist(a: &V3, b: &V3) -> f64 {
    ((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2])).sqrt()
}

/// Root of the summed squared differences of all elements of two matrices.
pub fn dist_m(a: &M3, b: &M3) -> f64 {
    let mut s = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            s += (a[i][j] - b[i][j]) * (a[i][j] - b[i][j]);
        }
    }
    s.sqrt()
}

/// Sum of two vectors.
pub fn add(a: &V3, b: &V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// Difference of two vectors.
pub fn sub(a: &V3, b: &V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// Vector times a number.
pub fn scale(c: f64, a: &V3) -> V3 {
    [c * a[0], c * a[1], c * a[2]]
}

/// Scalar product.
pub fn dot(a: &V3, b: &V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Brings each component into `[0, 1)`; components within the tolerance of an integer become zero.
pub fn reduce(r: &V3, tol: f64) -> V3 {
    let mut out = *r;
    for x in &mut out {
        *x -= x.round_ties_even();
        if x.abs() < tol {
            *x = 0.;
        } else if *x < 0. {
            *x += 1.;
        }
    }
    out
}

/// Volume spanned by three vectors (absolute value).
pub fn volume(r0: &V3, r1: &V3, r2: &V3) -> f64 {
    (r0[0] * r1[1] * r2[2] + r0[1] * r1[2] * r2[0] + r1[0] * r2[1] * r0[2]
        - r2[0] * r1[1] * r0[2]
        - r0[0] * r1[2] * r2[1]
        - r1[0] * r0[1] * r2[2])
        .abs()
}

/// Determinant.
pub fn det(a: &M3) -> f64 {
    a[0][0] * a[1][1] * a[2][2] + a[0][1] * a[1][2] * a[2][0] + a[1][0] * a[2][1] * a[0][2]
        - a[2][0] * a[1][1] * a[0][2]
        - a[2][1] * a[1][2] * a[0][0]
        - a[0][1] * a[1][0] * a[2][2]
}

/// Inverse matrix. A singular matrix is returned unchanged, as the original leaves its argument.
pub fn inv(a: &M3) -> M3 {
    let d = det(a);
    if d.abs() < 1e-28 {
        return *a;
    }
    [
        [
            (a[1][1] * a[2][2] - a[2][1] * a[1][2]) / d,
            -(a[0][1] * a[2][2] - a[2][1] * a[0][2]) / d,
            (a[0][1] * a[1][2] - a[1][1] * a[0][2]) / d,
        ],
        [
            -(a[1][0] * a[2][2] - a[2][0] * a[1][2]) / d,
            (a[0][0] * a[2][2] - a[2][0] * a[0][2]) / d,
            -(a[0][0] * a[1][2] - a[1][0] * a[0][2]) / d,
        ],
        [
            (a[1][0] * a[2][1] - a[2][0] * a[1][1]) / d,
            -(a[0][0] * a[2][1] - a[2][0] * a[0][1]) / d,
            (a[0][0] * a[1][1] - a[1][0] * a[0][1]) / d,
        ],
    ]
}

/// The matrix minus the unit matrix.
pub fn minus_one(a: &M3) -> M3 {
    let mut b = *a;
    b[0][0] -= 1.;
    b[1][1] -= 1.;
    b[2][2] -= 1.;
    b
}

/// Sets components smaller than the tolerance to zero.
pub fn round_v(r: &mut V3, tol: f64) {
    for x in r {
        if x.abs() < tol {
            *x = 0.;
        }
    }
}

/// Sets elements smaller than the tolerance to zero.
pub fn round_m(a: &mut M3, tol: f64) {
    for row in a {
        round_v(row, tol);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reduce_wraps_and_snaps() {
        assert_eq!(reduce(&[1.25, -0.25, 0.99999], 1e-4), [0.25, 0.75, 0.0]);
        assert_eq!(reduce(&[0.5, 1.5, -0.5], 1e-4), [0.5, 0.5, 0.5]);
    }

    #[test]
    fn inverse_times_matrix_is_one() {
        let a = [[2.0, 1.0, 0.0], [0.0, 1.0, 3.0], [1.0, 0.0, 1.0]];
        let p = mul_mm(&inv(&a), &a);
        assert!(dist_m(&p, &ONE) < 1e-14);
    }
}
