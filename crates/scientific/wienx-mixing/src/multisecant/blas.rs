//! The few vector operations of the original, in the order of operations of WIEN2k's own BLAS
//! (`SRC_lib/blas_lapw`, the reference of DECISIONS D-025).

/// `DNRM2`: the Euclidean norm with scaling against overflow (the version of 1993 with `DLASSQ` inline).
#[must_use]
pub fn nrm2(x: &[f64]) -> f64 {
    match x {
        [] => 0.0,
        [one] => one.abs(),
        _ => {
            let (mut scale, mut ssq) = (0.0_f64, 1.0_f64);
            for &v in x {
                if v != 0.0 {
                    let a = v.abs();
                    if scale < a {
                        ssq = 1.0 + ssq * (scale / a).powi(2);
                        scale = a;
                    } else {
                        ssq += (a / scale).powi(2);
                    }
                }
            }
            scale * ssq.sqrt()
        }
    }
}

/// `dnrm2K` of `SRC_mixer/charge.f`: the norm from a compensated sum of squares, without scaling.
#[must_use]
pub fn nrm2k(x: &[f64]) -> f64 {
    let (mut c, mut sum) = (0.0_f64, 0.0_f64);
    for &v in x {
        let y = v * v - c;
        let t = sum + y;
        c = (t - sum) - y;
        sum = t;
    }
    (sum - c * 0.5).sqrt()
}

/// `ddotK` of `SRC_mixer/charge.f`: the scalar product by a compensated sum.
#[must_use]
pub fn dotk(x: &[f64], y: &[f64]) -> f64 {
    let (mut c, mut sum) = (0.0_f64, 0.0_f64);
    for (a, b) in x.iter().zip(y) {
        let v = a * b - c;
        let t = sum + v;
        c = (t - sum) - v;
        sum = t;
    }
    sum - c * 0.5
}

/// `DSCAL`.
pub fn scal(factor: f64, x: &mut [f64]) {
    for v in x {
        *v *= factor;
    }
}

/// `DAXPY`: `y` plus `factor` times `x`.
pub fn axpy(factor: f64, x: &[f64], y: &mut [f64]) {
    if factor == 0.0 {
        return;
    }
    for (b, a) in y.iter_mut().zip(x) {
        *b += factor * a;
    }
}

/// `DGEMV('N')` with the columns given one by one: `y` plus `factor` times the sum of the columns weighted
/// by `x`, column by column as the reference routine does.
pub fn add_columns(factor: f64, columns: &[Vec<f64>], x: &[f64], y: &mut [f64]) {
    for (column, weight) in columns.iter().zip(x) {
        if *weight != 0.0 {
            let t = factor * weight;
            for (b, a) in y.iter_mut().zip(column) {
                *b += t * a;
            }
        }
    }
}

/// `DGEMV('T')`: `y` plus `factor` times the scalar products of the columns with `x`.
pub fn add_products(factor: f64, columns: &[Vec<f64>], x: &[f64], y: &mut [f64]) {
    for (column, b) in columns.iter().zip(y) {
        let mut t = 0.0;
        for (a, v) in column.iter().zip(x) {
            t += a * v;
        }
        *b += factor * t;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn norms_agree_on_ordinary_vectors_and_scaling_avoids_overflow() {
        let x = [3.0, -4.0, 0.0, 12.0];
        assert_eq!(nrm2(&x), 13.0);
        assert_eq!(nrm2k(&x), 13.0);
        assert_eq!(nrm2(&[-2.5]), 2.5);
        assert_eq!(nrm2(&[]), 0.0);
        let big = [1e200, 1e200];
        assert!((nrm2(&big) / 1e200 - 2f64.sqrt()).abs() < 1e-15);
        assert!(!nrm2k(&big).is_finite());
        assert_eq!(dotk(&x, &[1.0, 1.0, 5.0, 0.5]), 5.0);
        let columns = vec![vec![1.0, 2.0], vec![3.0, 4.0]];
        let mut y = vec![1.0, 1.0];
        add_columns(2.0, &columns, &[1.0, -1.0], &mut y);
        assert_eq!(y, vec![-3.0, -3.0]);
        let mut z = vec![0.0, 10.0];
        add_products(0.5, &columns, &[2.0, 4.0], &mut z);
        assert_eq!(z, vec![5.0, 21.0]);
        axpy(2.0, &[1.0, 1.0], &mut z);
        scal(0.5, &mut z);
        assert_eq!(z, vec![3.5, 11.5]);
    }
}
