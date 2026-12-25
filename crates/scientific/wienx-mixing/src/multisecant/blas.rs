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
    }
}
