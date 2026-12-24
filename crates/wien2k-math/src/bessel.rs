//! Spherical Bessel functions of the first kind.

/// `j_l(x)` for `l = 0..=lmax` and `x >= 0`.
///
/// Uses Miller's downward recurrence normalized by `sum (2l+1) j_l^2 = 1`, and the ascending series
/// for small `x`.
///
/// WIEN2k (`sphbes.f`) truncates the series after two correction terms for `x <= 0.1`, which leaves
/// an error of up to about 2e-10. This version is accurate to rounding there, so the two differ by
/// that amount.
///
/// # Panics
/// If `x` is negative or not finite.
pub fn spherical_bessel(lmax: usize, x: f64) -> Vec<f64> {
    assert!(
        x >= 0.0 && x.is_finite(),
        "spherical_bessel needs a finite x >= 0, got {x}"
    );
    if x < 0.5 {
        return small_argument(lmax, x);
    }
    let top = (lmax as f64).max(x);
    let start = (top + 20.0 + (40.0 * top).sqrt()) as usize;
    let mut j = vec![0.0; lmax + 1];
    let (mut above, mut here) = (0.0, 1e-30_f64);
    let mut norm = (2 * start + 1) as f64 * here * here;
    for l in (0..start).rev() {
        let below = (2 * l + 3) as f64 / x * here - above;
        (above, here) = (here, below);
        norm += (2 * l + 1) as f64 * here * here;
        if l <= lmax {
            j[l] = here;
        }
        if here.abs() > 1e100 {
            above *= 1e-100;
            here *= 1e-100;
            norm *= 1e-200;
            for v in &mut j {
                *v *= 1e-100;
            }
        }
    }
    let scale = 1.0 / norm.sqrt();
    for v in &mut j {
        *v *= scale;
    }
    j
}

fn small_argument(lmax: usize, x: f64) -> Vec<f64> {
    let q = 0.5 * x * x;
    let mut leading = 1.0; // x^l / (2l+1)!!
    (0..=lmax)
        .map(|l| {
            if l > 0 {
                leading *= x / (2 * l + 1) as f64;
            }
            let (mut term, mut sum, mut k) = (1.0_f64, 1.0_f64, 1);
            while term.abs() > 1e-18 {
                term *= -q / (k * (2 * (l + k) + 1)) as f64;
                sum += term;
                k += 1;
            }
            leading * sum
        })
        .collect()
}

/// Derivatives `dj_l/dx` from the values `j` returned by [`spherical_bessel`] at the same `x`.
///
/// `j` must hold at least `l = 0` and `l = 1`.
pub fn spherical_bessel_derivatives(j: &[f64], x: f64) -> Vec<f64> {
    assert!(j.len() >= 2, "need j_0 and j_1");
    if x <= 1e-5 {
        // The recurrence divides by x; use the limit, as dvbes1.f does.
        return (0..j.len()).map(|l| if l == 1 { 1.0 / 3.0 } else { 0.0 }).collect();
    }
    (0..j.len())
        .map(|l| {
            if l == 0 {
                -j[1]
            } else {
                j[l - 1] - (l + 1) as f64 / x * j[l]
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn closed_forms_and_matching_of_the_two_branches() {
        for x in [1e-3, 0.05, 0.1, 0.4999, 0.5, 2.0, 9.7, 40.0] {
            let j = spherical_bessel(6, x);
            let (s, c) = f64::sin_cos(x);
            assert!((j[0] - s / x).abs() < 1e-14, "x={x}");
            if x > 0.3 {
                assert!((j[1] - (s / x - c) / x).abs() < 1e-14, "x={x}");
            }
        }
        let j = spherical_bessel(3, 0.0);
        assert_eq!(j, vec![1.0, 0.0, 0.0, 0.0]);
    }
}
