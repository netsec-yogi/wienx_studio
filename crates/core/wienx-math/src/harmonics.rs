//! Complex spherical harmonics in the Condon-Shortley convention.

use num_complex::Complex64;

/// Position of `Y_lm` in the array returned by [`spherical_harmonics`].
pub fn lm_index(l: usize, m: i32) -> usize {
    debug_assert!(m.unsigned_abs() as usize <= l);
    (l * (l + 1)).wrapping_add_signed(m as isize)
}

/// All `Y_lm` of the direction of `v` for `l <= lmax`, ordered `(0,0), (1,-1), (1,0), (1,1), ...`.
///
/// `v` need not be normalized. A zero vector is treated as pointing along +z, and a vector on the
/// z axis has azimuth 0, as in WIEN2k (`ylm.f`).
///
/// Recursions: `Y_ll` from `Y_(l-1)(l-1)`; `Y_l(l-1)` from the same; the rest by the three-term
/// relation in `l` at fixed `m`. Negative `m` follow from `Y_l(-m) = (-1)^m conj(Y_lm)`.
pub fn spherical_harmonics(v: [f64; 3], lmax: usize) -> Vec<Complex64> {
    let rho = v[0].hypot(v[1]);
    let r = rho.hypot(v[2]);
    let (cos_t, sin_t) = if r > 0.0 { (v[2] / r, rho / r) } else { (1.0, 0.0) };
    let phase = if rho > 0.0 {
        Complex64::new(v[0] / rho, v[1] / rho)
    } else {
        Complex64::new(1.0, 0.0)
    };

    let mut y = vec![Complex64::new(0.0, 0.0); (lmax + 1) * (lmax + 1)];
    y[0].re = 0.5 / std::f64::consts::PI.sqrt();
    for l in 1..=lmax {
        let lf = l as f64;
        let prev = y[lm_index(l - 1, l as i32 - 1)];
        y[lm_index(l, l as i32)] = -((2.0 * lf + 1.0) / (2.0 * lf)).sqrt() * sin_t * phase * prev;
        y[lm_index(l, l as i32 - 1)] = (2.0 * lf + 1.0).sqrt() * cos_t * prev;
        for m in 0..l.saturating_sub(1) {
            let (mf, mi) = (m as f64, m as i32);
            let norm = ((lf + mf) * (lf - mf)).sqrt();
            let a = cos_t * (4.0 * lf * lf - 1.0).sqrt() / norm;
            let b = ((2.0 * lf + 1.0) / (2.0 * lf - 3.0) * (lf + mf - 1.0) * (lf - mf - 1.0)).sqrt() / norm;
            y[lm_index(l, mi)] = a * y[lm_index(l - 1, mi)] - b * y[lm_index(l - 2, mi)];
        }
        for m in 1..=l as i32 {
            let sign = if m % 2 == 0 { 1.0 } else { -1.0 };
            y[lm_index(l, -m)] = sign * y[lm_index(l, m)].conj();
        }
    }
    y
}

/// `YLM` of WIEN2k (`ylm.f`), operation by operation, for programs whose results must agree with
/// the original to the last bit. Same values and ordering as [`spherical_harmonics`], which
/// differs from this in rounding only.
pub fn ylm(v: [f64; 3], lmax: usize) -> Vec<Complex64> {
    let mut y = vec![Complex64::new(0.0, 0.0); (lmax + 1) * (lmax + 1)];
    let pi = 4.0 * 1f64.atan();
    let mut yllr = 1.0 / (4.0 * pi).sqrt();
    y[0] = Complex64::new(yllr, 0.0);
    if lmax == 0 {
        return y;
    }
    let abmax = v[0].abs().max(v[1].abs());
    let (cosph, sinph) = if abmax > 0.0 {
        let (a, b) = (v[0] / abmax, v[1] / abmax);
        let ab = (a * a + b * b).sqrt();
        (a / ab, b / ab)
    } else {
        (1.0, 0.0)
    };
    let abcmax = abmax.max(v[2].abs());
    let (costh, sinth) = if abcmax > 0.0 {
        let (a, b, c) = (v[0] / abcmax, v[1] / abcmax, v[2] / abcmax);
        let ab = a * a + b * b;
        let abc = (ab + c * c).sqrt();
        (c / abc, ab.sqrt() / abc)
    } else {
        (1.0, 0.0)
    };
    // One-based positions as in the original; `at` converts.
    let at = |i: usize| i - 1;
    let conj_times = |s: f64, z: Complex64| Complex64::new(s * z.re, s * -z.im);
    y[at(3)] = Complex64::new(3f64.sqrt() * yllr * costh, 0.0);
    let temp1 = -(1.5f64.sqrt()) * yllr * sinth;
    y[at(4)] = Complex64::new(temp1 * cosph, temp1 * sinph);
    y[at(2)] = Complex64::new(-y[at(4)].re, y[at(4)].im);
    for l in 2..=lmax {
        let mut index = l * l + 1;
        let mut index2 = index + 2 * l;
        let mut msign = 1.0 - 2.0 * (l % 2) as f64;
        let (yl1l1r, yl1l1i) = (y[at(index - 1)].re, y[at(index - 1)].im);
        let temp1 = -(((2 * l + 1) as f64 / (2 * l) as f64).sqrt()) * sinth;
        yllr = temp1 * (cosph * yl1l1r - sinph * yl1l1i);
        let ylli = temp1 * (cosph * yl1l1i + sinph * yl1l1r);
        y[at(index2)] = Complex64::new(yllr, ylli);
        y[at(index)] = conj_times(msign, y[at(index2)]);
        index2 -= 1;
        index += 1;
        let temp2 = ((2 * l + 1) as f64).sqrt() * costh;
        y[at(index2)] = Complex64::new(temp2 * yl1l1r, temp2 * yl1l1i);
        y[at(index)] = conj_times(-msign, y[at(index2)]);
        if l < 2 {
            continue;
        }
        index2 -= 1;
        index += 1;
        let mut i4l2 = index2 + 2 - 4 * l;
        let mut i2l = index2 - 2 * l;
        let d4ll1c = costh * ((4 * l * l - 1) as f64).sqrt();
        let d2l13 = -(((2 * l + 1) as f64 / (2 * l - 3) as f64).sqrt());
        for m in (0..=l - 2).rev() {
            let temp1 = 1.0 / (((l + m) * (l - m)) as f64).sqrt();
            let temp2 = d4ll1c * temp1;
            let temp3 = d2l13 * (((l + m - 1) * (l - m - 1)) as f64).sqrt() * temp1;
            let ylmr = temp2 * y[at(i2l)].re + temp3 * y[at(i4l2)].re;
            let ylmi = temp2 * y[at(i2l)].im + temp3 * y[at(i4l2)].im;
            y[at(index2)] = Complex64::new(ylmr, ylmi);
            y[at(index)] = conj_times(msign, y[at(index2)]);
            msign = -msign;
            index2 = index2.wrapping_sub(1);
            index += 1;
            i4l2 = i4l2.wrapping_sub(1);
            i2l = i2l.wrapping_sub(1);
        }
    }
    y
}

#[cfg(test)]
mod ylm_tests {
    use super::*;

    #[test]
    fn transcription_agrees_with_the_recursion_above() {
        for v in [
            [0.3, -0.7, 0.2],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            [-0.2, 0.5, -0.9],
            [0.0, 0.0, -2.0],
        ] {
            let (a, b) = (ylm(v, 10), spherical_harmonics(v, 10));
            for (x, y) in a.iter().zip(&b) {
                assert!((x - y).norm() < 2e-13, "{v:?} {x} {y}");
            }
        }
    }
}
