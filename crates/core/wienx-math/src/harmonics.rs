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
