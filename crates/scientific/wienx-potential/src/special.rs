//! Small numerical routines of `lapw0`, transcribed operation by operation: integer powers as the
//! Fortran run-time library forms them, spherical Bessel functions (`sphbes.f`), spherical harmonics
//! (`YLM_3` of `ykav.f`), compensated summation (`KSumC`) and the cubic harmonic coefficients.

use wienx_core::{Error, Result};
use wienx_math::Complex64;

/// Largest `l` of the spherical harmonics (`LMAX2`).
pub const LMAX2: usize = 10;

/// `x**n` for an integer `n`, by repeated squaring in the order of the GNU run-time library.
pub fn powi(x: f64, n: i32) -> f64 {
    let mut u = n.unsigned_abs();
    let mut x = x;
    let mut y = if u % 2 == 1 { x } else { 1.0 };
    loop {
        u >>= 1;
        if u == 0 {
            break;
        }
        x *= x;
        if u % 2 == 1 {
            y *= x;
        }
    }
    if n < 0 {
        1.0 / y
    } else {
        y
    }
}

/// `z**n` for a complex `z` and an integer `n >= 0`, as the GNU Fortran library forms it.
pub fn cpowi(z: Complex64, n: u32) -> Complex64 {
    let mut pow = Complex64::new(1.0, 0.0);
    if n == 0 {
        return pow;
    }
    let (mut u, mut x) = (n, z);
    loop {
        if u & 1 == 1 {
            pow *= x;
        }
        u >>= 1;
        if u == 0 {
            return pow;
        }
        x *= x;
    }
}

/// Complex quotient by Smith's method, as compiled Fortran forms it.
pub fn cdiv(a: Complex64, b: Complex64) -> Complex64 {
    if b.re.abs() < b.im.abs() {
        let ratio = b.re / b.im;
        let denom = b.re * ratio + b.im;
        Complex64::new((a.re * ratio + a.im) / denom, (a.im * ratio - a.re) / denom)
    } else {
        let ratio = b.im / b.re;
        let denom = b.im * ratio + b.re;
        Complex64::new((a.im * ratio + a.re) / denom, (a.im - a.re * ratio) / denom)
    }
}

/// Complex times real as compiled Fortran forms it: the real number is made complex first. The value
/// is that of multiplying both parts; the signs of zeros can differ, and they show in the files.
pub fn zr(z: Complex64, r: f64) -> Complex64 {
    z * Complex64::new(r, 0.0)
}

/// Complex divided by real, formed like [`zr`].
pub fn zdr(z: Complex64, r: f64) -> Complex64 {
    cdiv(z, Complex64::new(r, 0.0))
}

/// One step of a compensated (Kahan) sum of complex numbers: adds `add` to `sum`, with the running
/// error in `excess`.
pub fn ksum(sum: &mut Complex64, add: Complex64, excess: &mut Complex64) {
    let y = add - *excess;
    let t = *sum + y;
    *excess = (t - *sum) - y;
    *sum = t;
}

/// `SPHBES(N, X, FJ)`: spherical Bessel functions `j_0 … j_n` of `x >= 0`.
///
/// For `x <= 0.1` the series is cut after two correction terms, as in the original.
///
/// # Errors
/// If `n < 2` and `x > 0.1`: there the original writes in front of its array and returns values
/// that are wrong by some percent (defect D-20), which cannot be reproduced.
pub fn sphbes(n: usize, x: f64) -> Result<Vec<f64>> {
    let mut fj = vec![0.0; n + 2];
    if x <= 0.1 {
        let hfxsq = 0.5 * x * x;
        let (mut xl, mut twm) = (1.0f64, 1.0f64);
        let mut m = 0;
        loop {
            m += 1;
            let mut ta = xl;
            twm += 2.0;
            xl /= twm;
            ta -= xl * hfxsq;
            let xlp = xl / (twm + 2.0);
            fj[m - 1] = ta + 0.5 * xlp * hfxsq * hfxsq;
            xl *= x;
            if m > n {
                break;
            }
        }
        fj.truncate(n + 1);
        return Ok(fj);
    }
    if n < 2 {
        return Err(Error::Invalid(
            "spherical Bessel functions of order below 2 are not available (lapw0 defect D-20)".into(),
        ));
    }
    let nf = n as f64;
    let mut cufac = 4.2;
    if x < nf - 2.0 {
        cufac = 10.5 / (nf + 0.5 - x);
    }
    let mut ns = (nf + 5.0 + x * cufac) as i64;
    ns = (ns as f64 + 15.0 / (1.0 + x.sqrt())) as i64;
    let (mut ffo, mut ffn) = (0.0f64, 1.0e-25f64);
    let mut m = (ns - 1) as usize;
    let xi = 1.0 / x;
    let mut fm = (m + m) as f64 + 1.0;
    let mut sdr = fm * 1.0e-50;
    loop {
        let mut ffp = fm * xi * ffn - ffo;
        if ffp.abs() >= 1.0e25 {
            sdr *= 1.0e-50;
            ffp *= 1.0e-25;
            ffn *= 1.0e-25;
        }
        sdr += (fm - 2.0) * ffp * ffp;
        ffo = ffn;
        ffn = ffp;
        if m <= n {
            break;
        }
        m -= 1;
        fm -= 2.0;
    }
    // One-based fj(m), fj(m+1) of the original are fj[m-1], fj[m] here.
    fj[m - 1] = ffn;
    fj[m] = ffo;
    loop {
        m -= 1;
        fm -= 2.0;
        loop {
            fj[m - 1] = fm * xi * fj[m] - fj[m + 1];
            if fj[m - 1].abs() < 1.0e25 {
                break;
            }
            for v in &mut fj[m..=n] {
                *v *= 1.0e-25;
            }
            sdr *= 1.0e-50;
        }
        sdr += (fm - 2.0) * fj[m - 1] * fj[m - 1];
        if m <= 1 {
            break;
        }
    }
    let ser = 1.0 / sdr.sqrt();
    fj.truncate(n + 1);
    for v in &mut fj {
        *v *= ser;
    }
    Ok(fj)
}

/// `YLM_3` for one vector: spherical harmonics up to `lmax`, at index `l (l + 1) + m`.
///
/// Differs from `ylm.f` in rounding: the direction cosines are formed with reciprocals.
pub fn ylm3(v: [f64; 3], lmax: usize) -> Vec<Complex64> {
    let pi = std::f64::consts::PI;
    let mut y = vec![Complex64::new(0.0, 0.0); (lmax + 1) * (lmax + 1)];
    let yllr = 1.0 / (4.0 * pi).sqrt();
    y[0] = Complex64::new(yllr, 0.0);
    if lmax == 0 {
        return y;
    }
    // cart_2_kugel. The second maximum takes the reciprocal of the first, as the original does;
    // that only changes the scaling.
    let (cosph, sinph);
    let mut abmax = v[0].abs().max(v[1].abs());
    if abmax > 0.0 {
        abmax = 1.0 / abmax;
        let a = v[0] * abmax;
        let b = v[1] * abmax;
        let ab = 1.0 / (a * a + b * b).sqrt();
        cosph = a * ab;
        sinph = b * ab;
    } else {
        cosph = 1.0;
        sinph = 0.0;
    }
    let (costh, sinth);
    let mut abcmax = abmax.max(v[2].abs());
    if abcmax > 0.0 {
        abcmax = 1.0 / abcmax;
        let a = v[0] * abcmax;
        let b = v[1] * abcmax;
        let c = v[2] * abcmax;
        let ab = a * a + b * b;
        let abc = 1.0 / (ab + c * c).sqrt();
        costh = c * abc;
        sinth = ab.sqrt() * abc;
    } else {
        costh = 1.0;
        sinth = 0.0;
    }
    let rt3 = 3.0f64.sqrt();
    let rt15 = 1.5f64.sqrt();
    let yllrt = rt3 * yllr;
    y[2] = Complex64::new(yllrt * costh, 0.0);
    let temp1 = -rt15 * yllr * sinth;
    y[3] = Complex64::new(temp1 * cosph, temp1 * sinph);
    y[1] = -y[3].conj();
    let times = |sign: f64, z: Complex64| Complex64::new(sign * z.re, sign * z.im);
    for l in 2..=lmax {
        // One-based indices of the original, minus one when used.
        let mut index = l * l + 1;
        let mut index2 = index + 2 * l;
        let mut msign = 1.0 - 2.0 * (l % 2) as f64;
        let temp1 = -((2 * l + 1) as f64 / (2 * l) as f64).sqrt();
        let p = y[index - 2];
        let yr = temp1 * sinth * (cosph * p.re - sinph * p.im);
        let yi = temp1 * sinth * (cosph * p.im + sinph * p.re);
        y[index2 - 1] = Complex64::new(yr, yi);
        y[index - 1] = times(msign, y[index2 - 1].conj());
        index2 -= 1;
        index += 1;
        let temp2 = ((2 * l + 1) as f64).sqrt();
        let p = y[index - 3];
        y[index2 - 1] = Complex64::new(temp2 * costh * p.re, temp2 * costh * p.im);
        y[index - 1] = times(-msign, y[index2 - 1].conj());
        index2 -= 1;
        index += 1;
        let mut i4l2 = index2 + 2 - 4 * l;
        let mut i2l = index2 - 2 * l;
        let d4ll1c = ((4 * l * l - 1) as f64).sqrt();
        let d2l13 = -((2 * l + 1) as f64 / (2 * l - 3) as f64).sqrt();
        for m in (0..=l - 2).rev() {
            let temp1 = 1.0 / (((l + m) * (l - m)) as f64).sqrt();
            let temp2 = d4ll1c * temp1;
            let temp3 = d2l13 * (((l + m - 1) * (l - m - 1)) as f64).sqrt() * temp1;
            let (a, b) = (y[i2l - 1], y[i4l2 - 1]);
            let yr = temp2 * costh * a.re + temp3 * b.re;
            let yi = temp2 * costh * a.im + temp3 * b.im;
            y[index2 - 1] = Complex64::new(yr, yi);
            y[index - 1] = times(msign, y[index2 - 1].conj());
            msign = -msign;
            index2 -= 1;
            index += 1;
            i4l2 -= 1;
            i2l -= 1;
        }
    }
    y
}

/// Coefficients of the cubic harmonics (`c_kub` of `lapw0`), indexed `[l][m]`.
pub fn c_kub() -> [[f64; 11]; 11] {
    let mut c = [[0.0f64; 11]; 11];
    c[0][0] = 1.0;
    c[3][2] = 1.0;
    c[4][0] = 0.5 * (7.0f64 / 3.0).sqrt();
    c[4][4] = 0.5 * (5.0f64 / 3.0).sqrt();
    c[6][0] = 0.5 * 0.5f64.sqrt();
    c[6][2] = 0.25 * 11.0f64.sqrt();
    c[6][4] = -0.5 * (7.0f64 / 2.0).sqrt();
    c[6][6] = -0.25 * 5.0f64.sqrt();
    c[7][2] = 0.5 * (13.0f64 / 6.0).sqrt();
    c[7][6] = 0.5 * (11.0f64 / 6.0).sqrt();
    c[8][0] = 0.125 * 33.0f64.sqrt();
    c[8][4] = 0.25 * (7.0f64 / 3.0).sqrt();
    c[8][8] = 0.125 * (65.0f64 / 3.0).sqrt();
    c[9][2] = 0.25 * 3.0f64.sqrt();
    c[9][4] = 0.5 * (17.0f64 / 6.0).sqrt();
    c[9][6] = -0.25 * 13.0f64.sqrt();
    c[9][8] = -0.5 * (7.0f64 / 6.0).sqrt();
    c[10][0] = 0.125 * (65.0f64 / 6.0).sqrt();
    c[10][2] = 0.125 * (247.0f64 / 6.0).sqrt();
    c[10][4] = -0.25 * (11.0f64 / 2.0).sqrt();
    c[10][6] = 0.0625 * (19.0f64 / 3.0).sqrt();
    c[10][8] = -0.125 * (187.0f64 / 6.0).sqrt();
    c[10][10] = -0.0625 * 85.0f64.sqrt();
    c
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn integer_powers() {
        assert_eq!(powi(2.0, 10), 1024.0);
        assert_eq!(powi(3.0, 0), 1.0);
        assert_eq!(powi(2.0, -3), 0.125);
        assert_eq!(powi(1.5, 3), 1.5 * (1.5 * 1.5));
        let i = Complex64::new(0.0, 1.0);
        assert_eq!(cpowi(i, 0), Complex64::new(1.0, 0.0));
        assert_eq!(cpowi(i, 3), Complex64::new(0.0, -1.0));
        assert_eq!(cpowi(i, 6), Complex64::new(-1.0, 0.0));
        assert_eq!(
            cdiv(Complex64::new(2.0, 3.0), Complex64::new(0.0, -1.0)),
            Complex64::new(-3.0, 2.0)
        );
        assert_eq!(
            cdiv(Complex64::new(2.0, 3.0), Complex64::new(-1.0, 0.0)),
            Complex64::new(-2.0, -3.0)
        );
    }

    #[test]
    fn bessel_functions_match_closed_forms() {
        for x in [0.05f64, 0.1, 0.11, 0.7, 3.0, 12.5, 40.0] {
            let j = sphbes(11, x).unwrap();
            let j0 = x.sin() / x;
            let j1 = x.sin() / (x * x) - x.cos() / x;
            // The short series below 0.1 is good to about 2e-10 only.
            let tol = if x <= 0.1 { 3e-10 } else { 1e-14 };
            assert!((j[0] - j0).abs() < tol, "j0({x})");
            assert!((j[1] - j1).abs() < tol, "j1({x})");
            for l in 1..10 {
                let lhs = j[l - 1] + j[l + 1];
                let rhs = (2 * l + 1) as f64 / x * j[l];
                assert!((lhs - rhs).abs() < 1e-9 * lhs.abs().max(1e-3), "recurrence l={l} x={x}");
            }
        }
        assert!(sphbes(1, 1.3).is_err());
        assert_eq!(sphbes(2, 0.0).unwrap(), vec![1.0, 0.0, 0.0]);
    }

    #[test]
    fn harmonics_agree_with_the_general_routine() {
        for v in [
            [0.3, -0.2, 0.9],
            [0.0, 0.0, 2.0],
            [1.0, 1.0, 0.0],
            [-0.4, 0.1, -0.7],
            [0.0, 3.0, 1.0],
        ] {
            let a = ylm3(v, LMAX2);
            let b = wienx_math::harmonics::ylm(v, LMAX2);
            for (p, q) in a.iter().zip(&b) {
                assert!((p - q).norm() < 1e-13, "{v:?}");
            }
        }
    }

    #[test]
    fn cubic_coefficients_are_normalised() {
        let c = c_kub();
        for l in [4, 6, 8, 10] {
            let even: f64 = (0..=l).step_by(4).map(|m| c[l][m] * c[l][m]).sum();
            assert!((even - 1.0).abs() < 1e-14, "l={l}");
        }
        for (l, first) in [(6, 2), (7, 2), (9, 2), (9, 4), (10, 2)] {
            let s: f64 = (first..=l).step_by(4).map(|m| c[l][m] * c[l][m]).sum();
            assert!((s - 1.0).abs() < 1e-14, "l={l} m={first}");
        }
    }
}
