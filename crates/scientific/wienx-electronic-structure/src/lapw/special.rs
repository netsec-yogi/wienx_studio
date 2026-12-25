//! Special functions in the form `lapw1` uses them: spherical Bessel functions (`sphbes.f`), their derivatives
//! (`dvbes1.f`) and spherical harmonics (`ylm.f`).
//!
//! The same functions exist in `lapw0` with a different order of operations; these follow `lapw1`.

use num_complex::Complex64;
use wienx_core::{Error, Result};

/// `SPHBES(N, X, FJ)`: spherical Bessel functions `j_0 … j_n` of `x`, written to `fj[..=n]`.
///
/// For `x <= 0.1` the series is cut after two correction terms, as in the original.
///
/// # Errors
/// If `n < 2` or `x < 0` (the original prints a message and leaves the values undefined), or if `x > 15` asks for
/// a downward recursion longer than the original allows.
pub fn sphbes(n: usize, x: f64, fj: &mut [f64]) -> Result<()> {
    bessel(n, x, fj, true)
}

/// `SPHBES` of `lapw2`: the same recursion without a limit on the order it starts from, so that every
/// argument is allowed.
///
/// # Errors
/// If `n < 2` or `x < 0`.
pub fn sphbes_unlimited(n: usize, x: f64, fj: &mut [f64]) -> Result<()> {
    bessel(n, x, fj, false)
}

fn bessel(n: usize, x: f64, fj: &mut [f64], limited: bool) -> Result<()> {
    if n < 2 || x < 0.0 {
        return Err(Error::Invalid(format!(
            "spherical Bessel functions up to order {n} of {x} are not available"
        )));
    }
    if x <= 0.1 {
        let hfxsq = 0.5 * (x * x);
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
        return Ok(());
    }
    let nf = n as f64;
    let mut cufac = 4.2;
    if x < nf - 2.0 {
        cufac = 10.5 / (nf + 0.5 - x);
    }
    let mut ns = (nf + 5.0 + x * cufac) as i64;
    ns = (ns as f64 + 15.0 / (1.0 + x.sqrt())) as i64;
    if limited && ns + 2 > 100 {
        if x > 15.0 {
            return Err(Error::Invalid(format!(
                "spherical Bessel functions of {x}: the recursion would start at order {ns} (SPHBES)"
            )));
        }
        ns = 98;
    }
    // Scratch with one-based orders as in the original; the recursion starts above `n`.
    let mut f = vec![0.0f64; n + 3];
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
    f[m] = ffn;
    f[m + 1] = ffo;
    loop {
        m -= 1;
        fm -= 2.0;
        loop {
            f[m] = fm * xi * f[m + 1] - f[m + 2];
            if f[m].abs() < 1.0e25 {
                break;
            }
            for v in &mut f[m + 1..=n + 1] {
                *v *= 1.0e-25;
            }
            sdr *= 1.0e-50;
        }
        sdr += (fm - 2.0) * f[m] * f[m];
        if m <= 1 {
            break;
        }
    }
    let ser = 1.0 / sdr.sqrt();
    for (out, v) in fj[..=n].iter_mut().zip(&f[1..]) {
        *out = v * ser;
    }
    Ok(())
}

/// `DVBES1(FJ, DJ, SM, RI, NT)`: derivatives of the first `nt` spherical Bessel functions with respect to their
/// argument `sm * ri`, from the functions `fj`.
pub fn dvbes1(fj: &[f64], dj: &mut [f64], sm: f64, ri: f64, nt: usize) {
    let x = sm * ri;
    if x > 1.0e-5 {
        let q2 = -1.0 / x;
        let mut q3 = q2;
        dj[0] = -fj[1];
        for l in 1..nt {
            q3 += q2;
            dj[l] = fj[l - 1] + q3 * fj[l];
        }
    } else {
        dj[0] = 0.0;
        dj[1] = 1.0 / 3.0;
        for d in &mut dj[2..nt] {
            *d = 0.0;
        }
    }
}

/// `YLM(V, LMAX, Y)`: spherical harmonics of the direction of `v` up to `lmax`, at index `l (l + 1) + m` of `y`.
/// Entries above `lmax` are left as they are, as in the original.
pub fn ylm(v: [f64; 3], lmax: usize, y: &mut [Complex64]) {
    let pi = 4.0 * 1.0f64.atan();
    let mut yllr = 1.0 / (4.0 * pi).sqrt();
    y[0] = Complex64::new(yllr, 0.0);
    if lmax == 0 {
        return;
    }
    let abmax = v[0].abs().max(v[1].abs());
    let (cosph, sinph) = if abmax > 0.0 {
        let a = v[0] / abmax;
        let b = v[1] / abmax;
        let ab = (a * a + b * b).sqrt();
        (a / ab, b / ab)
    } else {
        (1.0, 0.0)
    };
    let abcmax = abmax.max(v[2].abs());
    let (costh, sinth) = if abcmax > 0.0 {
        let a = v[0] / abcmax;
        let b = v[1] / abcmax;
        let c = v[2] / abcmax;
        let ab = a * a + b * b;
        let abc = (ab + c * c).sqrt();
        (c / abc, ab.sqrt() / abc)
    } else {
        (1.0, 0.0)
    };
    y[2] = Complex64::new(3.0f64.sqrt() * yllr * costh, 0.0);
    let temp1 = -(1.5f64.sqrt()) * yllr * sinth;
    y[3] = Complex64::new(temp1 * cosph, temp1 * sinph);
    y[1] = -y[3].conj();
    for l in 2..=lmax {
        // One-based positions of the original.
        let mut index = l * l + 1;
        let mut index2 = index + 2 * l;
        let mut msign = if l % 2 == 0 { 1.0 } else { -1.0 };
        let yl1l1r = y[index - 2].re;
        let yl1l1i = y[index - 2].im;
        let temp1 = -(((2 * l + 1) as f64 / (2 * l) as f64).sqrt()) * sinth;
        yllr = temp1 * (cosph * yl1l1r - sinph * yl1l1i);
        let ylli = temp1 * (cosph * yl1l1i + sinph * yl1l1r);
        y[index2 - 1] = Complex64::new(yllr, ylli);
        y[index - 1] = y[index2 - 1].conj() * msign;
        index2 -= 1;
        index += 1;
        let temp2 = ((2 * l + 1) as f64).sqrt() * costh;
        y[index2 - 1] = Complex64::new(temp2 * yl1l1r, temp2 * yl1l1i);
        y[index - 1] = y[index2 - 1].conj() * -msign;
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
            let ylmr = temp2 * y[i2l - 1].re + temp3 * y[i4l2 - 1].re;
            let ylmi = temp2 * y[i2l - 1].im + temp3 * y[i4l2 - 1].im;
            y[index2 - 1] = Complex64::new(ylmr, ylmi);
            y[index - 1] = y[index2 - 1].conj() * msign;
            msign = -msign;
            if m > 0 {
                index2 -= 1;
                index += 1;
                i4l2 -= 1;
                i2l -= 1;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bessel_functions_and_derivatives() {
        for &x in &[0.05, 0.3, 2.0, 9.5, 14.0] {
            let mut j = [0.0; 14];
            sphbes(12, x, &mut j).unwrap();
            // The series for small arguments is cut after two terms.
            assert!((j[0] - x.sin() / x).abs() < 1e-11, "{x}");
            assert!((j[1] - (x.sin() / (x * x) - x.cos() / x)).abs() < 1e-11, "{x}");
            let mut d = [0.0; 13];
            dvbes1(&j, &mut d, x, 1.0, 13);
            assert!((d[0] + j[1]).abs() < 1e-15);
            // j_l' = j_(l-1) - (l+1)/x j_l
            assert!((d[3] - (j[2] - 4.0 / x * j[3])).abs() < 1e-14, "{x}");
        }
        let mut j = [0.0; 4];
        assert!(sphbes(1, 1.3, &mut j).is_err());
        assert!(sphbes(3, -1.0, &mut j).is_err());
        assert!(sphbes(3, 40.0, &mut j).is_err());
    }

    #[test]
    fn harmonics_are_normalised_and_symmetric() {
        let mut y = vec![Complex64::default(); 25];
        ylm([0.3, -0.7, 0.2], 4, &mut y);
        for l in 0..=4usize {
            let sum: f64 = (0..=2 * l).map(|i| y[l * l + i].norm_sqr()).sum();
            assert!(
                (sum - (2 * l + 1) as f64 / (16.0 * 1.0f64.atan())).abs() < 1e-14,
                "l = {l}"
            );
            for m in 1..=l {
                let sign = if m % 2 == 0 { 1.0 } else { -1.0 };
                let d = y[l * l + l - m] - y[l * l + l + m].conj() * sign;
                assert!(d.norm() < 1e-16);
            }
        }
        // Along z only m = 0 survives.
        ylm([0.0, 0.0, 2.0], 3, &mut y);
        assert!((y[2].re - (3.0f64 / (16.0 * 1.0f64.atan())).sqrt()).abs() < 1e-15);
        assert_eq!(y[3].norm(), 0.0);
    }
}
