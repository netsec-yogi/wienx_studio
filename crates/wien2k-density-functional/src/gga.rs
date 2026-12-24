//! Generalized gradient approximations: PBE, PBEsol and Wu-Cohen.

// Constants are written with the digits of the original so that they round to the same number.
#![allow(clippy::excessive_precision)]

use crate::lda::{interpolate, SpinInterpolation, FITS};
use crate::{Functional, Xc};
use std::f64::consts::PI;

const THIRD: f64 = 1.0 / 3.0;
const TWO_THIRDS: f64 = 2.0 * THIRD;
const PI2_3: f64 = 29.608813203268075856503472999628;
/// Exchange energy per electron of the uniform gas is `AX n^(1/3)`.
const AX: f64 = -0.738558766382022405884230032680836;
const KAPPA: f64 = 0.8040;

/// Density and its derivatives for one spin, or for the total density.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Gradients {
    /// Density.
    pub density: f64,
    /// `|grad n|`
    pub gradient: f64,
    /// `grad n . grad |grad n|`
    pub gradient_dot: f64,
    /// Laplacian.
    pub laplacian: f64,
}

impl Gradients {
    /// Derivatives of a spherical density from its first and second radial derivative.
    pub fn radial(r: f64, density: f64, first: f64, second: f64) -> Self {
        let gradient = first.abs();
        Self {
            density,
            gradient,
            gradient_dot: first * (first * second / gradient),
            laplacian: second + 2.0 * first / r,
        }
    }
}

/// Enhancement factor over uniform-gas exchange, `F'/s` and `(F'/s)'`.
fn enhancement(functional: Functional, s: f64) -> (f64, f64, f64) {
    let s2 = s * s;
    if functional == Functional::Wc {
        const MU: f64 = 0.21951;
        const C: f64 = 0.0079325;
        let x = 10.0 / 81.0 * s2 + (MU - 10.0 / 81.0) * s2 * (-s2).exp() + (1.0 + C * s2 * s2).ln();
        let f = 1.0 + KAPPA - KAPPA / (1.0 + x / KAPPA);
        let y = 20.0 / 81.0 + (2.0 * MU - 20.0 / 81.0) * (1.0 - s2) * (-s2).exp() + 4.0 * C * s2 / (1.0 + C * s2 * s2);
        let q = 1.0 + x / KAPPA;
        let t = 1.0 + C * s2 * s2;
        let dy =
            (4.0 * MU - 40.0 / 81.0) * (s2 * s - 2.0 * s) * (-s2).exp() + 8.0 * C * s * (1.0 - C * s2 * s2) / (t * t);
        return (f, y / (q * q), dy / (q * q) - 2.0 / KAPPA * s * (y * y) / q.powf(3.0));
    }
    let mu = if functional == Functional::PbeSol {
        10.0 / 81.0
    } else {
        0.2195149727645171
    };
    let ul = mu / KAPPA;
    let p0 = 1.0 + ul * s2;
    let fs = 2.0 * KAPPA * ul / (p0 * p0);
    (1.0 + KAPPA - KAPPA / p0, fs, -4.0 * ul * s * fs / p0)
}

/// Exchange energy per electron and potential of one spin.
fn exchange(functional: Functional, n: &Gradients) -> (f64, f64) {
    let rho = 2.0 * n.density;
    if rho <= 1e-18 {
        return (0.0, 0.0);
    }
    let fk = (PI2_3 * rho).powf(THIRD);
    let k2 = 2.0 * fk;
    let s = 2.0 * n.gradient / (2.0 * fk * rho);
    let u = 4.0 * n.gradient_dot / (rho * rho * (k2 * k2 * k2));
    let v = 2.0 * n.laplacian / (rho * (k2 * k2));
    let uniform = AX * rho.powf(THIRD);
    let (f, fs, fss) = enhancement(functional, s);
    const FOUR_THIRDS: f64 = 4.0 / 3.0;
    let s2 = s * s;
    (
        uniform * f,
        uniform * (FOUR_THIRDS * f - (u - FOUR_THIRDS * s2 * s) * fss - v * fs),
    )
}

fn fit([a, a1, b1, b2, b3, b4]: [f64; 6], root: f64) -> (f64, f64) {
    let q0 = -2.0 * a * (1.0 + a1 * root * root);
    let q1 = 2.0 * a * root * (b1 + root * (b2 + root * (b3 + b4 * root)));
    let q2 = (1.0 + 1.0 / q1).ln();
    let q3 = a * (b1 / root + 2.0 * b2 + root * (3.0 * b3 + 4.0 * b4 * root));
    (q0 * q2, -2.0 * a * a1 * q2 - q0 * q3 / (q1 * (1.0 + q1)))
}

/// Correlation energy per electron and potentials, following `CORPBE` by K. Burke.
fn correlation(bet: f64, spin: [&Gradients; 2], total: &Gradients) -> (f64, [f64; 2]) {
    const ALPHA: f64 = 1.91915829267751300662482032624669;
    const GAM: f64 = 0.5198420997897463295344212145565;
    const GAMMA: f64 = 0.03109069086965489503494086371273;
    const ETA: f64 = 1e-12;
    let [up, dn] = spin;
    let rho = up.density + dn.density;
    if rho < 1e-18 {
        return (0.0, [0.0; 2]);
    }
    let zet = (up.density - dn.density) / rho;
    let g = ((1.0 + zet).powf(TWO_THIRDS) + (1.0 - zet).powf(TWO_THIRDS)) / 2.0;
    let fk = (PI2_3 * rho).powf(THIRD);
    let rs = ALPHA / fk;
    let sk = (4.0 * fk / PI).sqrt();
    let twoksg = 2.0 * sk * g;
    // Reduced gradient and the higher derivatives that enter the potential.
    let t = total.gradient / (twoksg * rho);
    let uu = total.gradient_dot / (rho * rho * (twoksg * twoksg * twoksg));
    let vv = (up.laplacian + dn.laplacian) / (rho * (twoksg * twoksg));
    let square = |x: f64| x * x;
    let ww =
        (square(up.gradient) - square(dn.gradient) - zet * square(total.gradient)) / (rho * rho * (twoksg * twoksg));

    let constants = SpinInterpolation {
        gam: GAM,
        fzz: 8.0 / (9.0 * GAM),
        third: THIRD,
        four_thirds: 4.0 * THIRD,
    };
    let root = rs.sqrt();
    let lda = interpolate(rs, zet, FITS.map(|p| fit(p, root)), &constants);
    let (ec, ec_rs, ec_zeta) = (lda.energy, lda.by_rs, lda.by_zeta);

    // Gradient correction H and its derivatives.
    let delt = bet / GAMMA;
    let g3 = g * g * g;
    let pon = -ec / (g3 * GAMMA);
    let b = delt / (pon.exp() - 1.0);
    let b2 = b * b;
    let t2 = t * t;
    let t4 = t2 * t2;
    let q4 = 1.0 + b * t2;
    let q5 = 1.0 + b * t2 + b2 * t4;
    let h = g3 * (bet / delt) * (1.0 + delt * q4 * t2 / q5).ln();
    let g4 = g3 * g;
    let t6 = t4 * t2;
    let rs3 = rs / 3.0;
    let sixth = -THIRD / 2.0;
    let gz = ((square(1.0 + zet) + ETA).powf(sixth) - (square(1.0 - zet) + ETA).powf(sixth)) / 3.0;
    let fac = delt / b + 1.0;
    let bg = -3.0 * b2 * ec * fac / (bet * g4);
    let bec = b2 * fac / (bet * g3);
    let q8 = q5 * q5 + delt * q4 * q5 * t2;
    let q9 = 1.0 + 2.0 * b * t2;
    let hb = -bet * g3 * b * t6 * (2.0 + b * t2) / q8;
    let hrs = -rs3 * hb * bec * ec_rs;
    let fact0 = 2.0 * delt - 6.0 * b;
    let fact1 = q5 * q9 + q4 * q9 * q9;
    let hbt = 2.0 * bet * g3 * t4 * ((q4 * q5 * fact0 - delt * fact1) / q8) / q8;
    let hrst = rs3 * t2 * hbt * bec * ec_rs;
    let hz = 3.0 * gz * h / g + hb * (bg * gz + bec * ec_zeta);
    let ht = 2.0 * bet * g3 * q9 / q8;
    let hzt = 3.0 * gz * ht / g + hbt * (bg * gz + bec * ec_zeta);
    let fact2 = q4 * q5 + b * t2 * (q4 * q9 + q5);
    let fact3 = 2.0 * b * q5 * q9 + delt * fact2;
    let htt = 4.0 * bet * g3 * t * (2.0 * b / q8 - (q9 * fact3 / q8) / q8);
    let comm = h + hrs + hrst + t2 * ht / 6.0 + 7.0 * t2 * t * htt / 6.0;
    let pref = hz - gz * t2 * ht / g;
    let fact5 = gz * (2.0 * ht + t * htt) / g;
    let comm = comm - pref * zet - uu * htt - vv * ht - ww * (hzt - fact5);
    (
        ec + h,
        [lda.potential[0] + (comm + pref), lda.potential[1] + (comm - pref)],
    )
}

/// Exchange-correlation energy and potential for `spin` up and down; `total` describes their sum.
///
/// Zero if either spin density is at most 1e-10, as in WIEN2k: a fully polarized atom gets no
/// exchange-correlation at all.
///
/// # Panics
/// For a functional without gradients.
pub fn evaluate(functional: Functional, spin: [&Gradients; 2], total: &Gradients) -> Xc {
    assert!(functional.uses_gradient(), "not a gradient functional");
    if spin.iter().any(|n| n.density <= 1e-10) {
        return Xc::default();
    }
    let beta = if functional == Functional::PbeSol {
        0.046
    } else {
        0.06672455060314922
    };
    let x = spin.map(|n| exchange(functional, n));
    let (ec, vc) = correlation(beta, spin, total);
    Xc {
        energy: [x[0].0 + ec, x[1].0 + ec],
        potential: [x[0].1 + vc[0], x[1].1 + vc[1]],
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::lda;

    fn uniform(n: f64) -> Gradients {
        Gradients {
            density: n,
            ..Default::default()
        }
    }

    /// Without gradients every functional reduces to the local density approximation.
    #[test]
    fn uniform_gas_limit() {
        for (up, dn) in [(0.1, 0.1), (0.3, 0.05), (1e-3, 2e-3)] {
            let rs = (3.0 / (4.0 * PI * (up + dn))).powf(THIRD);
            let (ec, vc) = lda::correlation(rs, (up - dn) / (up + dn));
            for f in [Functional::Pbe, Functional::PbeSol, Functional::Wc] {
                let xc = evaluate(f, [&uniform(up), &uniform(dn)], &uniform(up + dn));
                for (s, n) in [up, dn].into_iter().enumerate() {
                    let vx = lda::exchange_potential(4.0 * PI * n);
                    assert!((xc.potential[s] - vx - vc[s]).abs() < 1e-6);
                    assert!((xc.energy[s] - 0.75 * vx - ec).abs() < 1e-6);
                }
            }
        }
    }

    /// The potential is the functional derivative of the energy: compare with moving a little charge.
    #[test]
    fn potential_is_derivative_of_energy() {
        // n_s(r) = a_s exp(-b_s r) on a fine radial grid, integrated with the trapezoidal rule.
        let step = 0.005;
        let energy = |f: Functional, a: [f64; 2]| -> f64 {
            (1..4000)
                .map(|i| {
                    let r = i as f64 * step;
                    let xc = evaluate(f, [&shape(a[0], 1.1, r), &shape(a[1], 1.4, r)], &both(a, r));
                    let e = shape(a[0], 1.1, r).density * xc.energy[0] + shape(a[1], 1.4, r).density * xc.energy[1];
                    4.0 * PI * r * r * e * step
                })
                .sum()
        };
        fn shape(a: f64, b: f64, r: f64) -> Gradients {
            let n = a * (-b * r).exp();
            Gradients::radial(r, n, -b * n, b * b * n)
        }
        fn both(a: [f64; 2], r: f64) -> Gradients {
            let n = [a[0] * (-1.1 * r).exp(), a[1] * (-1.4 * r).exp()];
            Gradients::radial(r, n[0] + n[1], -1.1 * n[0] - 1.4 * n[1], 1.21 * n[0] + 1.96 * n[1])
        }
        let a = [0.4, 0.3];
        for f in [Functional::Pbe, Functional::PbeSol, Functional::Wc] {
            for s in 0..2 {
                let h = 1e-4;
                let moved = |d: f64| {
                    let mut b = a;
                    b[s] += d;
                    energy(f, b)
                };
                let numeric = (moved(h) - moved(-h)) / (2.0 * h);
                let b = [1.1, 1.4][s];
                let analytic: f64 = (1..4000)
                    .map(|i| {
                        let r = i as f64 * step;
                        let xc = evaluate(f, [&shape(a[0], 1.1, r), &shape(a[1], 1.4, r)], &both(a, r));
                        4.0 * PI * r * r * (-b * r).exp() * xc.potential[s] * step
                    })
                    .sum();
                assert!(
                    (numeric - analytic).abs() < 2e-3 * analytic.abs(),
                    "{f:?} {s}: {numeric} {analytic}"
                );
            }
        }
    }
}
