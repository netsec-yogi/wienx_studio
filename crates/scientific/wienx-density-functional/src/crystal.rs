//! Exchange and correlation as the crystal program `lapw0` evaluates them (`vxclm2.F`, `pbex.f`,
//! `pbec.f`, `corlsd.f`, `gcor.f`, `xcener.f`, `xcpot.f`).
//!
//! Rydberg units: energies per electron and potentials are twice the Hartree values of the
//! formulas. The routines differ from those of the free-atom program in constants, in the order
//! of operations and in what they do at low densities, so they are written out separately:
//!
//! * densities at or below [`ZLEVEL`] in both spins give zero; a single spin below it is raised to it;
//! * where both spin densities are at or below the caller's cut, the gradient corrections are dropped;
//! * exchange of one spin drops its gradient correction where that spin density is at or below the
//!   cut, or where the potential differs from the local one by more than 40 % at densities below
//!   `10⁻⁶`; correlation then keeps half of its gradient correction to the energy, or none;
//! * a spin density below [`TLEV`] gets local values at the end.
//!
//! The local exchange routines raise the densities they are given to `10⁻¹²` and leave them raised
//! for whatever follows in the caller, as the Fortran routines do through their arguments.

// Constants are written with the digits of the original so that they round to the same number.
#![allow(clippy::excessive_precision)]

use crate::{Functional, Xc};
use std::f64::consts::PI;

/// Densities at or below this are treated as vacuum (`zlevel`).
pub const ZLEVEL: f64 = 1e-15;
/// A spin density below this gets local values (`tlev`).
pub const TLEV: f64 = 2e-9;

const THRD: f64 = 1.0 / 3.0;
const THRD2: f64 = 2.0 * THRD;
const THRD4: f64 = 4.0 * THRD;
const PI32: f64 = 29.608813203268075856503472999628;

/// One spin density with the derivatives the gradient corrections need.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Spin {
    /// Density.
    pub density: f64,
    /// Cartesian gradient (any orthogonal frame, the same for both spins).
    pub gradient: [f64; 3],
    /// `|∇n|`
    pub magnitude: f64,
    /// `∇n · ∇|∇n|`
    pub gradient_dot: f64,
    /// Laplacian.
    pub laplacian: f64,
}

/// `XCENER`: local exchange energy per electron of one spin. Raises both arguments to `10⁻¹²`.
fn xcener(rho: &mut f64, rhosp: &mut f64) -> f64 {
    *rho = rho.max(1e-12);
    *rhosp = rhosp.max(1e-12);
    let rhoh = 2.0 * *rhosp;
    -1.5 * (3.0 / PI * rhoh).powf(1.0 / 3.0)
}

/// `XCPOT`: local exchange potential of one spin. Raises both arguments to `10⁻¹²`.
fn xcpot(rho: &mut f64, rhosp: &mut f64) -> f64 {
    *rho = rho.max(1e-12);
    *rhosp = rhosp.max(1e-12);
    let rhoh = 2.0 * *rhosp;
    -2.0 * (3.0 / PI * rhoh).powf(1.0 / 3.0)
}

/// `GCOR` with `p = 1`: one fit of Perdew and Wang and its derivative by `rs`.
fn gcor(a: f64, a1: f64, b1: f64, b2: f64, b3: f64, b4: f64, rs: f64) -> (f64, f64) {
    let p1 = 2.0;
    let q0 = -2.0 * a * (1.0 + a1 * rs);
    let rs12 = rs.sqrt();
    let rs32 = rs12 * rs12 * rs12;
    let rsp = rs;
    let q1 = 2.0 * a * (b1 * rs12 + b2 * rs + b3 * rs32 + b4 * rs * rsp);
    let q2 = (1.0 + 1.0 / q1).ln();
    let q3 = a * (b1 / rs12 + 2.0 * b2 + 3.0 * b3 * rs12 + 2.0 * b4 * p1 * rsp);
    (q0 * q2, -2.0 * a * a1 * q2 - q0 * q3 / (q1 * q1 + q1))
}

/// The three fits: unpolarized, polarized, minus the spin stiffness.
fn fits(rs: f64) -> [(f64, f64); 3] {
    [
        gcor(0.0310907, 0.21370, 7.5957, 3.5876, 1.6382, 0.49294, rs),
        gcor(0.01554535, 0.20548, 14.1189, 6.1977, 3.3662, 0.62517, rs),
        gcor(0.0168869, 0.11125, 10.357, 3.6231, 0.88026, 0.49671, rs),
    ]
}

/// Local correlation: energy, potentials, derivatives by `rs` and `zeta`.
struct Local {
    ec: f64,
    vcup: f64,
    vcdn: f64,
    ecrs: f64,
    eczet: f64,
}

/// What `CORLSD` and `CORPBE` have in common once `f` and `f'` are known.
fn local(rs: f64, zet: f64, f: f64, fz: f64, fzz: f64) -> Local {
    let [(eu, eurs), (ep, eprs), (alfm, alfrsm)] = fits(rs);
    let z4 = (zet * zet) * (zet * zet);
    let ec = eu * (1.0 - f * z4) + ep * f * z4 - alfm * f * (1.0 - z4) / fzz;
    let ecrs = eurs * (1.0 - f * z4) + eprs * f * z4 - alfrsm * f * (1.0 - z4) / fzz;
    let eczet =
        4.0 * (zet * zet * zet) * f * (ep - eu + alfm / fzz) + fz * (z4 * ep - z4 * eu - (1.0 - z4) * alfm / fzz);
    let comm = ec - rs * ecrs / 3.0 - zet * eczet;
    Local {
        ec,
        vcup: comm + eczet,
        vcdn: comm - eczet,
        ecrs,
        eczet,
    }
}

/// `CORLSD` of `lapw0`: local spin density correlation with rounded interpolation constants.
fn corlsd(rs: f64, zet: f64) -> Local {
    const GAM: f64 = 0.5198421;
    const FZZ: f64 = 1.709921;
    let branch = |p: f64| {
        if p.abs() > 1e-12 {
            let pp = p.powf(THRD);
            (pp, pp * pp * pp * pp)
        } else {
            (0.0, 0.0)
        }
    };
    let (pp1, p1) = branch(1.0 + zet);
    let (pp2, p2) = branch(1.0 - zet);
    let f = (p1 + p2 - 2.0) / GAM;
    let fz = THRD4 * (pp1 - pp2) / GAM;
    local(rs, zet, f, fz, FZZ)
}

/// `EXCHPBE`: exchange of the unpolarized density `rho` with reduced gradients `s`, `u`, `v`.
fn exchpbe(um: f64, uk: f64, rho: f64, s: f64, u: f64, v: f64) -> (f64, f64) {
    const AX: f64 = -0.738558766382022405884230032680836;
    let exunif = AX * rho.powf(THRD);
    if uk.abs() <= 1e-12 {
        return (exunif, exunif * THRD4);
    }
    let ul = um / uk;
    let s2 = s * s;
    let p0 = 1.0 + ul * s2;
    let fxpbe = 1.0 + uk - uk / p0;
    let ex = exunif * fxpbe;
    let fs = 2.0 * uk * ul / (p0 * p0);
    let fss = -(4.0 * ul * s * fs / p0);
    (ex, exunif * (THRD4 * fxpbe - (u - THRD4 * s2 * s) * fss - v * fs))
}

/// Exchange of one spin in `pbex`: energy, potential and whether the gradient correction was dropped.
/// `up` and `ft` are raised to `10⁻¹²` when it is.
fn pbex_spin(um: f64, uk: f64, up: &mut f64, ft: &mut f64, s: &Spin, cut: f64) -> (f64, f64, bool) {
    let rho2 = 2.0 * *up;
    if *up > cut {
        let fk = (PI32 * rho2).powf(THRD);
        let tfk = 2.0 * fk;
        let ss = 2.0 * s.magnitude / (tfk * rho2);
        let u = 4.0 * s.gradient_dot / (rho2 * rho2 * (tfk * tfk * tfk));
        let v = 2.0 * s.laplacian / (rho2 * (tfk * tfk));
        let (ex, vx) = exchpbe(um, uk, rho2, ss, u, v);
        let lda = xcpot(ft, up);
        if (vx - lda).abs() / lda.abs() > 0.4 && rho2 < 1e-6 {
            let ex = xcener(ft, up);
            let vx = xcpot(ft, up);
            return (ex, vx, true);
        }
        (ex, vx, false)
    } else {
        let ex = xcener(ft, up);
        let vx = xcpot(ft, up);
        (ex, vx, true)
    }
}

/// `pbec` with `CORPBE`: correlation energy per electron and potentials (Hartree).
#[allow(clippy::too_many_arguments, clippy::many_single_char_names)]
fn pbec(bet: f64, up: f64, dn: f64, spins: [&Spin; 2], agr: f64, delgr: f64, cut: [bool; 2]) -> (f64, f64, f64) {
    const ALPHA: f64 = 1.91915829267751300662482032624669;
    const GAM: f64 = 0.5198420997897463295344212145565;
    const FZZ: f64 = 8.0 / (9.0 * GAM);
    const GAMMA: f64 = 0.03109069086965489503494086371273;
    const ETA: f64 = 1e-12;
    const SIXTHM: f64 = -THRD / 2.0;
    let (agrup, agrdn) = (spins[0].magnitude, spins[1].magnitude);
    let rho = up + dn;
    let zet = (up - dn) / rho;
    let g = ((1.0 + zet).powf(THRD2) + (1.0 - zet).powf(THRD2)) / 2.0;
    let fk = (PI32 * rho).powf(THRD);
    let rs = ALPHA / fk;
    let sk = (4.0 * fk / PI).sqrt();
    let twoksg = 2.0 * sk * g;
    let t = agr / (twoksg * rho);
    let uu = delgr / (rho * rho * (twoksg * twoksg * twoksg));
    let rholap = spins[0].laplacian + spins[1].laplacian;
    let vv = rholap / (rho * (twoksg * twoksg));
    let ww = (agrup * agrup - agrdn * agrdn - zet * (agr * agr)) / (rho * rho * (twoksg * twoksg));

    // CORPBE
    let delt = bet / GAMMA;
    let f = ((1.0 + zet).powf(THRD4) + (1.0 - zet).powf(THRD4) - 2.0) / GAM;
    let fz = THRD4 * ((1.0 + zet).powf(THRD) - (1.0 - zet).powf(THRD)) / GAM;
    let l = local(rs, zet, f, fz, FZZ);
    let (ec, ecrs, eczet) = (l.ec, l.ecrs, l.eczet);
    let (mut h, mut dvcup, mut dvcdn) = (0.0, 0.0, 0.0);
    if bet.abs() > 1e-12 {
        let g3 = g * g * g;
        let pon = -ec / (g3 * GAMMA);
        let b = delt / (pon.exp() - 1.0);
        let b2 = b * b;
        let t2 = t * t;
        let t4 = t2 * t2;
        let q4 = 1.0 + b * t2;
        let q5 = 1.0 + b * t2 + b2 * t4;
        h = g3 * (bet / delt) * (1.0 + delt * q4 * t2 / q5).ln();
        let g4 = g3 * g;
        let t6 = t4 * t2;
        let rsthrd = rs / 3.0;
        let one_plus = 1.0 + zet;
        let one_minus = 1.0 - zet;
        let gz = ((one_plus * one_plus + ETA).powf(SIXTHM) - (one_minus * one_minus + ETA).powf(SIXTHM)) / 3.0;
        let fac = delt / b + 1.0;
        let bg = -(3.0 * b2 * ec * fac / (bet * g4));
        let bec = b2 * fac / (bet * g3);
        let q8 = q5 * q5 + delt * q4 * q5 * t2;
        let q9 = 1.0 + 2.0 * b * t2;
        let hb = -(bet * g3 * b * t6 * (2.0 + b * t2) / q8);
        let hrs = -(rsthrd * hb * bec * ecrs);
        let fact0 = 2.0 * delt - 6.0 * b;
        let fact1 = q5 * q9 + q4 * q9 * q9;
        let hbt = 2.0 * bet * g3 * t4 * ((q4 * q5 * fact0 - delt * fact1) / q8) / q8;
        let hrst = rsthrd * t2 * hbt * bec * ecrs;
        let hz = 3.0 * gz * h / g + hb * (bg * gz + bec * eczet);
        let ht = 2.0 * bet * g3 * q9 / q8;
        let hzt = 3.0 * gz * ht / g + hbt * (bg * gz + bec * eczet);
        let fact2 = q4 * q5 + b * t2 * (q4 * q9 + q5);
        let fact3 = 2.0 * b * q5 * q9 + delt * fact2;
        let htt = 4.0 * bet * g3 * t * (2.0 * b / q8 - (q9 * fact3 / q8) / q8);
        let comm = h + hrs + hrst + t2 * ht / 6.0 + 7.0 * t2 * t * htt / 6.0;
        let pref = hz - gz * t2 * ht / g;
        let fact5 = gz * (2.0 * ht + t * htt) / g;
        let comm = comm - pref * zet - uu * htt - vv * ht - ww * (hzt - fact5);
        dvcup = comm + pref;
        dvcdn = comm - pref;
    }
    let (vcup, vcdn) = (l.vcup, l.vcdn);
    let mut ecpbe = ec + h;
    let mut vcuppbe = vcup + dvcup;
    let mut vcdnpbe = vcdn + dvcdn;
    match cut {
        [true, true] => {
            ecpbe = ec;
            vcuppbe = vcup;
            vcdnpbe = vcdn;
        }
        [true, false] => {
            ecpbe = ec + h * 0.5;
            vcuppbe = vcup;
        }
        [false, true] => {
            ecpbe = ec + h * 0.5;
            vcdnpbe = vcdn;
        }
        [false, false] => {}
    }
    if (up < 1e-6 || dn < 1e-6) && (dvcup.abs() > 1.1 * vcup.abs() || dvcdn.abs() > 1.1 * vcdn.abs()) {
        vcuppbe = 0.0;
        vcdnpbe = 0.0;
    }
    (ecpbe, vcuppbe, vcdnpbe)
}

/// Parameters `mu`, `kappa` of the exchange enhancement and `beta` of the correlation.
fn parameters(functional: Functional) -> Option<(f64, f64, f64)> {
    match functional {
        Functional::Pbe => Some((0.2195149727645171, 0.8040, 0.06672455060314922)),
        Functional::PbeSol => Some((10.0 / 81.0, 0.8040, 0.046)),
        Functional::Lda | Functional::Wc => None,
    }
}

/// True if [`evaluate`] has the functional.
pub fn available(functional: Functional) -> bool {
    functional == Functional::Lda || parameters(functional).is_some()
}

/// `VXCLM2` for the functionals of [`available`]: energies per electron and potentials in Rydberg.
///
/// `cut` is the density at or below which gradient corrections are dropped (`ChargeCut`). The
/// gradient quantities are not looked at for the local density approximation.
///
/// # Panics
/// For a functional that is not [`available`].
pub fn evaluate(functional: Functional, up: &Spin, down: &Spin, total_gradient_dot: f64, cut: f64) -> Xc {
    let (mut fu, mut fd) = (up.density, down.density);
    if fu <= ZLEVEL && fd <= ZLEVEL {
        return Xc::default();
    }
    if fu <= ZLEVEL {
        fu = ZLEVEL;
    }
    if fd <= ZLEVEL {
        fd = ZLEVEL;
    }
    let Some((um, uk, bet)) = parameters(functional) else {
        assert!(functional == Functional::Lda, "functional not available for crystals");
        let mut ft = fu + fd;
        let ex_u = xcener(&mut ft, &mut fu);
        let ex_d = xcener(&mut ft, &mut fd);
        let vx_u = xcpot(&mut ft, &mut fu);
        let vx_d = xcpot(&mut ft, &mut fd);
        let (mut ec, mut vc) = (0.0, [0.0; 2]);
        if ft > cut {
            let rs = (0.75 / (PI * ft)).powf(THRD);
            let zet = (fu - fd) / ft;
            let l = corlsd(rs, zet);
            ec = 2.0 * l.ec;
            vc = [2.0 * l.vcup, 2.0 * l.vcdn];
        }
        return Xc {
            energy: [ex_u + ec, ex_d + ec],
            potential: [vx_u + vc[0], vx_d + vc[1]],
        };
    };
    if fu <= cut && fd <= cut {
        let mut ft = fu + fd;
        let rs = (0.75 / (PI * ft)).powf(THRD);
        let zet = (fu - fd) / ft;
        let l = corlsd(rs, zet);
        let exu = xcener(&mut ft, &mut fu) + 2.0 * l.ec;
        let exd = xcener(&mut ft, &mut fd) + 2.0 * l.ec;
        let vxu = xcpot(&mut ft, &mut fu) + 2.0 * l.vcup;
        let vxd = xcpot(&mut ft, &mut fd) + 2.0 * l.vcdn;
        return Xc {
            energy: [exu, exd],
            potential: [vxu, vxd],
        };
    }
    let sum = |i: usize| up.gradient[i] + down.gradient[i];
    let t = (sum(0) * sum(0) + sum(1) * sum(1) + sum(2) * sum(2)).sqrt();
    // pbex: the sum of the spin densities is its own variable there
    let mut ft = fu + fd;
    let (exup, vxup, cut_up) = pbex_spin(um, uk, &mut fu, &mut ft, up, cut);
    let (exdn, vxdn, cut_dn) = pbex_spin(um, uk, &mut fd, &mut ft, down, cut);
    let (ec, vcup, vcdn) = pbec(bet, fu, fd, [up, down], t, total_gradient_dot, [cut_up, cut_dn]);
    let mut exu = 2.0 * (exup + ec);
    let mut exd = 2.0 * (exdn + ec);
    let mut vxu = 2.0 * (vxup + vcup);
    let mut vxd = 2.0 * (vxdn + vcdn);
    if fu < TLEV || fd < TLEV {
        let mut ft = fu + fd;
        let rs = (0.75 / (PI * ft)).powf(THRD);
        let zet = (fu - fd) / ft;
        let l = corlsd(rs, zet);
        if fu < TLEV {
            exu = xcener(&mut ft, &mut fu) + 2.0 * l.ec;
            vxu = xcpot(&mut ft, &mut fu) + 2.0 * l.vcup;
        }
        if fd < TLEV {
            exd = xcener(&mut ft, &mut fd) + 2.0 * l.ec;
            vxd = xcpot(&mut ft, &mut fd) + 2.0 * l.vcdn;
        }
    }
    Xc {
        energy: [exu, exd],
        potential: [vxu, vxd],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn uniform(n: f64) -> Spin {
        Spin {
            density: n,
            ..Spin::default()
        }
    }

    #[test]
    fn vacuum_gives_zero() {
        let s = uniform(1e-16);
        assert_eq!(evaluate(Functional::Pbe, &s, &s, 0.0, 1e-8), Xc::default());
    }

    #[test]
    fn uniform_gas_limit_of_pbe_is_the_local_exchange_with_exact_constants() {
        // Without gradients PBE exchange is Slater exchange; the correlations differ only in the
        // rounding of the interpolation constants, which do not enter at zero polarization.
        for n in [1e-3, 0.02, 0.5, 30.0] {
            let s = uniform(n / 2.0);
            let pbe = evaluate(Functional::Pbe, &s, &s, 0.0, 1e-8);
            let lda = evaluate(Functional::Lda, &s, &s, 0.0, 1e-8);
            for i in 0..2 {
                assert!((pbe.energy[i] - lda.energy[i]).abs() < 1e-9 * lda.energy[i].abs());
                assert!((pbe.potential[i] - lda.potential[i]).abs() < 1e-9 * lda.potential[i].abs());
            }
        }
    }

    #[test]
    fn local_exchange_is_the_slater_value() {
        // e_x = -(3/4)(3/pi)^(1/3) n^(1/3) Hartree for the unpolarized gas
        let n = 0.3f64;
        let s = uniform(n / 2.0);
        let mut big = n;
        let mut half = n / 2.0;
        let ex = xcener(&mut big, &mut half);
        assert!((ex - 2.0 * (-0.75 * (3.0 / PI * n).powf(1.0 / 3.0))).abs() < 1e-14);
        let x = evaluate(Functional::Lda, &s, &s, 0.0, 1e-8);
        assert!(x.energy[0] < ex && x.potential[0] < 4.0 / 3.0 * ex);
    }

    #[test]
    fn potential_is_the_derivative_of_the_energy_density_for_uniform_densities() {
        // v = d(n e)/dn, checked by a central difference for the local approximation
        let e = |n: f64| {
            let s = uniform(n / 2.0);
            n * evaluate(Functional::Lda, &s, &s, 0.0, 1e-8).energy[0]
        };
        for n in [0.01, 0.2, 3.0] {
            let d = 1e-5 * n;
            let numeric = (e(n + d) - e(n - d)) / (2.0 * d);
            let s = uniform(n / 2.0);
            let v = evaluate(Functional::Lda, &s, &s, 0.0, 1e-8).potential[0];
            assert!((numeric - v).abs() < 1e-7 * v.abs(), "{n}: {numeric} {v}");
        }
    }
}
