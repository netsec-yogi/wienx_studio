//! Exchange-correlation potential and energy density inside the atomic spheres (`xcpot1.f`).
//!
//! At every radius the density and, for gradient corrections, its first and second derivatives are
//! put together on a Lebedev grid of directions from their lattice harmonics; the functional is
//! evaluated at each direction and the result is projected back on the harmonics. The grid is not
//! exact for the product of the potential with a harmonic, so the projection is a fit; the root
//! mean square of what it leaves at the sphere surface is reported as `sigma` (`:FIT` in the SCF
//! file of the original).
//!
//! Without spin polarization each spin carries half of the density; with it the two spin densities are
//! given (`case.clmup`, `case.clmdn`).

use crate::density::Density;
use crate::lebedev::{grid, LMAX2X};
use crate::special::{c_kub, zr};
use crate::system::System;
use std::f64::consts::PI;
use wienx_core::{Error, Result};
use wienx_density::superposition::in_parallel;
use wienx_density_functional::crystal::{available, evaluate, Spin};
use wienx_density_functional::Functional;
use wienx_math::harmonics::ylm;
use wienx_math::spline::Spline;
use wienx_math::Complex64;

/// Density at or below which gradient corrections are dropped inside the spheres (`CutMuffin`).
pub const CUT_SPHERES: f64 = 1e-8;

/// Exchange and correlation in the spheres.
#[derive(Debug, Clone, PartialEq)]
pub struct SphereXc {
    /// Number of directions of the angular grid of each atom.
    pub directions: Vec<usize>,
    /// Potential in Rydberg, `[atom][lm][point]`, in the harmonics of the density.
    pub potential: Vec<Vec<Vec<f64>>>,
    /// Energy per electron in Rydberg, likewise.
    pub energy: Vec<Vec<Vec<f64>>>,
    /// Root mean square deviation of the fitted potential at the sphere surface, per atom.
    pub sigma: Vec<f64>,
}

/// One harmonic of the fit: where it starts in the LM list and the coefficients of the one to three
/// entries of the list it combines (a single 1 except for cubic sites).
#[derive(Debug, Clone, Copy)]
struct Member {
    first: usize,
    count: usize,
    c: [f64; 3],
    /// True for `L = 0`, whose first term is handled apart.
    constant: bool,
}

/// The cubic harmonics of an LM list, as `SUMFAC`, `srolyl` and `cub_xc_back` walk through it.
fn cubic_members(lm: &[(i32, i32)]) -> Result<Vec<Member>> {
    let ck = c_kub();
    let mut members = Vec::new();
    let mut i = 0;
    while i < lm.len() {
        let (l, m) = lm[i];
        let la = l.unsigned_abs() as usize;
        let at = |dm: i32| ck[la][(m + dm) as usize];
        let (count, c, constant) = if l == 0 && m == 0 {
            (1, [1.0, 0.0, 0.0], true)
        } else if l == -3 && m == 2 {
            (1, [1.0, 0.0, 0.0], false)
        } else if (matches!(l, 4 | 6 | -7 | -9)) && (0..=6).contains(&m) {
            (2, [at(0), at(4), 0.0], false)
        } else if matches!(l, 8 | 10) && (0..=2).contains(&m) {
            (3, [at(0), at(4), at(8)], false)
        } else {
            return Err(Error::Invalid(format!(
                "the LM list of a cubic site cannot hold {l} {m}"
            )));
        };
        if i + count > lm.len() {
            return Err(Error::Invalid(
                "the LM list of a cubic site ends inside a cubic harmonic".into(),
            ));
        }
        members.push(Member {
            first: i,
            count,
            c,
            constant,
        });
        i += count;
    }
    Ok(members)
}

/// `SUML` for one entry of an LM list applied to complex values indexed like spherical harmonics.
fn suml(values: &[Complex64], (l, m): (i32, i32), sqrt2: f64) -> f64 {
    let ll = l.unsigned_abs() as usize;
    let odd = m % 2 == 1;
    let (imaginary, sign, minu) = match (l < 0, odd) {
        (false, false) => (false, 1.0, 1.0),
        (false, true) => (false, -1.0, -1.0),
        (true, false) => (true, 1.0, -1.0),
        (true, true) => (true, -1.0, 1.0),
    };
    let part = |z: Complex64| sign * if imaginary { z.im } else { z.re };
    let y1 = values[(ll * (ll + 1)).wrapping_add_signed(m as isize)];
    if m == 0 {
        part(y1)
    } else {
        let y2 = values[(ll * (ll + 1)).wrapping_add_signed(-(m as isize))];
        part(Complex64::new(y1.re + y2.re * minu, y1.im + y2.im * minu)) / sqrt2
    }
}

/// Derivatives of the spherical harmonics by the polar angle θ and the azimuth φ (`dylm.f`).
struct Derivatives {
    dt: Vec<Complex64>,
    dt2: Vec<Complex64>,
    dp: Vec<Complex64>,
    dp2: Vec<Complex64>,
    dtp: Vec<Complex64>,
    sin: f64,
    cos: f64,
}

/// `DYLM`. On the z axis, where the azimuth is undefined, only the second derivative by θ of the
/// harmonics with `M = 0` is kept, and the sine is returned as zero.
fn dylm(v: [f64; 3], lomax: usize, y: &[Complex64]) -> Derivatives {
    let zero = Complex64::new(0.0, 0.0);
    let n = (lomax + 1) * (lomax + 1);
    let mut d = Derivatives {
        dt: vec![zero; n],
        dt2: vec![zero; n],
        dp: vec![zero; n],
        dp2: vec![zero; n],
        dtp: vec![zero; n],
        sin: 0.0,
        cos: 0.0,
    };
    let xy = v[0] * v[0] + v[1] * v[1];
    if xy < 1e-10 {
        d.cos = if v[2] < 0.0 { -1.0 } else { 1.0 };
        for l in 1..=lomax {
            let ind = l * (l + 1);
            d.dt2[ind] = -zr(y[ind], l as f64);
        }
        return d;
    }
    let xyz = xy + v[2] * v[2];
    let xy = xy.sqrt();
    let xyz = xyz.sqrt();
    let cth = v[2] / xyz;
    let sth = xy / xyz;
    d.sin = sth;
    d.cos = cth;
    // multiplication by the imaginary unit and by an integer, as two complex products
    let times_i = |z: Complex64| Complex64::new(z.re * 0.0 - z.im * 1.0, z.re * 1.0 + z.im * 0.0);
    for l in 1..=lomax {
        let lf = l as f64;
        for m in -(l as i32)..=l as i32 {
            let ind = (l * (l + 1)).wrapping_add_signed(m as isize);
            let mf = f64::from(m);
            d.dp[ind] = zr(times_i(y[ind]), mf);
            d.dp2[ind] = zr(times_i(d.dp[ind]), mf);
            let first = zr(y[ind], lf * cth / sth);
            if m.unsigned_abs() as usize == l {
                d.dt[ind] = first;
                d.dt2[ind] = -zr(y[ind], lf / sth / sth) + zr(d.dt[ind], lf * cth / sth);
            } else {
                let ind1 = ((l - 1) * l).wrapping_add_signed(m as isize);
                let (li, mi) = (l as i32, m);
                let fact = f64::from((2 * li + 1) * (li - mi) * (li + mi)) / f64::from(2 * li - 1);
                let sqrtl = fact.sqrt();
                d.dt[ind] = first - zr(y[ind1], sqrtl / sth);
                d.dt2[ind] =
                    -zr(y[ind], lf / sth / sth) + zr(d.dt[ind], lf * cth / sth) + zr(y[ind1], cth / sth / sth * sqrtl)
                        - zr(d.dt[ind1], sqrtl / sth);
            }
            d.dtp[ind] = zr(times_i(d.dt[ind]), mf);
        }
    }
    d
}

/// `INTERP` without derivative: the polynomial through `(r, p)` at `rs`.
fn interp(r: &[f64], p: &[f64], rs: f64) -> f64 {
    let mut ps = 0.0;
    for j in 0..r.len() {
        let mut term = 1.0;
        let mut denom = 1.0;
        for i in 0..r.len() {
            if i != j {
                denom *= r[j] - r[i];
                term *= rs - r[i];
            }
        }
        ps += term * p[j] / denom;
    }
    ps
}

/// `dergl`: derivative of a function tabulated at `r > 0` and continued to `-r` as an even or odd one.
fn dergl(r: &[f64], f: &[f64], even: bool) -> Vec<f64> {
    let x: Vec<f64> = r.iter().rev().map(|x| -x).chain(r.iter().copied()).collect();
    let y: Vec<f64> = f
        .iter()
        .rev()
        .map(|y| if even { *y } else { -y })
        .chain(f.iter().copied())
        .collect();
    Spline::new(&x, &y).slopes()[r.len()..].to_vec()
}

/// `dfundr`: first and second radial derivative of `f / r²` for a harmonic of order `l`. The first
/// three points of the first and five of the second are extrapolated from the following ones.
fn dfundr(r: &[f64], f: &[f64], l: i32) -> (Vec<f64>, Vec<f64>) {
    let even = l % 2 == 0;
    let c: Vec<f64> = r.iter().zip(f).map(|(r, f)| f * (1.0 / (r * r))).collect();
    let mut g = dergl(r, &c, even);
    for j in [2, 1, 0] {
        g[j] = interp(&r[3..6], &g[3..6], r[j]);
    }
    let mut g2 = dergl(r, &g, !even);
    for j in [4, 3, 2, 1, 0] {
        g2[j] = interp(&r[5..7], &g2[5..7], r[j]);
    }
    (g, g2)
}

/// Gradient quantities of a function from its derivatives in spherical coordinates (`grans.f`).
#[derive(Debug, Clone, Copy, Default)]
struct Polar {
    dr: f64,
    dt: f64,
    dp: f64,
    d2r: f64,
    d2t: f64,
    d2p: f64,
    drt: f64,
    drp: f64,
    dtp: f64,
}

fn grans(r: f64, qsin: f64, qcos: f64, d: &Polar, density: f64) -> Spin {
    let r2 = r * r;
    let (gx, gy, gz, mut gmag, g2, mut ggx, mut ggy, mut ggz);
    if qsin.abs() < 1e-10 {
        gx = d.dr;
        gy = d.dt / r;
        gz = 0.0;
        gmag = (gx * gx + gy * gy).sqrt();
        let g2x = d.d2r + 2.0 * d.dr / r;
        let g2y = d.d2t / r2;
        g2 = g2x + g2y;
        ggx = d.dr * d.d2r + d.dt * (d.drt - d.dt / r) / r2;
        ggy = (d.dr * d.drt + d.dt * d.d2t / r2) / r;
        ggz = 0.0;
    } else {
        let qsin2 = qsin * qsin;
        gx = d.dr;
        gy = d.dt / r;
        gz = d.dp / r / qsin;
        gmag = (gx * gx + gy * gy + gz * gz).sqrt();
        let g2x = d.d2r + 2.0 * d.dr / r;
        let g2y = (d.d2t + qcos / qsin * d.dt) / r2;
        let g2z = d.d2p / r2 / qsin2;
        g2 = g2x + g2y + g2z;
        ggx = d.dr * d.d2r + d.dt * (d.drt - d.dt / r) / r2 + d.dp * (d.drp - d.dp / r) / r2 / qsin2;
        ggy = (d.dr * d.drt + d.dt * d.d2t / r2 + d.dp * (d.dtp - qcos / qsin * d.dp) / r2 / qsin2) / r;
        ggz = (d.dr * d.drp + d.dt * d.dtp / r2 + d.dp * d.d2p / r2 / qsin2) / r / qsin;
    }
    if gmag < 1e-20 {
        gmag = 0.0;
        ggx = 0.0;
        ggy = 0.0;
        ggz = 0.0;
    } else {
        ggx /= gmag;
        ggy /= gmag;
        ggz /= gmag;
    }
    Spin {
        density,
        gradient: [gx, gy, gz],
        magnitude: gmag,
        gradient_dot: gx * ggx + gy * ggy + gz * ggz,
        laplacian: g2,
    }
}

/// `ddotK`: compensated dot product, with half of the last compensation taken off.
fn ddotk(a: &[f64], b: &[f64]) -> f64 {
    let mut c = 0.0;
    let mut sum = 0.0;
    for (x, y) in a.iter().zip(b) {
        let y = x * y - c;
        let t = sum + y;
        c = (t - sum) - y;
        sum = t;
    }
    sum - c * 0.5
}

/// The harmonics of the fit at the directions of the grid, `[harmonic][direction]`, with their
/// angular derivatives if gradients are needed.
struct Angular {
    weights: Vec<f64>,
    yy: Vec<Vec<f64>>,
    /// θ, θθ, φ, φφ, θφ
    derivatives: [Vec<Vec<f64>>; 5],
    sin: Vec<f64>,
    cos: Vec<f64>,
}

fn angular(lm: &[(i32, i32)], members: &[Member], luse: usize, gradients: bool) -> Angular {
    let (points, weights) = grid(luse);
    let order = lm.iter().map(|&(l, _)| l.unsigned_abs() as usize).max().unwrap_or(0) + 2;
    let sqrt2 = 2f64.sqrt();
    let n = points.len();
    let mut a = Angular {
        weights,
        yy: vec![vec![0.0; n]; members.len()],
        derivatives: std::array::from_fn(|_| vec![vec![0.0; n]; members.len()]),
        sin: vec![0.0; n],
        cos: vec![0.0; n],
    };
    let combine = |values: &[Complex64], member: &Member| {
        let mut sum = 0.0;
        for k in 0..member.count {
            let y = suml(values, lm[member.first + k], sqrt2);
            sum = match (member.count, k) {
                (1, _) => y,
                (_, 0) => member.c[0] * y,
                _ => sum + member.c[k] * y,
            };
        }
        sum
    };
    for (ind, &v) in points.iter().enumerate() {
        let yl = ylm(v, order);
        for (i, member) in members.iter().enumerate() {
            a.yy[i][ind] = combine(&yl, member);
        }
        if gradients {
            let d = dylm(v, order, &yl);
            a.sin[ind] = d.sin;
            a.cos[ind] = d.cos;
            for (which, values) in [&d.dt, &d.dt2, &d.dp, &d.dp2, &d.dtp].into_iter().enumerate() {
                for (i, member) in members.iter().enumerate() {
                    a.derivatives[which][i][ind] = combine(values, member);
                }
            }
        }
    }
    a
}

/// `srolylnsp`: a function at one direction from the coefficients of its harmonics. The constant
/// harmonic comes first with the factor `1/√4π`.
fn srolyl(coefficients: &[f64], members: &[Member], y: &[Vec<f64>], k: usize, sqfpi: f64) -> f64 {
    let mut f = coefficients[0] * y[0][k] * sqfpi;
    for (i, member) in members.iter().enumerate() {
        if member.constant {
            continue;
        }
        let q = &coefficients[member.first..];
        f += match member.count {
            1 => q[0] * y[i][k],
            2 => (member.c[0] * q[0] + member.c[1] * q[1]) * y[i][k],
            _ => (member.c[0] * q[0] + member.c[1] * q[1] + member.c[2] * q[2]) * y[i][k],
        };
    }
    f
}

/// Coefficients of the fit at one radius.
struct Row {
    potential: Vec<f64>,
    energy: Vec<f64>,
    sigma: f64,
}

/// Order of the angular rule for an atom: the larger of the requested one and the highest harmonic.
fn rule(luse2: i32, lm: &[(i32, i32)]) -> usize {
    let mut luse = luse2.unsigned_abs() as usize;
    if luse > 100 {
        luse -= luse / 100 * 100;
    }
    for &(l, _) in lm {
        luse = luse.max(l.unsigned_abs() as usize);
    }
    luse.min(LMAX2X)
}

/// Exchange-correlation potential and energy density in the spheres for a density without spin
/// polarization. `luse2` is the order of the angular rule from `case.in0` (13 if it gives none).
///
/// # Errors
/// If the functional is not available, or the LM list of a cubic site is not one of cubic harmonics.
pub fn spheres(system: &System, density: &Density, functional: Functional, luse2: i32) -> Result<SphereXc> {
    // each spin carries half of the total
    let half: Vec<Vec<Vec<f64>>> = density
        .clm
        .iter()
        .map(|atom| atom.iter().map(|f| f.iter().map(|x| x * 0.5).collect()).collect())
        .collect();
    let mut both = of_spins(system, &density.lm, &[&half], functional, luse2)?;
    Ok(both.swap_remove(0))
}

/// As [`spheres`] for the two spin densities of a spin-polarized calculation (`case.clmup` and
/// `case.clmdn`): the potential and the energy per electron of spin up, then of spin down.
///
/// # Errors
/// Those of [`spheres`], or if the two densities do not have the same harmonics.
pub fn spheres_of_spins(
    system: &System,
    up: &Density,
    down: &Density,
    functional: Functional,
    luse2: i32,
) -> Result<[SphereXc; 2]> {
    if up.lm != down.lm {
        return Err(Error::Invalid(
            "the two spin densities do not have the same lattice harmonics".into(),
        ));
    }
    let mut both = of_spins(system, &up.lm, &[&up.clm, &down.clm], functional, luse2)?;
    let second = both.swap_remove(1);
    Ok([both.swap_remove(0), second])
}

/// `XCPOT1` for one spin density that stands for both, or for two.
fn of_spins(
    system: &System,
    harmonics: &[Vec<(i32, i32)>],
    clm: &[&Vec<Vec<Vec<f64>>>],
    functional: Functional,
    luse2: i32,
) -> Result<Vec<SphereXc>> {
    if !available(functional) {
        return Err(Error::Invalid(format!(
            "the functional {functional:?} is not available for crystals yet"
        )));
    }
    let gradients = functional.uses_gradient();
    let sqfpi = 1.0 / (4.0 * PI).sqrt();
    let wnorm = 4.0 * PI;
    let spins = clm.len();
    let mut result: Vec<SphereXc> = (0..spins)
        .map(|_| SphereXc {
            directions: Vec::new(),
            potential: Vec::new(),
            energy: Vec::new(),
            sigma: Vec::new(),
        })
        .collect();
    for (jatom, atom) in system.atoms.iter().enumerate() {
        let lm = &harmonics[jatom];
        if lm.first() != Some(&(0, 0)) {
            return Err(Error::Invalid(format!(
                "the LM list of atom {} does not start with 0 0",
                jatom + 1
            )));
        }
        let cubic = atom.cubic && lm.len() > 1;
        let members = if cubic {
            cubic_members(lm)?
        } else {
            (0..lm.len())
                .map(|i| Member {
                    first: i,
                    count: 1,
                    c: [1.0, 0.0, 0.0],
                    constant: i == 0,
                })
                .collect()
        };
        let a = angular(lm, &members, rule(luse2, lm), gradients);
        let npt = a.weights.len();
        let mut sum0 = 0.0;
        for k in 0..npt {
            sum0 += a.yy[0][k] * a.weights[k];
        }
        let yyb: Vec<Vec<f64>> =
            a.yy.iter()
                .map(|y| y.iter().zip(&a.weights).map(|(y, w)| y * w).collect())
                .collect();
        let r = atom.mesh();
        // the spin densities of this atom and their radial derivatives
        let clmsp: Vec<&Vec<Vec<f64>>> = clm.iter().map(|c| &c[jatom]).collect();
        let radial: Vec<Vec<(Vec<f64>, Vec<f64>)>> = clmsp
            .iter()
            .map(|c| {
                if gradients {
                    c.iter().zip(lm).map(|(f, &(l, _))| dfundr(&r, f, l)).collect()
                } else {
                    Vec::new()
                }
            })
            .collect();
        let at = |f: &dyn Fn(usize) -> f64| -> Vec<f64> { (0..lm.len()).map(f).collect() };
        let rows = in_parallel(atom.points, |ir| {
            let rp = r[ir];
            let rpp = 1.0 / (r[ir] * r[ir]);
            // per spin: the harmonics at this radius, the same over r², first and second derivative
            let here: Vec<[Vec<f64>; 4]> = clmsp
                .iter()
                .zip(&radial)
                .map(|(c, d)| {
                    let (first, second) = if gradients {
                        (at(&|i| d[i].0[ir]), at(&|i| d[i].1[ir]))
                    } else {
                        (Vec::new(), Vec::new())
                    };
                    [at(&|i| c[i][ir]), at(&|i| c[i][ir] * rpp), first, second]
                })
                .collect();
            let mut vxcs = vec![vec![0.0; npt]; spins];
            let mut exs = vec![vec![0.0; npt]; spins];
            for k in 0..npt {
                let mut f = [0.0; 2];
                let mut polar = [Polar::default(); 2];
                for (s, [rho, rho_r2, first, second]) in here.iter().enumerate() {
                    f[s] = srolyl(rho, &members, &a.yy, k, sqfpi) * rpp;
                    if gradients {
                        let [dt, dt2, dp, dp2, dtp] = &a.derivatives;
                        polar[s] = Polar {
                            d2r: srolyl(second, &members, &a.yy, k, sqfpi),
                            dt: srolyl(rho_r2, &members, dt, k, sqfpi),
                            d2t: srolyl(rho_r2, &members, dt2, k, sqfpi),
                            dp: srolyl(rho_r2, &members, dp, k, sqfpi),
                            d2p: srolyl(rho_r2, &members, dp2, k, sqfpi),
                            dtp: srolyl(rho_r2, &members, dtp, k, sqfpi),
                            drt: srolyl(first, &members, dt, k, sqfpi),
                            drp: srolyl(first, &members, dp, k, sqfpi),
                            dr: srolyl(first, &members, &a.yy, k, sqfpi),
                        };
                    }
                }
                if spins == 1 {
                    f[1] = f[0];
                    polar[1] = polar[0];
                }
                let mut both = [0, 1].map(|s| Spin {
                    density: f[s],
                    ..Spin::default()
                });
                let mut total_dot = 0.0;
                if gradients {
                    // the total is the sum of the two spins
                    let (u, d) = (&polar[0], &polar[1]);
                    let t = Polar {
                        dr: u.dr + d.dr,
                        dt: u.dt + d.dt,
                        dp: u.dp + d.dp,
                        d2r: u.d2r + d.d2r,
                        d2t: u.d2t + d.d2t,
                        d2p: u.d2p + d.d2p,
                        drt: u.drt + d.drt,
                        drp: u.drp + d.drp,
                        dtp: u.dtp + d.dtp,
                    };
                    total_dot = grans(rp, a.sin[k], a.cos[k], &t, 0.0).gradient_dot;
                    both[0] = grans(rp, a.sin[k], a.cos[k], u, f[0]);
                    both[1] = if spins == 2 {
                        grans(rp, a.sin[k], a.cos[k], d, f[1])
                    } else {
                        both[0]
                    };
                }
                let xc = evaluate(functional, &both[0], &both[1], total_dot, CUT_SPHERES);
                for s in 0..spins {
                    vxcs[s][k] = xc.potential[s];
                    exs[s][k] = xc.energy[s];
                }
            }
            vxcs.iter_mut()
                .zip(&mut exs)
                .map(|(vxcsu, exu)| {
                    let vxcua = ddotk(&yyb[0], vxcsu);
                    let excua = ddotk(&yyb[0], exu);
                    for v in vxcsu.iter_mut() {
                        *v -= vxcua / sum0;
                    }
                    for e in exu.iter_mut() {
                        *e -= excua / sum0;
                    }
                    let mut bbu: Vec<f64> = yyb.iter().map(|y| ddotk(y, vxcsu)).collect();
                    let mut bbbu: Vec<f64> = yyb.iter().map(|y| ddotk(y, exu)).collect();
                    bbu[0] += vxcua;
                    bbbu[0] += excua;
                    for v in vxcsu.iter_mut() {
                        *v += vxcua / sum0;
                    }
                    let mut sigma = 0.0;
                    for k in 0..npt {
                        let mut test = 0.0;
                        for (b, y) in bbu.iter().zip(&a.yy) {
                            test += b * y[k];
                        }
                        let d = vxcsu[k] - test;
                        sigma += a.weights[k] * (d * d);
                    }
                    Row {
                        potential: bbu,
                        energy: bbbu,
                        sigma: (sigma / wnorm).sqrt(),
                    }
                })
                .collect::<Vec<Row>>()
        });
        for (s, result) in result.iter_mut().enumerate() {
            // back to the entries of the LM list (`cub_xc_back` for cubic sites)
            let unfold = |which: &dyn Fn(&Row) -> &Vec<f64>| -> Vec<Vec<f64>> {
                let mut out = vec![vec![0.0; atom.points]; lm.len()];
                for (ir, row) in rows.iter().enumerate() {
                    for (i, member) in members.iter().enumerate() {
                        let b = which(&row[s])[i];
                        out[member.first][ir] = if member.count == 1 { b } else { b / member.c[0] };
                    }
                }
                out
            };
            result.directions.push(npt);
            result.potential.push(unfold(&|row| &row.potential));
            result.energy.push(unfold(&|row| &row.energy));
            result.sigma.push(rows.last().map_or(0.0, |row| row[s].sigma));
        }
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::lattice::Lattice;
    use crate::system::Atom;

    fn direction(theta: f64, phi: f64) -> [f64; 3] {
        [theta.sin() * phi.cos(), theta.sin() * phi.sin(), theta.cos()]
    }

    #[test]
    fn angular_derivatives_agree_with_differences() {
        let (theta, phi, h, lmax) = (0.83, 2.1, 1e-4, 6);
        let y = |t: f64, p: f64| ylm(direction(t, p), lmax);
        let d = dylm(direction(theta, phi), lmax, &y(theta, phi));
        assert!((d.sin - theta.sin()).abs() < 1e-15 && (d.cos - theta.cos()).abs() < 1e-15);
        let (tp, tm, pp, pm, c) = (
            y(theta + h, phi),
            y(theta - h, phi),
            y(theta, phi + h),
            y(theta, phi - h),
            y(theta, phi),
        );
        let (cpp, cpm, cmp, cmm) = (
            y(theta + h, phi + h),
            y(theta + h, phi - h),
            y(theta - h, phi + h),
            y(theta - h, phi - h),
        );
        for i in 0..(lmax + 1) * (lmax + 1) {
            let close = |a: Complex64, b: Complex64, tol: f64| (a - b).norm() < tol;
            assert!(close(d.dt[i], (tp[i] - tm[i]) / (2.0 * h), 1e-6), "theta {i}");
            assert!(close(d.dp[i], (pp[i] - pm[i]) / (2.0 * h), 1e-6), "phi {i}");
            assert!(
                close(d.dt2[i], (tp[i] - c[i] * 2.0 + tm[i]) / (h * h), 1e-5),
                "theta theta {i}"
            );
            assert!(
                close(d.dp2[i], (pp[i] - c[i] * 2.0 + pm[i]) / (h * h), 1e-5),
                "phi phi {i}"
            );
            assert!(
                close(d.dtp[i], (cpp[i] - cpm[i] - cmp[i] + cmm[i]) / (4.0 * h * h), 1e-5),
                "theta phi {i}"
            );
        }
    }

    #[test]
    fn on_the_axis_only_the_curvature_of_zonal_harmonics_is_kept() {
        let y = ylm([0.0, 0.0, -1.0], 4);
        let d = dylm([0.0, 0.0, -1.0], 4, &y);
        assert_eq!((d.sin, d.cos), (0.0, -1.0));
        assert!(d
            .dt
            .iter()
            .chain(&d.dp)
            .chain(&d.dp2)
            .chain(&d.dtp)
            .all(|z| z.norm() == 0.0));
        for l in 1..=4usize {
            assert_eq!(d.dt2[l * (l + 1)].re, -(l as f64) * y[l * (l + 1)].re);
            assert_eq!(d.dt2[l * (l + 1) + 1].norm(), 0.0);
        }
    }

    #[test]
    fn gradients_of_a_known_function() {
        // n = x² + 2 y z + 3 z at a general point; x is radial, y along θ, z along φ in `grans`
        let (r, theta, phi) = (1.7f64, 0.9f64, 0.4f64);
        let n = |r: f64, t: f64, p: f64| {
            let [x, y, z] = direction(t, p).map(|c| c * r);
            x * x + 2.0 * y * z + 3.0 * z
        };
        let h = 1e-4;
        let d1 = |f: &dyn Fn(f64) -> f64, x: f64| (f(x + h) - f(x - h)) / (2.0 * h);
        let d2 = |f: &dyn Fn(f64) -> f64, x: f64| (f(x + h) - 2.0 * f(x) + f(x - h)) / (h * h);
        let mixed = |f: &dyn Fn(f64, f64) -> f64, a: f64, b: f64| {
            (f(a + h, b + h) - f(a + h, b - h) - f(a - h, b + h) + f(a - h, b - h)) / (4.0 * h * h)
        };
        let polar = Polar {
            dr: d1(&|x| n(x, theta, phi), r),
            dt: d1(&|x| n(r, x, phi), theta),
            dp: d1(&|x| n(r, theta, x), phi),
            d2r: d2(&|x| n(x, theta, phi), r),
            d2t: d2(&|x| n(r, x, phi), theta),
            d2p: d2(&|x| n(r, theta, x), phi),
            drt: mixed(&|a, b| n(a, b, phi), r, theta),
            drp: mixed(&|a, b| n(a, theta, b), r, phi),
            dtp: mixed(&|a, b| n(r, a, b), theta, phi),
        };
        let g = grans(r, theta.sin(), theta.cos(), &polar, 0.0);
        let [x, y, z] = direction(theta, phi).map(|c| c * r);
        let grad = [2.0 * x, 2.0 * z, 2.0 * y + 3.0];
        let magnitude = (grad[0] * grad[0] + grad[1] * grad[1] + grad[2] * grad[2]).sqrt();
        assert!((g.magnitude - magnitude).abs() < 1e-6);
        assert!((g.laplacian - 2.0).abs() < 1e-5);
        // ∇n·∇|∇n| = g·H·g / |g| with the Hessian H
        let hg = [2.0 * grad[0], 2.0 * grad[2], 2.0 * grad[1]];
        let exact = (grad[0] * hg[0] + grad[1] * hg[1] + grad[2] * hg[2]) / magnitude;
        assert!((g.gradient_dot - exact).abs() < 1e-5, "{} {exact}", g.gradient_dot);
    }

    #[test]
    fn radial_derivatives_of_a_smooth_function() {
        let r: Vec<f64> = (0..381).map(|j| 1e-4 * (0.025 * j as f64).exp()).collect();
        // f / r² = exp(-r²) (even) and r exp(-r²) (odd)
        for (l, f, d1, d2) in [
            (
                0,
                &(|x: f64| (-x * x).exp()) as &dyn Fn(f64) -> f64,
                &(|x: f64| -2.0 * x * (-x * x).exp()) as &dyn Fn(f64) -> f64,
                &(|x: f64| (4.0 * x * x - 2.0) * (-x * x).exp()) as &dyn Fn(f64) -> f64,
            ),
            (
                1,
                &|x: f64| x * (-x * x).exp(),
                &|x: f64| (1.0 - 2.0 * x * x) * (-x * x).exp(),
                &|x: f64| (4.0 * x * x * x - 6.0 * x) * (-x * x).exp(),
            ),
        ] {
            let values: Vec<f64> = r.iter().map(|&x| f(x) * x * x).collect();
            let (g, g2) = dfundr(&r, &values, l);
            for j in (0..r.len() - 3).step_by(7) {
                assert!((g[j] - d1(r[j])).abs() < 2e-5, "first {l} {j}: {} {}", g[j], d1(r[j]));
                assert!(
                    (g2[j] - d2(r[j])).abs() < 2e-3,
                    "second {l} {j}: {} {}",
                    g2[j],
                    d2(r[j])
                );
            }
        }
    }

    #[test]
    fn compensated_dot_product() {
        // ten terms far below the rounding of the first: a plain sum loses them all
        let mut a = vec![1.0];
        a.extend([1e-16; 10]);
        let ones = vec![1.0; a.len()];
        assert_eq!(a.iter().sum::<f64>(), 1.0);
        assert!((ddotk(&a, &ones) - (1.0 + 1e-15)).abs() < 2.3e-16);
        assert_eq!(ddotk(&[1.5, 2.0], &[2.0, 0.25]), 3.5);
    }

    #[test]
    fn spherical_density_gives_the_local_potential_in_the_constant_harmonic() {
        // A sphere with a spherical density next to an anisotropic term that is zero: the L = 0
        // coefficient of the potential must be √4π times the functional of the density, the other zero.
        let points = 201;
        let atom = Atom {
            name: "X".into(),
            cubic: false,
            first: 0,
            multiplicity: 1,
            points,
            r0: 1e-4,
            dx: 0.05,
            rmt: 0.0,
            z: 1.0,
            rotation: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        };
        let r = atom.mesh();
        let n = |x: f64| 0.4 * (-0.7 * x).exp() + 0.02;
        let system = System {
            lattice: Lattice::new("P", [8.0, 8.0, 8.0], [90.0, 90.0, 90.0]).unwrap(),
            atoms: vec![atom],
            positions: vec![[0.0; 3]],
            operations: Vec::new(),
            inversion: true,
        };
        let density = Density {
            iteration: 0,
            lm: vec![vec![(0, 0), (2, 0)]],
            clm: vec![vec![
                r.iter().map(|&x| 4.0 * PI * x * x * n(x)).collect(),
                vec![0.0; points],
            ]],
            vectors: Vec::new(),
            coefficients: Vec::new(),
        };
        let x = spheres(&system, &density, Functional::Lda, 13).unwrap();
        assert_eq!(x.directions, [350]);
        for j in (0..points).step_by(10) {
            let half = Spin {
                density: n(r[j]) / 2.0,
                ..Spin::default()
            };
            let exact = evaluate(Functional::Lda, &half, &half, 0.0, CUT_SPHERES);
            let scale = (4.0 * PI).sqrt();
            assert!((x.potential[0][0][j] - scale * exact.potential[0]).abs() < 1e-11, "{j}");
            assert!((x.energy[0][0][j] - scale * exact.energy[0]).abs() < 1e-11);
            assert!(x.potential[0][1][j].abs() < 1e-12);
        }
        assert!(x.sigma[0] < 1e-12);
        // with gradient corrections the result stays spherical and the fit exact
        let pbe = spheres(&system, &density, Functional::Pbe, 13).unwrap();
        assert!(pbe.sigma[0] < 1e-11);
        assert!(pbe.potential[0][1].iter().all(|v| v.abs() < 1e-10));
        assert!((pbe.potential[0][0][150] - x.potential[0][0][150]).abs() > 1e-4);
    }

    #[test]
    fn cubic_lists_are_checked() {
        assert_eq!(
            cubic_members(&[(0, 0), (4, 0), (4, 4), (6, 0), (6, 4)]).unwrap().len(),
            3
        );
        assert!(cubic_members(&[(0, 0), (2, 0)]).is_err());
        assert!(cubic_members(&[(0, 0), (4, 0)]).is_err());
    }
}
