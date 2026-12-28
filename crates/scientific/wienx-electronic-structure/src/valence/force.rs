//! The force of the valence electrons on the atoms (`FOMAI1`, `FOMAI2` with `vdrho`, `FOMAI3` and `fsumai1` of
//! `lapw2`, mode `FOR` of `case.in2`).
//!
//! The force on an atom has a part from the Hellmann-Feynman theorem, which `lapw0` gives (`:FHF`), a part of
//! the core states (`:FCO` of `lcore`) and the part of the valence states that is formed here: the correction
//! for a basis that moves with the atom (Yu, Singh and Krakauer 1991; Kohler et al. 1996), in four pieces:
//!
//! * `sph`: the spherical potential and the energy derivative of the radial functions,
//! * `sph2`: a surface term of the kinetic energy,
//! * `nsp`: the non-spherical potential, with the radial integrals that `lapw1` leaves in `case.nsh`,
//! * the integral of the potential times the gradient of the valence density in the sphere,
//!
//! printed together as `:FVA`, and a term of the plane waves on the surface of the sphere, `:FSU`. All of them
//! are in the local coordinate system of the atom. The sums are formed in the order of the original, with its
//! index conventions kept as they are written there; see `docs/NUMERICAL_ALGORITHMS.md`.

use super::atomic::Sphere;
use super::interstitial::Stars;
use super::lattice::{rotate, Geometry};
use super::matching::{Coefficients, Gradient};
use crate::lapw::orbital::Shell;
use crate::lapw::special::sphbes_unlimited;
use crate::lapw::LOMAX;
use num_complex::Complex64;
use std::fmt::Write as _;
use wienx_core::{Error, Result};
use wienx_potential::System;

/// Which components of the force the site symmetry of an atom allows, from its lattice harmonics in `case.in2`:
/// any at all (a harmonic with `|L| = 1`), x (`1 1`), y (`-1 1`) and z (`1 0`).
pub fn allowed(lm: &[(i32, i32)]) -> [bool; 4] {
    let mut flags = [false; 4];
    for &(l, m) in lm.iter().skip(1) {
        flags[0] |= l.abs() == 1;
        flags[1] |= l == 1 && m == 1;
        flags[2] |= l == -1 && m == 1;
        flags[3] |= l == 1 && m == 0;
    }
    flags
}

/// One combination of angular momenta of `case.nsh`: radial integrals of the non-spherical potential times the
/// Gaunt number.
#[derive(Debug, Clone, PartialEq)]
pub struct Term {
    /// Angular momentum of the left function (`lpv` of `lapw2`, `L0` of `lapw1`).
    pub lpv: usize,
    /// Its magnetic quantum number (`mpv`).
    pub mpv: i32,
    /// Angular momentum of the right function (`lv`).
    pub lv: usize,
    /// Its magnetic quantum number (`mv`).
    pub mv: i32,
    /// `<u|V|u>`.
    pub tuu: Complex64,
    /// `<u̇|V|u̇>`.
    pub tdd: Complex64,
    /// `<u|V|u̇>`.
    pub tud: Complex64,
    /// `<u̇|V|u>`.
    pub tdu: Complex64,
    /// With a local orbital on the left, per place.
    pub tuu21: Vec<Complex64>,
    /// With a local orbital on the right.
    pub tuu12: Vec<Complex64>,
    /// Local orbital on the left, energy derivative on the right.
    pub tud21: Vec<Complex64>,
    /// Energy derivative on the left, local orbital on the right.
    pub tdu12: Vec<Complex64>,
    /// Between local orbitals, `[left][right]`.
    pub tuu22: Vec<Vec<Complex64>>,
}

fn bad(what: &str) -> Error {
    Error::Invalid(format!("case.nsh: {what}"))
}

/// The records of a sequential unformatted file.
fn records(bytes: &[u8]) -> Result<Vec<&[u8]>> {
    let mut list = Vec::new();
    let mut at = 0;
    while at < bytes.len() {
        let head = bytes
            .get(at..at + 4)
            .ok_or_else(|| bad("the file ends within a record"))?;
        let n = u32::from_le_bytes([head[0], head[1], head[2], head[3]]) as usize;
        let payload = bytes
            .get(at + 4..at + 4 + n)
            .ok_or_else(|| bad("the file ends within a record"))?;
        if bytes.get(at + 4 + n..at + 8 + n) != Some(head) {
            return Err(bad("a record does not end with its length"));
        }
        list.push(payload);
        at += 8 + n;
    }
    Ok(list)
}

fn integer(record: &[u8], i: usize) -> i32 {
    let b = &record[4 * i..4 * i + 4];
    i32::from_le_bytes([b[0], b[1], b[2], b[3]])
}

fn complex(record: &[u8], offset: usize, i: usize) -> Complex64 {
    let real = |at: usize| {
        let mut b = [0u8; 8];
        b.copy_from_slice(&record[at..at + 8]);
        f64::from_le_bytes(b)
    };
    let at = offset + 16 * i;
    Complex64::new(real(at), real(at + 8))
}

/// Reads `case.nsh`: for every inequivalent atom the terms of its non-spherical potential. An atom of which
/// the file says nothing has none.
///
/// # Errors
/// If the file is cut off or its records are not those `lapw1` writes.
pub fn matrix_elements(bytes: &[u8], atoms: usize) -> Result<Vec<Vec<Term>>> {
    let list = records(bytes)?;
    let mut all = vec![Vec::new(); atoms];
    let mut at = 1;
    while at < list.len() {
        if list[at].len() != 4 {
            return Err(bad("the number of an atom is expected"));
        }
        let ja = integer(list[at], 0);
        at += 1;
        if ja < 1 || ja as usize > atoms {
            return Err(bad(&format!("atom {ja} is not in the structure")));
        }
        let terms = &mut all[ja as usize - 1];
        loop {
            let record = list.get(at).ok_or_else(|| bad("the terms of an atom do not end"))?;
            at += 1;
            if record.len() != 88 {
                return Err(bad("a term is expected"));
            }
            let (l0, ll, lp) = (integer(record, 0), integer(record, 1), integer(record, 2));
            if ll == 0 {
                break;
            }
            if l0 < 0 || lp < 0 {
                return Err(bad("negative angular momentum"));
            }
            let (lpv, lv) = (l0 as usize, lp as usize);
            let mut term = Term {
                lpv,
                mpv: integer(record, 3),
                lv,
                mv: integer(record, 5),
                tuu: complex(record, 24, 0),
                tdd: complex(record, 24, 1),
                tud: complex(record, 24, 2),
                tdu: complex(record, 24, 3),
                tuu21: Vec::new(),
                tuu12: Vec::new(),
                tud21: Vec::new(),
                tdu12: Vec::new(),
                tuu22: Vec::new(),
            };
            if lpv <= LOMAX || lv <= LOMAX {
                let five = list
                    .get(at..at + 5)
                    .ok_or_else(|| bad("the local orbitals of a term are missing"))?;
                at += 5;
                let places = five[0].len() / 16;
                if five[..4].iter().any(|r| r.len() != 16 * places) || five[4].len() != 16 * places * places {
                    return Err(bad("the records of the local orbitals have unequal lengths"));
                }
                let row = |r: &[u8]| (0..places).map(|i| complex(r, 0, i)).collect::<Vec<_>>();
                term.tuu21 = row(five[0]);
                term.tuu12 = row(five[1]);
                term.tud21 = row(five[2]);
                term.tdu12 = row(five[3]);
                term.tuu22 = (0..places)
                    .map(|jlo| (0..places).map(|klo| complex(five[4], 0, jlo + places * klo)).collect())
                    .collect();
            }
            terms.push(term);
        }
    }
    Ok(all)
}

/// The parts of the force on one atom of the cell that are sums over the states, Ry/bohr.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Parts {
    /// From the spherical potential (`fsph`).
    pub sph: [f64; 3],
    /// The surface term of the kinetic energy (`fsph2`).
    pub sph2: [f64; 3],
    /// From the non-spherical potential (`fnsp`).
    pub nsp: [f64; 3],
    /// From the orbital potential of an LDA+U calculation (`forb`); zero without one.
    pub orb: [f64; 3],
}

/// The sums over the states for every atom of the cell, and what the site symmetries allow.
#[derive(Debug, Clone, PartialEq)]
pub struct StateSums {
    /// Per inequivalent atom the sums of its equivalent atoms.
    pub parts: Vec<Vec<Parts>>,
    /// Per inequivalent atom the components that its site symmetry allows ([`allowed`]).
    pub allowed: Vec<[bool; 4]>,
}

/// The forces that `lapw2` gives, per inequivalent atom in its local coordinates, mRy/bohr.
#[derive(Debug, Clone, PartialEq)]
pub struct Forces {
    /// The force of the valence states in the spheres (`:FVA`); `None` if `case.vns` or `case.nsh` is empty.
    pub valence: Option<Vec<[f64; 3]>>,
    /// The term on the surfaces of the spheres (`:FSU`).
    pub surface: Vec<[f64; 3]>,
}

/// Adds the bands of one k-point (`FOMAI1`). `coefficients` must hold the sums for the force; `weights` and
/// `energies` are those of the bands the coefficients were made for.
///
/// # Errors
/// If a term of `case.nsh` names a local orbital or an angular momentum the wave functions do not have.
#[allow(clippy::too_many_arguments)]
pub fn add(
    parts: &mut Parts,
    sphere: &Sphere,
    rmt: f64,
    lmax: usize,
    coefficients: &Coefficients,
    weights: &[f64],
    energies: &[f64],
    terms: &[Term],
    orbital: &[&Shell],
) -> Result<()> {
    let Some(Gradient { a: ga, b: gb, c: gc }) = &coefficients.gradient else {
        return Err(Error::Invalid(
            "the force needs the gradient of the coefficients".into(),
        ));
    };
    let (alm, blm, clm) = (&coefficients.alm, &coefficients.blm, &coefficients.clm);
    let ilo = |l: usize| if l <= LOMAX { sphere.local[l].len() } else { 0 };
    let size = alm.first().map_or(0, Vec::len);
    let place = |l: usize, m: i32| (l * (l + 1)) as i64 + i64::from(m);
    for term in terms {
        let (lpy, ly) = (place(term.lpv, term.mpv), place(term.lv, term.mv));
        if lpy < 0 || ly < 0 || lpy as usize >= size || ly as usize >= size {
            return Err(bad("an angular momentum beyond that of the wave functions"));
        }
        if !term.tuu21.is_empty() && (ilo(term.lpv) > term.tuu21.len() || ilo(term.lv) > term.tuu21.len()) {
            return Err(bad("fewer places for local orbitals than case.vector has"));
        }
    }
    let rmt2 = rmt * rmt;
    let zero = Complex64::default();
    let places = clm.len();
    let (mut cfacf, mut cfac2) = (vec![zero; places], vec![zero; places]);
    // from the last band down, as the original does: the later bands have the smaller weights
    for slot in (0..weights.len()).rev() {
        let (w, e) = (weights[slot], energies[slot]);
        for l in 0..=lmax {
            let el = sphere.e[l];
            let local = if l <= LOMAX { &sphere.local[l][..] } else { &[] };
            for ly in l * l..(l + 1) * (l + 1) {
                let (a, b) = (alm[slot][ly], blm[slot][ly]);
                let mut afac = 2.0 * a * (el - e) + b;
                for (jlo, lo) in local.iter().enumerate() {
                    afac += clm[jlo][slot][ly] * lo.pi12 * (lo.energy + el - 2.0 * e);
                }
                let mut bfac = a + 2.0 * b * (el - e) * sphere.pei[l];
                for (jlo, lo) in local.iter().enumerate() {
                    bfac += clm[jlo][slot][ly] * (lo.pi12 + lo.pe12 * (lo.energy + el - 2.0 * e));
                }
                for (jlo, lo) in local.iter().enumerate() {
                    cfacf[jlo] = b * lo.pi12 + (lo.energy + el - 2.0 * e) * (a * lo.pi12 + lo.pe12 * b);
                }
                let mut kinfac1 = a * sphere.p[l] + b * sphere.pe[l];
                let mut kinfac2 = a * sphere.dp[l] + b * sphere.dpe[l];
                for (jlo, lo) in local.iter().enumerate() {
                    kinfac1 += clm[jlo][slot][ly] * lo.p;
                    kinfac2 += clm[jlo][slot][ly] * lo.dp;
                }
                for ik in 0..3 {
                    let (aa, bb) = (ga[slot][ly][ik], gb[slot][ly][ik]);
                    parts.sph[ik] += w * (aa * afac.conj() + bb * bfac.conj()).im;
                    // the pair of local orbitals as the original has it: the coefficient of the first one in
                    // both factors
                    for (jlo, lo) in local.iter().enumerate() {
                        for jlop in 0..local.len() {
                            let inner =
                                cfacf[jlop] + 2.0 * clm[jlo][slot][ly] * (lo.energy - e) * sphere.pr12[l][jlo][jlop];
                            parts.sph[ik] += w * (gc[jlo][slot][ly][ik] * inner.conj()).im;
                        }
                    }
                    let mut kinfac3 = aa * sphere.dp[l] + bb * sphere.dpe[l];
                    let mut kinfac4 = aa * sphere.p[l] + bb * sphere.pe[l];
                    for (jlo, lo) in local.iter().enumerate() {
                        kinfac3 += gc[jlo][slot][ly][ik] * lo.dp;
                        kinfac4 += gc[jlo][slot][ly][ik] * lo.p;
                    }
                    parts.sph2[ik] += w * (rmt2 * (kinfac1.conj() * kinfac3 - kinfac4.conj() * kinfac2)).im;
                }
            }
            // the orbital potential of this shell (LDA+U): the matrix element of V(m1, m2) between the wave
            // function and its gradient, with the radial overlaps of the functions. As in the original the
            // pair of two local orbitals has no overlap.
            for shell in orbital.iter().filter(|s| s.l == l) {
                for (m1, row) in shell.v.iter().enumerate() {
                    for (m2, v) in row.iter().enumerate() {
                        let (ly1, ly2) = (l * l + m1, l * l + m2);
                        let (ca, cb) = (alm[slot][ly1].conj(), blm[slot][ly1].conj());
                        for ik in 0..3 {
                            let (aa, bb) = (ga[slot][ly2][ik], gb[slot][ly2][ik]);
                            parts.orb[ik] += 2.0 * w * (v * (ca * aa + cb * bb * sphere.pei[l])).im;
                            for jlo in 0..local.len() {
                                for jlop in 0..local.len() {
                                    parts.orb[ik] +=
                                        2.0 * w * (v * clm[jlo][slot][ly1].conj() * gc[jlop][slot][ly2][ik]).im;
                                }
                            }
                            for (jlo, lo) in local.iter().enumerate() {
                                let (cc, gcc) = (clm[jlo][slot][ly1].conj(), gc[jlo][slot][ly2][ik]);
                                parts.orb[ik] += 2.0
                                    * w
                                    * (v * ((ca * gcc + cc * aa) * lo.pi12 + (cb * gcc + cc * bb) * lo.pe12)).im;
                            }
                        }
                    }
                }
            }
        }
        for term in terms {
            let (lpy, ly) = (place(term.lpv, term.mpv) as usize, place(term.lv, term.mv) as usize);
            let (left, right) = (ilo(term.lpv), ilo(term.lv));
            let (ca, cb) = (alm[slot][lpy].conj(), blm[slot][lpy].conj());
            let mut afac = ca * term.tuu + cb * term.tdu;
            let mut bfac = ca * term.tud + cb * term.tdd;
            for jlo in 0..left {
                afac += clm[jlo][slot][lpy].conj() * term.tuu21[jlo];
                bfac += clm[jlo][slot][lpy].conj() * term.tud21[jlo];
            }
            for value in cfac2.iter_mut() {
                *value = zero;
            }
            // the test is that of the original: the local orbitals of the left angular momentum decide
            if left > 0 {
                for klo in 0..right {
                    cfac2[klo] = ca * term.tuu12[klo] + cb * term.tdu12[klo];
                }
            }
            for klo in 0..right {
                for jlo in 0..left {
                    cfac2[klo] += clm[jlo][slot][lpy].conj() * term.tuu22[jlo][klo];
                }
            }
            for ik in 0..3 {
                parts.nsp[ik] += 2.0 * w * (afac * ga[slot][ly][ik] + bfac * gb[slot][ly][ik]).im;
                for jlop in 0..right {
                    parts.nsp[ik] += 2.0 * w * (cfac2[jlop] * gc[jlop][slot][ly][ik]).im;
                }
            }
        }
    }
    Ok(())
}

/// Coefficients of a cubic spline through `(x, y)`; returns the first derivative at every point (`SPLINE` of
/// the original, of which only `B` is used).
fn spline_slopes(x: &[f64], y: &[f64]) -> Vec<f64> {
    let n = x.len();
    let (mut b, mut c, mut d) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    if n < 2 {
        return b;
    }
    if n < 3 {
        b[0] = (y[1] - y[0]) / (x[1] - x[0]);
        b[1] = b[0];
        return b;
    }
    let nm1 = n - 1;
    d[0] = x[1] - x[0];
    c[1] = (y[1] - y[0]) / d[0];
    for i in 1..nm1 {
        d[i] = x[i + 1] - x[i];
        b[i] = 2.0 * (d[i - 1] + d[i]);
        c[i + 1] = (y[i + 1] - y[i]) / d[i];
        c[i] = c[i + 1] - c[i];
    }
    b[0] = -d[0];
    b[n - 1] = -d[n - 2];
    c[0] = 0.0;
    c[n - 1] = 0.0;
    if n != 3 {
        c[0] = c[2] / (x[3] - x[1]) - c[1] / (x[2] - x[0]);
        c[n - 1] = c[n - 2] / (x[n - 1] - x[n - 3]) - c[n - 3] / (x[n - 2] - x[n - 4]);
        c[0] = c[0] * d[0].powi(2) / (x[3] - x[0]);
        c[n - 1] = -c[n - 1] * d[n - 2].powi(2) / (x[n - 1] - x[n - 4]);
    }
    for i in 1..n {
        let t = d[i - 1] / b[i - 1];
        b[i] -= t * d[i - 1];
        c[i] -= t * c[i - 1];
    }
    c[n - 1] /= b[n - 1];
    for i in (0..nm1).rev() {
        c[i] = (c[i] - d[i] * c[i + 1]) / b[i];
    }
    b[n - 1] = (y[n - 1] - y[nm1 - 1]) / d[nm1 - 1] + d[nm1 - 1] * (c[nm1 - 1] + 2.0 * c[n - 1]);
    for i in 0..nm1 {
        b[i] = (y[i + 1] - y[i]) / d[i] - d[i] * (c[i + 1] + 2.0 * c[i]);
    }
    b
}

/// Derivative of a radial function by a spline through the function and its mirror image at the origin, even
/// or odd (`dergl`).
fn derivative(r: &[f64], f: &[f64], even: bool) -> Vec<f64> {
    let n = r.len();
    let sign = if even { 1.0 } else { -1.0 };
    let (mut x, mut y) = (Vec::with_capacity(2 * n), Vec::with_capacity(2 * n));
    for j in (0..n).rev() {
        x.push(-r[j]);
        y.push(sign * f[j]);
    }
    x.extend_from_slice(r);
    y.extend_from_slice(&f[..n]);
    spline_slopes(&x, &y)[n..].to_vec()
}

/// The integral of the potential times the gradient of the valence density in a sphere (`vdrho`), Ry/bohr.
///
/// `lm` are the lattice harmonics of the atom, `potential[i]` and `density[i]` the radial functions that belong
/// to `lm[i]`: the potential in Ry in the normalisation of `case.vns`, with √4π times the spherical potential
/// in the first place, and the density times r² as it goes to `case.clmval`. Harmonics that differ by one in
/// `L` are found only if the one with the larger `L` comes later in the list.
pub fn potential_gradient(
    lm: &[(i32, i32)],
    r: &[f64],
    dx: f64,
    potential: &[Vec<f64>],
    density: &[Vec<f64>],
) -> [f64; 3] {
    let Some(last) = lm.last() else {
        return [0.0; 3];
    };
    let jri = r.len();
    let la8max = last.0.unsigned_abs() as usize;
    let n = la8max + 3;
    let place = |l: usize, m: usize, k: i32, lp: usize, mp: usize, kp: i32| -> usize {
        ((((l * n + m) * 2 + usize::from(k < 0)) * n + lp) * n + mp) * 2 + usize::from(kp < 0)
    };
    let mut field1 = vec![0.0; n * n * n * n * 4];
    let mut field2 = vec![0.0; n * n * n * n * 4];
    let mut value = vec![0.0; jri];
    let integrals = |v: &[f64], rho: &[f64], l: i32, value: &mut [f64]| -> (f64, f64) {
        let derv = derivative(r, &rho[..jri], l % 2 == 0);
        for j in 0..jri {
            value[j] = v[j] * rho[j] / r[j];
        }
        let i2 = wienx_math::mesh::integrate(r, dx, value);
        for j in 0..jri {
            value[j] = v[j] * (derv[j] - 2.0 * rho[j] / r[j]);
        }
        (wienx_math::mesh::integrate(r, dx, value), i2)
    };
    for lm1 in 0..lm.len() - 1 {
        let indexl = lm[lm1].0.unsigned_abs() as usize;
        let indexm = lm[lm1].1;
        let indexk = if lm[lm1].0 < 0 { -1 } else { 1 };
        let lplone = indexl + 1;
        for lm11 in lm1 + 1..lm.len() {
            let indexkh = if lm[lm11].0 < 0 { -1 } else { 1 };
            let m11 = lm[lm11].1;
            if lm[lm11].0.unsigned_abs() as usize != lplone || (m11 - indexm).abs() > 1 || indexm < 0 || m11 < 0 {
                continue;
            }
            let (m, mh) = (indexm as usize, m11 as usize);
            let (i1, i2) = integrals(&potential[lm1], &density[lm11], lm[lm11].0, &mut value);
            field1[place(indexl, m, indexk, lplone, mh, indexkh)] = i1;
            field2[place(indexl, m, indexk, lplone, mh, indexkh)] = i2;
            let (i1, i2) = integrals(&potential[lm11], &density[lm1], lm[lm1].0, &mut value);
            field1[place(lplone, mh, indexkh, indexl, m, indexk)] = i1;
            field2[place(lplone, mh, indexkh, indexl, m, indexk)] = i2;
        }
    }
    let f1 = |l: usize, m: usize, k: i32, lp: usize, mp: usize, kp: i32| field1[place(l, m, k, lp, mp, kp)];
    let f2 = |l: usize, m: usize, k: i32, lp: usize, mp: usize, kp: i32| field2[place(l, m, k, lp, mp, kp)];
    let d2 = |l: f64| (2.0 * l + 3.0) * (2.0 * l + 1.0);
    let vfa = |l: f64, m: f64| ((l + m + 1.0) * (l + m + 2.0) / d2(l)).sqrt();
    let vfc = |l: f64, m: f64| ((l - m + 1.0) * (l - m + 2.0) / d2(l)).sqrt();
    let vff = |l: f64, m: f64| ((l + m + 1.0) * (l - m + 1.0) / d2(l)).sqrt();
    let (half, sqhalf) = (0.5f64, 0.5f64.sqrt());
    let (mut forvrx, mut forvry, mut forvrz) = (0.0, 0.0, 0.0);
    for l in 0..la8max {
        let fl = l as f64;
        for mz in -(l as i32)..=l as i32 {
            let fm = f64::from(mz);
            let m = mz.unsigned_abs() as usize;
            let (mp, mm) = ((mz + 1).unsigned_abs() as usize, (mz - 1).unsigned_abs() as usize);

            let fakt = if m == 0 { 1.0 } else { half };
            forvrz += vff(fl, fm)
                * fakt
                * ((2.0 + fl) * (f2(l, m, 1, l + 1, m, 1) + f2(l, m, -1, l + 1, m, -1))
                    - fl * (f2(l + 1, m, 1, l, m, 1) + f2(l + 1, m, -1, l, m, -1))
                    + (f1(l, m, 1, l + 1, m, 1) + f1(l, m, -1, l + 1, m, -1))
                    + (f1(l + 1, m, 1, l, m, 1) + f1(l + 1, m, -1, l, m, -1)));

            let mut faktmo = half;
            let mut faktpo = -half;
            if mz == 0 {
                faktpo = -sqhalf;
                faktmo = sqhalf;
            }
            if mz > 1 {
                faktmo = -half;
            }
            if mz == 1 {
                faktmo = -sqhalf;
            }
            if mz < -1 {
                faktpo = half;
            }
            if mz == -1 {
                faktpo = sqhalf;
            }
            forvrx -= vfa(fl, fm)
                * half
                * faktpo
                * ((2.0 + fl) * (f2(l, m, 1, l + 1, mp, 1) + f2(l, m, -1, l + 1, mp, -1))
                    - fl * (f2(l + 1, mp, 1, l, m, 1) + f2(l + 1, mp, -1, l, m, -1))
                    + (f1(l, m, 1, l + 1, mp, 1) + f1(l, m, -1, l + 1, mp, -1))
                    + (f1(l + 1, mp, 1, l, m, 1) + f1(l + 1, mp, -1, l, m, -1)));
            forvrx += vfc(fl, fm)
                * half
                * faktmo
                * ((2.0 + fl) * (f2(l, m, 1, l + 1, mm, 1) + f2(l, m, -1, l + 1, mm, -1))
                    - fl * (f2(l + 1, mm, 1, l, m, 1) + f2(l + 1, mm, -1, l, m, -1))
                    + (f1(l, m, 1, l + 1, mm, 1) + f1(l, m, -1, l + 1, mm, -1))
                    + (f1(l + 1, mm, 1, l, m, 1) + f1(l + 1, mm, -1, l, m, -1)));

            let faktmo = if mz == 1 || mz == 0 { sqhalf } else { half };
            forvry += vfc(fl, fm)
                * half
                * faktmo
                * ((fl + 2.0) * (f2(l, m, 1, l + 1, mm, -1) - f2(l, m, -1, l + 1, mm, 1))
                    + (f1(l, m, 1, l + 1, mm, -1) - f1(l, m, -1, l + 1, mm, 1)));
            forvry += vfc(fl, fm)
                * half
                * faktmo
                * (fl * (f2(l + 1, mm, 1, l, m, -1) - f2(l + 1, mm, -1, l, m, 1))
                    - (f1(l + 1, mm, 1, l, m, -1) - f1(l + 1, mm, -1, l, m, 1)));

            let faktpo = if mz == -1 || mz == 0 { sqhalf } else { half };
            forvry += vfa(fl, fm)
                * half
                * faktpo
                * ((fl + 2.0) * (f2(l, m, 1, l + 1, mp, -1) - f2(l, m, -1, l + 1, mp, 1))
                    + (f1(l, m, 1, l + 1, mp, -1) - f1(l, m, -1, l + 1, mp, 1)));
            forvry += vfa(fl, fm)
                * half
                * faktpo
                * (fl * (f2(l + 1, mp, 1, l, m, -1) - f2(l + 1, mp, -1, l, m, 1))
                    - (f1(l + 1, mp, 1, l, m, -1) - f1(l + 1, mp, -1, l, m, 1)));
        }
    }
    [forvrx, forvry, forvrz]
}

fn length(v: [f64; 3]) -> f64 {
    (v[0].powi(2) + v[1].powi(2) + v[2].powi(2)).sqrt()
}

/// The valence force on every inequivalent atom in mRy/bohr and the lines `:FVA` of `case.scf2` (`FOMAI3`).
///
/// `parts[jatom]` holds the sums of the equivalent atoms, each already in the local coordinates of the first
/// one; their mean is taken, and components that the site symmetry does not allow are left out of it.
/// `gradient[jatom]` is the integral of [`potential_gradient`], which is added as it is.
pub fn valence(sums: &StateSums, gradient: &[[f64; 3]]) -> (Vec<[f64; 3]>, String) {
    let (parts, allowed) = (&sums.parts, &sums.allowed);
    let mut text = String::new();
    let mut forces = Vec::with_capacity(parts.len());
    for (ja, of_atom) in parts.iter().enumerate() {
        let mult = of_atom.len() as f64;
        let mut ftot = [0.0; 3];
        for ik in 0..3 {
            let mut fpsi = 0.0;
            for p in of_atom {
                if allowed[ja][ik + 1] {
                    fpsi += (p.sph[ik] + p.sph2[ik] + p.orb[ik] + p.nsp[ik]) / mult;
                } else {
                    fpsi = 0.0;
                }
            }
            ftot[ik] = gradient[ja][ik] + fpsi;
        }
        let milli = [ftot[0] * 1000.0, ftot[1] * 1000.0, ftot[2] * 1000.0];
        text.push_str("       VALENCE-FORCE IN mRy/a.u. = |F|   Fx             Fy             Fz\n");
        let _ = writeln!(
            text,
            ":FVA{:03}: {:3}.ATOM{:20.12}{:20.12}{:20.12}{:20.12}",
            ja + 1,
            ja + 1,
            length(ftot) * 1000.0,
            milli[0],
            milli[1],
            milli[2]
        );
        forces.push(milli);
    }
    (forces, text)
}

/// The term of the plane waves on the surface of every sphere in mRy/bohr and the lines `:FSU` (`fsumai1`).
///
/// `kinetic` holds for every star the sum that the interstitial part forms next to the density: the back
/// transform of `Σ w (|∇ψ|² − ε |ψ|²)` on the mesh, summed over the star with its phases and not yet scaled;
/// `scale` is one over the number of mesh points.
///
/// # Errors
/// Never for valid stars; kept because the Bessel routine checks its arguments.
pub fn surface(
    system: &System,
    geometry: &Geometry,
    stars: &Stars,
    kinetic: &[Complex64],
    scale: f64,
    complex: bool,
) -> Result<(Vec<[f64; 3]>, String)> {
    let cartesian = |v: [f64; 3]| -> [f64; 3] {
        let b = &geometry.br1;
        [
            v[0] * b[0][0] + v[1] * b[0][1] + v[2] * b[0][2],
            v[0] * b[1][0] + v[1] * b[1][1] + v[2] * b[1][2],
            v[0] * b[2][0] + v[1] * b[2][1] + v[2] * b[2][2],
        ]
    };
    let real = |g: [i32; 3]| [f64::from(g[0]), f64::from(g[1]), f64::from(g[2])];
    let pi2 = 2.0 * std::f64::consts::PI;
    let factor = scale * 1.0e3 / geometry.volume;
    let mut text = String::new();
    let mut forces = Vec::with_capacity(system.atoms.len());
    let mut fj = [0.0; 3];
    for (jneq, atom) in system.atoms.iter().enumerate() {
        let frmt = 4.0 * std::f64::consts::PI * atom.rmt.powi(2);
        let position = system.positions[atom.first];
        let ptemp = [position[0] * pi2, position[1] * pi2, position[2] * pi2];
        let rotij = &geometry.rotij[atom.first];
        let mut fsur = [0.0; 3];
        for j in 1..stars.vectors.len() {
            let lenkzz = length(cartesian(real(stars.vectors[j])));
            sphbes_unlimited(2, atom.rmt * lenkzz, &mut fj)?;
            let nst = stars.members[j].len() as f64;
            let mut fstar = [Complex64::default(); 3];
            for (g, taup) in stars.members[j].iter().zip(&stars.phases[j]) {
                let stg = real(*g);
                let rotkzz = rotate(cartesian(rotate(stg, rotij)), &atom.rotation);
                let pha = ptemp[0] * stg[0] + ptemp[1] * stg[1] + ptemp[2] * stg[2];
                let weight = if complex {
                    Complex64::new(-pha.sin(), pha.cos()) * taup
                } else {
                    Complex64::new(-pha.sin() * taup.re, 0.0)
                };
                for ik in 0..3 {
                    fstar[ik] += weight * rotkzz[ik];
                }
            }
            for ik in 0..3 {
                fsur[ik] += if complex {
                    (kinetic[j] * fstar[ik]).re / nst * fj[1] / lenkzz
                } else {
                    kinetic[j].re * fstar[ik].re / nst * fj[1] / lenkzz
                };
            }
        }
        for value in &mut fsur {
            *value = *value * frmt * factor;
        }
        let _ = writeln!(
            text,
            ":FSU{:03}: {:3}.ATOM{:20.12}{:20.12}{:20.12}{:20.12}",
            jneq + 1,
            jneq + 1,
            length(fsur),
            fsur[0],
            fsur[1],
            fsur[2]
        );
        forces.push(fsur);
    }
    Ok((forces, text))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn components_follow_from_the_harmonics() {
        assert_eq!(allowed(&[(0, 0), (4, 0), (4, 4)]), [false; 4]);
        assert_eq!(allowed(&[(0, 0), (1, 0), (2, 0)]), [true, false, false, true]);
        assert_eq!(allowed(&[(0, 0), (1, 1), (-1, 1)]), [true, true, true, false]);
        // the first entry is the spherical one whatever it says
        assert_eq!(allowed(&[(1, 0)]), [false; 4]);
    }

    #[test]
    fn spline_gives_the_derivative_of_a_cubic() {
        // not-a-knot conditions at both ends: a cubic is reproduced
        let x: Vec<f64> = (0..12).map(|i| 0.1 * f64::from(i) + 0.01 * f64::from(i * i)).collect();
        let y: Vec<f64> = x.iter().map(|t| 2.0 * t.powi(3) - t.powi(2) + 0.5 * t - 3.0).collect();
        for (t, slope) in x.iter().zip(spline_slopes(&x, &y)) {
            assert!((slope - (6.0 * t * t - 2.0 * t + 0.5)).abs() < 1.0e-11, "{t} {slope}");
        }
    }

    #[test]
    fn mirrored_derivative_of_even_and_odd_functions() {
        let r: Vec<f64> = (0..200).map(|i| 1.0e-3 * (0.04 * f64::from(i)).exp()).collect();
        let even: Vec<f64> = r.iter().map(|t| 1.0 + t * t).collect();
        let odd: Vec<f64> = r.iter().map(|t| t + t.powi(3)).collect();
        for (j, t) in r.iter().enumerate() {
            assert!((derivative(&r, &even, true)[j] - 2.0 * t).abs() < 1.0e-6);
            assert!((derivative(&r, &odd, false)[j] - (1.0 + 3.0 * t * t)).abs() < 1.0e-6);
        }
    }

    #[test]
    fn gradient_integral_of_a_shifted_sphere() {
        // V = √4π v(r) Y00 + c r Y10-like term and a density with the matching partner: only z survives, and
        // exchanging the harmonics (1 0) for (1 1) moves the same number to x
        let r: Vec<f64> = (0..381).map(|i| 1.0e-4 * (0.026 * f64::from(i)).exp()).collect();
        let dx = 0.026;
        let v0: Vec<f64> = r.iter().map(|t| -2.0 / t + t * t).collect();
        let v1: Vec<f64> = r.iter().map(|t| 0.3 * t).collect();
        let rho0: Vec<f64> = r.iter().map(|t| t * t * (-t).exp()).collect();
        let rho1: Vec<f64> = r.iter().map(|t| 0.1 * t * t * t * (-t).exp()).collect();
        let z = potential_gradient(
            &[(0, 0), (1, 0)],
            &r,
            dx,
            &[v0.clone(), v1.clone()],
            &[rho0.clone(), rho1.clone()],
        );
        let x = potential_gradient(&[(0, 0), (1, 1)], &r, dx, &[v0, v1], &[rho0, rho1]);
        assert!(z[0] == 0.0 && z[1] == 0.0 && z[2].abs() > 1.0e-3, "{z:?}");
        assert!(x[1] == 0.0 && x[2] == 0.0, "{x:?}");
        assert!((x[0] - z[2]).abs() < 1.0e-12 * z[2].abs(), "{x:?} {z:?}");
    }

    #[test]
    fn records_of_the_matrix_elements_are_read() {
        let record = |payload: &[u8]| {
            let n = (payload.len() as u32).to_le_bytes();
            [&n[..], payload, &n[..]].concat()
        };
        let ints = |v: &[i32]| v.iter().flat_map(|i| i.to_le_bytes()).collect::<Vec<u8>>();
        let reals = |v: &[f64]| v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>();
        let mut file = record(&[b' '; 120]);
        file.extend(record(&ints(&[2])));
        // l0 = 5 and lp = 4: no records of local orbitals
        let mut term = ints(&[5, 1, 4, -2, 0, 3]);
        term.extend(reals(&[1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]));
        file.extend(record(&term));
        // l0 = 1: five records for two places
        let mut term = ints(&[1, 2, 5, 0, 0, 0]);
        term.extend(reals(&[0.0; 8]));
        file.extend(record(&term));
        for _ in 0..4 {
            file.extend(record(&reals(&[1.5, 0.0, 2.5, 0.0])));
        }
        file.extend(record(&reals(&[11.0, 0.0, 21.0, 0.0, 12.0, 0.0, 22.0, 0.0])));
        let mut end = ints(&[0; 6]);
        end.extend(reals(&[0.0; 8]));
        file.extend(record(&end));
        let all = matrix_elements(&file, 2).expect("read");
        assert!(all[0].is_empty());
        assert_eq!(all[1].len(), 2);
        let t = &all[1][0];
        assert_eq!((t.lpv, t.mpv, t.lv, t.mv), (5, -2, 4, 3));
        assert_eq!(t.tud, Complex64::new(5.0, 6.0));
        assert!(t.tuu22.is_empty());
        let t = &all[1][1];
        assert_eq!(t.tuu12[1].re, 2.5);
        // the first index runs fastest in the file
        assert_eq!(t.tuu22[1][0].re, 21.0);
        assert_eq!(t.tuu22[0][1].re, 12.0);
        assert!(matrix_elements(&file[..file.len() - 3], 2).is_err());
        assert!(matrix_elements(&file, 1).is_err());
    }
}
