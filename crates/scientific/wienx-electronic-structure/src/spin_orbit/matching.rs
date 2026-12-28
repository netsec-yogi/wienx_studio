//! The coefficients of the scalar-relativistic states in the radial functions of an atom (`abclm.F` and
//! `lomain.F` of `lapwso`).

use super::radial::{Functions, Layout};
use super::{LMAX, LOMAX};
use crate::lapw::special::{dvbes1, sphbes_unlimited, ylm};
use crate::valence::lattice::{rotate, M3};
use crate::valence::vector::KPoint;
use num_complex::Complex64;
use wienx_core::Result;

/// Where an atom of the cell is and how it is seen.
#[derive(Debug, Clone, Copy)]
pub struct Site<'a> {
    /// Turns the units of the plane-wave lists into Cartesian coordinates (`BR1`).
    pub br1: &'a M3,
    /// Volume of the cell, bohr³.
    pub volume: f64,
    /// The operation that makes the atom from the first of its set (`ROTIJ`, `TAUIJ`).
    pub rotij: &'a M3,
    /// See `rotij`.
    pub tauij: [f64; 3],
    /// Local rotation of the set (`ROTLOC`).
    pub rotloc: &'a M3,
    /// Position of the first atom of the set.
    pub first: [f64; 3],
    /// Sphere radius, bohr.
    pub rmt: f64,
    /// Number of atoms in the set.
    pub multiplicity: usize,
    /// Local orbitals in the basis in all, and those of the atoms before this set.
    pub orbitals: (usize, usize),
}

/// The coefficients of `states` states: for every state, `(l, m)` and radial function one number (`abcdlm`).
#[derive(Debug, Clone, PartialEq)]
pub struct Coefficients {
    /// Radial functions per angular momentum that have a place.
    pub width: usize,
    /// Number of `(l, m)`.
    pub harmonics: usize,
    /// `[(state * harmonics + lm) * width + function]`.
    pub values: Vec<Complex64>,
}

impl Coefficients {
    /// The coefficients of one state: `[lm * width + function]`.
    pub fn state(&self, state: usize) -> &[Complex64] {
        let n = self.harmonics * self.width;
        &self.values[state * n..(state + 1) * n]
    }
}

/// The spherical harmonics of the direction of one basis function `k + K` seen from the atom (`yl`), its phase
/// at the atom, which is returned, and their product `conj(Y_lm) e^{i…}` for every `(l, m)` (`h`).
fn harmonics(site: &Site<'_>, bk: [f64; 3], lmax: usize, yl: &mut [Complex64], h: &mut [Complex64]) -> Complex64 {
    let twopi = 2.0 * (-1.0f64).acos();
    let bkrot = rotate(bk, site.rotij);
    let cartesian = rotate(bkrot, site.br1);
    let local = rotate(cartesian, site.rotloc);
    ylm(local, lmax, yl);
    let arg1 = bkrot[0] * site.first[0] * twopi;
    let arg2 = bkrot[1] * site.first[1] * twopi;
    let arg3 = bkrot[2] * site.first[2] * twopi;
    let argt = (bk[0] * site.tauij[0] + bk[1] * site.tauij[1] + bk[2] * site.tauij[2]) * twopi;
    let phase = (Complex64::new(0.0, 1.0) * (arg1 + arg2 + arg3 + argt)).exp();
    for (h, y) in h.iter_mut().zip(yl.iter()) {
        *h = y.conj() * phase;
    }
    phase
}

/// The coefficients of the first `states` states of a k-point at one atom of the cell.
///
/// # Errors
/// If a Bessel function cannot be evaluated.
#[allow(clippy::too_many_arguments)]
pub fn coefficients(
    site: &Site<'_>,
    lmax: usize,
    layout: &Layout,
    radial: &Functions,
    point: &KPoint,
    states: usize,
    width: usize,
    threads: usize,
) -> Result<Coefficients> {
    let pi = (-1.0f64).acos();
    let lm = (lmax + 1) * (lmax + 1);
    let nv = point.indices.len();
    let waves = nv - site.orbitals.0;
    let fac = 4.0 * pi * site.rmt * site.rmt / site.volume.sqrt();
    let vector = |i: usize| {
        [
            point.k[0] + f64::from(point.indices[i][0]),
            point.k[1] + f64::from(point.indices[i][1]),
            point.k[2] + f64::from(point.indices[i][2]),
        ]
    };

    // for every plane wave what it gives to u and to its energy derivative, per (l, m)
    let zero = Complex64::new(0.0, 0.0);
    let (mut fa, mut fb) = (vec![zero; waves * lm], vec![zero; waves * lm]);
    let (mut yl, mut h) = (vec![zero; lm], vec![zero; lm]);
    let (mut fj, mut dfj) = ([0.0; LMAX + 2], [0.0; LMAX + 2]);
    for i in 0..waves {
        let bk = vector(i);
        harmonics(site, bk, lmax, &mut yl, &mut h);
        let a = rotate(bk, site.br1);
        let xm = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
        let xa = site.rmt * xm;
        sphbes_unlimited(LMAX, xa, &mut fj)?;
        dvbes1(&fj, &mut dfj, xa, 1.0, LMAX + 1);
        for d in &mut dfj[..=LMAX] {
            *d *= xm;
        }
        let mut index = 0;
        for l in 0..=lmax {
            let (al, bl) = if layout.lapw[l] {
                (
                    dfj[l] * radial.pe[l] - fj[l] * radial.dpe[l],
                    fj[l] * radial.dp[l] - dfj[l] * radial.p[l],
                )
            } else {
                (fj[l] / radial.p[l] / (site.rmt * site.rmt), 0.0)
            };
            for _ in 0..2 * l + 1 {
                fa[i * lm + index] = h[index] * al;
                fb[i * lm + index] = h[index] * bl;
                index += 1;
            }
        }
    }

    let mut values = vec![zero; states * lm * width];
    let block = lm * width;
    let work = |first: usize, part: &mut [Complex64]| {
        let (mut alm, mut blm) = (vec![zero; lm], vec![zero; lm]);
        for (n, out) in part.chunks_mut(block).enumerate() {
            let coefficients = &point.vectors[first + n];
            alm.fill(zero);
            blm.fill(zero);
            for i in 0..waves {
                let c = coefficients[i];
                let (a, b) = (&fa[i * lm..(i + 1) * lm], &fb[i * lm..(i + 1) * lm]);
                for index in 0..lm {
                    alm[index] += a[index] * c;
                    blm[index] += b[index] * c;
                }
            }
            let mut index = 0;
            for l in 0..=lmax {
                let cfac = Complex64::new(0.0, 1.0).powu(l as u32) * fac;
                for _ in 0..2 * l + 1 {
                    out[index * width] = alm[index] * cfac;
                    out[index * width + 1] = blm[index] * cfac;
                    index += 1;
                }
            }
        }
    };
    let per = states.div_ceil(threads.max(1)).max(1);
    if threads <= 1 || states <= per {
        work(0, &mut values);
    } else {
        std::thread::scope(|scope| {
            for (n, part) in values.chunks_mut(per * block).enumerate() {
                let work = &work;
                scope.spawn(move || work(n * per, part));
            }
        });
    }

    // the local orbitals of the set (`lomain`)
    if layout.orbitals > 0 {
        let mut i = waves + site.orbitals.1;
        for l in 0..=LOMAX {
            let cfac = Complex64::new(0.0, 1.0).powu(l as u32) * fac;
            for jlo in 0..layout.ilo[l] {
                let irf = if layout.lapw[l] { jlo + 2 } else { jlo + 1 };
                let (alo, blo, clo) = (radial.alo[l][jlo], radial.blo[l][jlo], radial.clo[l][jlo]);
                for _ in 0..site.multiplicity * (2 * l + 1) {
                    let phase = harmonics(site, vector(i), lmax, &mut yl, &mut h);
                    for num in 0..states {
                        // the coefficient with its phase; the original drops parts below 1e-6
                        let pt = phase * point.vectors[num][i];
                        let phs = Complex64::new(
                            if pt.re.abs() > 1.0e-6 { pt.re } else { 0.0 },
                            if pt.im.abs() > 1.0e-6 { pt.im } else { 0.0 },
                        );
                        let out = &mut values[num * block..(num + 1) * block];
                        for index in l * l..(l + 1) * (l + 1) {
                            let y = yl[index].conj();
                            out[index * width] += y * alo * phs * cfac;
                            out[index * width + 1] += y * blo * phs * cfac;
                            out[index * width + irf] += y * clo * phs * cfac;
                        }
                    }
                    i += 1;
                }
            }
        }
    }
    Ok(Coefficients {
        width,
        harmonics: lm,
        values,
    })
}
