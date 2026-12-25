//! The coefficients that continue an eigenvector into a sphere: `A_lm`, `B_lm` and `C_lm` of `lapw2`
//! (`HARMON`, the matching part of `l2main` and `lomain`).
//!
//! Inside the sphere of an atom the wave function of band `n` is
//! `Σ_lm [A_lm u_l(r) + B_lm u̇_l(r) + Σ_lo C_lm u_lo(r)] Y_lm`, in the local coordinate system of the atom.

use super::atomic::{Sphere, LMAX2};
use super::lattice::{rotate, Geometry};
use super::vector::KPoint;
use crate::lapw::special::{dvbes1, sphbes_unlimited, ylm};
use crate::lapw::LOMAX;
use num_complex::Complex64;
use wienx_core::Result;
use wienx_potential::System;

/// Number of `(l, m)` pairs up to [`LMAX2`].
pub const LM: usize = (LMAX2 + 1) * (LMAX2 + 1);

/// Bessel functions of every plane wave of a k-point at the radius of a sphere (`HARMON`).
#[derive(Debug, Clone, PartialEq)]
pub struct Bessel {
    /// `j_l(|k+K| R)`.
    pub fj: Vec<[f64; LMAX2 + 1]>,
    /// Its derivative with respect to the radius.
    pub dfj: Vec<[f64; LMAX2 + 1]>,
}

/// `k + K` of basis function `i` in the units of the list.
fn wave(point: &KPoint, i: usize) -> [f64; 3] {
    let g = point.indices[i];
    [
        point.k[0] + f64::from(g[0]),
        point.k[1] + f64::from(g[1]),
        point.k[2] + f64::from(g[2]),
    ]
}

/// To Cartesian coordinates with `BR1`, in the order of the source.
fn cartesian(v: [f64; 3], br1: &[[f64; 3]; 3]) -> [f64; 3] {
    [
        v[0] * br1[0][0] + v[1] * br1[0][1] + v[2] * br1[0][2],
        v[0] * br1[1][0] + v[1] * br1[1][1] + v[2] * br1[1][2],
        v[0] * br1[2][0] + v[1] * br1[2][1] + v[2] * br1[2][2],
    ]
}

impl Bessel {
    /// For the first `waves` basis functions of a k-point and a sphere of radius `rmt`.
    ///
    /// # Errors
    /// Never for valid plane waves; kept because the Bessel routine checks its arguments.
    pub fn new(geometry: &Geometry, point: &KPoint, waves: usize, rmt: f64) -> Result<Self> {
        let (mut fj, mut dfj) = (vec![[0.0; LMAX2 + 1]; waves], vec![[0.0; LMAX2 + 1]; waves]);
        for i in 0..waves {
            let a = cartesian(wave(point, i), &geometry.br1);
            let xm = (a[0].powi(2) + a[1].powi(2) + a[2].powi(2)).sqrt();
            let xa = rmt * xm;
            sphbes_unlimited(LMAX2, xa, &mut fj[i])?;
            // The derivative routine of `lapw2` takes the argument itself.
            dvbes1(&fj[i], &mut dfj[i], xa, 1.0, LMAX2 + 1);
            for d in &mut dfj[i] {
                *d *= xm;
            }
        }
        Ok(Self { fj, dfj })
    }
}

/// The bands of a k-point that contribute to the density, as `read_vec` selects them: from the first state at
/// or above `emin` on, as many as have an energy at or above `emin` and a weight larger than 1e-13. The original
/// counts and does not look where the states with small weights are; neither does this.
pub fn window(energies: &[f64], weights: &[f64], emin: f64) -> std::ops::Range<usize> {
    let below = energies.iter().filter(|e| **e < emin).count();
    let dropped = energies
        .iter()
        .zip(weights)
        .filter(|(e, w)| **e >= emin && w.abs() <= 1.0e-13)
        .count();
    let end = energies.len() - dropped;
    below..end.max(below)
}

/// Coefficients of the bands of one k-point in the sphere of one atom of the cell.
#[derive(Debug, Clone, PartialEq)]
pub struct Coefficients {
    /// `A_lm` per band, index `l (l + 1) + m`.
    pub alm: Vec<Vec<Complex64>>,
    /// `B_lm` per band.
    pub blm: Vec<Vec<Complex64>>,
    /// `C_lm` per local-orbital place and band.
    pub clm: Vec<Vec<Vec<Complex64>>>,
}

/// Matches the bands `bands` of a k-point to the radial functions of atom `latom` of the cell, which belongs to
/// the inequivalent atom `jatom` (both counted from zero). `lmax` is the largest angular momentum used.
#[allow(clippy::too_many_arguments)]
pub fn coefficients(
    geometry: &Geometry,
    system: &System,
    jatom: usize,
    latom: usize,
    sphere: &Sphere,
    lmax: usize,
    point: &KPoint,
    bessel: &Bessel,
    bands: std::ops::Range<usize>,
) -> Coefficients {
    let atom = &system.atoms[jatom];
    let first = system.positions[atom.first];
    let (rotij, tauij) = (&geometry.rotij[latom], geometry.tauij[latom]);
    let twopi = 2.0 * std::f64::consts::PI;
    let waves = bessel.fj.len();
    let count = (lmax + 1) * (lmax + 1);
    let rmt = atom.rmt;
    let rmt2 = 1.0 / rmt.powi(2);

    // conj(Y_lm) times the phase of the atom, for every plane wave.
    let mut yl = vec![Complex64::default(); LM];
    let mut hyl = vec![Complex64::default(); waves * count];
    for i in 0..waves {
        let bk = wave(point, i);
        let bkrot = rotate(bk, rotij);
        let local = rotate(cartesian(bkrot, &geometry.br1), &atom.rotation);
        ylm(local, LMAX2, &mut yl);
        let arg1 = bkrot[0] * first[0];
        let arg2 = bkrot[1] * first[1];
        let arg3 = bkrot[2] * first[2];
        let mut argt = bk[0] * tauij[0] + bk[1] * tauij[1] + bk[2] * tauij[2];
        argt = (argt + arg1 + arg2 + arg3) * twopi;
        let phase = Complex64::new(argt.cos(), argt.sin());
        for index in 0..count {
            hyl[i * count + index] = yl[index].conj() * phase;
        }
    }
    let size = bands.len();
    let mut alm = vec![vec![Complex64::default(); LM]; size];
    let mut blm = vec![vec![Complex64::default(); LM]; size];
    let (mut al, mut bl) = (vec![0.0; waves], vec![0.0; waves]);
    let mut column = vec![Complex64::default(); waves];
    let mut index = 0;
    for l in 0..=lmax {
        for i in 0..waves {
            let (fj, dfj) = (bessel.fj[i][l], bessel.dfj[i][l]);
            if sphere.lapw[l] {
                al[i] = dfj * sphere.pe[l] - fj * sphere.dpe[l];
                bl[i] = fj * sphere.dp[l] - dfj * sphere.p[l];
            } else {
                al[i] = rmt2 * fj / sphere.p[l];
                bl[i] = 0.0;
            }
        }
        for _ in 0..2 * l + 1 {
            for i in 0..waves {
                column[i] = hyl[i * count + index];
            }
            for (slot, num) in bands.clone().enumerate() {
                let vector = &point.vectors[num];
                let (mut a, mut b) = (Complex64::default(), Complex64::default());
                for i in 0..waves {
                    a += al[i] * column[i] * vector[i];
                    b += bl[i] * column[i] * vector[i];
                }
                alm[slot][index] = a;
                blm[slot][index] = b;
            }
            index += 1;
        }
    }

    // Local orbitals (`lomain`): their basis functions follow the plane waves, atom by atom.
    let places = sphere.local.iter().map(Vec::len).max().unwrap_or(0);
    let mut clm = vec![vec![vec![Complex64::default(); LM]; size]; places];
    let mut i = waves + sphere.orbitals[1];
    let mut yl = vec![Complex64::default(); (LOMAX + 1) * (LOMAX + 1)];
    for l in 0..=LOMAX {
        for (jlo, lo) in sphere.local[l].iter().enumerate() {
            for _ in 0..atom.multiplicity {
                for _ in 0..2 * l + 1 {
                    let bk = wave(point, i);
                    let bkrot = rotate(bk, rotij);
                    let local = rotate(cartesian(bkrot, &geometry.br1), &atom.rotation);
                    ylm(local, LOMAX, &mut yl);
                    let arg1 = bkrot[0] * first[0] * twopi;
                    let arg2 = bkrot[1] * first[1] * twopi;
                    let arg3 = bkrot[2] * first[2] * twopi;
                    let argt = (bk[0] * tauij[0] + bk[1] * tauij[1] + bk[2] * tauij[2]) * twopi;
                    let angle = arg1 + arg2 + arg3 + argt;
                    let phase = Complex64::new(angle.cos(), angle.sin());
                    for m in 0..2 * l + 1 {
                        let index = l * l + m;
                        let y = yl[index].conj();
                        for (slot, num) in bands.clone().enumerate() {
                            let phs = phase * point.vectors[num][i];
                            alm[slot][index] += lo.a * y * phs;
                            blm[slot][index] += lo.b * y * phs;
                            clm[jlo][slot][index] += lo.c * y * phs;
                        }
                    }
                    i += 1;
                }
            }
        }
    }

    // i^l 4π R² / √V
    let fac = 4.0 * std::f64::consts::PI * rmt.powi(2) / geometry.volume.sqrt();
    let imag = Complex64::new(0.0, 1.0);
    let mut power = Complex64::new(1.0, 0.0);
    let mut index = 0;
    for l in 0..=lmax {
        let cfac = power * fac;
        for _ in 0..2 * l + 1 {
            for slot in 0..size {
                alm[slot][index] *= cfac;
                blm[slot][index] *= cfac;
            }
            if l <= LOMAX {
                for jlo in 0..sphere.local[l].len() {
                    for slot in 0..size {
                        clm[jlo][slot][index] *= cfac;
                    }
                }
            }
            index += 1;
        }
        power *= imag;
    }
    Coefficients { alm, blm, clm }
}
