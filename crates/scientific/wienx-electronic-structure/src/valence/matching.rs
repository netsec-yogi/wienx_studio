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
    /// If asked for: the same sums with every basis function multiplied by its reciprocal lattice vector.
    pub gradient: Option<Gradient>,
}

/// The coefficients with every basis function multiplied by its reciprocal lattice vector `K` (without the
/// k-point), in the local Cartesian coordinates of the atom: what the force on the atom needs (`aalm`, `bblm`,
/// `cclm` of the original).
#[derive(Debug, Clone, PartialEq)]
pub struct Gradient {
    /// Per band and `(l, m)` the three components that belong to `A_lm`.
    pub a: Vec<Vec<[Complex64; 3]>>,
    /// Those that belong to `B_lm`.
    pub b: Vec<Vec<[Complex64; 3]>>,
    /// Those that belong to `C_lm`, per local-orbital place and band.
    pub c: Vec<Vec<Vec<[Complex64; 3]>>>,
}

/// Matches the bands `bands` of a k-point to the radial functions of atom `latom` of the cell, which belongs to
/// the inequivalent atom `jatom` (both counted from zero). `lmax` is the largest angular momentum used. With
/// `gradient` the sums for the force are formed as well.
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
    gradient: bool,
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
    // the reciprocal lattice vector of a basis function in the local coordinates of the atom
    let lattice_vector = |i: usize| -> [f64; 3] {
        let g = point.indices[i];
        let k = [f64::from(g[0]), f64::from(g[1]), f64::from(g[2])];
        rotate(cartesian(rotate(k, rotij), &geometry.br1), &atom.rotation)
    };
    let hk: Vec<[f64; 3]> = if gradient {
        (0..waves).map(lattice_vector).collect()
    } else {
        Vec::new()
    };
    let size = bands.len();
    let zero3 = [Complex64::default(); 3];
    let wanted = if gradient { size } else { 0 };
    let mut ga = vec![vec![zero3; LM]; wanted];
    let mut gb = vec![vec![zero3; LM]; wanted];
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
                if gradient {
                    let (mut da, mut db) = (zero3, zero3);
                    for i in 0..waves {
                        let t = column[i] * vector[i];
                        let (ta, tb) = (al[i] * t, bl[i] * t);
                        for ik in 0..3 {
                            da[ik] += ta * hk[i][ik];
                            db[ik] += tb * hk[i][ik];
                        }
                    }
                    ga[slot][index] = da;
                    gb[slot][index] = db;
                }
            }
            index += 1;
        }
    }

    // Local orbitals (`lomain`): their basis functions follow the plane waves, atom by atom.
    let places = sphere.local.iter().map(Vec::len).max().unwrap_or(0);
    let mut clm = vec![vec![vec![Complex64::default(); LM]; size]; places];
    let mut gc = vec![vec![vec![zero3; LM]; wanted]; places];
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
                    let k = if gradient { lattice_vector(i) } else { [0.0; 3] };
                    for m in 0..2 * l + 1 {
                        let index = l * l + m;
                        let y = yl[index].conj();
                        for (slot, num) in bands.clone().enumerate() {
                            let phs = phase * point.vectors[num][i];
                            alm[slot][index] += lo.a * y * phs;
                            blm[slot][index] += lo.b * y * phs;
                            clm[jlo][slot][index] += lo.c * y * phs;
                            if gradient {
                                let (ayp, byp, cyp) = (lo.a * y * phs, lo.b * y * phs, lo.c * y * phs);
                                for ik in 0..3 {
                                    ga[slot][index][ik] += ayp * k[ik];
                                    gb[slot][index][ik] += byp * k[ik];
                                    gc[jlo][slot][index][ik] += cyp * k[ik];
                                }
                            }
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
            for slot in 0..wanted {
                for ik in 0..3 {
                    ga[slot][index][ik] *= cfac;
                    gb[slot][index][ik] *= cfac;
                }
            }
            if l <= LOMAX {
                for jlo in 0..sphere.local[l].len() {
                    for slot in 0..size {
                        clm[jlo][slot][index] *= cfac;
                    }
                    for slot in 0..wanted {
                        for ik in 0..3 {
                            gc[jlo][slot][index][ik] *= cfac;
                        }
                    }
                }
            }
            index += 1;
        }
        power *= imag;
    }
    Coefficients {
        alm,
        blm,
        clm,
        gradient: gradient.then_some(Gradient { a: ga, b: gb, c: gc }),
    }
}
