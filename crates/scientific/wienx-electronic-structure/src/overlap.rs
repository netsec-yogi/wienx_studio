//! Overlaps of the periodic parts of the wave functions at neighbouring k-points,
//! `M_mn(k, b) = <u_mk | u_n,k+b> = <ψ_mk | exp(-i b r) | ψ_n,k+b>`: what a Berry phase is made of, and what
//! `w2w` of WIEN2k (wien2wannier) writes to `case.mmn`.
//!
//! The formulation is that of wien2wannier (J. Kuneš, R. Arita, P. Wissgott, A. Toschi, H. Ikeda, K. Held,
//! Comp. Phys. Commun. 181, 1888 (2010); `SRC_w2w/modules_rc.F`, routines `l2Mmn` and `planew`, GPL v3): the
//! spheres by the expansion of the plane wave `exp(-i b r)` in spherical harmonics and Bessel functions, the
//! interstitial by the Fourier transform of the step function. The code is written anew on the matching
//! coefficients of [`crate::valence`]: every atom keeps its local coordinate system, and the vector `b` is turned
//! into it.
//!
//! In a sphere at `R`, with `ψ_k = Σ A_lm^f(k) u_l^f(r) Y_lm`:
//! `M = exp(-i b R) 4π Σ_LM (-i)^L conj(Y_LM(b)) Σ conj(A_l1m1^f1(k)) A_l2m2^f2(k+b) <u_l1^f1 | j_L(|b| r) | u_l2^f2>
//! ∫ conj(Y_l1m1) Y_LM Y_l2m2`.
//! Between the spheres, with `ψ_k = Σ c(G) exp(i (k+G) r) / √Ω` and `k+b = k2 + G0`:
//! `M = Σ conj(c1(G1)) c2(G2) Θ(G1 + G0 - G2)`, `Θ(G) = δ_G0 - Σ_atoms (V_sphere/Ω) 3 (sin x - x cos x)/x³
//! exp(-i G R)`, `x = |G| R_mt`.

// The loops keep the index form of the formulas they implement.
#![allow(clippy::needless_range_loop)]

use crate::lapw::gaunt::{allowed, gaunt};
use crate::lapw::radial::{integral, Weights};
use crate::lapw::special::{sphbes_unlimited, ylm};
use crate::lapw::LOMAX;
use crate::valence::atomic::{self, Basis, Sphere};
use crate::valence::lattice::{rotate, Geometry, M3};
use crate::valence::matching::{coefficients, Bessel};
use crate::valence::vector::{KPoint, Reader, Source};
use num_complex::Complex64;
use std::collections::HashMap;
use std::fmt::Write as _;
use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_potential::System;

/// A k-point and one of its neighbours, as the block `nnkpts` of `case.nnkp` lists them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Pair {
    /// The k-point, counted from zero in the order of `case.vector`.
    pub from: usize,
    /// Its neighbour.
    pub to: usize,
    /// The reciprocal lattice vector (primitive cell) that is added to the neighbour: `b = k_to + G - k_from`.
    pub shift: [i32; 3],
}

/// What `case.inwf` says in the mode `MMN`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Window {
    /// First band, counted from one.
    pub first: usize,
    /// Last band.
    pub last: usize,
    /// Largest angular momentum of the expansion of `exp(-i b r)` (`LJMAX`).
    pub ljmax: usize,
}

/// Reads `case.inwf`.
///
/// # Errors
/// If the mode is not `MMN` or `BOTH`, or the numbers cannot be read.
pub fn window(text: &str) -> Result<Window> {
    let mut lines = text.lines();
    let bad = |what: &str| Error::Invalid(format!("case.inwf: {what}"));
    let mode = lines
        .next()
        .and_then(|l| l.split_whitespace().next())
        .unwrap_or("")
        .to_uppercase();
    if mode != "MMN" && mode != "BOTH" {
        return Err(bad("the mode must be MMN (or BOTH, of which the overlaps are made)"));
    }
    let numbers = |line: Option<&str>| -> Vec<usize> {
        line.unwrap_or("")
            .split_whitespace()
            .map_while(|w| w.parse().ok())
            .collect()
    };
    let bands = numbers(lines.next());
    let third = numbers(lines.next());
    match (bands.as_slice(), third.first()) {
        ([first, last, ..], Some(ljmax)) if *first >= 1 && last >= first => Ok(Window {
            first: *first,
            last: *last,
            ljmax: *ljmax,
        }),
        _ => Err(bad(
            "the second line holds the first and the last band, the third LJMAX",
        )),
    }
}

/// Reads the pairs of `case.nnkp`: the number of neighbours of every k-point and the pairs in the order of
/// the file.
///
/// # Errors
/// If the block `nnkpts` is missing or a line cannot be read.
pub fn pairs(text: &str) -> Result<(usize, Vec<Pair>)> {
    let bad = |what: &str| Error::Invalid(format!("case.nnkp: {what}"));
    let mut lines = text.lines().skip_while(|l| !l.contains("begin nnkpts"));
    lines.next().ok_or_else(|| bad("there is no block nnkpts"))?;
    let neighbours: usize = lines
        .next()
        .and_then(|l| l.trim().parse().ok())
        .ok_or_else(|| bad("the number of neighbours cannot be read"))?;
    let mut out = Vec::new();
    for line in lines {
        if line.contains("end nnkpts") {
            break;
        }
        let n: Vec<i64> = line.split_whitespace().map_while(|w| w.parse().ok()).collect();
        if n.len() < 5 || n[0] < 1 || n[1] < 1 {
            return Err(bad(&format!("the pair '{line}' cannot be read")));
        }
        out.push(Pair {
            from: n[0] as usize - 1,
            to: n[1] as usize - 1,
            shift: [n[2] as i32, n[3] as i32, n[4] as i32],
        });
    }
    if neighbours == 0 || out.is_empty() || out.len() % neighbours != 0 {
        return Err(bad("the pairs do not fit the number of neighbours"));
    }
    Ok((neighbours, out))
}

pub(crate) fn invert(m: &M3) -> Option<M3> {
    let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    if det.abs() < 1e-14 {
        return None;
    }
    let c = |a: usize, b: usize, c: usize, d: usize| m[a][b] * m[c][d] - m[a][d] * m[c][b];
    Some([
        [c(1, 1, 2, 2) / det, c(0, 2, 2, 1) / det, c(0, 1, 1, 2) / det],
        [c(1, 2, 2, 0) / det, c(0, 0, 2, 2) / det, c(0, 2, 1, 0) / det],
        [c(1, 0, 2, 1) / det, c(0, 1, 2, 0) / det, c(0, 0, 1, 1) / det],
    ])
}

/// The radial functions of one angular momentum: `u`, its energy derivative, and the local orbitals that have a
/// function of their own, each with large and small component.
pub(crate) fn functions(sphere: &Sphere, l: usize) -> Vec<(&[f64], &[f64])> {
    let mut out: Vec<(&[f64], &[f64])> = vec![(&sphere.u[l], &sphere.u_small[l]), (&sphere.ue[l], &sphere.ue_small[l])];
    if l <= LOMAX {
        for lo in sphere.local[l].iter().filter(|lo| lo.own) {
            out.push((&lo.u, &lo.small));
        }
    }
    out
}

/// The coefficients of the bands of one k-point in every sphere: `[atom of the cell][band][function][l(l+1)+m]`,
/// the functions in the order of [`functions`].
pub(crate) type Matched = Vec<Vec<Vec<Vec<Complex64>>>>;

/// `<u_l1^f1 | j_L | u_l2^f2>` of one atom by `(l1, l2, L)`, then `[f1][f2]`.
type Integrals = HashMap<(usize, usize, usize), Vec<Vec<f64>>>;

/// Everything that is the same for all pairs.
pub(crate) struct Setup<'a> {
    pub(crate) system: &'a System,
    pub(crate) geometry: &'a Geometry,
    pub(crate) spheres: &'a [Sphere],
    /// For every atom of the cell its inequivalent atom.
    pub(crate) owner: Vec<usize>,
    pub(crate) lmax: usize,
    pub(crate) ljmax: usize,
    pub(crate) weights: Weights,
    /// Turns a reciprocal lattice vector of the primitive cell into the units of the lists of plane waves.
    pub(crate) to_list: M3,
}

impl Setup<'_> {
    /// `2π R·v` for atom `latom` of the cell and a vector in the units of the lists, as the matching does it.
    pub(crate) fn angle(&self, latom: usize, v: [f64; 3]) -> f64 {
        let atom = &self.system.atoms[self.owner[latom]];
        let first = self.system.positions[atom.first];
        let turned = rotate(v, &self.geometry.rotij[latom]);
        let tau = self.geometry.tauij[latom];
        2.0 * std::f64::consts::PI
            * (turned[0] * first[0]
                + turned[1] * first[1]
                + turned[2] * first[2]
                + v[0] * tau[0]
                + v[1] * tau[1]
                + v[2] * tau[2])
    }

    pub(crate) fn cartesian(&self, v: [f64; 3]) -> [f64; 3] {
        let m = &self.geometry.br1;
        std::array::from_fn(|i| v[0] * m[i][0] + v[1] * m[i][1] + v[2] * m[i][2])
    }

    /// The vector in the local Cartesian coordinates of an atom of the cell.
    pub(crate) fn local(&self, latom: usize, v: [f64; 3]) -> [f64; 3] {
        let atom = &self.system.atoms[self.owner[latom]];
        rotate(self.cartesian(rotate(v, &self.geometry.rotij[latom])), &atom.rotation)
    }

    pub(crate) fn plane_waves(&self, point: &KPoint) -> usize {
        point.indices.len() - self.spheres[0].orbitals.iter().sum::<usize>()
    }

    pub(crate) fn matched(&self, point: &KPoint, bands: std::ops::Range<usize>) -> Result<Matched> {
        let waves = self.plane_waves(point);
        let count = (self.lmax + 1) * (self.lmax + 1);
        let mut out = Vec::with_capacity(self.owner.len());
        for (latom, &jatom) in self.owner.iter().enumerate() {
            let sphere = &self.spheres[jatom];
            let bessel = Bessel::new(self.geometry, point, waves, self.system.atoms[jatom].rmt)?;
            let c = coefficients(
                self.geometry,
                self.system,
                jatom,
                latom,
                sphere,
                self.lmax,
                point,
                &bessel,
                bands.clone(),
                false,
            );
            let mut of_bands = Vec::with_capacity(bands.len());
            for slot in 0..bands.len() {
                let mut of_functions = vec![c.alm[slot][..count].to_vec(), c.blm[slot][..count].to_vec()];
                // the local orbitals with a function of their own, in the order of every angular momentum:
                // one list per place, zero where the angular momentum has fewer
                let places = (0..=LOMAX.min(self.lmax))
                    .map(|l| sphere.local[l].iter().filter(|lo| lo.own).count())
                    .max()
                    .unwrap_or(0);
                for place in 0..places {
                    let mut values = vec![Complex64::default(); count];
                    for l in 0..=LOMAX.min(self.lmax) {
                        let own: Vec<usize> = (0..sphere.local[l].len()).filter(|j| sphere.local[l][*j].own).collect();
                        if let Some(&jlo) = own.get(place) {
                            values[l * l..(l + 1) * (l + 1)]
                                .copy_from_slice(&c.clm[jlo][slot][l * l..(l + 1) * (l + 1)]);
                        }
                    }
                    of_functions.push(values);
                }
                of_bands.push(of_functions);
            }
            out.push(of_bands);
        }
        Ok(out)
    }

    /// The part of the spheres for one pair: added to `m[band at k][band at k+b]`.
    fn spheres(&self, b: [f64; 3], from: &Matched, to: &Matched, m: &mut [Vec<Complex64>]) -> Result<()> {
        let size = (self.cartesian(b).iter().map(|x| x * x).sum::<f64>()).sqrt();
        let four_pi = 4.0 * std::f64::consts::PI;
        let harmonics = (self.ljmax + 1) * (self.ljmax + 1);
        // per inequivalent atom: <u_l1^f1 | j_L | u_l2^f2>
        let mut radial: Vec<Integrals> = Vec::new();
        for (jatom, sphere) in self.spheres.iter().enumerate() {
            let atom = &self.system.atoms[jatom];
            let order = (self.ljmax + 1).max(2);
            let mut bessel = vec![vec![0.0; sphere.r.len()]; self.ljmax + 1];
            let mut fj = vec![0.0; order + 1];
            for (i, r) in sphere.r.iter().enumerate() {
                sphbes_unlimited(order, r * size, &mut fj)?;
                for big in 0..=self.ljmax {
                    bessel[big][i] = fj[big];
                }
            }
            let mut table = HashMap::new();
            for l1 in 0..=self.lmax {
                for l2 in 0..=self.lmax {
                    for big in (l1.abs_diff(l2)..=(l1 + l2).min(self.ljmax)).step_by(2) {
                        let (f1, f2) = (functions(sphere, l1), functions(sphere, l2));
                        let values = f1
                            .iter()
                            .map(|(u, small)| {
                                let a: Vec<f64> = u.iter().zip(&bessel[big]).map(|(x, j)| x * j).collect();
                                let s: Vec<f64> = small.iter().zip(&bessel[big]).map(|(x, j)| x * j).collect();
                                f2.iter()
                                    .map(|(x, y)| integral(self.weights, &a, &s, x, y, &sphere.r, atom.dx))
                                    .collect()
                            })
                            .collect();
                        table.insert((l1, l2, big), values);
                    }
                }
            }
            radial.push(table);
        }
        let mut y = vec![Complex64::default(); harmonics.max(4)];
        for (latom, &jatom) in self.owner.iter().enumerate() {
            ylm(self.local(latom, b), self.ljmax, &mut y);
            let angle = -self.angle(latom, b);
            let phase = Complex64::new(angle.cos(), angle.sin()) * four_pi;
            // (-i)^L conj(Y_LM(b))
            let mut of_b = vec![Complex64::default(); harmonics];
            let mut power = Complex64::new(1.0, 0.0);
            for big in 0..=self.ljmax {
                for index in big * big..(big + 1) * (big + 1) {
                    of_b[index] = power * y[index].conj();
                }
                power *= Complex64::new(0.0, -1.0);
            }
            let (a1, a2) = (&from[latom], &to[latom]);
            for l1 in 0..=self.lmax {
                for l2 in 0..=self.lmax {
                    for big in (l1.abs_diff(l2)..=(l1 + l2).min(self.ljmax)).step_by(2) {
                        let integrals = &radial[jatom][&(l1, l2, big)];
                        for m1 in -(l1 as i32)..=l1 as i32 {
                            for mb in -(big as i32)..=big as i32 {
                                let m2 = m1 - mb;
                                let (l, mm) = ([l1 as i32, big as i32, l2 as i32], [m1, mb, m2]);
                                if !allowed(l, mm) {
                                    continue;
                                }
                                let factor = phase * of_b[(big as i32 * (big as i32 + 1) + mb) as usize] * gaunt(l, mm);
                                let index1 = (l1 as i32 * (l1 as i32 + 1) + m1) as usize;
                                let index2 = (l2 as i32 * (l2 as i32 + 1) + m2) as usize;
                                for (f1, row) in integrals.iter().enumerate() {
                                    for (f2, value) in row.iter().enumerate() {
                                        let t = factor * *value;
                                        for (i, left) in a1.iter().enumerate() {
                                            let c1 = left[f1][index1].conj() * t;
                                            if c1 == Complex64::default() {
                                                continue;
                                            }
                                            for (j, right) in a2.iter().enumerate() {
                                                m[i][j] += c1 * right[f2][index2];
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// `Θ(G)` for a vector in the units of the lists.
    pub(crate) fn step(&self, g: [i32; 3]) -> Complex64 {
        let v = [f64::from(g[0]), f64::from(g[1]), f64::from(g[2])];
        let size = (self.cartesian(v).iter().map(|x| x * x).sum::<f64>()).sqrt();
        let mut out = if g == [0, 0, 0] {
            Complex64::new(1.0, 0.0)
        } else {
            Complex64::default()
        };
        for (latom, &jatom) in self.owner.iter().enumerate() {
            let rmt = self.system.atoms[jatom].rmt;
            let share = 4.0 * std::f64::consts::PI * rmt.powi(3) / 3.0 / self.geometry.volume;
            if g == [0, 0, 0] {
                out -= share;
            } else {
                let x = rmt * size;
                let angle = -self.angle(latom, v);
                out -= Complex64::new(angle.cos(), angle.sin()) * (3.0 * (x.sin() - x * x.cos()) / x.powi(3) * share);
            }
        }
        out
    }

    /// The part between the spheres for one pair; `shift` is `G0` in the units of the lists.
    fn interstitial(
        &self,
        from: &KPoint,
        to: &KPoint,
        shift: [i32; 3],
        bands: std::ops::Range<usize>,
        steps: &mut HashMap<[i32; 3], Complex64>,
        m: &mut [Vec<Complex64>],
    ) {
        let (n1, n2) = (self.plane_waves(from), self.plane_waves(to));
        let size = bands.len();
        let mut folded = vec![Complex64::default(); size];
        for g2 in 0..n2 {
            // Σ_G1 conj(c1_m(G1)) Θ(G1 + G0 - G2)
            folded.fill(Complex64::default());
            for g1 in 0..n1 {
                let g: [i32; 3] = std::array::from_fn(|i| from.indices[g1][i] + shift[i] - to.indices[g2][i]);
                let theta = *steps.entry(g).or_insert_with(|| self.step(g));
                for (slot, band) in bands.clone().enumerate() {
                    folded[slot] += from.vectors[band][g1].conj() * theta;
                }
            }
            for (i, left) in folded.iter().enumerate() {
                for (j, band) in bands.clone().enumerate() {
                    m[i][j] += *left * to.vectors[band][g2];
                }
            }
        }
    }
}

/// The overlaps of every pair: `[pair][band m at k][band n at k+b]`.
///
/// `lmax` is the largest angular momentum of the wave functions in the spheres that is used (`w2w` uses 5).
///
/// # Errors
/// If the files do not fit together, a k-point of a pair is not in `case.vector`, or a band of the window is
/// missing at a k-point.
#[allow(clippy::too_many_arguments)]
pub fn overlaps(
    structure: &Structure,
    in1: &str,
    vsp: &str,
    vector: Source,
    complex: bool,
    window: Window,
    lmax: usize,
    pairs: &[Pair],
) -> Result<Vec<Vec<Vec<Complex64>>>> {
    let system = System::new(structure)?;
    let atoms = system.atoms.len();
    let geometry = Geometry::new(structure, &system)?;
    let basis = Basis::new(&crate::lapw::input::read(in1, atoms)?)?;
    let lmax = lmax.min(basis.lmax);
    let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
    let (_, potential) = wienx_core::radial_file::read_spherical(vsp, &points)?;
    let relativistic = !structure.mode.starts_with("NREL");
    let (mut reader, energies) = Reader::new(vector, atoms, complex)?;
    let spheres = (0..atoms)
        .map(|jatom| atomic::sphere(&system.atoms, jatom, &basis, &energies, relativistic, &potential[jatom]))
        .collect::<Result<Vec<_>>>()?;
    let owner: Vec<usize> = system
        .atoms
        .iter()
        .enumerate()
        .flat_map(|(jatom, atom)| std::iter::repeat_n(jatom, atom.multiplicity))
        .collect();
    let inverse = invert(&geometry.br1).ok_or_else(|| Error::Invalid("the lattice cannot be inverted".into()))?;
    // list units = BR1⁻¹ BR2 (primitive units): whole numbers for every lattice
    let to_list: M3 = std::array::from_fn(|i| {
        std::array::from_fn(|j| (0..3).map(|k| inverse[i][k] * geometry.br2[k][j]).sum::<f64>())
    });
    let setup = Setup {
        system: &system,
        geometry: &geometry,
        spheres: &spheres,
        owner,
        lmax,
        ljmax: window.ljmax,
        weights: Weights::new(relativistic),
        to_list,
    };
    let bands = window.first - 1..window.last;
    let mut all = Vec::new();
    let mut matched = Vec::new();
    while let Some(mut point) = reader.next_point()? {
        if point.energies.len() < window.last {
            return Err(Error::Invalid(format!(
                "k-point {} has {} states, the window of bands ends at {}",
                all.len() + 1,
                point.energies.len(),
                window.last
            )));
        }
        matched.push(setup.matched(&point, bands.clone())?);
        // only the bands of the window are kept
        for (n, v) in point.vectors.iter_mut().enumerate() {
            if !bands.contains(&n) {
                *v = Vec::new();
            }
        }
        all.push(point);
    }
    let mut steps = HashMap::new();
    let mut out = Vec::with_capacity(pairs.len());
    for pair in pairs {
        if pair.from >= all.len() || pair.to >= all.len() {
            return Err(Error::Invalid(format!(
                "case.nnkp names k-point {}, case.vector has {}",
                pair.from.max(pair.to) + 1,
                all.len()
            )));
        }
        let shift_real: [f64; 3] = std::array::from_fn(|i| {
            (0..3)
                .map(|j| setup.to_list[i][j] * f64::from(pair.shift[j]))
                .sum::<f64>()
        });
        let shift: [i32; 3] = std::array::from_fn(|i| shift_real[i].round() as i32);
        if (0..3).any(|i| (shift_real[i] - f64::from(shift[i])).abs() > 1e-6) {
            return Err(Error::Invalid(
                "a reciprocal lattice vector of case.nnkp is not one of the lists of plane waves".into(),
            ));
        }
        let (from, to) = (&all[pair.from], &all[pair.to]);
        let b: [f64; 3] = std::array::from_fn(|i| to.k[i] + f64::from(shift[i]) - from.k[i]);
        let mut m = vec![vec![Complex64::default(); bands.len()]; bands.len()];
        setup.spheres(b, &matched[pair.from], &matched[pair.to], &mut m)?;
        setup.interstitial(from, to, shift, bands.clone(), &mut steps, &mut m);
        out.push(m);
    }
    Ok(out)
}

/// `case.mmn` as `w2w` writes it.
pub fn mmn(title: &str, points: usize, neighbours: usize, pairs: &[Pair], overlaps: &[Vec<Vec<Complex64>>]) -> String {
    let mut out = String::new();
    let bands = overlaps.first().map_or(0, Vec::len);
    let _ = writeln!(out, "{:<20.20}", title);
    let _ = writeln!(out, "{bands:12}{points:12}{neighbours:12}");
    for (pair, m) in pairs.iter().zip(overlaps) {
        let _ = writeln!(
            out,
            "{:8}{:8}{:8}{:8}{:8}",
            pair.from + 1,
            pair.to + 1,
            pair.shift[0],
            pair.shift[1],
            pair.shift[2]
        );
        for n in 0..bands {
            for row in m {
                let _ = writeln!(out, "{:18.12}{:18.12}", row[n].re, row[n].im);
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_inputs_are_read() {
        let w =
            window("MMN              # AMN, MMN, or BOTH\n  1  14          # min band, max band\n  3   0   # LJMAX\n")
                .expect("case.inwf");
        assert_eq!(
            w,
            Window {
                first: 1,
                last: 14,
                ljmax: 3
            }
        );
        assert!(window("AMN\n 1 4\n 3 0\n").is_err());
        assert!(window("MMN\n 4 1\n 3 0\n").is_err());
        let text = "begin kpoints\n 2\n 0 0 0\n 0 0 0.5\nend kpoints\n\nbegin nnkpts\n   1\n     1     2      0   0   0\n     2     1      0   0   1\nend nnkpts\n";
        let (neighbours, list) = pairs(text).expect("case.nnkp");
        assert_eq!(neighbours, 1);
        assert_eq!(
            list[1],
            Pair {
                from: 1,
                to: 0,
                shift: [0, 0, 1]
            }
        );
        assert!(pairs("begin kpoints\nend kpoints\n").is_err());
    }

    #[test]
    fn a_matrix_times_its_inverse_is_one() {
        let m = [[2.0, 1.0, 0.0], [0.5, 3.0, 1.0], [-1.0, 0.0, 4.0]];
        let inverse = invert(&m).expect("inverse");
        for i in 0..3 {
            for j in 0..3 {
                let value: f64 = (0..3).map(|k| m[i][k] * inverse[k][j]).sum();
                assert!((value - f64::from(u8::from(i == j))).abs() < 1e-14);
            }
        }
    }
}
