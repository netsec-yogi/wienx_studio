//! `Radial2`: the compensation of the pseudo charge.
//!
//! The plane waves describe the density between the spheres; inside the spheres their sum (the pseudo charge)
//! has no meaning, but a mixed density must still keep the total charge. When the pseudo charges of the new and
//! the old density differ much (first iteration after a superposition of atomic densities), the original
//! changes the mixed plane waves by the transform of a smooth function that lives inside the spheres and takes
//! up the difference: for each atom the spherical average of the difference new minus mixed is formed on 64
//! radii, damped towards the sphere boundary, transformed back and added.

use crate::charges::dot;
use std::f64::consts::PI;
use std::fmt::Write as _;
use wienx_core::fortran::scientific;
use wienx_math::Complex64;

/// Number of radii between the centre and the sphere radius.
const POINTS: usize = 64;
/// Weights of the first and last four points of the integration rule.
const ENDS: [f64; 4] = [17.0 / 48.0, 59.0 / 48.0, 43.0 / 48.0, 49.0 / 48.0];

/// `ddotK`: a compensated sum of products.
fn dot_real(a: &[f64], b: &[f64]) -> f64 {
    let (mut c, mut sum) = (0.0_f64, 0.0_f64);
    for (x, y) in a.iter().zip(b) {
        let term = x * y - c;
        let t = sum + term;
        c = (t - sum) - term;
        sum = t;
    }
    sum - c * 0.5
}

/// What the routine needs to know of the cell.
pub struct Geometry<'a> {
    /// Whether the structure has inversion symmetry (real coefficients).
    pub inversion: bool,
    /// Volume of the unit cell (`VI` of the original at this point).
    pub volume: f64,
    /// Number of equivalent atoms of each inequivalent atom.
    pub multiplicities: &'a [usize],
    /// Sphere radius of each inequivalent atom.
    pub radii: &'a [f64],
    /// Positions of all atoms in units of the lattice vectors, in the order of the structure file.
    pub positions: &'a [[f64; 3]],
    /// The plane waves used.
    pub vectors: &'a [[i32; 3]],
    /// Length of each plane wave in bohr^-1 (`BR1` applied).
    pub lengths: &'a [f64],
    /// Number of members of the star of each plane wave.
    pub stars: &'a [usize],
}

/// Adds the compensation to `mixed` (one entry per spin), from its difference to `new`; the lines for
/// `case.scfm` go to `w`. With `same` (both spins hold the same density) the first spin is worked out and
/// copied to the second.
pub fn compensate(g: &Geometry<'_>, mixed: &mut [Vec<Complex64>], new: &[Vec<Complex64>], same: bool, w: &mut String) {
    let nkk = g.vectors.len();
    w.push_str("  \n");
    let _ = writeln!(w, ":INFO: Pseudo Compensation for mesh of {POINTS:4}");
    let spins = if same { 1 } else { mixed.len() };
    let changes: Vec<Vec<Complex64>> = (0..spins)
        .map(|spin| correction(g, &mixed[spin][..nkk], &new[spin][..nkk], w))
        .collect();
    let largest = |values: &mut dyn Iterator<Item = f64>| values.fold(f64::NEG_INFINITY, f64::max);
    let old_zero = largest(&mut mixed[..spins].iter().map(|m| m[0].re));
    let zero = largest(&mut changes.iter().map(|c| c[0].re));
    if zero > old_zero / 3.0 {
        let rescale = (old_zero / zero).abs() / 3.0;
        for (mixed, change) in mixed.iter_mut().zip(&changes) {
            for (m, c) in mixed.iter_mut().zip(change) {
                *m += Complex64::new(c.re * rescale, c.im * rescale);
            }
        }
        let _ = writeln!(w, ":INFO: Pseudo reducing scale {}", scientific(rescale, 10, 3));
    } else {
        for (mixed, change) in mixed.iter_mut().zip(&changes) {
            for (m, c) in mixed.iter_mut().zip(change) {
                *m += *c;
            }
        }
    }
    if same && mixed.len() == 2 {
        let (up, down) = mixed.split_at_mut(1);
        down[0][..nkk].copy_from_slice(&up[0][..nkk]);
    }
    w.push_str("  \n");
}

/// The change of the plane waves of one spin, with the scale that keeps the charge between the spheres.
fn correction(g: &Geometry<'_>, mixed: &[Complex64], new: &[Complex64], w: &mut String) -> Vec<Complex64> {
    let nkk = g.vectors.len();
    let (pi2, vi) = (2.0 * PI, g.volume);
    let (pih, pi4) = (0.25 * pi2, 2.0 * pi2);
    let mut weights = [1.0_f64; POINTS];
    for (k, e) in ENDS.iter().enumerate() {
        weights[k] = *e;
        weights[POINTS - 1 - k] = *e;
    }
    let difference: Vec<Complex64> = (0..nkk).map(|n| new[n] - mixed[n]).collect();
    let volumes: Vec<f64> = g.radii.iter().map(|r| pi4 / 3.0 * r.powi(3)).collect();
    let mut u0 = vi;
    for (v, m) in volumes.iter().zip(g.multiplicities) {
        u0 -= *m as f64 * v;
    }
    let mut change = vec![Complex64::new(0.0, 0.0); nkk];
    let mut bess = vec![Complex64::new(0.0, 0.0); nkk];
    let mut first = 0;
    for (jatom, (&mult, &rmt)) in g.multiplicities.iter().zip(g.radii).enumerate() {
        let fmult = mult as f64;
        let atoms = &g.positions[first..first + mult];
        first += mult;
        let rp: Vec<f64> = (0..POINTS).map(|n| n as f64 / (POINTS - 1) as f64 * rmt).collect();
        let mut value: Vec<f64> = rp.iter().map(|r| pi4 * r * difference[0].re * fmult).collect();
        // The original sums the contributions of the plane waves in a loop with an OpenMP reduction: they
        // are collected from zero and added to the term above at the end (on one thread; DECISIONS D-017).
        let mut waves = vec![0.0_f64; POINTS];
        let mut besa = vec![Complex64::new(0.0, 0.0); nkk];
        besa[0] = Complex64::new(vi - volumes[jatom] * fmult, 0.0);
        // The structure factor of the atom for each plane wave (conjugated without inversion, as it is used
        // from here on).
        let mut phase = vec![Complex64::new(0.0, 0.0); nkk];
        for i in 1..nkk {
            let k = g.vectors[i];
            let (mut re, mut im) = (0.0_f64, 0.0_f64);
            for p in atoms {
                let arg = p[0] * pi2 * f64::from(k[0]) + p[1] * pi2 * f64::from(k[1]) + p[2] * pi2 * f64::from(k[2]);
                re += arg.cos();
                if !g.inversion {
                    im += arg.sin();
                }
            }
            let s = g.lengths[i];
            if g.inversion {
                let factor = difference[i].re * (pi4 * re / s);
                for n in 1..POINTS {
                    waves[n] += factor * (s * rp[n]).sin();
                }
            } else {
                let structure = Complex64::new(re, im);
                for n in 1..POINTS {
                    let b = (s * rp[n]).sin() / s;
                    let uu = Complex64::new(b * structure.re * pi4, b * structure.im * pi4);
                    waves[n] += (uu * difference[i]).re;
                }
            }
            let q = s * rmt;
            let b = (q * q.cos() - q.sin()) / (q * q * q) * volumes[jatom];
            phase[i] = Complex64::new(re, -im);
            besa[i] = Complex64::new(b * phase[i].re * 3.0, b * phase[i].im * 3.0);
        }
        for (v, sum) in value.iter_mut().zip(&waves) {
            *v = (*v + sum) / fmult;
        }
        let (c1, mut correction) = (0.25, vec![0.0_f64; POINTS]);
        let c2 = 2.0 / (1.0 - c1) * pih;
        for n in 1..POINTS {
            let fraction = rp[n] / rmt;
            let f2 = (1.0 + (c2 * (fraction - c1).max(0.0)).cos()) * 0.4;
            correction[n] = f2 * value[n] * rp[n];
        }
        for (total, part) in bess.iter_mut().zip(&besa) {
            *total += *part;
        }
        let dxr = rmt / (POINTS - 1) as f64;
        let sum = dot_real(&correction, &weights) * dxr * fmult;
        change[0] += Complex64::new(sum / vi, 0.0);
        for i in 1..nkk {
            let s = g.lengths[i];
            let star = g.stars[i] as f64;
            if g.inversion {
                let mut work = [0.0_f64; POINTS];
                for n in 1..POINTS {
                    let q = s * rp[n];
                    work[n] = q.sin() / q * weights[n];
                }
                let mut sum = correction[0] * weights[0];
                sum += dot_real(&correction[1..], &work[1..]);
                let sum = sum * phase[i].re * dxr;
                change[i] += Complex64::new(sum * star / vi, 0.0);
            } else {
                let mut sum = weights[0] * correction[0];
                for n in 1..POINTS {
                    let q = s * rp[n];
                    sum += q.sin() / q * correction[n] * weights[n];
                }
                let sum = sum * dxr;
                change[i] += Complex64::new(sum * phase[i].re * star / vi, sum * phase[i].im * star / vi);
            }
        }
    }
    bess[0] = Complex64::new(u0, 0.0);
    // The change must not alter the charge between the spheres: its higher coefficients are scaled for that.
    let zero = change[0].re;
    let integral = if g.inversion {
        let real: Vec<f64> = bess.iter().map(|b| b.re).collect();
        let parts: Vec<f64> = change.iter().map(|c| c.re).collect();
        dot_real(&parts, &real)
    } else {
        dot(&change, &bess)
    };
    let (tot1, tot2, tot3) = (vi * zero - integral, vi * zero, (vi - bess[0].re) * zero);
    if (tot1 - tot3).abs() > 1e-16 {
        let rescale = (tot2 - tot3) / (tot1 - tot3);
        w.push_str("  \n");
        let _ = writeln!(w, ":INFO: Pseudo Compensation Rescaling {}", scientific(rescale, 15, 5));
        for c in &mut change[1..] {
            *c = Complex64::new(c.re * rescale, c.im * rescale);
        }
    }
    change
}

#[cfg(test)]
mod tests {
    use super::*;

    fn geometry<'a>(
        inversion: bool,
        vectors: &'a [[i32; 3]],
        lengths: &'a [f64],
        positions: &'a [[f64; 3]],
    ) -> Geometry<'a> {
        Geometry {
            inversion,
            volume: 270.0,
            multiplicities: &[2],
            radii: &[2.1],
            positions,
            vectors,
            lengths,
            stars: &[1, 8, 6, 12],
        }
    }

    #[test]
    fn equal_densities_are_left_alone_and_a_difference_is_taken_up() {
        let vectors = [[0, 0, 0], [1, 1, 1], [2, 0, 0], [2, 2, 0]];
        let lengths = [0.0, 1.06, 1.22, 1.73];
        let positions = [[0.125, 0.125, 0.125], [0.875, 0.875, 0.875]];
        for inversion in [true, false] {
            let g = geometry(inversion, &vectors, &lengths, &positions);
            let new: Vec<Complex64> = [0.03, 0.01, -0.004, 0.002]
                .iter()
                .map(|v| Complex64::new(*v, 0.0))
                .collect();
            let new = vec![new];
            let mut same = new.clone();
            let mut text = String::new();
            compensate(&g, &mut same, &new, false, &mut text);
            assert_eq!(same, new);
            assert!(text.starts_with("  \n:INFO: Pseudo Compensation for mesh of   64\n"));
            assert!(text.ends_with("  \n"));

            let mut mixed = vec![new[0]
                .iter()
                .map(|c| Complex64::new(c.re * 0.9, 0.0))
                .collect::<Vec<_>>()];
            let before = mixed[0].clone();
            let mut text = String::new();
            compensate(&g, &mut mixed, &new, false, &mut text);
            let (mixed, new) = (&mixed[0], &new[0]);
            assert!(text.contains(":INFO: Pseudo Compensation Rescaling "), "{text}");
            // (2,0,0) has no structure factor for atoms at ±(1/8,1/8,1/8) and keeps its value.
            assert!(mixed[0] != before[0] && mixed[1] != before[1] && mixed[2] == before[2]);
            // The mean density moves towards the new one.
            assert!(mixed[0].re > before[0].re && mixed[0].re < new[0].re, "{:?}", mixed[0]);
            if inversion {
                assert!(mixed.iter().all(|c| c.im == 0.0));
            }
        }
    }

    #[test]
    fn both_versions_agree_for_a_structure_with_inversion() {
        let vectors = [[0, 0, 0], [1, 1, 1], [2, 0, 0], [2, 2, 0]];
        let lengths = [0.0, 1.06, 1.22, 1.73];
        let positions = [[0.125, 0.125, 0.125], [0.875, 0.875, 0.875]];
        let new: Vec<Complex64> = [0.03, 0.01, -0.004, 0.002]
            .iter()
            .map(|v| Complex64::new(*v, 0.0))
            .collect();
        let start: Vec<Complex64> = new.iter().map(|c| Complex64::new(c.re * 0.8, 0.0)).collect();
        let new = vec![new];
        let (mut a, mut b) = (vec![start.clone()], vec![start.clone()]);
        compensate(
            &geometry(true, &vectors, &lengths, &positions),
            &mut a,
            &new,
            false,
            &mut String::new(),
        );
        compensate(
            &geometry(false, &vectors, &lengths, &positions),
            &mut b,
            &new,
            false,
            &mut String::new(),
        );
        for (x, y) in a[0].iter().zip(&b[0]) {
            assert!((x.re - y.re).abs() < 1e-15 && y.im.abs() < 1e-17, "{x:?} {y:?}");
        }
        // Two spins with the same densities get what one gets, also when only the first is worked out.
        for same in [false, true] {
            let both_new = vec![new[0].clone(), new[0].clone()];
            let mut both = vec![start.clone(), start.clone()];
            compensate(
                &geometry(true, &vectors, &lengths, &positions),
                &mut both,
                &both_new,
                same,
                &mut String::new(),
            );
            assert_eq!(both[0], a[0]);
            assert_eq!(both[1], a[0]);
        }
    }
}
