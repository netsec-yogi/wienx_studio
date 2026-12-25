//! Charges of a density: in the spheres by radial integration, between them with the step function
//! (`setn.f`, `integrn.f`, `normal.f`, `distan.f`, and the compensated sums of `charge.f`).

use crate::cell::Cell;
use std::f64::consts::PI;
use std::fmt::Write as _;
use wienx_core::fortran::{fixed_or_stars, list_real};
use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_math::mesh::integrate;
use wienx_math::Complex64;

/// `SETN`: the step function of the interstitial for the representative of every star.
pub fn step_function(
    cell: &Cell,
    structure: &Structure,
    positions: &[[f64; 3]],
    vectors: &[[i32; 3]],
    inversion: bool,
) -> Vec<Complex64> {
    let pi2 = 2.0 * PI;
    let volumes: Vec<f64> = structure.sites.iter().map(|s| 4.0 * PI / 3.0 * s.rmt.powi(3)).collect();
    let mut u0 = cell.volume;
    for (site, v) in structure.sites.iter().zip(&volumes) {
        u0 -= v * site.positions.len() as f64;
    }
    let mut list = Vec::with_capacity(vectors.len());
    list.push(Complex64::new(u0, 0.0));
    let b = &cell.br1;
    for k in vectors.iter().skip(1) {
        let mut sk = [f64::from(k[0]), f64::from(k[1]), f64::from(k[2])];
        let ssk: [f64; 3] = std::array::from_fn(|i| sk[0] * b[i][0] + sk[1] * b[i][1] + sk[2] * b[i][2]);
        let s = (ssk[0] * ssk[0] + ssk[1] * ssk[1] + ssk[2] * ssk[2]).sqrt();
        for v in &mut sk {
            *v *= pi2;
        }
        let mut uu = Complex64::new(0.0, 0.0);
        let mut index = 0;
        for (site, volume) in structure.sites.iter().zip(&volumes) {
            let q = s * site.rmt;
            let bess = (q * q.cos() - q.sin()) / (q * q * q) * volume;
            let mut phase = Complex64::new(0.0, 0.0);
            for _ in 0..site.positions.len() {
                let p = positions[index];
                index += 1;
                let arg = p[0] * sk[0] + p[1] * sk[1] + p[2] * sk[2];
                if inversion {
                    phase.re += arg.cos();
                } else {
                    phase += Complex64::new(arg.cos(), -arg.sin());
                }
            }
            if inversion {
                uu.re += bess * phase.re;
            } else {
                // A real number times a complex one: both parts are multiplied.
                uu += Complex64::new(bess * phase.re, bess * phase.im);
            }
        }
        list.push(if inversion {
            Complex64::new(uu.re * 3.0, 0.0)
        } else {
            Complex64::new(uu.re * 3.0, uu.im * 3.0)
        });
    }
    list
}

/// `zdotK` and `zzdotK`: the real part of `Σ conj(a) b` with a compensated sum, as the original writes it.
pub fn dot(a: &[Complex64], b: &[Complex64]) -> f64 {
    let (mut c, mut sum) = (0.0, 0.0);
    for (x, y) in a.iter().zip(b) {
        let term = x.re * y.re + x.im * y.im - c;
        let t = sum + term;
        c = (t - sum) - term;
        sum = t;
    }
    sum - c * 0.5
}

/// Radial mesh of a sphere as `mixer` computes it.
pub fn mesh(r0: f64, rmt: f64, points: usize) -> (Vec<f64>, f64) {
    let dx = (rmt / r0).ln() / (points as f64 - 1.0);
    ((0..points).map(|j| r0 * (dx * j as f64).exp()).collect(), dx)
}

/// Charges of a density.
#[derive(Debug, Clone, PartialEq)]
pub struct Charges {
    /// Charge between the spheres.
    pub interstitial: f64,
    /// Charge of the plane-wave density inside the spheres (`:NPC`).
    pub pseudo: f64,
    /// Charge in a sphere of each kind.
    pub spheres: Vec<f64>,
}

/// `INTEGRN`: the charges, and the lines for `case.scfm` with the letter `tag` (`N`, `O` or `C`) in their
/// labels. `before` is the charge of the plane waves inside the spheres one iteration earlier, given for the new
/// density only.
#[allow(clippy::too_many_arguments)]
pub fn charges(
    cell: &Cell,
    structure: &Structure,
    step: &[Complex64],
    waves: &[Complex64],
    clm: &[Vec<Vec<f64>>],
    tag: char,
    before: Option<f64>,
    w: &mut String,
) -> Charges {
    let all = waves[0].re * cell.volume;
    let interstitial = dot(step, &waves[..step.len()]);
    let _ = writeln!(
        w,
        ":{tag}TO   : INTERSTITIAL CHARGE  = {}",
        fixed_or_stars(interstitial, 12, 6)
    );
    let _ = writeln!(
        w,
        ":{tag}PC   : INTERSTITIAL CHARGE  = {}",
        fixed_or_stars(all - interstitial, 12, 6)
    );
    // A jump of the charge of the plane waves inside the spheres since the iteration before.
    if before.is_some_and(|b| b > -0.1 && (all - interstitial - b).abs() > 5.0) {
        w.push_str(":WARNING Pseudo-Force Indicator Set\n");
    }
    let mut spheres = Vec::new();
    for (jatom, (site, functions)) in structure.sites.iter().zip(clm).enumerate() {
        let (r, dx) = mesh(site.r0, site.rmt, site.mesh_points);
        let q = integrate(&r, dx, &functions[0]);
        let _ = writeln!(
            w,
            ":{tag}TO{:03}: CHARGE SPHERE{:4}    = {}",
            jatom + 1,
            jatom + 1,
            fixed_or_stars(q, 12, 6)
        );
        spheres.push(q);
    }
    Charges {
        interstitial,
        pseudo: all - interstitial,
        spheres,
    }
}

/// Number of electrons the nuclei ask for (with the background charge) and number found.
/// `|Z - Q|` for a density: how far its charge is from that of the nuclei (with the background charge).
#[must_use]
pub fn charge_error(structure: &Structure, charges: &Charges, background: f64) -> f64 {
    let (z, q, _) = balance(structure, charges, background);
    (z - q).abs()
}

fn balance(structure: &Structure, charges: &Charges, background: f64) -> (f64, f64, usize) {
    let (mut z, mut q, mut atoms) = (0.0, charges.interstitial, 0);
    for (site, sphere) in structure.sites.iter().zip(&charges.spheres) {
        let mult = site.positions.len();
        atoms += mult;
        z += site.z * mult as f64;
        q += sphere * mult as f64;
    }
    (z + background, q, atoms)
}

/// The check of the first normalisation: a warning above 0.005 electrons per atom, an error above 0.1.
fn leakage(z: f64, q: f64, atoms: usize, w: &mut String, warning: &mut bool) -> Result<()> {
    let per_atom = (z - q).abs() / atoms as f64;
    if per_atom > 0.005 {
        let _ = writeln!(
            w,
            " :WARNING:   NEC01: average large charge leakage:{} e/atom",
            list_real(per_atom)
        );
        *warning = true;
    }
    if per_atom > 0.1 {
        return Err(Error::Invalid(format!(
            "NEC01: the new density has {q:.6} electrons where the nuclei have {z:.6}: charge leakage of {per_atom:.4} \
             electrons per atom is too large (check the Fermi method and the symmetry of case.struct)"
        )));
    }
    Ok(())
}

/// `NORMAL` for the new density: writes `:NEC01` and returns the factor for the plane waves that restores the
/// number of electrons, `None` if they stay as they are.
///
/// # Errors
/// If more than 0.1 electrons per atom are missing.
pub fn normalize_waves(
    structure: &Structure,
    charges: &Charges,
    background: f64,
    renormalize: bool,
    w: &mut String,
    warning: &mut bool,
) -> Result<Option<f64>> {
    let (z, q, atoms) = balance(structure, charges, background);
    let factor = (charges.interstitial + z - q) / charges.interstitial;
    if background.abs() > 1e-6 {
        let _ = writeln!(w, "        Background charge of{}", list_real(background));
    }
    let _ = writeln!(
        w,
        "\n:NEC01: NUCLEAR AND ELECTRONIC CHARGE {}{} Plane Wave",
        fixed_or_stars(z, 15, 8),
        fixed_or_stars(q, 15, 8)
    );
    if !renormalize {
        w.push_str("        Charge not renormalized due to INPUT-option\n");
        return Ok(None);
    }
    leakage(z, q, atoms, w, warning)?;
    Ok(((1.0 - factor).abs() >= 1e-14).then_some(factor))
}

/// `RENORMAL`: writes `:NEC02` or `:NEC03` (`number` 2 or 3) and returns the factor for the whole density that
/// restores the number of electrons.
pub fn renormalize(
    structure: &Structure,
    charges: &Charges,
    background: f64,
    renormalize: bool,
    number: u8,
    w: &mut String,
) -> f64 {
    let (z, q, _) = balance(structure, charges, background);
    let factor = z / q;
    let line = format!(
        "\n:NEC0{number}: NUCLEAR AND ELECTRONIC CHARGE {}{}",
        fixed_or_stars(z, 15, 8),
        fixed_or_stars(q, 15, 8)
    );
    if !renormalize {
        let _ = writeln!(w, "{line}");
        w.push_str("        Charge not renormalized due to INPUT-option\n");
        return 1.0;
    }
    if (factor - 1.0).abs() > 1e-12 {
        let _ = writeln!(w, "{line} Total");
    } else {
        let _ = writeln!(w, "{line}");
    }
    factor
}

/// `DISTAN`: the charge distance between two densities, from their spherical parts; writes `:DTO` and `:DIS`.
pub fn distance(structure: &Structure, new: &[Vec<Vec<f64>>], old: &[Vec<Vec<f64>>], w: &mut String) -> f64 {
    distance_parts(structure, new, old, w).0
}

/// [`distance`] with the distance of every atom, which the multisecant schemes use as well.
pub fn distance_parts(
    structure: &Structure,
    new: &[Vec<Vec<f64>>],
    old: &[Vec<Vec<f64>>],
    w: &mut String,
) -> (f64, Vec<f64>) {
    let mut each = Vec::new();
    let (mut total, mut atoms, mut largest, mut where_) = (0.0, 0.0, 0.0, 0);
    for (jatom, site) in structure.sites.iter().enumerate() {
        let (r, dx) = mesh(site.r0, site.rmt, site.mesh_points);
        let rho: Vec<f64> = (0..site.mesh_points)
            .map(|j| ((new[jatom][0][j] - old[jatom][0][j]) / r[j]).powi(2))
            .collect();
        let q = integrate(&r, dx, &rho).sqrt();
        each.push(q);
        let mult = site.positions.len() as f64;
        total += q * mult;
        if largest < q {
            largest = q;
            where_ = jatom + 1;
        }
        atoms += mult;
        let _ = writeln!(
            w,
            ":DTO{:03}: DIFFERENCE IN SPHERE{:3} = {}",
            jatom + 1,
            jatom + 1,
            fixed_or_stars(q, 10, 7)
        );
    }
    let total = total / atoms * 1.0;
    let (width, decimals) = if total < 100.0 { (7, 7) } else { (3, 3) };
    let _ = writeln!(
        w,
        "\n:DIS  :  CHARGE DISTANCE      ({} for atom{:5} spin{:2}){}",
        fixed_or_stars(largest, 11, width),
        where_,
        1,
        fixed_or_stars(total, 15, decimals)
    );
    (total, each)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compensated_dot_product() {
        // conj(1+2i)(3-i) has the real part 1.
        assert_eq!(dot(&[Complex64::new(1.0, 2.0)], &[Complex64::new(3.0, -1.0)]), 1.0);
        // Ten terms of 1e-16 after a one: a plain sum would lose them all.
        let mut a = vec![Complex64::new(1.0, 0.0)];
        a.extend(std::iter::repeat_n(Complex64::new(1e-16, 0.0), 10));
        let b = vec![Complex64::new(1.0, 0.0); 11];
        let sum = dot(&a, &b);
        assert!(sum > 1.0 && (sum - (1.0 + 1e-15)).abs() < 2.3e-16, "{sum:e}");
    }

    #[test]
    fn mesh_ends_at_the_sphere_radius() {
        let (r, dx) = mesh(1e-4, 2.0, 781);
        assert_eq!(r[0], 1e-4);
        assert!((r[780] - 2.0).abs() < 1e-13);
        assert!((dx - (2.0e4_f64).ln() / 780.0).abs() < 1e-18);
    }
}
