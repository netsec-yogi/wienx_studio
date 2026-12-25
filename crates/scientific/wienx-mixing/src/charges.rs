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
    /// Charge between the spheres (of both spins together in a spin-polarized calculation).
    pub interstitial: f64,
    /// Charge of the plane-wave density inside the spheres (`:NPC`).
    pub pseudo: f64,
    /// Charge in a sphere of each kind.
    pub spheres: Vec<f64>,
    /// For each spin the charge between the spheres and the charge in a sphere of each kind; one entry without
    /// spin polarization.
    pub spins: Vec<(f64, Vec<f64>)>,
    /// Spin magnetic moment of the cell, which is printed for the mixed density of a spin-polarized calculation.
    pub moment: Option<f64>,
}

/// `INTEGRN`: the charges, and the lines for `case.scfm` with the letter `tag` (`N`, `O` or `C`) in their
/// labels. `waves` and `clm` hold one entry per spin. `before` is the charge of the plane waves inside the
/// spheres one iteration earlier, given for the new density only. `same` is true if both spins of a
/// spin-polarized calculation hold the same density: the original then prints as without spin polarization.
#[allow(clippy::too_many_arguments)]
pub fn charges(
    cell: &Cell,
    structure: &Structure,
    step: &[Complex64],
    waves: &[Vec<Complex64>],
    clm: &[Vec<Vec<Vec<f64>>>],
    tag: char,
    before: Option<f64>,
    same: bool,
    w: &mut String,
) -> Charges {
    let polarized = waves.len() == 2;
    let means: Vec<f64> = waves.iter().map(|c| c[0].re * cell.volume).collect();
    let all = if polarized { means[0] + means[1] } else { means[0] };
    let between: Vec<f64> = waves.iter().map(|c| dot(step, &c[..step.len()])).collect();
    let f = |v: f64| fixed_or_stars(v, 12, 6);
    if polarized && !same {
        let _ = writeln!(
            w,
            ":{tag}TO   : INTERSTITIAL      UP = {} DN = {} TOT = {}",
            f(between[0]),
            f(between[1]),
            f(between[0] + between[1])
        );
        let _ = writeln!(
            w,
            ":{tag}PC   : INTERSTITIAL      UP = {} DN = {} TOT = {}",
            f(means[0] - between[0]),
            f(means[1] - between[1]),
            f(all - (between[0] + between[1]))
        );
    } else {
        let shown = if polarized { between[0] * 2.0 } else { between[0] };
        let _ = writeln!(w, ":{tag}TO   : INTERSTITIAL CHARGE  = {}", f(shown));
        let _ = writeln!(w, ":{tag}PC   : INTERSTITIAL CHARGE  = {}", f(all - shown));
    }
    let mut pseudo = all - between[0];
    if polarized {
        pseudo -= between[1];
    }
    // A jump of the charge of the plane waves inside the spheres since the iteration before.
    if before.is_some_and(|b| b > -0.1 && (pseudo - b).abs() > 5.0) {
        w.push_str(":WARNING Pseudo-Force Indicator Set\n");
    }
    let mut spins: Vec<(f64, Vec<f64>)> = between.iter().map(|q| (*q, Vec::new())).collect();
    let mut spheres = Vec::new();
    for (jatom, site) in structure.sites.iter().enumerate() {
        let (r, dx) = mesh(site.r0, site.rmt, site.mesh_points);
        let q: Vec<f64> = clm.iter().map(|spin| integrate(&r, dx, &spin[jatom][0])).collect();
        if polarized && !same {
            let _ = writeln!(
                w,
                ":{tag}TO{:03}: CHARGE SPHERE{:4} UP ={} DN ={} TOT ={}",
                jatom + 1,
                jatom + 1,
                f(q[0]),
                f(q[1]),
                f(q[0] + q[1])
            );
        } else {
            let _ = writeln!(
                w,
                ":{tag}TO{:03}: CHARGE SPHERE{:4}    = {}",
                jatom + 1,
                jatom + 1,
                f(if polarized { q[0] * 2.0 } else { q[0] })
            );
        }
        spheres.push(if polarized { q[0] + q[1] } else { q[0] });
        for (spin, q) in spins.iter_mut().zip(q) {
            spin.1.push(q);
        }
    }
    let mut moment = None;
    if polarized && !same && tag == 'C' {
        let mut total = between[0] - between[1];
        let _ = writeln!(
            w,
            "\n       SPIN MAGNETIC MOMENTS OF MIXED CHARGE DENSITY\n:MMINT:  MAGNETIC MOMENT IN INTERSTITIAL  = {}",
            fixed_or_stars(total, 10, 5)
        );
        for (jatom, site) in structure.sites.iter().enumerate() {
            let m = spins[0].1[jatom] - spins[1].1[jatom];
            total += m * site.positions.len() as f64;
            let _ = writeln!(
                w,
                ":MMI{:03}: MAGNETIC MOMENT IN SPHERE {:3}    = {}",
                jatom + 1,
                jatom + 1,
                fixed_or_stars(m, 10, 5)
            );
        }
        let _ = writeln!(
            w,
            ":MMTOT:  SPIN MAGNETIC MOMENT IN CELL     = {}",
            fixed_or_stars(total, 10, 5)
        );
        moment = Some(total);
    }
    Charges {
        interstitial: if polarized { between[0] + between[1] } else { between[0] },
        pseudo,
        spheres,
        spins,
        moment,
    }
}

/// `HYPER`: the density averaged over the Thomson sphere of the nucleus (radius `Z` times 5.325e-5 bohr), from
/// the spherical part `values` times `factor`.
///
/// # Errors
/// If the mesh ends inside the Thomson radius.
pub fn at_nucleus(values: &[f64], r: &[f64], z: f64, dx: f64, factor: f64) -> Result<f64> {
    let thomson = z * 0.000_053_25;
    let r3 = r[0].powi(3);
    for j in 2..values.len() {
        if r[j] < thomson {
            continue;
        }
        let rho: Vec<f64> = values[..=j].iter().map(|v| v * factor).collect();
        let outer = integrate(r, dx, &rho) / (4.0 / 3.0 * PI * (r[j].powi(3) - r3));
        let inner = integrate(r, dx, &rho[..j]) / (4.0 / 3.0 * PI * (r[j - 1].powi(3) - r3));
        return Ok(inner + (outer - inner) * (thomson - r[j - 1]) / (r[j] - r[j - 1]));
    }
    Err(Error::Invalid(format!(
        "the radial mesh of the atom with Z = {z} ends inside the Thomson radius of its nucleus"
    )))
}

/// Number of electrons the nuclei ask for (with the background charge) and number found.
/// `|Z - Q|` for a density: how far its charge is from that of the nuclei (with the background charge).
#[must_use]
pub fn charge_error(structure: &Structure, charges: &Charges, background: f64) -> f64 {
    let (z, q, ..) = balance(structure, charges, background);
    (z - q).abs()
}

fn balance(structure: &Structure, charges: &Charges, background: f64) -> (f64, f64, f64, usize) {
    let (mut z, mut q, mut waves, mut atoms) = (0.0, 0.0, 0.0, 0);
    for (between, spheres) in &charges.spins {
        q += between;
        waves += between;
        (z, atoms) = (0.0, 0);
        for (site, sphere) in structure.sites.iter().zip(spheres) {
            let mult = site.positions.len();
            atoms += mult;
            z += site.z * mult as f64;
            q += sphere * mult as f64;
        }
    }
    (z + background, q, waves, atoms)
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
    let (z, q, waves, atoms) = balance(structure, charges, background);
    let factor = (waves + z - q) / waves;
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
    let (z, q, ..) = balance(structure, charges, background);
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

/// `DISTAN`: the charge distance between two densities (one entry per spin), from their spherical parts; writes
/// `:DTO` and `:DIS`. Returns the distance and that of every atom and spin (atom by atom), which the
/// multisecant schemes use as well. For `same` see [`charges`].
pub fn distance_parts(
    structure: &Structure,
    new: &[Vec<Vec<Vec<f64>>>],
    old: &[Vec<Vec<Vec<f64>>>],
    same: bool,
    w: &mut String,
) -> (f64, Vec<f64>) {
    let spins = new.len();
    let mut each = Vec::new();
    let (mut total, mut atoms, mut largest, mut where_, mut which) = (0.0, 0.0, 0.0, 0, 0);
    for (jatom, site) in structure.sites.iter().enumerate() {
        let (r, dx) = mesh(site.r0, site.rmt, site.mesh_points);
        let mult = site.positions.len() as f64;
        let mut found = Vec::new();
        for spin in 0..spins {
            let rho: Vec<f64> = (0..site.mesh_points)
                .map(|j| ((new[spin][jatom][0][j] - old[spin][jatom][0][j]) / r[j]).powi(2))
                .collect();
            let q = integrate(&r, dx, &rho).sqrt();
            total += q * mult;
            if largest < q {
                largest = q;
                where_ = jatom + 1;
                which = spin + 1;
            }
            found.push(q);
        }
        atoms += mult;
        let f = |v: f64| fixed_or_stars(v, 10, 7);
        if spins == 2 && !same {
            let _ = writeln!(
                w,
                ":DTO{:03}: DIFFERENCE SPHERE{:3} UP = {} DN = {} TOT = {}",
                jatom + 1,
                jatom + 1,
                f(found[0]),
                f(found[1]),
                f(found[0] + found[1])
            );
        } else {
            let _ = writeln!(
                w,
                ":DTO{:03}: DIFFERENCE IN SPHERE{:3} = {}",
                jatom + 1,
                jatom + 1,
                f(if spins == 2 { found[0] * 2.0 } else { found[0] })
            );
        }
        each.extend(found);
    }
    let total = total / atoms * spins as f64;
    let (width, decimals) = if total < 100.0 { (7, 7) } else { (3, 3) };
    let _ = writeln!(
        w,
        "\n:DIS  :  CHARGE DISTANCE      ({} for atom{:5} spin{:2}){}",
        fixed_or_stars(largest, 11, width),
        where_,
        which,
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
