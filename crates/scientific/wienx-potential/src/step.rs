//! The step function of the interstitial region and the potential multiplied by it (`rean0.F`,
//! `rean4.F`, `setfft.f`, `getfft.F` of `lapw0`).
//!
//! `lapw1` needs the plane-wave coefficients of `V(r) Θ(r)`, where `Θ` is one between the spheres
//! and zero inside them. The Fourier coefficients of `Θ` are known in closed form; they are put on
//! the FFT mesh, transformed to real space, multiplied there with the potential, and the product
//! is transformed back and averaged over each star.

use crate::coulomb::stern;
use crate::system::System;
use std::f64::consts::PI;
use wienx_core::{Error, Result};
use wienx_density::superposition::in_parallel;
use wienx_fft::{Direction, Fast, Grid, Transform};
use wienx_math::Complex64;

/// Below this length a mesh vector counts as zero (`ZILCH`).
const ZILCH: f64 = 1e-10;

/// Volume of the sphere of an atom as the main program computes it.
fn sphere_volume(rmt: f64) -> f64 {
    4.0 * PI / 3.0 * (rmt * rmt * rmt)
}

/// Volume of the cell outside all spheres: the coefficient of the step function at `K = 0`.
pub fn interstitial_volume(system: &System) -> f64 {
    let mut u0 = system.lattice.volume;
    for atom in &system.atoms {
        u0 -= sphere_volume(atom.rmt) * atom.multiplicity as f64;
    }
    u0
}

/// `REAN0`: the Fourier coefficients of the step function, times the cell volume, for every
/// vector of the mesh,
/// `U(K) = -Σ_atoms 3 V_sphere (sin q - q cos q)/q³ e^{iK·r}` with `q = |K| R`, and the
/// interstitial volume at `K = 0`.
///
/// # Errors
/// If the mesh has no points.
pub fn step_function(system: &System, size: [usize; 3]) -> Result<Grid> {
    let [n1, n2, n3] = size;
    let pi2 = 2.0 * PI;
    let b = &system.lattice.br1;
    let index = |i: usize, n: usize| if i + 1 > n / 2 { i as f64 - n as f64 } else { i as f64 };
    let planes: Vec<Vec<Complex64>> = in_parallel(n3, |i3| {
        let mut plane = Vec::with_capacity(n1 * n2);
        let sk3 = index(i3, n3);
        for i2 in 0..n2 {
            let sk2 = index(i2, n2);
            for i1 in 0..n1 {
                let sk1 = index(i1, n1);
                let ssk1 = sk1 * b[0][0] + sk2 * b[0][1] + sk3 * b[0][2];
                let ssk2 = sk1 * b[1][0] + sk2 * b[1][1] + sk3 * b[1][2];
                let ssk3 = sk1 * b[2][0] + sk2 * b[2][1] + sk3 * b[2][2];
                let s = (ssk1 * ssk1 + ssk2 * ssk2 + ssk3 * ssk3).sqrt();
                if s < ZILCH {
                    plane.push(Complex64::new(0.0, 0.0));
                    continue;
                }
                let mut u = Complex64::new(0.0, 0.0);
                for atom in &system.atoms {
                    let mut phs = Complex64::new(0.0, 0.0);
                    for p in &system.positions[atom.first..atom.first + atom.multiplicity] {
                        let arg = (p[0] * sk1 + p[1] * sk2 + p[2] * sk3) * pi2;
                        phs.re += arg.cos();
                        if !system.inversion {
                            phs.im += arg.sin();
                        }
                    }
                    let q = s * atom.rmt;
                    let besr = (q * q.cos() - q.sin()) / (q * q * q);
                    let factor = sphere_volume(atom.rmt) * besr;
                    u.re += factor * phs.re;
                    u.im += factor * phs.im;
                }
                plane.push(Complex64::new(3.0 * u.re, 3.0 * u.im));
            }
        }
        plane
    });
    // plane by plane into a vector that has its room already: each plane is freed when it is copied, and
    // nothing grows (a vector that grows exists twice while it is copied)
    let mut data: Vec<Complex64> = Vec::with_capacity(n1 * n2 * n3);
    for plane in planes {
        data.extend(plane);
    }
    if let Some(first) = data.first_mut() {
        *first = Complex64::new(interstitial_volume(system), 0.0);
    }
    Grid::from_values(size, data).map_err(|e| Error::Invalid(e.to_string()))
}

/// `SETFFT`: the coefficients of the stars at their places on the mesh.
fn place(stars: &[Vec<([i32; 3], Complex64)>], coefficients: &[Complex64], size: [usize; 3]) -> Result<Grid> {
    let mut grid = Grid::zeros(size).map_err(|e| Error::Invalid(e.to_string()))?;
    for (star, c) in stars.iter().zip(coefficients) {
        let nst = star.len() as f64;
        for (k, taup) in star {
            for d in 0..3 {
                if ((k[d] + 1).unsigned_abs() as usize) * 2 > size[d] {
                    return Err(Error::Invalid(format!(
                        "the FFT mesh {size:?} is too small for the plane wave {k:?}"
                    )));
                }
            }
            let at = grid.index_of(k.map(i64::from));
            grid.values_mut()[at] = c * taup / nst;
        }
    }
    Ok(grid)
}

/// `GETFFT`: the average of the mesh values over each star, with the conjugate phases. As in the
/// original, a star with a member outside the half of the mesh keeps the sum collected up to that
/// member.
fn collect(system: &System, stars: &[Vec<([i32; 3], Complex64)>], grid: &Grid) -> Vec<Complex64> {
    let size = grid.size();
    stars
        .iter()
        .map(|star| {
            let nst = star.len() as f64;
            let mut sum = Complex64::new(0.0, 0.0);
            for (k, taup) in star {
                if (0..3).any(|d| k[d].unsigned_abs() as usize >= size[d] / 2) {
                    break;
                }
                let value = grid.values()[grid.index_of(k.map(i64::from))];
                let t = Complex64::new(taup.re / nst, taup.im / nst);
                if system.inversion {
                    sum += Complex64::new(value.re * t.re, value.im * t.re);
                } else {
                    sum += value * t.conj();
                }
            }
            sum
        })
        .collect()
}

/// `REAN4`: star coefficients, times the cell volume (`VKEXC` after the call), of the product of the step function with
/// the function whose star coefficients are `coefficients`. `step` is the result of
/// [`step_function`] for the same mesh.
///
/// # Errors
/// If the mesh is too small for a plane wave.
pub fn times_step(
    system: &System,
    vectors: &[[i32; 3]],
    coefficients: &[Complex64],
    step: Grid,
) -> Result<Vec<Complex64>> {
    let size = step.size();
    let stars: Vec<Vec<([i32; 3], Complex64)>> = vectors.iter().map(|g| stern(*g, system)).collect();
    // The step function in real space, in the place of the one that was given, and of it the real parts,
    // which are all that is used: so two meshes are held and not three.
    let mut theta = step;
    for t in theta.values_mut() {
        *t = t.conj();
    }
    Fast.transform(&mut theta, Direction::Forward);
    let theta: Vec<f64> = theta.values().iter().map(|t| t.re).collect();
    let mut function = place(&stars, coefficients, size)?;
    Fast.transform(&mut function, Direction::Forward);
    for (f, t) in function.values_mut().iter_mut().zip(&theta) {
        *f = Complex64::new(f.re * t, 0.0);
    }
    drop(theta);
    Fast.transform(&mut function, Direction::Backward);
    function.scale(1.0 / (size[0] * size[1] * size[2]) as f64);
    Ok(collect(system, &stars, &function))
}

/// Integrals over the interstitial region that the total energy needs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Integrals {
    /// `∫ ρ (V_xc - ε_xc + V_C/2)` (`EKVOL1`), Ry.
    pub density_potential: f64,
    /// `∫ ρ (V_xc + V_C)` (`EKININT`), only with `components`; for a charged cell instead the
    /// integral of the Coulomb potential.
    pub effective: f64,
    /// `-∫ ρ ε_xc` (`EXCINT`), only with `components`.
    pub exchange_correlation: f64,
}

/// `REAN3`: integral over the interstitial of the function with the mesh coefficients `function`,
/// which is the sum over the mesh of coefficient times step function.
fn interstitial_integral(function: &mut Grid, step: &Grid) -> f64 {
    let vmean = function.values()[0];
    function.values_mut()[0] = Complex64::new(0.0, 0.0);
    let mut sum = Complex64::new(0.0, 0.0);
    for (f, u) in function.values().iter().zip(step.values()) {
        sum += f * u;
    }
    let u0 = step.values()[0];
    let value = vmean + crate::special::cdiv(sum, u0);
    value.re * u0.re
}

/// Star coefficients of the potentials between the spheres.
#[derive(Debug, Clone, Copy)]
pub struct Potentials<'a> {
    /// Coulomb potential (`POTK`).
    pub coulomb: &'a [Complex64],
    /// Exchange-correlation potential (`VKVXC`).
    pub xc: &'a [Complex64],
    /// Exchange-correlation energy density (`VKEXC`).
    pub exc: &'a [Complex64],
}

/// The integrals of density times potential between the spheres (the end of `xcpot3.F` and the
/// calls of `REAN3` in the main program).
///
/// `spins` holds the star coefficients of the spin densities and `potentials` their potentials: one
/// entry each (half of the total density, which stands for both spins) or two.
/// With `components` also the two integrals of the option `KXC`; with `charged` the integral of
/// the Coulomb potential, for the energy of the compensating background.
///
/// # Errors
/// If the mesh is too small for a plane wave, or both options are asked for.
pub fn integrals(
    system: &System,
    vectors: &[[i32; 3]],
    spins: &[&[Complex64]],
    potentials: &[Potentials],
    step: &Grid,
    components: bool,
    charged: bool,
) -> Result<Integrals> {
    if components && charged {
        return Err(Error::Invalid(
            "the energy components (KXC) are not available for a charged cell".into(),
        ));
    }
    let size = step.size();
    let scale = 1.0 / (size[0] * size[1] * size[2]) as f64;
    let stars: Vec<Vec<([i32; 3], Complex64)>> = vectors.iter().map(|g| stern(*g, system)).collect();
    // of a density on the mesh only the real parts are used
    let on_mesh = |c: &[Complex64]| -> Result<Vec<f64>> {
        let mut grid = place(&stars, c, size)?;
        Fast.transform(&mut grid, Direction::Forward);
        Ok(grid.values().iter().map(|r| r.re).collect())
    };
    // Without spin polarization the one density is kept for all products. With it the density of a spin is
    // made when its product is: the mesh then holds the step function, the sum, one density and one product
    // (56 bytes a point) and not both densities (64); the numbers are the same, and for the one product of a
    // usual run so is the count of transforms.
    let kept = if spins.len() == 1 {
        Some(on_mesh(spins[0])?)
    } else {
        None
    };
    // density of one spin times its potential, summed over both spins, as mesh coefficients
    let product = |coefficients: &dyn Fn(&Potentials) -> Vec<Complex64>| -> Result<Grid> {
        let mut sum: Option<Grid> = None;
        for (c, p) in spins.iter().zip(potentials) {
            let made;
            let rho: &[f64] = match &kept {
                Some(rho) => rho,
                None => {
                    made = on_mesh(c)?;
                    &made
                }
            };
            let mut u = place(&stars, &coefficients(p), size)?;
            Fast.transform(&mut u, Direction::Forward);
            for (u, r) in u.values_mut().iter_mut().zip(rho) {
                *u = Complex64::new(r * u.re, 0.0);
            }
            Fast.transform(&mut u, Direction::Backward);
            u.scale(scale);
            match &mut sum {
                None => sum = Some(u),
                Some(total) => {
                    for (t, u) in total.values_mut().iter_mut().zip(u.values()) {
                        *t += *u;
                    }
                }
            }
        }
        let mut u = sum.ok_or_else(|| Error::Invalid("no spin density was given".into()))?;
        if spins.len() == 1 {
            for u in u.values_mut() {
                *u = *u + *u;
            }
        }
        Ok(u)
    };
    let first = |p: &Potentials| -> Vec<Complex64> {
        (0..p.xc.len())
            .map(|j| p.xc[j] - p.exc[j] + p.coulomb[j] * 0.5)
            .collect()
    };
    let density_potential = interstitial_integral(&mut product(&first)?, step);
    let (mut effective, mut exchange_correlation) = (0.0, 0.0);
    if components {
        let second = |p: &Potentials| -> Vec<Complex64> { (0..p.xc.len()).map(|j| p.xc[j] + p.coulomb[j]).collect() };
        effective = interstitial_integral(&mut product(&second)?, step);
        let third = |p: &Potentials| -> Vec<Complex64> { p.exc.iter().map(|e| -e).collect() };
        exchange_correlation = interstitial_integral(&mut product(&third)?, step);
    }
    if charged {
        let coulomb = potentials.first().map_or(&[][..], |p| p.coulomb);
        effective = interstitial_integral(&mut place(&stars, coulomb, size)?, step);
    }
    Ok(Integrals {
        density_potential,
        effective,
        exchange_correlation,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::lattice::Lattice;
    use crate::system::Atom;
    use wienx_density::stars::Operation;

    fn one_sphere(rmt: f64, position: [f64; 3], inversion: bool) -> System {
        System {
            lattice: Lattice::new("P", [6.0, 7.0, 8.0], [90.0; 3]).unwrap(),
            atoms: vec![Atom {
                name: "X".into(),
                cubic: false,
                first: 0,
                multiplicity: 1,
                points: 11,
                r0: 1e-4,
                dx: 0.1,
                rmt,
                z: 1.0,
                rotation: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            }],
            positions: vec![position],
            operations: vec![Operation {
                rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
                translation: [0.0; 3],
            }],
            inversion,
        }
    }

    #[test]
    fn step_function_is_zero_in_the_sphere_and_one_outside() {
        // in real space the truncated series oscillates around the step; its mean over the cell
        // is exact and points far from the surface are close to 0 and 1
        let system = one_sphere(2.0, [0.25, 0.5, 0.5], false);
        let size = [48, 54, 60];
        let mut u = step_function(&system, size).unwrap();
        assert!((u.values()[0].re - (336.0 - 4.0 * PI / 3.0 * 8.0)).abs() < 1e-12);
        // U(K) carries exp(+iK·r_atom): summed with exp(+iK·r) it is the step function at -r
        Fast.transform(&mut u, Direction::Backward);
        let at = |f: [f64; 3]| {
            let k = [0, 1, 2].map(|d| (f[d] * size[d] as f64).round() as i64);
            u.values()[u.index_of(k)] / 336.0
        };
        let inside = at([-0.25, -0.5, -0.5]);
        let outside = at([0.25, 0.0, 0.0]);
        assert!(inside.re.abs() < 0.02 && inside.im.abs() < 1e-12, "{inside}");
        assert!((outside.re - 1.0).abs() < 0.02 && outside.im.abs() < 1e-12, "{outside}");
    }

    #[test]
    fn product_with_a_constant_is_the_step_function_itself() {
        // the coefficient of the product with 1 at K is U(K)
        let system = one_sphere(2.2, [0.0; 3], true);
        let size = [24, 28, 32];
        let step = step_function(&system, size).unwrap();
        let vectors = [[0, 0, 0], [1, 0, 0], [0, 2, 1], [3, -2, 5]];
        let one = [
            Complex64::new(1.0, 0.0),
            Complex64::new(0.0, 0.0),
            Complex64::new(0.0, 0.0),
            Complex64::new(0.0, 0.0),
        ];
        let product = times_step(&system, &vectors, &one, step.clone()).unwrap();
        for (k, c) in vectors.iter().zip(&product) {
            let expected = step.values()[step.index_of(k.map(i64::from))];
            assert!((c - expected).norm() < 1e-12 * 336.0, "{k:?}: {c} and {expected}");
        }
    }

    #[test]
    fn product_with_one_plane_wave_shifts_the_step_function() {
        // V = exp(iG·r): the coefficient of V·Θ at K is U(K - G)
        let system = one_sphere(1.9, [0.1, 0.2, 0.3], false);
        let size = [24, 28, 32];
        let step = step_function(&system, size).unwrap();
        let vectors = [[0, 0, 0], [1, 0, 0], [2, 1, -1], [-1, 3, 2]];
        let zero = Complex64::new(0.0, 0.0);
        let wave = [zero, zero, Complex64::new(1.0, 0.0), zero];
        let product = times_step(&system, &vectors, &wave, step.clone()).unwrap();
        // taking the real part of both factors on the mesh adds the wave with -G
        for (k, c) in vectors.iter().zip(&product) {
            let plus = step.values()[step.index_of([0, 1, 2].map(|d| i64::from(k[d] - vectors[2][d])))];
            let minus = step.values()[step.index_of([0, 1, 2].map(|d| i64::from(k[d] + vectors[2][d])))];
            let expected = (plus + minus) * 0.5;
            // the step function on the mesh is not band limited: compare loosely
            assert!((c - expected).norm() < 0.05 * 336.0, "{k:?}: {c} and {expected}");
        }
    }
}
