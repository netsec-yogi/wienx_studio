//! Self-consistent free atoms with spin-polarized density functionals: the task of `lstart`.
//!
//! Starting from the Thomas-Fermi potential, the Dirac equation is solved for every shell, the density
//! gives a new potential, and both potentials are mixed point by point until nothing changes.
//! Several constants of the original have only single precision; they are kept.

use crate::configuration::Configuration;
use crate::dirac::{power, Normalization, Shell, Solver, NONRELATIVISTIC, SPEED_OF_LIGHT};
use std::f64::consts::PI;
use wien2k_core::{Error, Result};
use wien2k_density_functional::gga::{self, Gradients};
use wien2k_density_functional::{lda, Functional, Xc};
use wien2k_math::spline::Spline;

/// Accuracy of the energies when solving the Dirac equation.
pub const EIGENVALUE_TOLERANCE: f64 = 1e-8f32 as f64;
/// Self-consistency: largest relative change of an energy.
pub const ENERGY_TOLERANCE: f64 = 5e-7f32 as f64;
/// Self-consistency: largest change of a wave function.
pub const FUNCTION_TOLERANCE: f64 = 1e-6f32 as f64;
/// Limit on SCF steps.
pub const MAX_STEPS: usize = 350;
/// Limit on corrections of one energy.
pub const MAX_CORRECTIONS: usize = 150;
/// The mesh ends at the first point beyond this radius.
const MAX_RADIUS: f64 = 16.0;
/// Densities (times 4 pi) without exchange and correlation.
const NEGLIGIBLE: f64 = 1e-18f32 as f64;
/// Points added to those in the sphere.
const EXTRA_POINTS: usize = 190;

/// One function for each spin.
pub type Spins = [Vec<f64>; 2];

/// Atom to calculate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Nucleus {
    /// Charge.
    pub z: f64,
    /// First mesh point.
    pub r0: f64,
    /// Radius of the atomic sphere in the crystal.
    pub rmt: f64,
    /// Mesh points up to there.
    pub points: usize,
}

/// Record of one SCF step.
#[derive(Debug, Clone, PartialEq)]
pub struct Step {
    /// Largest change of the potential: relative where it is Coulomb-like, else absolute.
    pub potential_change: f64,
    /// Radius of this change, and potential before and after it.
    pub at: [f64; 3],
    /// Largest relative change of an energy.
    pub energy_change: f64,
    /// Largest change of a wave function, with sign: old minus new.
    pub function_change: f64,
    /// Old and new value of this function.
    pub function: [f64; 2],
    /// Energies in Hartree.
    pub energies: Vec<[f64; 2]>,
}

/// Parts of the total energy, in Hartree.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Energies {
    /// Total energy.
    pub total: f64,
    /// Sum of the orbital energies.
    pub orbitals: f64,
    /// Attraction by the nucleus.
    pub nucleus: f64,
    /// Integral of density times total electrostatic potential.
    pub coulomb: f64,
    /// Integral of density times exchange-correlation potential, per spin.
    pub xc_potential: [f64; 2],
    /// Exchange-correlation energy, per spin.
    pub xc: [f64; 2],
}

/// A shell of the self-consistent atom.
#[derive(Debug, Clone, PartialEq)]
pub struct AtomicShell {
    /// Quantum numbers.
    pub shell: Shell,
    /// Electrons with spin up and down.
    pub electrons: [f64; 2],
    /// Energies in Hartree.
    pub energy: [f64; 2],
    /// Large and small component times `r`.
    pub functions: [[Vec<f64>; 2]; 2],
    /// Exponent of `r` at the nucleus.
    pub exponent: f64,
    /// Points where the spin-down function is not zero.
    pub extent: usize,
    /// Electrons in the atomic sphere.
    pub charge_in_sphere: f64,
}

/// Self-consistent atom.
#[derive(Debug, Clone, PartialEq)]
pub struct FreeAtom {
    /// Mesh.
    pub r: Vec<f64>,
    /// Logarithmic step.
    pub dx: f64,
    /// Points the mesh would have without the limit on the radius.
    pub planned_points: usize,
    /// Whether the mesh extends to the radius considered large enough, 16 bohr.
    pub reaches_limit: bool,
    /// Points in the atomic sphere.
    pub sphere_points: usize,
    /// Potential in Hartree.
    pub potential: Spins,
    /// `4 pi r^2` times the density.
    pub density: Spins,
    /// `4 pi r^2` times the density of the shells marked for plotting.
    pub plot_density: Spins,
    /// `4 pi r^2` times the kinetic energy density in Hartree.
    pub kinetic: Spins,
    /// Shells in input order.
    pub shells: Vec<AtomicShell>,
    /// SCF history.
    pub steps: Vec<Step>,
    /// Whether self-consistency was reached.
    pub converged: bool,
    /// Energies.
    pub energies: Energies,
}

/// Thomas-Fermi potential of a neutral atom (`fpot.f`).
fn thomas_fermi(r: f64, z: f64) -> f64 {
    let s = |x: f32| f64::from(x);
    let ion = -1.0;
    let w = ((r * (z + ion).powf(s(1.0 / 3.0))) / s(0.8853)).sqrt();
    let d = w * (s(0.60112) * w + s(1.81061)) + 1.0;
    let e = w * (w * (w * (w * (s(0.04793) * w + s(0.21465)) + s(0.77112)) + s(1.39515)) + s(1.81061)) + 1.0;
    let q = d / e;
    let w = (z + ion) * (q * q) - ion;
    -w / r
}

/// Integral of `f(r) r^m`, where `f` behaves as `r^a` at the nucleus (`somm.f`): Simpson's rule plus the
/// part below the first mesh point.
///
/// Positive and negative terms of `f = f1 + f2` are summed separately, as in the original.
fn integrate(r: &[f64], dx: f64, f1: &[f64], f2: Option<&[f64]>, a: f64, m: i32) -> f64 {
    let n = f1.len();
    let mm = m + 1;
    let d1 = a + f64::from(mm);
    let (mut positive, mut negative) = (0.0, 0.0);
    for i in 0..n {
        let mut w = power(r[i], mm);
        if i > 0 && i < n - 1 {
            w += w;
            if i % 2 == 1 {
                w += w;
            }
        }
        for f in std::iter::once(f1).chain(f2) {
            let t = f[i] * w;
            if t < 0.0 {
                negative += t;
            } else if t > 0.0 {
                positive += t;
            }
        }
    }
    let f = |i: usize| f1[i] + f2.map_or(0.0, |f| f[i]);
    let sum = dx * (positive + negative) / 3.0;
    let e = dx.exp() - 1.0;
    let b = d1 * (d1 + 1.0) * e * ((d1 - 1.0) * dx).exp();
    let b = r[0] * power(r[1], m) / b;
    let c = power(r[0], mm) * (1.0 + 1.0 / (e * (d1 + 1.0))) / d1;
    sum + c * f(0) - b * f(1)
}

/// Electrostatic potential of the electrons times `r`, from `4 pi r^2` times their density (`potsl.f`).
fn hartree(r: &[f64], dx: f64, d: &[f64]) -> Vec<f64> {
    let n = r.len();
    let das = dx / 24.0;
    let mut v: Vec<f64> = d.iter().zip(r).map(|(d, r)| d * r).collect();
    let dlo = dx.exp();
    let dlo2 = dlo * dlo;
    // Charge inside r.
    let mut q = vec![0.0; n];
    q[1] = r[0] * (d[1] - d[0] * dlo2) / (12.0 * (dlo - 1.0));
    q[0] = v[0] / 3.0 - q[1] / dlo2;
    q[1] = v[1] / 3.0 - q[1] * dlo2;
    for i in 2..n - 1 {
        q[i] = q[i - 1] + das * (13.0 * (v[i] + v[i - 1]) - (v[i - 2] + v[i + 1]));
    }
    q[n - 1] = q[n - 2];
    // Inward integration of dV/dr = V/r - Q/r.
    v[n - 2] = q[n - 2];
    v[n - 1] = q[n - 2];
    for k in (1..n - 2).rev() {
        v[k] = v[k + 1] / dlo + das * (13.0 * (q[k + 1] / dlo + q[k]) - (q[k + 2] / dlo2 + q[k - 1] * dlo));
    }
    v[0] = v[2] / dlo2 + dx * (q[0] + 4.0 * q[1] / dlo + q[2] / dlo2) / 3.0;
    v
}

/// First and second derivative of the density `d / r^2` (`drho.f`).
fn derivatives(r: &[f64], d: &[f64]) -> [Vec<f64>; 2] {
    let x: Vec<f64> = r.iter().map(|r| r.ln()).collect();
    let fx = Spline::new(&x, d).slopes_by_sweep(&x);
    let first: Vec<f64> = (0..r.len())
        .map(|j| (fx[j] - 2.0 * d[j]) / r[j] / r[j] / r[j])
        .collect();
    let fxx = Spline::new(&x, &fx).slopes_by_sweep(&x);
    let second = (0..r.len())
        .map(|j| ((fxx[j] - 4.0 * d[j]) / r[j] / r[j] / r[j] - 5.0 * first[j]) / r[j])
        .collect();
    [first, second]
}

/// Exchange-correlation at all mesh points of a gradient functional.
fn gradient_xc(functional: Functional, r: &[f64], d: &Spins) -> Vec<Xc> {
    let slopes = [derivatives(r, &d[0]), derivatives(r, &d[1])];
    let over = |x: f64| x / 4.0 / PI;
    (0..r.len())
        .map(|i| {
            let at = |s: usize| {
                (
                    over(d[s][i]) / r[i] / r[i],
                    over(slopes[s][0][i]),
                    over(slopes[s][1][i]),
                )
            };
            let (up, dn) = (at(0), at(1));
            let radial = |(n, d1, d2): (f64, f64, f64)| Gradients::radial(r[i], n, d1, d2);
            let total = radial((up.0 + dn.0, up.1 + dn.1, up.2 + dn.2));
            gga::evaluate(functional, [&radial(up), &radial(dn)], &total)
        })
        .collect()
}

/// Potential of the electrons and the nucleus.
fn potential(functional: Functional, z: f64, r: &[f64], dx: f64, d: &Spins) -> Spins {
    let both: Vec<f64> = d[0].iter().zip(&d[1]).map(|(a, b)| a + b).collect();
    let coulomb = hartree(r, dx, &both);
    if functional.uses_gradient() {
        let xc = gradient_xc(functional, r, d);
        return [0, 1].map(|s| {
            (0..r.len())
                .map(|i| (coulomb[i] - z + r[i] * xc[i].potential[s]) / r[i])
                .collect()
        });
    }
    let mut v = [vec![0.0; r.len()], vec![0.0; r.len()]];
    for i in 0..r.len() {
        for s in 0..2 {
            let xc = if 2.0 * d[s][i] > 1e-18 {
                let rho = both[i] / r[i] / r[i];
                let rs = (3.0 / rho).powf(1.0 / 3.0);
                let (_, vc) = lda::correlation(rs, (d[0][i] - d[1][i]) / both[i]);
                let vx = if rho > NEGLIGIBLE {
                    lda::exchange_potential(d[s][i] / r[i] / r[i])
                } else {
                    0.0
                };
                r[i] * (vx + vc[s])
            } else {
                0.0
            };
            v[s][i] = (coulomb[i] - z + xc) / r[i];
        }
    }
    v
}

/// Fraction of the old potential to keep at a point, from the last two steps (`dalp.f`).
fn old_fraction(old_in: f64, old_out: f64, new_in: f64, new_out: f64) -> f64 {
    let f = if old_in + new_out == old_out + new_in {
        0.5
    } else {
        let f = (new_out - old_out) / ((old_in + new_out) - (old_out + new_in));
        if f < 0.0 {
            0.0
        } else if f < 0.5 {
            f
        } else {
            0.5
        }
    };
    f / f64::from(0.8f32)
}

/// Mesh of the atom: that of the sphere, continued to large radii.
fn mesh(nucleus: &Nucleus) -> Result<(Vec<f64>, f64, usize, bool)> {
    let Nucleus { z, r0, rmt, points } = *nucleus;
    if !(r0 > 0.0 && rmt > r0 && z >= 1.0) || points < 10 {
        return Err(Error::Invalid(format!(
            "unusable radial mesh or nuclear charge: {nucleus:?}"
        )));
    }
    let dx = (rmt / r0).ln() / (points - 1) as f64;
    let planned = 2 * ((points + EXTRA_POINTS) / 2) + 1;
    let first = r0 * z / z;
    let mut r = vec![first];
    for i in 1..planned {
        r.push(first * (i as f64 * dx).exp());
        if r[i] > MAX_RADIUS {
            break;
        }
    }
    // An odd number of points, for Simpson's rule.
    let beyond = r[r.len() - 1] > MAX_RADIUS;
    if beyond && r.len() % 2 == 0 {
        r.pop();
    }
    Ok((r, dx, planned, beyond))
}

/// Solve for the atom.
///
/// # Errors
/// If a shell is not bound or the input is not usable.
pub fn solve(
    nucleus: &Nucleus,
    configuration: &Configuration,
    functional: Functional,
    nonrelativistic: bool,
) -> Result<FreeAtom> {
    let z = nucleus.z;
    let (r, dx, planned_points, reaches_limit) = mesh(nucleus)?;
    let n = r.len();
    if n < nucleus.points {
        return Err(Error::Invalid(format!(
            "the sphere radius must be below {MAX_RADIUS} bohr"
        )));
    }
    let shells = &configuration.shells;
    if shells.is_empty() {
        return Err(Error::Invalid(format!(
            "no electrons in '{}'",
            configuration.title.trim()
        )));
    }
    // The exponent at the nucleus is calculated with a single-precision speed of light.
    let (c, rough_c) = if nonrelativistic {
        (NONRELATIVISTIC, f64::from(1e30f32))
    } else {
        (SPEED_OF_LIGHT, f64::from(SPEED_OF_LIGHT as f32))
    };
    let exponents = shells
        .iter()
        .map(|s| s.shell.origin_exponent(z, rough_c))
        .collect::<Result<Vec<f64>>>()?;

    let start: Vec<f64> = r.iter().map(|&r| thomas_fermi(r, z)).collect();
    let mut v = [start.clone(), start];
    let mut previous: Option<(Spins, Spins)> = None;
    let mut energies: Vec<[f64; 2]> = shells.iter().map(|s| [s.shell.start_energy(z); 2]).collect();
    let mut slopes: Vec<f64> = shells.iter().map(|s| s.shell.start_slope()).collect();
    let mut extents = vec![0; shells.len()];
    let zero = || [vec![0.0; n], vec![0.0; n]];
    let mut functions: Vec<[[Vec<f64>; 2]; 2]> = shells.iter().map(|_| [zero(), zero()]).collect();
    let mut steps: Vec<Step> = Vec::new();

    let (converged, density, plot_density, kinetic, output) = loop {
        let (mut density, mut plot_density, mut kinetic) = (zero(), zero(), zero());
        let mut step = Step {
            potential_change: 0.0,
            at: [0.0; 3],
            energy_change: 0.0,
            function_change: 0.0,
            function: [0.0; 2],
            energies: Vec::new(),
        };
        for (j, occupied) in shells.iter().enumerate() {
            for s in 0..2 {
                let solver = Solver {
                    r: &r,
                    dx,
                    v: &v[s],
                    z,
                    c,
                    tolerance: EIGENVALUE_TOLERANCE,
                    max_corrections: MAX_CORRECTIONS,
                    normalization: Normalization::WithOrigin,
                };
                let old = energies[j][s];
                let state = solver
                    .bound_state_with(occupied.shell, exponents[j], old, slopes[j])
                    .map_err(|e| {
                        let atom = configuration.title.trim();
                        Error::Invalid(format!(
                            "{atom}, step {}: shell {}: {e}",
                            steps.len() + 1,
                            occupied.shell
                        ))
                    })?;
                energies[j][s] = state.energy;
                slopes[j] = state.slope;
                extents[j] = state.extent;
                step.energy_change = step.energy_change.max(((state.energy - old) / old).abs());
                let electrons = occupied.electrons[s];
                let k = f64::from(occupied.shell.kappa);
                let old = &functions[j][s];
                for i in 0..n {
                    let (p, q, r2) = (state.p[i], state.q[i], r[i] * r[i]);
                    for (new, old) in [(p, old[0][i]), (q, old[1][i])] {
                        let mut change = old - new;
                        if new.abs() > 1.0 {
                            change /= new;
                        }
                        if change.abs() >= step.function_change.abs() {
                            step.function_change = change;
                            step.function = [old, new];
                        }
                    }
                    let charge = electrons * (p * p + q * q);
                    density[s][i] += charge;
                    if occupied.plotted(s) {
                        plot_density[s][i] += charge;
                    }
                    kinetic[s][i] += (electrons / 2.0)
                        * (state.dp[i] * state.dp[i]
                            + k * (k + 1.0) * p * p / r2
                            + state.dq[i] * state.dq[i]
                            + k * (k - 1.0) * q * q / r2);
                }
                functions[j][s] = [state.p, state.q];
            }
        }

        let mut output = potential(functional, z, &r, dx, &density);
        if let Some((radius, charge)) = configuration.watson {
            for s in &mut output {
                for (v, &r) in s.iter_mut().zip(&r) {
                    *v += if r < radius { -charge / radius } else { -charge / r };
                }
            }
        }
        for i in 0..n {
            for s in 0..2 {
                let mut change = (output[s][i] - v[s][i]).abs();
                if r[i] * output[s][i] <= -1.0 {
                    change = -change / output[s][i];
                }
                if change > step.potential_change {
                    step.potential_change = change;
                    step.at = [r[i], v[s][i], output[s][i]];
                }
            }
        }
        step.energies.clone_from(&energies);
        // The change of the wave functions is compared with its sign, as in the original.
        let done = step.energy_change <= ENERGY_TOLERANCE && step.function_change <= FUNCTION_TOLERANCE;
        steps.push(step);
        if done || steps.len() >= MAX_STEPS {
            break (done, density, plot_density, kinetic, output);
        }

        let mixed = [0, 1].map(|s| -> Vec<f64> {
            (0..n)
                .map(|i| {
                    let keep = match (&previous, configuration.mixing) {
                        (Some((old_in, old_out)), None) => {
                            old_fraction(old_in[s][i], old_out[s][i], v[s][i], output[s][i])
                        }
                        (_, mixing) => {
                            let new = mixing.unwrap_or(f64::from(0.3f32));
                            return (1.0 - new) * v[s][i] + new * output[s][i];
                        }
                    };
                    keep * v[s][i] + (1.0 - keep) * output[s][i]
                })
                .collect()
        });
        previous = Some((std::mem::replace(&mut v, mixed), output));
    };

    let sphere = nucleus.points;
    let shells: Vec<AtomicShell> = shells
        .iter()
        .zip(functions)
        .enumerate()
        .map(|(j, (occupied, functions))| {
            let mut charge = shell_density(occupied.electrons, &functions);
            charge.truncate(sphere);
            AtomicShell {
                shell: occupied.shell,
                electrons: occupied.electrons,
                energy: energies[j],
                functions,
                exponent: exponents[j],
                extent: extents[j],
                charge_in_sphere: integrate(&r, dx, &charge, None, 1.0, 0),
            }
        })
        .collect();
    let energies = total_energy(functional, z, &r, dx, &density, &output, &shells);
    Ok(FreeAtom {
        r,
        dx,
        planned_points,
        reaches_limit,
        sphere_points: sphere,
        potential: v,
        density,
        plot_density,
        kinetic,
        shells,
        steps,
        converged,
        energies,
    })
}

fn shell_density(electrons: [f64; 2], functions: &[[Vec<f64>; 2]; 2]) -> Vec<f64> {
    let spin = |s: usize, i: usize| {
        let [p, q] = &functions[s];
        electrons[s] * (p[i] * p[i] + q[i] * q[i])
    };
    (0..functions[0][0].len()).map(|i| spin(0, i) + spin(1, i)).collect()
}

fn total_energy(
    functional: Functional,
    z: f64,
    r: &[f64],
    dx: f64,
    d: &Spins,
    v: &Spins,
    shells: &[AtomicShell],
) -> Energies {
    let n = r.len();
    let orbitals = shells
        .iter()
        .flat_map(|s| [0, 1].map(|i| s.electrons[i] * s.energy[i]))
        .fold(0.0, |a, b| a + b);
    // Integrands: xc energy, xc potential, and the electrostatic potential, times the density.
    let (mut e, mut p, mut coulomb) = ([vec![0.0; n], vec![0.0; n]], [vec![0.0; n], vec![0.0; n]], vec![0.0; n]);
    let gradient = functional.uses_gradient().then(|| gradient_xc(functional, r, d));
    for i in 0..n {
        let sum = d[0][i] + d[1][i];
        let rho = sum / r[i] / r[i];
        coulomb[i] = v[0][i] + v[1][i];
        if rho < NEGLIGIBLE {
            continue;
        }
        if let Some(xc) = &gradient {
            for s in 0..2 {
                e[s][i] = xc[i].energy[s] * d[s][i];
                p[s][i] = xc[i].potential[s] * d[s][i];
                coulomb[i] -= xc[i].potential[s];
            }
        } else {
            let rs = (3.0 / rho).powf(1.0 / 3.0);
            for s in 0..2 {
                let rho = d[s][i] / r[i] / r[i];
                if rho < NEGLIGIBLE {
                    continue;
                }
                let (ec, vc) = lda::correlation(rs, (d[0][i] - d[1][i]) / sum);
                let vx = lda::exchange_potential(rho);
                e[s][i] = d[s][i] * (ec + 0.75 * vx);
                p[s][i] = (vx + vc[s]) * d[s][i];
                coulomb[i] -= vx + vc[s];
            }
        }
        coulomb[i] = coulomb[i] * sum / 2.0;
    }
    let nuclear: Vec<f64> = (0..n).map(|i| d[0][i] / r[i] + d[1][i] / r[i]).collect();
    let nucleus = -z * integrate(r, dx, &nuclear, None, 1.0, 0);
    let coulomb = integrate(r, dx, &coulomb, None, 1.0, 0);
    let xc_potential = [0, 1].map(|s| integrate(r, dx, &p[s], None, 1.0, 0));
    let xc = [0, 1].map(|s| integrate(r, dx, &e[s], None, 1.0, 0));
    let double_counting = (xc[0] - xc_potential[0]) + xc[1] - xc_potential[1];
    Energies {
        total: double_counting + orbitals + 0.5 * nucleus - 0.5 * coulomb,
        orbitals,
        nucleus,
        coulomb,
        xc_potential,
        xc,
    }
}

impl FreeAtom {
    /// Integral of `f`, given up to some mesh point, over the radius.
    pub fn integrate(&self, f: &[f64]) -> f64 {
        integrate(&self.r, self.dx, f, None, 1.0, 0)
    }

    /// Overlap of two shells with the same `kappa` for one spin; ideally zero.
    pub fn overlap(&self, a: &AtomicShell, b: &AtomicShell, spin: usize) -> f64 {
        let n = a.extent.min(b.extent);
        let product = |c: usize| -> Vec<f64> {
            (0..n)
                .map(|i| a.functions[spin][c][i] * b.functions[spin][c][i])
                .collect()
        };
        integrate(
            &self.r,
            self.dx,
            &product(0),
            Some(&product(1)),
            a.exponent + b.exponent,
            0,
        )
    }

    /// `4 pi r^2` times the density of one shell, both spins.
    pub fn shell_density(&self, shell: &AtomicShell) -> Vec<f64> {
        shell_density(shell.electrons, &shell.functions)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::configuration;

    fn atom(z: f64, configuration: &str, functional: Functional, nonrelativistic: bool) -> FreeAtom {
        let c = configuration::read(&format!("X\n{configuration}\n****\n")).unwrap();
        let nucleus = Nucleus {
            z,
            r0: 1e-5,
            rmt: 2.0,
            points: 781,
        };
        solve(&nucleus, &c[0], functional, nonrelativistic).unwrap()
    }

    /// Published nonrelativistic PBE total energies in Hartree.
    #[test]
    fn total_energies_from_literature() {
        for (z, configuration, energy) in [
            (2.0, "He 0", -2.8929),
            (10.0, "Ne 0", -128.8664),
            (18.0, "Ar 0", -527.3461),
        ] {
            let a = atom(z, configuration, Functional::Pbe, true);
            assert!(a.converged);
            assert!((a.energies.total - energy).abs() < 2e-3, "Z={z}: {}", a.energies.total);
        }
    }

    #[test]
    fn neutral_closed_shell_atom() {
        for functional in [Functional::Lda, Functional::Pbe, Functional::PbeSol, Functional::Wc] {
            let a = atom(36.0, "Kr 0", functional, false);
            assert!((a.integrate(&a.density[0]) - 18.0).abs() < 1e-6);
            for i in 0..a.r.len() {
                assert!(
                    (a.density[0][i] - a.density[1][i]).abs() < 1e-5,
                    "{functional:?} {i}: {}",
                    a.density[0][i] - a.density[1][i]
                );
            }
            // Outside a neutral atom the potential decays faster than 1/r.
            let last = a.r.len() - 1;
            let tail = a.r[last] * a.potential[0][last];
            // The local exchange potential goes as the cube root of the density.
            assert!(tail.abs() < 5e-3, "{functional:?}: r V = {tail} at {}", a.r[last]);
            for (i, x) in a.shells.iter().enumerate() {
                for y in a.shells[..i].iter().filter(|y| y.shell.kappa == x.shell.kappa) {
                    assert!(a.overlap(x, y, 0).abs() < 1e-5);
                }
            }
        }
    }
}
