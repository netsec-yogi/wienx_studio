//! The potential-energy integral of `lapw0` (`energy.F`): the sum that `mixer` later combines
//! with the eigenvalue sums of `lapw2` and `lcore` to the total energy.
//!
//! In Rydberg, `:DEN` is `-∫ρ (V_xc - ε_xc + V_C/2) - Σ Z/R (Z + R V_C(R)/2 - Q)`, the first
//! part integrated harmonic by harmonic in the spheres and with the step function between them.
//! With the option `KXC` two further integrals are reported: `∫ρ V_eff` and the
//! exchange-correlation energy.

use crate::coulomb::Coulomb;
use crate::density::Density;
use crate::special::c_kub;
use crate::step::Integrals;
use crate::system::System;
use crate::xc::SphereXc;
use std::f64::consts::PI;
use wienx_math::mesh::integrate;

/// Result of the energy integral.
#[derive(Debug, Clone, PartialEq)]
pub struct Energy {
    /// `:DEN`, the density integral, Ry.
    pub density_integral: f64,
    /// `:INTRV`, `-∫ρ V_eff`, Ry; only meaningful with `components`.
    pub effective: f64,
    /// `:EXC`, the exchange-correlation energy, Ry; only meaningful with `components`.
    pub exchange_correlation: f64,
    /// `:EBG`, the correction for a compensating background, Hartree as printed by the original.
    pub background: f64,
    /// Contribution of each lattice harmonic of each atom, one atom of the set, Hartree (`ESP`).
    pub harmonics: Vec<Vec<f64>>,
    /// The constant term of each set of atoms, Hartree (`ECONST`).
    pub constants: Vec<f64>,
}

/// `ENERGY`. `components` is the option `KXC`.
///
/// `spins` are the spin densities in the spheres, `[atom][lm][point]`, and `xc` their potentials:
/// one entry each (half of the total density, standing for both spins) or two.
pub fn energy(
    system: &System,
    density: &Density,
    spins: &[&Vec<Vec<Vec<f64>>>],
    coulomb: &Coulomb,
    xc: &[&SphereXc],
    interstitial: &Integrals,
    components: bool,
) -> Energy {
    let sq4pii = 1.0 / (4.0 * PI).sqrt();
    let delcc = coulomb.background_density;
    let charged = delcc.abs() > 1e-14;
    let ck = c_kub();
    let (mut etotal, mut ekin, mut exc2, mut etot_bg) = (0.0, 0.0, 0.0, 0.0);
    let mut harmonics = Vec::with_capacity(system.atoms.len());
    let mut constants = Vec::with_capacity(system.atoms.len());
    for (i, atom) in system.atoms.iter().enumerate() {
        let r = atom.mesh();
        let n = r.len();
        let mult = atom.multiplicity as f64;
        constants.push(
            -0.5 * atom.z / atom.rmt * (atom.z + atom.rmt * coulomb.at_surface[i] / 2.0 - coulomb.electrons[i]) * mult,
        );
        let lm = &density.lm[i];
        let v = &coulomb.spheres[i];
        let vcoul2 = &coulomb.spherical_half[i];
        let at = |list: &[Vec<f64>], k: usize, j: usize| list.get(k).map_or(0.0, |x| x[j]);
        let (mut esp, mut ekinsp, mut excsp) = (vec![0.0; lm.len()], vec![0.0; lm.len()], vec![0.0; lm.len()]);
        let mut e_bg = 0.0;
        for lmx in 0..lm.len() {
            let (l, m) = (lm[lmx].0.unsigned_abs() as usize, lm[lmx].1);
            for spin in 0..2 {
                // without spin polarization the one density given is that of either spin
                let which = spin.min(spins.len() - 1);
                let clmsp = &spins[which][i];
                let (vxc, exc) = (&xc[which].potential[i], &xc[which].energy[i]);
                let (mut value, mut value2, mut value3) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
                if lmx == 0 {
                    for j in 0..n {
                        let rho = clmsp[0][j] * sq4pii;
                        value[j] = -rho * (vxc[0][j] + vcoul2[j] - exc[0][j]) * 0.5;
                        value2[j] = -rho * (vxc[0][j] + 2.0 * (vcoul2[j] - atom.z / r[j] / sq4pii)) * 0.5;
                        value3[j] = -rho * (-exc[0][j]) * 0.5;
                    }
                } else if atom.cubic && ((l != 9 && m == 4) || m == 6 || m == 8 || m == 10) {
                    continue;
                } else if atom.cubic && matches!(l, 4 | 6 | 7 | 8 | 9 | 10) {
                    let m = m.unsigned_abs() as usize;
                    let three = l == 8 || l == 10;
                    // coefficients of the members of the cubic harmonic; a list that ends early
                    // counts as zeros, and so does a coefficient outside the table
                    let c = |k: usize| ck[l].get(m + 4 * k).copied().unwrap_or(0.0);
                    let members = if three { 3 } else { 2 };
                    for j in 0..n {
                        let mut rho = at(clmsp, lmx, j) * c(0) + at(clmsp, lmx + 1, j) * c(1);
                        if three {
                            rho += at(clmsp, lmx + 2, j) * c(2);
                        }
                        let term = |k: usize| at(vxc, lmx + k, j) + at(v, lmx + k, j) * 0.5 - at(exc, lmx + k, j);
                        let term2 = |k: usize| at(vxc, lmx + k, j) + at(v, lmx + k, j);
                        let term3 = |k: usize| -at(exc, lmx + k, j);
                        let (mut rho1, mut rho2, mut rho3) = (
                            term(0) * c(0) + term(1) * c(1),
                            term2(0) * c(0) + term2(1) * c(1),
                            term3(0) * c(0) + term3(1) * c(1),
                        );
                        if members == 3 {
                            rho1 += term(2) * c(2);
                            rho2 += term2(2) * c(2);
                            rho3 += term3(2) * c(2);
                        }
                        value[j] = -rho * rho1 * 0.5;
                        value2[j] = -rho * rho2 * 0.5;
                        value3[j] = -rho * rho3 * 0.5;
                    }
                } else {
                    for j in 0..n {
                        let rho = clmsp[lmx][j];
                        value[j] = -rho * (vxc[lmx][j] + v[lmx][j] * 0.5 - exc[lmx][j]) * 0.5;
                        value2[j] = -rho * (vxc[lmx][j] + v[lmx][j]) * 0.5;
                        value3[j] = -rho * (-exc[lmx][j]) * 0.5;
                    }
                }
                esp[lmx] += integrate(&r, atom.dx, &value);
                if components {
                    ekinsp[lmx] += integrate(&r, atom.dx, &value2);
                    excsp[lmx] += integrate(&r, atom.dx, &value3);
                }
                if lmx == 0 && charged {
                    let value4: Vec<f64> = (0..n)
                        .map(|j| 4.0 * PI * r[j] * r[j] / 2.0 * vcoul2[j] * 0.5 * sq4pii / mult)
                        .collect();
                    e_bg += integrate(&r, atom.dx, &value4) * delcc;
                }
            }
        }
        let (mut sum, mut sumkin, mut sumxc, mut sum_bg) = (0.0, 0.0, 0.0, 0.0);
        for lmx in 0..lm.len() {
            let m = lm[lmx].1;
            if atom.cubic && matches!(m, 4 | 6 | 8 | 10) {
                continue;
            }
            sum += esp[lmx] * mult;
            sumkin += ekinsp[lmx] * mult;
            sumxc += excsp[lmx] * mult;
            if charged && lmx == 0 {
                sum_bg += e_bg * mult;
            }
        }
        etotal += sum;
        ekin += sumkin;
        exc2 += sumxc;
        etot_bg += sum_bg;
        harmonics.push(esp);
    }
    for c in &constants {
        etotal += c;
    }
    let mut e_bg_int = 0.0;
    if charged {
        e_bg_int = interstitial.effective * delcc / 2.0 * 0.5;
    }
    etot_bg += e_bg_int;
    etotal = etotal + interstitial.density_potential * (-0.5) + etot_bg;
    Energy {
        density_integral: etotal * 2.0,
        effective: 2.0 * ekin - interstitial.effective,
        exchange_correlation: 2.0 * exc2 - interstitial.exchange_correlation,
        background: etot_bg,
        harmonics,
        constants,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::lattice::Lattice;
    use crate::system::Atom;

    /// One atom with smooth made-up densities and potentials in three harmonics.
    fn parts(cubic: bool) -> (System, Density, Coulomb, SphereXc) {
        let atom = Atom {
            name: "X".into(),
            cubic,
            first: 0,
            multiplicity: 2,
            points: 41,
            r0: 1e-3,
            dx: (2.0f64 / 1e-3).ln() / 40.0,
            rmt: 2.0,
            z: 3.0,
            rotation: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        };
        let r = atom.mesh();
        let f = |a: f64, b: f64| -> Vec<f64> { r.iter().map(|r| a * r * r * (-b * r).exp()).collect() };
        let system = System {
            lattice: Lattice::new("P", [6.0, 6.0, 6.0], [90.0; 3]).unwrap(),
            atoms: vec![atom],
            positions: vec![[0.0; 3], [0.5; 3]],
            operations: Vec::new(),
            inversion: true,
        };
        let density = Density {
            iteration: 0,
            lm: vec![vec![(0, 0), (4, 0), (4, 4)]],
            clm: vec![vec![f(2.0, 1.0), f(0.3, 0.7), f(0.2, 0.9)]],
            vectors: Vec::new(),
            coefficients: Vec::new(),
        };
        let coulomb = Coulomb {
            sphere_moments: Vec::new(),
            moments: Vec::new(),
            waves: Vec::new(),
            star_sizes: Vec::new(),
            surface: Vec::new(),
            spheres: vec![vec![f(1.0, 0.5), f(0.4, 0.3), f(-0.6, 0.2)]],
            at_surface: vec![0.25],
            convergence: None,
            electrons: vec![2.5],
            spherical_half: vec![f(0.7, 0.4)],
            background_density: 0.0,
            surface_at_nucleus: Vec::new(),
            nucleus: Vec::new(),
            rk: 0.0,
        };
        let xc = SphereXc {
            directions: vec![0],
            potential: vec![vec![f(-0.8, 0.6), f(0.1, 0.5), f(0.05, 0.4)]],
            energy: vec![vec![f(-0.6, 0.6), f(0.07, 0.5), f(0.03, 0.4)]],
            sigma: vec![0.0],
        };
        (system, density, coulomb, xc)
    }

    const NONE: Integrals = Integrals {
        density_potential: 0.0,
        effective: 0.0,
        exchange_correlation: 0.0,
    };

    #[test]
    fn harmonics_are_integrated_one_by_one_and_weighted_with_the_multiplicity() {
        let (system, density, coulomb, xc) = parts(false);
        let e = energy(
            &system,
            &density,
            &[&density.half_in_spheres()],
            &coulomb,
            &[&xc],
            &NONE,
            true,
        );
        let atom = &system.atoms[0];
        let r = atom.mesh();
        // L = 4, M = 4: -∫ ρ (V_xc + V_C/2 - ε_xc) / 2, the two half densities together
        let integrand: Vec<f64> = (0..r.len())
            .map(|j| {
                -density.clm[0][2][j]
                    * (xc.potential[0][2][j] + coulomb.spheres[0][2][j] * 0.5 - xc.energy[0][2][j])
                    * 0.5
            })
            .collect();
        let expected = integrate(&r, atom.dx, &integrand);
        assert!((e.harmonics[0][2] - expected).abs() < 1e-14 * expected.abs().max(1.0));
        // -Z/2R (Z + R V(R)/2 - Q) for each of the two atoms
        let constant = -0.5 * 3.0 / 2.0 * (3.0 + 2.0 * 0.25 / 2.0 - 2.5) * 2.0;
        assert_eq!(e.constants, [constant]);
        let total = 2.0 * (2.0 * e.harmonics[0].iter().sum::<f64>() + constant);
        assert!((e.density_integral - total).abs() < 1e-13 * total.abs());
        // the interstitial integral enters with -1/2, and the whole is doubled to Rydberg
        let with = Integrals {
            density_potential: 0.3,
            ..NONE
        };
        let shifted = energy(
            &system,
            &density,
            &[&density.half_in_spheres()],
            &coulomb,
            &[&xc],
            &with,
            false,
        );
        assert!((shifted.density_integral - (e.density_integral - 0.3)).abs() < 1e-13);
    }

    #[test]
    fn cubic_harmonics_are_combined_before_the_product() {
        let (system, density, coulomb, xc) = parts(true);
        let e = energy(
            &system,
            &density,
            &[&density.half_in_spheres()],
            &coulomb,
            &[&xc],
            &NONE,
            false,
        );
        let atom = &system.atoms[0];
        let r = atom.mesh();
        let ck = c_kub();
        let (a, b) = (ck[4][0], ck[4][4]);
        let integrand: Vec<f64> = (0..r.len())
            .map(|j| {
                let rho = density.clm[0][1][j] * a + density.clm[0][2][j] * b;
                let v = |k: usize| xc.potential[0][k][j] + coulomb.spheres[0][k][j] * 0.5 - xc.energy[0][k][j];
                -rho * (v(1) * a + v(2) * b) * 0.5
            })
            .collect();
        let expected = integrate(&r, atom.dx, &integrand);
        assert!((e.harmonics[0][1] - expected).abs() < 1e-14 * expected.abs().max(1.0));
        // the second member carries nothing of its own
        assert_eq!(e.harmonics[0][2], 0.0);
    }

    #[test]
    fn a_background_adds_its_energy_in_the_potential() {
        let (system, density, mut coulomb, xc) = parts(false);
        let plain = energy(
            &system,
            &density,
            &[&density.half_in_spheres()],
            &coulomb,
            &[&xc],
            &NONE,
            false,
        );
        coulomb.background_density = 0.01;
        let with = Integrals { effective: 4.0, ..NONE };
        let charged = energy(
            &system,
            &density,
            &[&density.half_in_spheres()],
            &coulomb,
            &[&xc],
            &with,
            false,
        );
        let atom = &system.atoms[0];
        let r = atom.mesh();
        // ρ_b/2 ∫ V_C: in the spheres 4π r² · VCOUL2/√4π, between them the integral given. As in the
        // original, the sphere of only one atom of the set is counted (divided by the multiplicity
        // in the integrand, multiplied by it in the sum).
        let integrand: Vec<f64> = (0..r.len())
            .map(|j| 4.0 * PI * r[j] * r[j] * coulomb.spherical_half[0][j] / (4.0 * PI).sqrt())
            .collect();
        let expected = 0.01 / 2.0 * integrate(&r, atom.dx, &integrand) + 4.0 * 0.01 / 4.0;
        assert!(
            (charged.background - expected).abs() < 1e-13,
            "{} {expected}",
            charged.background
        );
        assert!((charged.density_integral - plain.density_integral - 2.0 * expected).abs() < 1e-12);
    }
}
