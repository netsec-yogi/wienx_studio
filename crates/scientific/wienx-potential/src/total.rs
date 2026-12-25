//! The whole potential of one density, in the order of the main program of `lapw0`: Coulomb
//! potential, exchange and correlation in the spheres and between them, the product with the step
//! function, and the energy integral.

use crate::coulomb::{coulomb, Coulomb, Settings};
use crate::density::Density;
use crate::efg::Gradient;
use crate::energy::{energy, Energy};
use crate::mesh::{interstitial, interstitial_of_spins, MeshRequest, MeshXc};
use crate::scf::{forces, gradients};
use crate::step::{integrals, step_function, times_step, Integrals, Potentials};
use crate::system::System;
use crate::xc::{spheres, spheres_of_spins, SphereXc};
use wienx_core::{Error, Result};
use wienx_density_functional::Functional;
use wienx_fft::Grid;
use wienx_math::Complex64;

/// What `case.in0` and `case.inm` ask for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Request {
    /// Pseudo-charge order and background charge.
    pub settings: Settings,
    /// Exchange-correlation functional.
    pub functional: Functional,
    /// Order of the angular rule in the spheres (`LUSE`).
    pub luse: i32,
    /// FFT mesh.
    pub mesh: MeshRequest,
    /// Compute the energy integral (`TOT` or `KXC`; not with `POT`).
    pub energy: bool,
    /// Also the two components of the option `KXC`.
    pub components: bool,
}

/// The parts of the potential that differ for the second spin.
#[derive(Debug, Clone)]
pub struct Down {
    /// Exchange and correlation in the spheres.
    pub spheres: SphereXc,
    /// Exchange and correlation between the spheres.
    pub mesh: MeshXc,
    /// Total potential between the spheres multiplied by the step function, as in [`Potential`].
    pub stepped: Vec<Complex64>,
}

/// The two spin densities of a spin-polarized calculation (`case.clmup`, `case.clmdn`).
#[derive(Debug, Clone, Copy)]
pub struct Spins<'a> {
    /// Density of spin up.
    pub up: &'a Density,
    /// Density of spin down.
    pub down: &'a Density,
}

/// Everything `lapw0` derives from one density. With spin polarization the exchange-correlation
/// parts are those of spin up and [`Potential::down`] holds those of spin down.
#[derive(Debug, Clone)]
pub struct Potential {
    /// Coulomb potential.
    pub coulomb: Coulomb,
    /// Exchange and correlation in the spheres.
    pub spheres: SphereXc,
    /// Exchange and correlation between the spheres.
    pub mesh: MeshXc,
    /// Star coefficients, times the cell volume, of the total potential between the spheres
    /// multiplied by the step function.
    pub stepped: Vec<Complex64>,
    /// The same three for spin down, in a spin-polarized calculation.
    pub down: Option<Down>,
    /// Integrals over the interstitial, if the energy was asked for.
    pub integrals: Option<Integrals>,
    /// The energy integral, if asked for.
    pub energy: Option<Energy>,
    /// Electric field gradient of each atom that has one.
    pub gradients: Vec<Option<Gradient>>,
    /// Hellmann-Feynman force term of each atom, if any atom has an `L = 1` harmonic.
    pub forces: Option<Vec<[f64; 4]>>,
}

/// The potential of `density`; with `spins`, of a spin-polarized calculation whose total density
/// is `density` (the Coulomb potential comes from the total, exchange and correlation from the
/// spin densities, as in the original).
///
/// # Errors
/// Those of the parts: a functional that is not available, harmonics the original refuses, a mesh
/// that is too small, energy components for a charged cell, spin densities whose harmonics or
/// plane waves differ from those of the total.
pub fn potential(system: &System, density: &Density, spins: Option<Spins>, request: &Request) -> Result<Potential> {
    if let Some(Spins { up, down }) = spins {
        for spin in [up, down] {
            if spin.lm != density.lm || spin.vectors != density.vectors {
                return Err(Error::Invalid(
                    "the spin densities do not have the harmonics and plane waves of the total density".into(),
                ));
            }
        }
    }
    let coulomb = coulomb(system, density, request.settings)?;
    let (spheres, spheres_down) = match spins {
        Some(Spins { up, down }) => {
            let [u, d] = spheres_of_spins(system, up, down, request.functional, request.luse)?;
            (u, Some(d))
        }
        None => (spheres(system, density, request.functional, request.luse)?, None),
    };
    let (mesh, mesh_down) = match spins {
        Some(Spins { up, down }) => {
            let [u, d] = interstitial_of_spins(system, up, down, request.functional, request.mesh)?;
            (u, Some(d))
        }
        None => (interstitial(system, density, request.functional, request.mesh)?, None),
    };
    let step = step_function(system, mesh.size)?;
    let (mut found, mut result) = (None, None);
    if request.energy {
        fn of<'a>(coulomb: &'a Coulomb, mesh: &'a MeshXc) -> Potentials<'a> {
            Potentials {
                coulomb: &coulomb.waves,
                xc: &mesh.potential,
                exc: &mesh.energy,
            }
        }
        let charged = coulomb.background_density.abs() > 1e-14;
        // without spin polarization half of the total stands for either spin
        let (half, half_clm) = (density.half_between(), density.half_in_spheres());
        let mut waves: Vec<&[Complex64]> = vec![&half];
        let mut potentials = vec![of(&coulomb, &mesh)];
        let mut clm = vec![&half_clm];
        let mut xc = vec![&spheres];
        if let (Some(Spins { up, down }), Some(mesh_down), Some(spheres_down)) = (spins, &mesh_down, &spheres_down) {
            waves = vec![&up.coefficients, &down.coefficients];
            potentials.push(of(&coulomb, mesh_down));
            clm = vec![&up.clm, &down.clm];
            xc.push(spheres_down);
        }
        let i = integrals(
            system,
            &density.vectors,
            &waves,
            &potentials,
            &step,
            request.components,
            charged,
        )?;
        result = Some(energy(system, density, &clm, &coulomb, &xc, &i, request.components));
        found = Some(i);
    }
    let with_step = |mesh: &MeshXc, step: Grid| -> Result<Vec<Complex64>> {
        let total: Vec<Complex64> = coulomb.waves.iter().zip(&mesh.potential).map(|(c, x)| x + c).collect();
        times_step(system, &density.vectors, &total, step)
    };
    let down = match (spheres_down, mesh_down) {
        (Some(spheres), Some(mesh)) => {
            let stepped = with_step(&mesh, step.clone())?;
            Some(Down { spheres, mesh, stepped })
        }
        _ => None,
    };
    let stepped = with_step(&mesh, step)?;
    Ok(Potential {
        gradients: gradients(system, density, &coulomb)?,
        forces: forces(system, density, &coulomb),
        coulomb,
        spheres,
        mesh,
        stepped,
        down,
        integrals: found,
        energy: result,
    })
}
