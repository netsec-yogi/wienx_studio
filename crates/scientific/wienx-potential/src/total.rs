//! The whole potential of one density, in the order of the main program of `lapw0`: Coulomb
//! potential, exchange and correlation in the spheres and between them, the product with the step
//! function, and the energy integral.

use crate::coulomb::{coulomb, Coulomb, Settings};
use crate::density::Density;
use crate::efg::Gradient;
use crate::energy::{energy, Energy};
use crate::mesh::{interstitial, MeshRequest, MeshXc};
use crate::scf::{forces, gradients};
use crate::step::{integrals, step_function, times_step, Integrals, Potentials};
use crate::system::System;
use crate::xc::{spheres, SphereXc};
use wienx_core::Result;
use wienx_density_functional::Functional;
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

/// Everything `lapw0` derives from one density without spin polarization.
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
    /// Integrals over the interstitial, if the energy was asked for.
    pub integrals: Option<Integrals>,
    /// The energy integral, if asked for.
    pub energy: Option<Energy>,
    /// Electric field gradient of each atom that has one.
    pub gradients: Vec<Option<Gradient>>,
    /// Hellmann-Feynman force term of each atom, if any atom has an `L = 1` harmonic.
    pub forces: Option<Vec<[f64; 4]>>,
}

/// The potential of `density`.
///
/// # Errors
/// Those of the parts: a functional that is not available, harmonics the original refuses, a mesh
/// that is too small, energy components for a charged cell.
pub fn potential(system: &System, density: &Density, request: &Request) -> Result<Potential> {
    let coulomb = coulomb(system, density, request.settings)?;
    let spheres = spheres(system, density, request.functional, request.luse)?;
    let mesh = interstitial(system, density, request.functional, request.mesh)?;
    let step = step_function(system, mesh.size)?;
    let (mut found, mut result) = (None, None);
    if request.energy {
        let potentials = Potentials {
            coulomb: &coulomb.waves,
            xc: &mesh.potential,
            exc: &mesh.energy,
        };
        let charged = coulomb.background_density.abs() > 1e-14;
        let i = integrals(system, density, potentials, &step, request.components, charged)?;
        result = Some(energy(system, density, &coulomb, &spheres, &i, request.components));
        found = Some(i);
    }
    let total: Vec<Complex64> = coulomb.waves.iter().zip(&mesh.potential).map(|(c, x)| x + c).collect();
    let stepped = times_step(system, &density.vectors, &total, &step)?;
    Ok(Potential {
        gradients: gradients(system, density, &coulomb)?,
        forces: forces(system, density, &coulomb),
        coulomb,
        spheres,
        mesh,
        stepped,
        integrals: found,
        energy: result,
    })
}
