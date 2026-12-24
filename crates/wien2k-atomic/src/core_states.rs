//! Core states of an atom in a crystal: the task of `lcore`.
//!
//! Core electrons are confined to their sphere, so they are treated as in a free atom, but in the
//! spherical part of the crystal potential.

use crate::dirac::{Normalization, Shell, Solver, NONRELATIVISTIC, SPEED_OF_LIGHT};
use wien2k_core::radial_file::Component;
use wien2k_core::{Error, Result};
use wien2k_crystal::Site;
use wien2k_math::mesh::integrate;
use wien2k_math::spline::derivative_of_odd;

/// Core shells of one atom, from `case.inc`.
#[derive(Debug, Clone, PartialEq)]
pub struct CoreInput {
    /// Shells and the number of electrons in each.
    pub shells: Vec<(Shell, f64)>,
    /// Constant subtracted from the potential while solving, in Ry.
    pub shift: f64,
    /// Whether wave functions are printed.
    pub print: bool,
}

/// Quantity accumulated with the density for potentials that depend on the orbital energies.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ResponseWeight {
    /// Minus the energy: gives the response part of the exchange potential.
    Energy,
    /// `sqrt(E_F - e)`, with the Fermi energy in Ry (GLLB potential).
    Gllb {
        /// Fermi energy in Ry.
        fermi: f64,
    },
    /// Discontinuity of the GLLB potential across the gap.
    GllbGap {
        /// Fermi energy in Ry.
        fermi: f64,
        /// Band gap in Ry.
        gap: f64,
    },
}

impl ResponseWeight {
    fn of(self, energy: f64) -> f64 {
        match self {
            Self::Energy => -2.0 * energy,
            Self::Gllb { fermi } => 2.0 * (0.5 * fermi - energy).abs().sqrt(),
            Self::GllbGap { fermi, gap } => {
                2.0 * ((0.5 * (fermi + gap) - energy).abs().sqrt() - (0.5 * fermi - energy).abs().sqrt())
            }
        }
    }
}

/// One solved shell.
#[derive(Debug, Clone, PartialEq)]
pub struct CoreShell {
    /// Quantum numbers.
    pub shell: Shell,
    /// Number of electrons.
    pub occupation: f64,
    /// Energy in Hartree, relative to the shifted potential.
    pub energy: f64,
    /// Large component times `r`.
    pub p: Vec<f64>,
    /// Small component times `r`.
    pub q: Vec<f64>,
    /// Number of points where the functions are not zero.
    pub extent: usize,
    /// Whether the energy reached its accuracy.
    pub converged: bool,
}

/// Force on the core density, with estimates of the quadrature error at the sphere boundary.
#[derive(Debug, Clone, PartialEq)]
pub struct CoreForce {
    /// Cartesian components in the local frame, Ry/bohr.
    pub force: [f64; 3],
    /// Components that change by more than 1e-4 when the last mesh point is left out: integrand and
    /// integral up to the last, last but one, and last but two points.
    pub doubtful: Vec<[(f64, f64); 3]>,
}

/// Core electrons of one atom.
#[derive(Debug, Clone, PartialEq)]
pub struct CoreAtom {
    /// Mesh continued beyond the sphere.
    pub r: Vec<f64>,
    /// Potential in Hartree on this mesh, after the shift.
    pub potential: Vec<f64>,
    /// Shells in input order.
    pub shells: Vec<CoreShell>,
    /// `4 pi r^2` times the density.
    pub density: Vec<f64>,
    /// `4 pi r^2` times the density weighted with [`ResponseWeight`].
    pub response: Vec<f64>,
    /// `4 pi r^2` times the kinetic energy density in Hartree.
    pub kinetic: Vec<f64>,
    /// Number of mesh points inside the sphere.
    pub sphere_points: usize,
}

/// Points added outside the sphere; makes their total number odd.
fn points_outside(n: usize) -> usize {
    if n.is_multiple_of(2) {
        141
    } else {
        140
    }
}

/// Continue the potential as `a/r + b/r^2` with matching value and slope, but never let it decrease.
fn extrapolate(v: &mut Vec<f64>, r: &[f64]) {
    let n = v.len();
    let (y, x) = (v[n - 1], r[n - 1]);
    let slope = (y - v[n - 2]) / (x - r[n - 2]);
    let a = 2.0 * y * x + slope * (x * x);
    let b = -slope * (x * x * x) - y * (x * x);
    for x in &r[n..] {
        let next = a / x + b / (x * x);
        let last = v[v.len() - 1];
        v.push(if next < last { last } else { next });
    }
}

/// Solve for the core states of `site` in the spherical potential `rv` (`r V` in Ry on its mesh).
///
/// # Errors
/// If a shell is not bound, or the input does not fit the atom.
pub fn solve(
    site: &Site,
    rv: &[f64],
    input: &CoreInput,
    nonrelativistic: bool,
    weight: ResponseWeight,
) -> Result<CoreAtom> {
    let bad_mesh = || Error::Invalid(format!("{}: unusable radial mesh", site.name));
    let inner = site.mesh().ok_or_else(bad_mesh)?;
    let n = inner.r().len();
    if n < 4 || rv.len() != n {
        return Err(bad_mesh());
    }
    let mesh = wien2k_math::mesh::RadialMesh::with_step(site.r0, inner.dx(), n + points_outside(n));
    let r = mesh.r();
    let mut v: Vec<f64> = rv.iter().zip(r).map(|(v, r)| (v - input.shift * r) / 2.0 / r).collect();
    extrapolate(&mut v, r);

    let c = if nonrelativistic {
        NONRELATIVISTIC
    } else {
        SPEED_OF_LIGHT
    };
    let mut atom = CoreAtom {
        r: r.to_vec(),
        potential: v,
        shells: Vec::new(),
        density: vec![0.0; r.len()],
        response: vec![0.0; r.len()],
        kinetic: vec![0.0; r.len()],
        sphere_points: n,
    };
    let solver = Solver {
        r,
        dx: mesh.dx(),
        v: &atom.potential,
        z: site.z,
        c,
        tolerance: 1e-13,
        max_corrections: 30,
        normalization: Normalization::MeshOnly,
    };
    for &(shell, occupation) in &input.shells {
        let gamma = shell.origin_exponent(site.z, c)?;
        let start = shell.start_energy(site.z);
        // All electrons of hydrogen and helium are valence electrons; their entry is a placeholder.
        if site.z < 2.1 {
            atom.shells.push(CoreShell {
                shell,
                occupation,
                energy: start,
                p: vec![0.0; r.len()],
                q: vec![0.0; r.len()],
                extent: r.len(),
                converged: true,
            });
            continue;
        }
        let s = solver
            .bound_state_with(shell, gamma, start, shell.start_slope())
            .map_err(|e| {
                Error::Invalid(format!(
                    "core state {shell} of {}: {e}; try a potential shift in case.inc",
                    site.name
                ))
            })?;
        let k = f64::from(shell.kappa);
        let w = weight.of(s.energy);
        for i in 0..r.len() {
            let (p, q, r2) = (s.p[i], s.q[i], r[i] * r[i]);
            let charge = occupation * (p * p + q * q);
            atom.density[i] += charge;
            atom.response[i] += charge * w;
            atom.kinetic[i] += (occupation / 2.0)
                * (s.dp[i] * s.dp[i] + k * (k + 1.0) * p * p / r2 + s.dq[i] * s.dq[i] + k * (k - 1.0) * q * q / r2);
        }
        atom.shells.push(CoreShell {
            shell,
            occupation,
            energy: s.energy,
            p: s.p,
            q: s.q,
            extent: s.extent,
            converged: s.converged,
        });
    }
    Ok(atom)
}

impl CoreAtom {
    /// `<r^m>` of a shell in atomic units.
    pub fn moment(&self, shell: &CoreShell, m: i32) -> f64 {
        let f: Vec<f64> = (0..shell.extent)
            .map(|i| {
                let (p, q) = (shell.p[i], shell.q[i]);
                (p * p + q * q) * crate::dirac::power(self.r[i], m)
            })
            .collect();
        self.integrate(&f)
    }

    /// Overlap of two shells with the same `kappa`; ideally zero.
    pub fn overlap(&self, a: &CoreShell, b: &CoreShell) -> f64 {
        let f: Vec<f64> = (0..a.extent.min(b.extent))
            .map(|i| a.p[i] * b.p[i] + a.q[i] * b.q[i])
            .collect();
        self.integrate(&f)
    }

    fn integrate(&self, f: &[f64]) -> f64 {
        integrate(&self.r, (self.r[1] / self.r[0]).ln(), f)
    }

    /// Core electrons in the sphere and in total.
    pub fn charge(&self) -> [f64; 2] {
        [self.sphere_points, self.r.len()].map(|n| self.integrate(&self.density[..n]))
    }

    /// Force from the `l = 1` part of the potential; `None` if there is no such part by symmetry.
    pub fn force(&self, potential: &[Component]) -> Option<CoreForce> {
        let n = self.sphere_points;
        let r = &self.r;
        let dx = (r[n - 1] / r[0]).ln() / (n - 1) as f64;
        let norm = (4.0 * std::f64::consts::PI).sqrt() * 3f64.sqrt();
        let mut result = CoreForce {
            force: [0.0; 3],
            doubtful: Vec::new(),
        };
        let mut found = false;
        for part in potential.iter().filter(|c| c.l.abs() == 1) {
            found = true;
            // (1,1) is x, (-1,1) is y, (1,0) is z.
            let axis = (part.l + part.m + 1).rem_euclid(3) as usize;
            let slope = derivative_of_odd(&r[..n], &part.values);
            let mut f: Vec<f64> = (0..n)
                .map(|i| self.density[i] * (slope[i] + 2.0 * (part.values[i] / r[i])))
                .collect();
            // The integrand is taken as zero at the first point outside the sphere.
            f.push(0.0);
            let [full, one_less, two_less] = [n + 1, n, n - 1].map(|k| -integrate(r, dx, &f[..k]) / norm);
            result.force[axis] = full;
            if (full - one_less).abs() > 1e-4 {
                result
                    .doubtful
                    .push([(f[n - 1], full), (f[n - 2], one_less), (f[n - 3], two_less)]);
            }
        }
        found.then_some(result)
    }
}
