//! The valence density of `lapw2`: the loop over k-points, bands and atoms.

use super::atomic::{self, Basis, Sphere};
use super::charge::{harmonics, Accumulator, SphereCharge};
use super::density_matrix::{Matrix, Sums};
use super::fermi::Occupation;
use super::force::{self, Parts, StateSums, Term};
use super::input::Input;
use super::lattice::Geometry;
use super::matching::{coefficients, window, Bessel};
use super::vector::{Reader, Source};
use crate::lapw::orbital::Potential;
use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_potential::System;

/// The density inside the spheres and the sums over the occupied states.
#[derive(Debug, Clone, PartialEq)]
pub struct Spheres {
    /// Radial functions per inequivalent atom.
    pub functions: Vec<Sphere>,
    /// Density and charges per inequivalent atom.
    pub charges: Vec<SphereCharge>,
    /// Sum of the eigenvalues times their weights (`:SUM`), Ry.
    pub eigenvalue_sum: f64,
    /// Sum of the weights: the number of valence electrons in the cell (`:CHA`).
    pub electrons: f64,
    /// Number of k-points in `case.vector`.
    pub points: usize,
    /// If asked for: the parts of the force on every atom of the cell that are sums over the states.
    pub forces: Option<StateSums>,
    /// If asked for: per inequivalent atom the density matrices of its chosen shells with their angular
    /// momenta, as they are summed in the local coordinates, before any symmetrization.
    pub density_matrices: Option<Vec<Vec<(usize, Matrix)>>>,
}

/// What `lapw2` needs to know of states with spin-orbit coupling: it is given one of their two spin components.
#[derive(Debug, Clone, Copy)]
pub struct SpinOrbit<'a> {
    /// The share of that spin in every state, k-point by k-point (`case.normsoup` or `case.normsodn` of
    /// `lapwso`). Where it ends, or cannot be read, the shares count as one.
    pub norms: &'a str,
    /// True for a spin-polarized calculation (the potential is `case.vspup` or `case.vspdn`). Without spin
    /// polarization the two components give the same density, and the one that is read stands for both.
    pub polarized: bool,
}

/// Sums the density inside all spheres.
///
/// `vector` holds `case.vector`, `vsp` the spherical potential `r V` of every atom in Ry. At each k-point the
/// inequivalent atoms are worked on by up to `threads` threads: each atom has sums of its own, to which its
/// k-points are added in their order, so the result does not depend on the number of threads.
///
/// With `terms`, the contents of `case.nsh`, the sums for the force of the valence states are formed too, and
/// with `shells`, the angular momenta named in `case.indm` for every atom, their density matrices.
///
/// # Errors
/// If the files do not fit together or ask for something that is not available.
#[allow(clippy::too_many_arguments)]
pub fn spheres(
    structure: &Structure,
    system: &System,
    geometry: &Geometry,
    basis: &Basis,
    input: &Input,
    occupation: &Occupation,
    vector: Source,
    complex: bool,
    vsp: &[Vec<f64>],
    threads: usize,
    per_state: bool,
    spin_orbit: Option<&SpinOrbit<'_>>,
    terms: Option<&[Vec<Term>]>,
    shells: Option<&[Vec<usize>]>,
    orbital: Option<&Potential>,
) -> Result<Spheres> {
    let coordinates = input.coordinates.trim();
    if coordinates == "OCTAH" || coordinates == "TRIGO" {
        return Err(Error::Invalid(format!(
            "case.in2: the coordinate system {coordinates} for the d charges is not available"
        )));
    }
    let atoms = system.atoms.len();
    let relativistic = !structure.mode.starts_with("NREL");
    let (mut reader, energies) = Reader::new(vector, atoms, complex)?;
    let functions = (0..atoms)
        .map(|jatom| atomic::sphere(&system.atoms, jatom, basis, &energies, relativistic, &vsp[jatom]))
        .collect::<Result<Vec<_>>>()?;
    let mut accumulators = Vec::with_capacity(atoms);
    let mut allowed = Vec::with_capacity(atoms);
    for (jatom, sphere) in functions.iter().enumerate() {
        let lm = harmonics(input.lm.get(jatom).map_or("", String::as_str))?;
        allowed.push(force::allowed(&lm));
        let parts = vec![Parts::default(); system.atoms[jatom].multiplicity];
        accumulators.push((
            Accumulator::new(
                sphere,
                basis.lmax,
                system.atoms[jatom].multiplicity,
                structure.sites[jatom].isplit,
                lm,
                relativistic,
                occupation.separation,
            )?,
            parts,
            shells.map(|s| {
                Sums::new(
                    &s[jatom],
                    system.atoms[jatom].multiplicity,
                    structure.sites[jatom].isplit,
                )
            }),
        ));
        if per_state {
            if let Some(last) = accumulators.last_mut() {
                last.0.keep_states();
            }
        }
    }
    let (mut eigenvalue_sum, mut electrons, mut points) = (0.0, 0.0f64, 0);
    // with spin-orbit coupling: the share of this spin in every state, and one half where the density of one
    // spin stands for both
    let mut shares = spin_orbit.map(|so| so.norms.lines());
    let half = if spin_orbit.is_some_and(|so| !so.polarized) {
        0.5
    } else {
        1.0
    };
    while let Some(point) = reader.next_point()? {
        let ne = point.energies.len();
        let share = shares.as_mut().and_then(|lines| {
            let values: Vec<f64> = lines
                .take(ne.div_ceil(4))
                .flat_map(|l| {
                    l.split_whitespace()
                        .map(wienx_core::fortran::read_real)
                        .collect::<Vec<_>>()
                })
                .collect::<Option<_>>()?;
            (values.len() >= ne).then_some(values)
        });
        let row = occupation.weights.get(points * occupation.width..).unwrap_or(&[]);
        if row.len() < ne || occupation.width < ne {
            return Err(Error::Invalid(format!(
                "case.vector has more k-points or states than case.energy (k-point {})",
                points + 1
            )));
        }
        let weights = &row[..ne];
        for (n, (e, w)) in point.energies.iter().zip(weights).enumerate() {
            if *e >= input.emin && w.abs() > 1.0e-13 {
                let vnorm = share.as_ref().map_or(1.0, |s| s[n]);
                eigenvalue_sum += e * w * vnorm * half;
                electrons += w * vnorm * half;
            }
        }
        // for the charges of every state the original takes all states from the lower limit on, whatever
        // their weight
        let bands = if per_state {
            point.energies.iter().filter(|e| **e < input.emin).count()..ne
        } else {
            window(&point.energies, weights, input.emin)
        };
        let one = |jatom: usize, sums: &mut (Accumulator, Vec<Parts>, Option<Sums>)| -> Result<()> {
            let (accumulator, parts, matrices) = sums;
            // the force only where the site symmetry leaves one
            let terms = terms.filter(|_| allowed[jatom][0]).map(|t| &t[jatom][..]);
            let atom = &system.atoms[jatom];
            let sphere = &functions[jatom];
            let of_potential: Vec<&crate::lapw::orbital::Shell> =
                orbital.map_or(Vec::new(), |p| p.shells.iter().filter(|s| s.atom == jatom).collect());
            if let Some(shell) = of_potential
                .iter()
                .find(|s| terms.is_some() && sphere.local[s.l].iter().any(|lo| lo.own))
            {
                // the terms of the local orbitals are written as in the original, but no case was found in which
                // the original itself gets through a cycle with them (ghost bands in the three that were tried)
                return Err(Error::Invalid(format!(
                    "the force with an orbital potential is not validated for a shell with a local orbital (atom \
                     {}, l = {}): take the local orbital out of case.in1 or leave the forces out",
                    jatom + 1,
                    shell.l
                )));
            }
            let orbitals: usize = sphere.orbitals.iter().sum();
            let waves =
                point.indices.len().checked_sub(orbitals).ok_or_else(|| {
                    Error::Invalid("case.vector has fewer basis functions than local orbitals".into())
                })?;
            let bessel = Bessel::new(geometry, &point, waves, atom.rmt)?;
            for mu in 0..atom.multiplicity {
                let c = coefficients(
                    geometry,
                    system,
                    jatom,
                    atom.first + mu,
                    sphere,
                    basis.lmax,
                    &point,
                    &bessel,
                    bands.clone(),
                    terms.is_some(),
                );
                if let Some(terms) = terms {
                    force::add(
                        &mut parts[mu],
                        sphere,
                        atom.rmt,
                        basis.lmax,
                        &c,
                        &weights[bands.clone()],
                        &point.energies[bands.clone()],
                        terms,
                        &of_potential,
                    )?;
                }
                accumulator.add(mu, &c, &weights[bands.clone()]);
                if let Some(matrices) = matrices {
                    matrices.add(mu, sphere, &c);
                }
            }
            accumulator.finish_point(&point.energies[bands.clone()], &weights[bands.clone()]);
            if let Some(matrices) = matrices {
                matrices.finish_point(&weights[bands.clone()]);
            }
            Ok(())
        };
        let workers = threads.min(atoms);
        if workers < 2 {
            for (jatom, accumulator) in accumulators.iter_mut().enumerate() {
                one(jatom, accumulator)?;
            }
        } else {
            // each thread takes the next atom that is free; the first refusal in the order of the atoms counts
            let queue = std::sync::Mutex::new(accumulators.iter_mut().enumerate());
            let next = || queue.lock().ok().and_then(|mut q| q.next());
            let mut refused: Vec<(usize, Error)> = std::thread::scope(|scope| {
                let handles: Vec<_> = (0..workers)
                    .map(|_| {
                        scope.spawn(|| {
                            let mut refused = Vec::new();
                            while let Some((jatom, accumulator)) = next() {
                                if let Err(e) = one(jatom, accumulator) {
                                    refused.push((jatom, e));
                                }
                            }
                            refused
                        })
                    })
                    .collect();
                handles
                    .into_iter()
                    .flat_map(|h| h.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic)))
                    .collect()
            });
            refused.sort_by_key(|r| r.0);
            if let Some((_, e)) = refused.into_iter().next() {
                return Err(e);
            }
        }
        points += 1;
    }
    let mut matrices = Vec::new();
    let (accumulators, parts): (Vec<_>, Vec<_>) = accumulators
        .into_iter()
        .map(|(a, p, m)| {
            matrices.extend(m.map(Sums::finish));
            (a, p)
        })
        .unzip();
    let charges = accumulators
        .into_iter()
        .zip(&system.atoms)
        .map(|(a, atom): (Accumulator, _)| a.finish(atom.dx))
        .collect();
    Ok(Spheres {
        functions,
        charges,
        eigenvalue_sum,
        electrons,
        points,
        forces: terms.map(|_| StateSums { parts, allowed }),
        density_matrices: shells.map(|_| matrices),
    })
}
