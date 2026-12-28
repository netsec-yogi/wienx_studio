//! `lapw2` from its input files to its output files.

use super::atomic::Basis;
use super::density::SpinOrbit;
use super::fermi::{self, Occupation};
use super::input::Input;
use super::interstitial::{self, Stars};
use super::lattice::Geometry;
use super::output::{self, Linearization};
use super::{bands, density, density_matrix, tetrahedron};
use crate::lapw;
use wienx_core::radial_file::{read_nonspherical, read_spherical};
use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_potential::System;

/// The contents of the input files of `lapw2`.
#[derive(Debug, Clone, Copy)]
pub struct Files<'a> {
    /// `case.in1` or `case.in1c`.
    pub in1: &'a str,
    /// `case.energy`; with spin polarization the eigenvalues of the spin the density is wanted for.
    pub energy: &'a str,
    /// With spin polarization the eigenvalues of the other spin (`case.energydn` for the density of spin up):
    /// both give the Fermi energy.
    pub energy_other: Option<&'a str>,
    /// `case.kgen`.
    pub kgen: &'a str,
    /// `case.vsp`.
    pub vsp: &'a str,
    /// `case.vector`: in memory, or the file, of which only one k-point at a time is read.
    pub vector: super::vector::Source<'a>,
    /// True if `lapw1c` wrote the vectors (no inversion symmetry).
    pub complex: bool,
    /// Threads for the density in the spheres, where the inequivalent atoms are worked on side by side; the
    /// result does not depend on it. 0 counts as 1.
    pub threads: usize,
    /// For mode `FOR` of `case.in2`: the non-spherical potential `case.vns` and the radial integrals of it that
    /// `lapw1` wrote, `case.nsh`. If one of them is missing or empty there is no force of the valence states,
    /// as in the original; the term on the surfaces of the spheres is given all the same.
    pub forces: Option<(&'a str, &'a [u8])>,
    /// For eigenvectors of `lapwso` (`lapw2 -so`): `vector` is then one spin component of the states
    /// (`case.vectorso`, `case.vectorsoup` or `case.vectorsodn`, always complex), `energy` their eigenvalues
    /// (`case.energyso` and so on) and `energy_other` the file of `lapwso` that stands for an empty second spin
    /// (`case.energydum`), so that a state holds one electron.
    pub spin_orbit: Option<SpinOrbit<'a>>,
    /// For `lapw2 -orb` of a spin-polarized calculation: `case.indm` (or `case.indmc`), which names the shells
    /// whose density matrix is written.
    pub density_matrix: Option<&'a str>,
    /// For the force with an orbital potential: `case.vorbup` or `case.vorbdn`, the potential that `lapw1 -orb`
    /// had in its Hamiltonian. Its term is added to the valence force (`forb` of `FOMAI1`). Give it only when
    /// the eigenvectors were made with it: the original looks for the mark that `lapw1 -orb` leaves in
    /// `case.energy`.
    pub orbital: Option<&'a str>,
}

/// What `lapw2` writes.
#[derive(Debug, Clone)]
pub struct Output {
    /// Fermi energy, weights and the lines about the bands.
    pub occupation: Occupation,
    /// `case.scf2`.
    pub scf: String,
    /// `case.clmval`.
    pub density: String,
    /// Number of valence electrons found (`:CHA`).
    pub electrons: f64,
    /// Sum of eigenvalues (`:SUM`), Ry.
    pub eigenvalue_sum: f64,
    /// Charge inside each sphere.
    pub charges: Vec<f64>,
    /// The verdict on the share of the energy derivative in the charge of any band (`QTL-B`). With
    /// [`Linearization::Ghostbands`] the original ends with an error after it has written its files, unless
    /// `case.in2` has a negative switch after the separation energies.
    pub linearization: Linearization,
    /// That share in percent.
    pub derivative_share: f64,
    /// In mode `FOR`: the force of the valence states.
    pub forces: Option<super::force::Forces>,
    /// With [`Files::density_matrix`]: `case.dmatup` or `case.dmatdn`.
    pub density_matrix: Option<String>,
}

/// The charges of every state in the spheres, split by angular momentum (mode `QTL` of the original): the
/// contents of `case.qtl`, from which `tetra` takes the partial densities of states. `spin_polarized` is what
/// the original learns from the name of the potential (`case.vspup` or `case.vspdn`).
///
/// # Errors
/// If a file cannot be read, the files do not fit together, or `case.in2` asks for something that is not
/// available.
pub fn partial_charges(
    structure: &Structure,
    input: &Input,
    files: &Files<'_>,
    spin_polarized: bool,
) -> Result<String> {
    let system = System::new(structure)?;
    let atoms = system.atoms.len();
    let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
    let band_list = bands::read(files.energy, atoms)?;
    let other = match files.energy_other {
        Some(text) => Some(bands::read(text, atoms)?),
        None => None,
    };
    let paired = files.spin_orbit.is_some_and(|so| !so.polarized);
    let occupation = if input.method.trim_end() == "ROOT" {
        // k-points without tetrahedra, those of a path: only the Fermi energy for the head of the file is
        // found, the weights of the states are not needed for their charges
        Occupation {
            fermi: fermi::root_energy(input, &band_list, other.as_ref())?,
            shifted: 9.0,
            entropy_term: 0.0,
            weights: vec![0.0; band_list.width * band_list.points()],
            width: band_list.width,
            occupied_bands: 0,
            gap: None,
            separation: -999.0,
            scf: String::new(),
            weight_file: String::new(),
        }
    } else {
        let tetrahedra = tetrahedron::read(files.kgen, band_list.points())?;
        fermi::occupation_of_states(input, &band_list, other.as_ref(), &tetrahedra, paired)?
    };
    let basis = Basis::new(&lapw::input::read(files.in1, atoms)?)?;
    let (_, vsp) = read_spherical(files.vsp, &points)?;
    let geometry = Geometry::new(structure, &system)?;
    let spheres = density::spheres(
        structure,
        &system,
        &geometry,
        &basis,
        input,
        &occupation,
        files.vector,
        files.complex,
        &vsp,
        files.threads,
        true,
        files.spin_orbit.as_ref(),
        None,
        None,
        None,
    )?;
    // the smallest and the largest matrix of the k-points, of both spins as the Fermi part reads both
    let sizes = |text: &str| -> Vec<usize> {
        text.lines()
            .skip(2 * atoms)
            .filter(|l| l.len() > 78)
            .filter_map(|l| l.get(67..73).and_then(|t| t.trim().parse().ok()))
            .collect()
    };
    let mut all = sizes(files.energy);
    if let Some(text) = files.energy_other {
        all.extend(sizes(text));
    }
    let matrix = (
        all.iter().copied().min().unwrap_or(0),
        all.iter().copied().max().unwrap_or(0),
    );
    let multiplicities: Vec<usize> = structure.sites.iter().map(|s| s.positions.len()).collect();
    let splits: Vec<i32> = structure.sites.iter().map(|s| s.isplit).collect();
    let states: Vec<&Vec<Vec<Vec<f32>>>> = spheres.charges.iter().filter_map(|c| c.states.as_ref()).collect();
    output::partial_charges(
        &structure.title,
        structure.lengths,
        occupation.fermi,
        matrix,
        spin_polarized,
        &multiplicities,
        &splits,
        &states,
    )
}

/// The valence density of mode `TOT`, and with mode `FOR` the force of the valence states as well.
///
/// # Errors
/// If a file cannot be read, the files do not fit together, or `case.in2` asks for something that is not
/// available.
pub fn total(structure: &Structure, input: &Input, files: &Files<'_>) -> Result<Output> {
    let force = input.mode == "FOR";
    if input.mode != "TOT" && !force {
        return Err(Error::Invalid(format!(
            "case.in2: mode {} is not available, only TOT, FOR, FERMI and QTL",
            input.mode
        )));
    }
    if force && files.spin_orbit.is_some() {
        return Err(Error::Invalid(
            "case.in2: forces (mode FOR) are not available with spin-orbit coupling".into(),
        ));
    }
    if !input.selection.trim().is_empty() {
        return Err(Error::Invalid(format!(
            "case.in2: the selection {} is not available",
            input.selection.trim()
        )));
    }
    let system = System::new(structure)?;
    let atoms = system.atoms.len();
    let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
    let band_list = bands::read(files.energy, atoms)?;
    let tetrahedra = tetrahedron::read(files.kgen, band_list.points())?;
    let other = match files.energy_other {
        Some(text) => Some(bands::read(text, atoms)?),
        None => None,
    };
    let paired = files.spin_orbit.is_some_and(|so| !so.polarized);
    let occupation = fermi::occupation_of_states(input, &band_list, other.as_ref(), &tetrahedra, paired)?;
    let basis = Basis::new(&lapw::input::read(files.in1, atoms)?)?;
    let (_, vsp) = read_spherical(files.vsp, &points)?;
    let geometry = Geometry::new(structure, &system)?;
    let shells = match files.density_matrix {
        Some(_) if files.spin_orbit.is_some() => {
            return Err(Error::Invalid(
                "the density matrix of lapw2 -orb is not available with spin-orbit coupling (the original uses lapwdm there)"
                    .into(),
            ))
        }
        Some(indm) => Some(density_matrix::shells(indm, atoms)?),
        None => None,
    };
    let orbital = match files.orbital.filter(|_| force) {
        Some(text) => lapw::orbital::Potential::read(text, atoms)?,
        None => None,
    };
    // the force of the valence states needs both files, as the original has it
    let (terms, potential) = match files
        .forces
        .filter(|(vns, nsh)| force && !nsh.is_empty() && vns.lines().count() > 2)
    {
        Some((vns, nsh)) => (
            Some(super::force::matrix_elements(nsh, atoms)?),
            read_nonspherical(vns, &points)?,
        ),
        None => (None, None),
    };
    let terms = terms.filter(|_| potential.is_some());
    let spheres = density::spheres(
        structure,
        &system,
        &geometry,
        &basis,
        input,
        &occupation,
        files.vector,
        files.complex,
        &vsp,
        files.threads,
        false,
        files.spin_orbit.as_ref(),
        terms.as_deref(),
        shells.as_deref(),
        orbital.as_ref(),
    )?;
    // the density matrices: symmetrized, for case.scf2 and for the file of their own
    let mut matrix_lines = vec![String::new(); atoms];
    let mut matrix_file = None;
    if let Some(all) = &spheres.density_matrices {
        let rotations = density_matrix::Rotations::new(structure, &geometry);
        let mut text = String::new();
        for (jatom, of_atom) in all.iter().enumerate() {
            for (l, raw) in of_atom {
                let m = rotations.symmetrized(*l, raw, &system.atoms[jatom].rotation, &geometry.fixing[jatom]);
                matrix_lines[jatom].push_str(&density_matrix::record(*l, &m));
                text.push_str(&density_matrix::file(jatom + 1, *l, &m));
            }
        }
        matrix_file = Some(text);
    }

    let mut scf = occupation.scf.clone();
    if basis.truncated {
        // The original writes this before the lines of the Fermi energy; the place does not matter to readers
        // of the file, which look for the labels.
        scf.insert_str(
            0,
            &format!(
                ":WARN    LMAX2 too small in lapw2 as compared to lapw1. Recompile with larger LMAX2 in module.F. LMAX2N truncated to{:3}\n",
                basis.lmax
            ),
        );
    }
    let mut share = (0.0, 0.0, 0, 0);
    for (jatom, c) in spheres.charges.iter().enumerate() {
        scf.push_str(&output::atom(
            jatom + 1,
            &structure.sites[jatom],
            &system.atoms[jatom],
            c,
            &matrix_lines[jatom],
        ));
        if c.derivative_share.0 > share.0 {
            share = (
                c.derivative_share.0,
                c.derivative_share.1,
                jatom + 1,
                c.derivative_share.2,
            );
        }
    }
    // with a broadening the original adds the entropy term of the Fermi routine to the sum that it prints
    let eigenvalue_sum = spheres.eigenvalue_sum + occupation.entropy_term;
    let (text, linearization) = output::summary(spheres.electrons, eigenvalue_sum, share);
    // the lines of the force follow the sum of the eigenvalues, before what the original says about QTL-B
    let cut = text.find("\n\n\n\n   QTL-B").map_or(text.len(), |i| i + 2);
    let (text, about_share) = text.split_at(cut);
    scf.push_str(text);
    let mut valence_force = None;
    if let (Some(sums), Some(potential)) = (&spheres.forces, &potential) {
        let sqfp = (4.0 * std::f64::consts::PI).sqrt();
        let mut gradient = Vec::with_capacity(atoms);
        for (jatom, c) in spheres.charges.iter().enumerate() {
            let r = &spheres.functions[jatom].r;
            // the spherical potential in the normalisation of the others, then those of case.vns in the order
            // of the file, which the original takes for the order of the harmonics of case.in2
            let mut vlm = vec![vsp[jatom]
                .iter()
                .zip(r)
                .map(|(v, r)| v * sqfp / r)
                .collect::<Vec<f64>>()];
            vlm.extend(potential[jatom].iter().map(|c| c.values.clone()));
            vlm.resize(c.lm.len().max(vlm.len()), vec![0.0; r.len()]);
            gradient.push(super::force::potential_gradient(
                &c.lm,
                r,
                system.atoms[jatom].dx,
                &vlm,
                &c.density,
            ));
        }
        let (values, lines) = super::force::valence(sums, &gradient);
        scf.push_str(&lines);
        valence_force = Some(values);
    }
    scf.push_str(about_share);
    if linearization != Linearization::Good {
        scf.push_str(&output::warning(share));
    }

    // The iteration number of the potential, columns 50 to 52 of its first line.
    let iteration = files
        .vsp
        .lines()
        .next()
        .and_then(|l| l.get(49..l.len().min(52)))
        .and_then(|t| t.trim().parse().ok())
        .unwrap_or(0);
    let mut text = output::density_head(iteration);
    for (jatom, c) in spheres.charges.iter().enumerate() {
        text.push_str(&output::density(jatom + 1, c));
    }
    let gmax = input
        .gmax
        .ok_or_else(|| Error::Invalid("case.in2 has no line with GMAX".into()))?;
    let stars = Stars::new(structure, &geometry, gmax, files.complex)?;
    let orbitals: usize = spheres.functions.first().map_or(0, |s| s.orbitals.iter().sum());
    let between = interstitial::density(
        &geometry,
        &stars,
        files.vector,
        atoms,
        files.complex,
        orbitals,
        &band_list,
        &occupation,
        input.emin,
        force,
    )?;
    text.push_str(&interstitial::text(&stars, &between.coefficients));
    let forces = match &between.kinetic {
        Some(sums) => {
            let (surface, lines) =
                super::force::surface(&system, &geometry, &stars, sums, between.scale, files.complex)?;
            scf.push_str(&lines);
            Some(super::force::Forces {
                valence: valence_force,
                surface,
            })
        }
        None => None,
    };
    Ok(Output {
        scf,
        density: text,
        electrons: spheres.electrons,
        eigenvalue_sum,
        charges: spheres.charges.iter().map(|c| c.total).collect(),
        linearization,
        derivative_share: share.0,
        occupation,
        forces,
        density_matrix: matrix_file,
    })
}
