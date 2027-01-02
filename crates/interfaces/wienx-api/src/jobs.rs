//! Calculations as jobs: what the interface may ask for, turned into the options of the engine.
//!
//! Nothing is computed here. The request is checked, the settings become the command-line options of
//! `wienx init` and `wienx scf`, and `wienx-jobs` runs the engine in a process of its own.

use serde::Deserialize;
use serde_json::{json, Value};
use wienx_jobs::{Job, Manager, Post, Progress, Request};

/// Most text of a log or file that one answer carries.
pub const TEXT_LIMIT: u64 = 256 << 10;

/// The choices of a calculation that the interface offers. Everything else is as WIEN2k chooses it.
/// The radius of the sphere of one inequivalent atom, given by hand.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SphereRadius {
    /// The number of the inequivalent atom in the struct file the initialisation works on (after the symmetry
    /// search, if there is one), from 1: as `POST /jobs/spheres` lists the atoms.
    pub atom: u32,
    /// The element of that atom. The engine refuses radii whose elements are not those of the atoms numbered:
    /// they were given for another structure.
    pub element: String,
    /// The radius in bohr, as a decimal number, 0.3 to 5.
    pub radius: String,
}

#[derive(Debug, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CalculationSettings {
    /// The precision setting of the initialisation, 0 to 3 (default 1).
    #[serde(default)]
    pub precision: Option<u8>,
    /// Number of k-points in the whole Brillouin zone; without it the mesh follows from the precision.
    #[serde(default)]
    pub kpoints: Option<u32>,
    /// The k-mesh by its divisions along the three reciprocal lattice vectors of the cell the calculation
    /// runs in (`init_lapw -numk 0 N1 N2 N3`), each 1 to 200; not together with `kpoints`. Divisions that the
    /// symmetry of the lattice does not allow (unequal ones along equivalent vectors) are refused by the engine.
    #[serde(default)]
    pub kmesh: Option<[u32; 3]>,
    /// Whether the mesh is shifted off the centre of the zone where the symmetry allows it (the default, as
    /// `init_lapw`); `false`: the mesh contains the centre (`-nokshift`).
    #[serde(default)]
    pub kmesh_shift: Option<bool>,
    /// Exchange-correlation functional: `PBE` (default), `LDA` or `PBESOL`.
    #[serde(default)]
    pub functional: Option<String>,
    /// RKmax, as a decimal number; without it the initialisation chooses.
    #[serde(default)]
    pub rkmax: Option<String>,
    /// Broadening of the occupation by a Fermi function in Ry (`TEMP` in `case.in2`), above 0 and at most
    /// 0.02; without it the tetrahedron method is used (but for a two-dimensional k-mesh, see the engine).
    #[serde(default)]
    pub broadening: Option<String>,
    /// Limit of the energy test in Ry (default 0.0001).
    #[serde(default)]
    pub energy_limit: Option<String>,
    /// Limit of the charge test in electrons; without it the charge is not tested.
    #[serde(default)]
    pub charge_limit: Option<String>,
    /// Largest number of iterations (default 40).
    #[serde(default)]
    pub max_iterations: Option<u32>,
    /// A spin-polarized calculation (collinear), as `init_lapw -sp` and `runsp_lapw`: every atom starts with
    /// the moment of its free atom, all in the same direction (default: without spin polarization).
    #[serde(default)]
    pub spin_polarized: bool,
    /// The moment each atom starts with, for an antiferromagnetic start: one letter for each inequivalent atom
    /// in the order of the struct file the initialisation works on, `u` (up), `d` (down) or `n` (none), as the
    /// answers to `instgen_lapw -ask`. Only with `spin_polarized`; without it all moments are up.
    #[serde(default)]
    pub moments: Option<String>,
    /// The spin moment of the cell in Bohr magnetons that the cycle keeps fixed, as a decimal number, 0 and
    /// negative values included (`runfsm_lapw -m`, `wienx scf -fsm`): each spin gets a Fermi energy of its
    /// own. Only with `spin_polarized`.
    #[serde(default)]
    pub fixed_moment: Option<String>,
    /// For an antiferromagnet whose spin down follows from spin up by a symmetry operation of the structure
    /// without moments (`afminput` and `runafm_lapw`; `wienx afminput`, `wienx scf -afm`): that operation, in
    /// the coordinates of the struct file the initialisation works on. A translation `X,Y,Z` in fractions of
    /// the lattice constants (`0.5,0.5,0.5`), or three rows of a rotation in whole numbers and a translation,
    /// `R R R T; R R R T; R R R T`, or the word `auto`: the engine then looks for the operation itself, from
    /// the structure and the starting densities of the two spins. Only with `spin_polarized` and `moments` that name atoms up and down, and
    /// not with `fixed_moment`. The programs then run for spin up only.
    #[serde(default)]
    pub spin_operation: Option<String>,
    /// Set the sphere radii from the distances to the nearest neighbours before the initialisation, as
    /// `setrmt_lapw` does (default: the radii of the struct file are used).
    #[serde(default)]
    pub set_radii: bool,
    /// Sphere radii given by hand for single inequivalent atoms, written into the struct file after the
    /// symmetry search and after `set_radii`; the other atoms keep theirs. Not with `radius_reduction`.
    /// Spheres that overlap end the calculation in its initialisation: no radius is changed for the user.
    #[serde(default)]
    pub radii: Option<Vec<SphereRadius>>,
    /// The factor that nn is run with (as `x nn` of WIEN2k asks for it): neighbours are listed up to this many
    /// times the nearest distance, 1 to 10 (default 2). Giving it also has the spheres checked against their
    /// neighbours before the symmetry is set up, and the result recorded with the calculation.
    #[serde(default)]
    pub nn_factor: Option<String>,
    /// Find the space group, the conventional cell and the equivalent atoms first, as `x sgroup` does and
    /// with its struct file (default: yes for the structure of the project, no for a struct file).
    #[serde(default)]
    pub find_symmetry: Option<bool>,
    /// For structures whose positions are rounded (1/3 given as 0.3333): the symmetry is found with this
    /// tolerance, a decimal number between 0.00001 and 0.01, and positions and cell are made exact for it
    /// before anything else (not a step of WIEN2k). Only where the symmetry is looked for.
    #[serde(default)]
    pub symmetry_tolerance: Option<String>,
    /// After a cycle that converged also the band structure along a path through the Brillouin zone
    /// (`wienx bands`: `lapw1` on the k-points of the path and `spaghetti`).
    #[serde(default)]
    pub band_structure: bool,
    /// The corners of the path, as `wienx kpath -corners` takes them: `NAME x y z` separated by commas, `|`
    /// where the path jumps. Without it the usual path of the lattice, which exists for every lattice of
    /// WIEN2k. Only with `band_structure`.
    #[serde(default)]
    pub band_path: Option<String>,
    /// About how many k-points the path has, 10 to 2000 (default 100). Only with `band_structure`.
    #[serde(default)]
    pub band_points: Option<u32>,
    /// The inequivalent atom, counted from one in the order of the struct file the calculation works on,
    /// whose partial charge weights the bands ("fat bands": `lapw2 -band` on the path). Only with
    /// `band_structure`.
    #[serde(default)]
    pub band_weight_atom: Option<u32>,
    /// Which part of the charge of that atom: `total` (default), `s`, `p`, `d` or `f`. Only with
    /// `band_weight_atom`.
    #[serde(default)]
    pub band_weight_part: Option<String>,
    /// After a cycle that converged also the densities of states (`wienx dos`: `lapw2 -qtl` and `tetra`): the
    /// total and the total, s, p and d parts of every atom, from the k-mesh of the cycle.
    #[serde(default)]
    pub density_of_states: bool,
    /// k-points in the whole Brillouin zone of a mesh for the densities of states alone (`wienx dos -numk`),
    /// 1 to 1000000; without it the mesh of the cycle. Only with `density_of_states`.
    #[serde(default)]
    pub dos_kpoints: Option<u64>,
    /// After a cycle that converged also the optical spectra (`wienx optics`): the dielectric function from the
    /// transitions between the bands on a dense k-mesh of their own, with conductivity, absorption, loss
    /// function, refraction and reflectivity. Needs `optics_kpoints`.
    #[serde(default)]
    pub optical_spectra: bool,
    /// k-points in the whole Brillouin zone of the mesh of the optical spectra, 10 to 1000000. Nothing is
    /// assumed for it.
    #[serde(default)]
    pub optics_kpoints: Option<u64>,
    /// The states are taken up to this many Ry above the Fermi energy, 0.5 to 50 (default 4): so far the
    /// spectra are complete.
    #[serde(default)]
    pub optics_above_fermi_ry: Option<f64>,
    /// Lorentzian broadening of the spectra in eV, 0 to 5 (default 0.1, as the template of `kram`).
    #[serde(default)]
    pub optics_broadening_ev: Option<f64>,
    /// Shift of the transitions to higher energies in eV, 0 to 20 (scissors operator; default none). Not for a
    /// metal.
    #[serde(default)]
    pub optics_shift_ev: Option<f64>,
    /// Damping of the Drude term of a metal in eV, 0.001 to 5. With it the electrons at the Fermi energy are
    /// added to the spectra with the calculated plasma frequency; without it the spectra hold the transitions
    /// between the bands only. Not calculated: a number of the user. For an insulator the engine refuses it.
    #[serde(default)]
    pub optics_drude_ev: Option<f64>,
    /// The transitions are summed on a mesh this many times finer along each reciprocal vector than the
    /// k-points of the spectra, 2 to 15, with the bands and matrix elements between them from k·p
    /// (`wienx optics -finer`). Without it they are summed on those k-points themselves.
    #[serde(default)]
    pub optics_finer: Option<u32>,
    /// Sphere radii from `setrmt` reduced by this many per cent below touching spheres, a decimal number from
    /// 0 to 50 (`init_lapw -red`). A series of volumes needs spheres that do not overlap at its smallest
    /// volume.
    #[serde(default)]
    pub radius_reduction: Option<String>,
    /// With it the calculation is a series of volumes and the fit of the equation of state
    /// (`wienx calculate -volumes`), not one cycle.
    #[serde(default)]
    pub volume_optimization: Option<VolumeOptimization>,
    /// With it the calculation is a series of ratios c/a at constant volume and the polynomial fit of its
    /// energies (`wienx calculate -coa`), for hexagonal, rhombohedral and tetragonal lattices. Together with
    /// `volume_optimization`: every volume at every ratio, with a harmonic surface in a and c fitted to the
    /// energies (`wienx calculate -volumes … -coa …`).
    #[serde(default)]
    pub shape_optimization: Option<ShapeOptimization>,
    /// With it the atomic positions are optimized until the forces are below a threshold
    /// (`wienx calculate -positions`); together with `volume_optimization` at every volume of the series.
    #[serde(default)]
    pub position_optimization: Option<PositionOptimization>,
    /// With it the shells named get an orbital potential (LDA+U, `wienx calculate -hubbard`). The calculation
    /// must be spin-polarized.
    #[serde(default)]
    pub hubbard: Option<Hubbard>,
    /// With it the calculation is one of phonons by finite displacements (`wienx calculate -phonons`), not
    /// one cycle. Needs Phonopy on the machine.
    #[serde(default)]
    pub phonons: Option<Phonons>,
}

/// Phonons by finite displacements: Phonopy names the displaced supercells, the engine calculates the
/// forces in each, Phonopy makes dispersion, density of states and thermal properties from them.
#[derive(Clone, Debug, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Phonons {
    /// How many cells the supercell has along the three vectors the positions of the struct file refer to
    /// (the conventional cell; the rhombohedral one for an R lattice): each 1 to 6.
    pub supercell: [u32; 3],
    /// The length of a displacement in Å: 0.001 to 0.2 (default 0.01, that of Phonopy).
    #[serde(default)]
    pub displacement_angstrom: Option<f64>,
    /// The q-mesh of density of states and thermal properties: each 1 to 60 (default 16).
    #[serde(default)]
    pub q_mesh: Option<[u32; 3]>,
    /// The highest temperature of the thermal properties in K: 10 to 5000 (default 1000).
    #[serde(default)]
    pub max_temperature: Option<f64>,
    /// How many displaced cells are calculated at the same time, 1 to 16 (default 1): each in a directory
    /// of its own, with its part of the threads of the job; the memory is that of so many cycles. The results
    /// do not depend on it. It holds for the displaced supercells and for the displaced unit cells of Born
    /// charges and Raman activities.
    #[serde(default)]
    pub cells_at_once: Option<u32>,
    /// With it the Born effective charges are calculated as well (`-born`).
    #[serde(default)]
    pub born_charges: Option<BornCharges>,
    /// With it the Raman activities of the modes at the zone centre are calculated as well (`-raman`).
    #[serde(default)]
    pub raman: Option<RamanActivities>,
}

/// Raman activities of an insulator far from resonance: the dielectric tensor of the electrons of the unit cell
/// with every independent atom moved forth and back, differentiated by the displacement.
#[derive(Clone, Debug, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct RamanActivities {
    /// The k-points of the dielectric tensor of every displaced cell in the whole zone, 10 to 1000000. No
    /// default: the derivative converges slowly with them.
    pub k_points: u32,
    /// The states are taken up to this many Ry above the Fermi energy, 0.5 to 50; 4 if it is missing.
    #[serde(default)]
    pub above_fermi_ry: Option<f64>,
    /// The transitions are summed on a mesh this many times finer along each reciprocal vector, 2 to 15, with
    /// the bands between the k-points from k·p (`-raman-finer`).
    #[serde(default)]
    pub finer: Option<u32>,
}

/// Born effective charges of an insulator from Berry phases: the unit cell with every independent atom moved
/// forth and back.
#[derive(Clone, Debug, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct BornCharges {
    /// The k-points of the Berry phases along the reciprocal vectors of the cell that the positions refer to:
    /// each 1 to 24.
    pub k_mesh: [u32; 3],
    /// The dielectric tensor of the electrons as it is given: one number, the three of the diagonal, or the
    /// nine of the symmetric tensor row by row (Cartesian). With it, or with a calculated one, the longitudinal
    /// modes are split from the transverse ones; without either the charges are reported and the frequencies
    /// stay unsplit.
    #[serde(default)]
    pub dielectric: Option<Vec<f64>>,
    /// The dielectric tensor of the electrons is calculated instead (`-epsilon calculated`): independent
    /// particles in the bands of the functional. Not together with `dielectric`.
    #[serde(default)]
    pub dielectric_calculated: Option<CalculatedDielectric>,
}

/// How the dielectric tensor of the electrons is calculated.
#[derive(Clone, Debug, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct CalculatedDielectric {
    /// The k-points in the whole zone, 10 to 1000000; 5000 if it is missing.
    #[serde(default)]
    pub k_points: Option<u32>,
    /// The states are taken up to this many Ry above the Fermi energy, 0.5 to 50; 4 if it is missing.
    #[serde(default)]
    pub above_fermi_ry: Option<f64>,
}

/// The options `-phonons …` of `wienx calculate` for a phonon calculation.
///
/// # Errors
/// A message for the first value out of range, or if the calculation is one that phonons are not available
/// for.
pub fn phonon_options(settings: Option<&CalculationSettings>) -> Result<Option<Vec<String>>, String> {
    let Some((s, p)) = settings.and_then(|s| s.phonons.as_ref().map(|p| (s, p))) else {
        return Ok(None);
    };
    let not_with = [
        (s.volume_optimization.is_some(), "a volume optimization"),
        (s.shape_optimization.is_some(), "an optimization of c/a"),
        (
            s.position_optimization.is_some(),
            "an optimization of positions (optimize first, then calculate the phonons of the result)",
        ),
        (
            s.hubbard
                .as_ref()
                .is_some_and(|h| h.shells.iter().any(|shell| shell.atom.is_some())),
            "a shell of Hubbard U named by the number of an atom (the inequivalent atoms of a displaced supercell \
             are not those of the cell: name the element)",
        ),
        (
            s.spin_operation.is_some() || s.fixed_moment.is_some(),
            "an operation between the spins or a fixed spin moment (the forces are not validated for them)",
        ),
        (
            s.moments.is_some(),
            "starting moments atom by atom (the atoms of a supercell are not those of the unit cell)",
        ),
        (
            s.band_structure || s.density_of_states,
            "a band structure or densities of states (the calculation ends in a displaced supercell)",
        ),
    ];
    if let Some((_, what)) = not_with.iter().find(|n| n.0) {
        return Err(format!("phonons do not go with {what}"));
    }
    let join = |n: [u32; 3]| n.map(|x| x.to_string()).join(",");
    if !p.supercell.iter().all(|n| (1..=6).contains(n)) {
        return Err(format!(
            "the supercell has 1 to 6 cells along every axis, got {}",
            join(p.supercell)
        ));
    }
    let mut out = vec!["-phonons".to_string(), join(p.supercell)];
    match p.displacement_angstrom {
        None => {}
        Some(d) if (0.001..=0.2).contains(&d) => out.extend(["-displacement".to_string(), d.to_string()]),
        Some(d) => return Err(format!("the displacement must be between 0.001 and 0.2 Å, got {d}")),
    }
    match p.q_mesh {
        None => {}
        Some(m) if m.iter().all(|n| (1..=60).contains(n)) => out.extend(["-qmesh".to_string(), join(m)]),
        Some(m) => {
            return Err(format!(
                "the q-mesh has 1 to 60 points along every axis, got {}",
                join(m)
            ))
        }
    }
    match p.max_temperature {
        None => {}
        Some(t) if (10.0..=5000.0).contains(&t) => out.extend(["-tmax".to_string(), t.to_string()]),
        Some(t) => {
            return Err(format!(
                "the highest temperature must be between 10 and 5000 K, got {t}"
            ))
        }
    }
    match p.cells_at_once {
        None | Some(1) => {}
        Some(n @ 2..=16) => out.extend(["-at-once".to_string(), n.to_string()]),
        Some(n) => {
            return Err(format!(
                "the displaced cells calculated at the same time must be 1 to 16, got {n}"
            ))
        }
    }
    if let Some(born) = &p.born_charges {
        if !born.k_mesh.iter().all(|n| (1..=24).contains(n)) {
            return Err(format!(
                "the k-mesh of the Born charges has 1 to 24 points along every axis, got {}",
                join(born.k_mesh)
            ));
        }
        out.extend(["-born".to_string(), join(born.k_mesh)]);
        if let Some(calculated) = &born.dielectric_calculated {
            if born.dielectric.is_some() {
                return Err(
                    "the dielectric tensor of the electrons is either given or calculated, not both".to_string(),
                );
            }
            out.extend(["-epsilon".to_string(), "calculated".to_string()]);
            if let Some(n) = calculated.k_points {
                if !(10..=1_000_000).contains(&n) {
                    return Err(format!(
                        "the k-points of the dielectric tensor are 10 to 1000000 in the whole zone, got {n}"
                    ));
                }
                out.extend(["-epsilon-k".to_string(), n.to_string()]);
            }
            if let Some(e) = calculated.above_fermi_ry {
                if !(0.5..=50.0).contains(&e) {
                    return Err(format!(
                        "the states of the dielectric tensor are taken up to 0.5 to 50 Ry above the Fermi energy, \
                         got {e}"
                    ));
                }
                out.extend(["-epsilon-de".to_string(), e.to_string()]);
            }
        }
        if let Some(e) = &born.dielectric {
            let diagonal: &[usize] = match e.len() {
                1 => &[0],
                3 => &[0, 1, 2],
                9 => &[0, 4, 8],
                _ => &[],
            };
            let symmetric = e.len() != 9
                || [(1, 3), (2, 6), (5, 7)]
                    .iter()
                    .all(|(a, b)| (e[*a] - e[*b]).abs() < 1e-9);
            if diagonal.is_empty()
                || !symmetric
                || !e.iter().all(|x| x.is_finite())
                || !diagonal.iter().all(|i| (1.0..=1000.0).contains(&e[*i]))
            {
                return Err(
                    "the dielectric tensor of the electrons is one number, the three of the diagonal or the nine \
                     of the symmetric tensor, on the diagonal from 1 to 1000"
                        .to_string(),
                );
            }
            out.extend([
                "-epsilon".to_string(),
                e.iter().map(f64::to_string).collect::<Vec<_>>().join(","),
            ]);
        }
    }
    if let Some(raman) = &p.raman {
        if !(10..=1_000_000).contains(&raman.k_points) {
            return Err(format!(
                "the k-points of the Raman activities are 10 to 1000000 in the whole zone, got {}",
                raman.k_points
            ));
        }
        out.extend(["-raman".to_string(), raman.k_points.to_string()]);
        if let Some(e) = raman.above_fermi_ry {
            if !(0.5..=50.0).contains(&e) {
                return Err(format!(
                    "the states of the Raman activities are taken up to 0.5 to 50 Ry above the Fermi energy, got {e}"
                ));
            }
            out.extend(["-raman-de".to_string(), e.to_string()]);
        }
        if let Some(m) = raman.finer {
            if !(2..=15).contains(&m) {
                return Err(format!(
                    "the finer mesh of the Raman activities is 2 to 15 times finer than the k-points, got {m}"
                ));
            }
            out.extend(["-raman-finer".to_string(), m.to_string()]);
        }
    }
    Ok(Some(out))
}

/// Hubbard U: an orbital potential on correlated shells, made from their density matrices in every iteration.
/// No value of U or J is assumed: every shell is given with its own.
#[derive(Clone, Debug, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Hubbard {
    /// How the part of the interaction that the functional already holds is taken off: `fll` (fully localized
    /// limit, the default; WIEN2k calls it SIC), `amf` (around the mean field) or `hmf` (mean field Hubbard).
    #[serde(default)]
    pub double_counting: Option<String>,
    /// At least one shell.
    pub shells: Vec<HubbardShell>,
}

/// One shell with an orbital potential: named by `element` (every inequivalent atom of the element) or by
/// `atom` (one inequivalent atom, counted from one in the order of the struct file the calculation works on).
#[derive(Clone, Debug, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct HubbardShell {
    #[serde(default)]
    pub element: Option<String>,
    #[serde(default)]
    pub atom: Option<u32>,
    /// `d` or `f`: the shells WIEN2k has the Slater integrals of.
    pub shell: String,
    /// U in eV: above 0, at most 30.
    pub u_ev: f64,
    /// J in eV: 0 (default) to U. With J = 0 the potential is the one of U alone ("U effective").
    #[serde(default)]
    pub j_ev: Option<f64>,
}

/// The options `-hubbard …` and `-dc …` of `wienx calculate` for an orbital potential.
///
/// # Errors
/// A message for the first value that cannot be, or if the calculation is one the orbital potential is not
/// available for (not spin-polarized, an operation between the spins, a fixed spin moment).
pub fn hubbard_options(settings: Option<&CalculationSettings>) -> Result<Option<Vec<String>>, String> {
    let Some((s, h)) = settings.and_then(|s| s.hubbard.as_ref().map(|h| (s, h))) else {
        return Ok(None);
    };
    if !s.spin_polarized {
        return Err("Hubbard U needs a spin-polarized calculation: the orbital potential is made for each spin".into());
    }
    if s.spin_operation.is_some() || s.fixed_moment.is_some() {
        return Err(
            "Hubbard U does not go with an operation between the spins or a fixed spin moment yet: those parts of \
             the orbital potential are not migrated"
                .into(),
        );
    }
    let scheme = match h.double_counting.as_deref() {
        None => "fll",
        Some(m @ ("fll" | "amf" | "hmf")) => m,
        Some(other) => return Err(format!("the double counting is fll, amf or hmf, got '{other}'")),
    };
    if h.shells.is_empty() {
        return Err("Hubbard U needs at least one shell".into());
    }
    let mut words: Vec<String> = Vec::new();
    let mut seen: Vec<(String, &str)> = Vec::new();
    for shell in &h.shells {
        let atom = match (&shell.element, shell.atom) {
            (Some(e), None) if !e.is_empty() && e.len() <= 2 && e.chars().all(|c| c.is_ascii_alphabetic()) => e.clone(),
            (Some(e), None) => return Err(format!("'{e}' is not the symbol of an element")),
            (None, Some(0)) => return Err("the atoms of Hubbard U are counted from one".into()),
            (None, Some(n)) => n.to_string(),
            _ => {
                return Err(
                    "a shell of Hubbard U is named by an element or by the number of an atom, one of them".into(),
                )
            }
        };
        if !matches!(shell.shell.as_str(), "d" | "f") {
            return Err(format!("the shell of Hubbard U is d or f, got '{}'", shell.shell));
        }
        let (u, j) = (shell.u_ev, shell.j_ev.unwrap_or(0.0));
        if !(u > 0.0 && u <= 30.0) {
            return Err(format!("U must be above 0 and at most 30 eV, got {u}"));
        }
        if !(0.0..=u).contains(&j) {
            return Err(format!("J must be between 0 and U = {u} eV, got {j}"));
        }
        let key = (atom.to_ascii_lowercase(), shell.shell.as_str());
        if seen.contains(&key) {
            return Err(format!("the shell {} of {atom} is given twice", shell.shell));
        }
        seen.push(key);
        words.push(format!("{atom}:{}:{u}:{j}", shell.shell));
    }
    Ok(Some(vec![
        "-hubbard".to_string(),
        words.join(";"),
        "-dc".to_string(),
        scheme.to_string(),
    ]))
}

/// One mRy/bohr in eV/Å (1 Ry = 13.605693123 eV, 1 bohr = 0.529177210903 Å).
pub const EV_ANGSTROM_PER_MRY_BOHR: f64 = 0.025_711_034;

/// An optimization of the atomic positions at fixed cell: cycles with total forces, and between them steps
/// of the atoms along the forces. The symmetry of the structure is kept.
#[derive(Clone, Debug, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct PositionOptimization {
    /// How the steps are chosen: `bfgs` (default), `lbfgs` or `cg` (conjugate gradients).
    #[serde(default)]
    pub method: Option<String>,
    /// The positions count as optimized when the largest force on an atom that may move is below this, in
    /// eV/Å: 0.001 to 1 (default 0.05, which is 1.94 mRy/bohr). It is a test of its own, next to those of the
    /// cycle for energy and charge.
    #[serde(default)]
    pub force_threshold_ev_angstrom: Option<f64>,
    /// The largest number of geometries: 1 to 500 (default 40).
    #[serde(default)]
    pub max_steps: Option<u32>,
    /// The farthest an atom may move in one step, in bohr: 0.01 to 1 (default 0.2).
    #[serde(default)]
    pub max_displacement_bohr: Option<f64>,
    /// Inequivalent atoms that stay where they are, counted from one in the order of the struct file the
    /// calculation works on (where the symmetry is looked for first, that order can differ from the one of
    /// the structure given).
    #[serde(default)]
    pub fixed_atoms: Vec<u32>,
    /// A layer whose atoms stay where they are: the lower and the upper coordinate z of the struct file, 0 to
    /// 1. Every set of equivalent atoms with an atom in it is held.
    #[serde(default)]
    pub fixed_layer: Option<[f64; 2]>,
}

/// The options `-positions …` of `wienx calculate` for an optimization of the atomic positions.
///
/// # Errors
/// A message for the first value out of range, or if the calculation is one the forces are not validated for
/// (an operation between the spins, a fixed spin moment).
pub fn position_options(settings: Option<&CalculationSettings>) -> Result<Option<Vec<String>>, String> {
    let Some((s, p)) = settings.and_then(|s| s.position_optimization.as_ref().map(|p| (s, p))) else {
        return Ok(None);
    };
    if s.spin_operation.is_some() || s.fixed_moment.is_some() {
        return Err(
            "the atomic positions are not optimized with an operation between the spins or a fixed spin moment yet"
                .into(),
        );
    }
    let method = match p.method.as_deref() {
        None => "bfgs",
        Some(m @ ("bfgs" | "lbfgs" | "cg")) => m,
        Some(other) => return Err(format!("the method is bfgs, lbfgs or cg, got '{other}'")),
    };
    let threshold = p.force_threshold_ev_angstrom.unwrap_or(0.05);
    if !(0.001..=1.0).contains(&threshold) {
        return Err(format!(
            "the force threshold must be between 0.001 and 1 eV/Å, got {threshold}"
        ));
    }
    let mut out = vec![
        "-positions".to_string(),
        method.to_string(),
        "-fmax".to_string(),
        format!("{:.4}", threshold / EV_ANGSTROM_PER_MRY_BOHR),
    ];
    match p.max_steps {
        None => {}
        Some(n @ 1..=500) => out.extend(["-steps".to_string(), n.to_string()]),
        Some(n) => return Err(format!("the number of geometries is 1 to 500, got {n}")),
    }
    match p.max_displacement_bohr {
        None => {}
        Some(d) if (0.01..=1.0).contains(&d) => out.extend(["-maxstep".to_string(), d.to_string()]),
        Some(d) => return Err(format!("the largest step must be between 0.01 and 1 bohr, got {d}")),
    }
    if !p.fixed_atoms.is_empty() {
        if p.fixed_atoms.contains(&0) {
            return Err("the fixed atoms are counted from one".into());
        }
        let mut atoms = p.fixed_atoms.clone();
        atoms.sort_unstable();
        atoms.dedup();
        out.extend([
            "-fix".to_string(),
            atoms.iter().map(u32::to_string).collect::<Vec<_>>().join(","),
        ]);
    }
    if let Some([low, high]) = p.fixed_layer {
        if !((0.0..=1.0).contains(&low) && (0.0..=1.0).contains(&high) && low <= high) {
            return Err(format!(
                "the fixed layer needs two coordinates z between 0 and 1, the lower first, got {low} and {high}"
            ));
        }
        out.extend(["-fixz".to_string(), format!("{low},{high}")]);
    }
    Ok(Some(out))
}

/// A series of volumes around the volume of the structure, at constant ratios a:b:c, and the Birch-Murnaghan
/// fit of its energies.
#[derive(Clone, Debug, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct VolumeOptimization {
    /// The series runs from this many per cent below the volume of the structure to as many above: 0.5 to 30.
    pub range_percent: f64,
    /// Number of volumes, evenly spaced over the range: 4 to 21 (3 to 21 for the second order).
    pub points: u32,
    /// Order of the Birch-Murnaghan form, 2 (B' = 4) or 3 (default).
    #[serde(default)]
    pub order: Option<u8>,
    /// How many calculations at the fitted minimum may follow the series: 0 to 5 (default 1).
    #[serde(default)]
    pub refinements: Option<u32>,
    /// The minimum counts as found when it lies within this many per cent of the volume calculated last:
    /// 0.01 to 5 (default 0.1).
    #[serde(default)]
    pub tolerance_percent: Option<f64>,
}

/// A series of ratios c/a around that of the structure, at constant volume with b = a, and the polynomial
/// fit of its energies.
#[derive(Clone, Debug, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ShapeOptimization {
    /// The series runs from this many per cent below the ratio c/a of the structure to as many above: 0.5
    /// to 15.
    pub range_percent: f64,
    /// Number of ratios, evenly spaced over the range: 3 to 21. The polynomial has the degree 4, or the
    /// number of ratios less one if that is smaller.
    pub points: u32,
    /// How many calculations at the fitted minimum may follow the series: 0 to 5 (default 1).
    #[serde(default)]
    pub refinements: Option<u32>,
    /// The minimum counts as found when it lies within this many per cent of the ratio calculated last:
    /// 0.01 to 5 (default 0.1).
    #[serde(default)]
    pub tolerance_percent: Option<f64>,
    /// Which ratio is varied: "c/a" (default; with b = a where a and b are the same, at the b/a given
    /// where they differ) or "b/a" (at the c/a given, for lattices with a and b different).
    #[serde(default)]
    pub ratio: Option<String>,
}

/// The options `-coa …` or `-boa …` of `wienx calculate` for a series of ratios.
fn shape_options(s: &CalculationSettings, v: &ShapeOptimization) -> Result<Vec<String>, String> {
    if s.spin_operation.is_some() {
        return Err("a series of ratios does not go with an operation between the spins yet".into());
    }
    let (option, label) = match v.ratio.as_deref() {
        None | Some("c/a") => ("-coa", "c/a"),
        Some("b/a") => ("-boa", "b/a"),
        Some(other) => return Err(format!("the ratio to vary is c/a or b/a, got {other}")),
    };
    if !(0.5..=15.0).contains(&v.range_percent) {
        return Err(format!(
            "the range of {label} must be between 0.5 and 15 per cent, got {}",
            v.range_percent
        ));
    }
    if !(3..=21).contains(&v.points) {
        return Err(format!(
            "the number of ratios must be between 3 and 21, got {}",
            v.points
        ));
    }
    let changes: Vec<f64> = (0..v.points)
        .map(|n| -v.range_percent + 2.0 * v.range_percent * f64::from(n) / f64::from(v.points - 1))
        .map(|c| (c * 100.0).round() / 100.0 + 0.0)
        .collect();
    if changes.windows(2).any(|w| w[1] - w[0] < 0.005) {
        return Err("the ratios lie closer than 0.01 per cent: fewer ratios or a wider range".into());
    }
    let mut out = vec![
        option.to_string(),
        changes.iter().map(f64::to_string).collect::<Vec<_>>().join(","),
    ];
    match v.refinements {
        None => {}
        Some(n @ 0..=5) => out.extend(["-refine".to_string(), n.to_string()]),
        Some(n) => return Err(format!("the refinements are 0 to 5, got {n}")),
    }
    match v.tolerance_percent {
        None => {}
        Some(t) if (0.01..=5.0).contains(&t) => out.extend(["-ctol".to_string(), t.to_string()]),
        Some(t) => {
            return Err(format!(
                "the tolerance of {label} must be between 0.01 and 5 per cent, got {t}"
            ))
        }
    }
    Ok(out)
}

/// The options `-volumes … -coa …` of `wienx calculate` for a grid: every volume at every ratio c/a, with a
/// harmonic surface fitted to the energies.
fn grid_options(
    s: &CalculationSettings,
    volumes: &VolumeOptimization,
    ratios: &ShapeOptimization,
) -> Result<Vec<String>, String> {
    if s.spin_operation.is_some() {
        return Err("a series of volumes and ratios does not go with an operation between the spins yet".into());
    }
    if volumes.order.is_some() {
        return Err(
            "the order of the Birch-Murnaghan form does not apply to volumes and ratios together: their \
             energies are fitted with a harmonic surface in a and c"
                .into(),
        );
    }
    if !matches!(ratios.ratio.as_deref(), None | Some("c/a")) {
        return Err(
            "every volume at every ratio is available for c/a only (with b = a): b/a is varied in a series of \
             its own"
                .into(),
        );
    }
    if !(0.5..=15.0).contains(&volumes.range_percent) || !(0.5..=15.0).contains(&ratios.range_percent) {
        return Err(format!(
            "on a grid the ranges of the volume and of c/a must be between 0.5 and 15 per cent (the surface is \
             harmonic), got {} and {}",
            volumes.range_percent, ratios.range_percent
        ));
    }
    if !(3..=9).contains(&volumes.points) || !(3..=9).contains(&ratios.points) {
        return Err(format!(
            "on a grid the numbers of volumes and of ratios must be between 3 and 9 each, got {} and {}",
            volumes.points, ratios.points
        ));
    }
    let spread = |range: f64, points: u32| -> Vec<f64> {
        (0..points)
            .map(|n| -range + 2.0 * range * f64::from(n) / f64::from(points - 1))
            .map(|c| (c * 100.0).round() / 100.0 + 0.0)
            .collect()
    };
    let list = |changes: Vec<f64>| changes.iter().map(f64::to_string).collect::<Vec<_>>().join(",");
    let mut out = vec![
        "-volumes".to_string(),
        list(spread(volumes.range_percent, volumes.points)),
        "-coa".to_string(),
        list(spread(ratios.range_percent, ratios.points)),
    ];
    match (volumes.refinements, ratios.refinements) {
        (Some(a), Some(b)) if a != b => {
            return Err(format!(
                "the refinements of the grid are given twice and differ: {a} with the volumes, {b} with the ratios"
            ))
        }
        (Some(n @ 0..=5), _) | (None, Some(n @ 0..=5)) => out.extend(["-refine".to_string(), n.to_string()]),
        (None, None) => {}
        (Some(n), _) | (None, Some(n)) => return Err(format!("the refinements are 0 to 5, got {n}")),
    }
    for (option, tolerance, what) in [
        ("-vtol", volumes.tolerance_percent, "the volume"),
        ("-ctol", ratios.tolerance_percent, "c/a"),
    ] {
        match tolerance {
            None => {}
            Some(t) if (0.01..=5.0).contains(&t) => out.extend([option.to_string(), t.to_string()]),
            Some(t) => {
                return Err(format!(
                    "the tolerance of {what} must be between 0.01 and 5 per cent, got {t}"
                ))
            }
        }
    }
    Ok(out)
}

/// The options of `wienx calculate` for a series: `-volumes …` for one of volumes, `-coa …` for one of
/// ratios c/a, both for a grid of every volume at every ratio.
///
/// # Errors
/// A message for the first value out of range, if both series are asked for, or if the calculation is an
/// antiferromagnetic one with an operation between the spins (the series is not validated for it).
pub fn volume_options(settings: Option<&CalculationSettings>) -> Result<Option<Vec<String>>, String> {
    if let Some((s, v)) = settings.and_then(|s| s.shape_optimization.as_ref().map(|v| (s, v))) {
        return match &s.volume_optimization {
            Some(volumes) => grid_options(s, volumes, v).map(Some),
            None => shape_options(s, v).map(Some),
        };
    }
    let Some((s, v)) = settings.and_then(|s| s.volume_optimization.as_ref().map(|v| (s, v))) else {
        return Ok(None);
    };
    if s.spin_operation.is_some() {
        return Err("a series of volumes does not go with an operation between the spins yet".into());
    }
    if !(0.5..=30.0).contains(&v.range_percent) {
        return Err(format!(
            "the range of the volumes must be between 0.5 and 30 per cent, got {}",
            v.range_percent
        ));
    }
    let order = match v.order {
        None | Some(3) => 3,
        Some(2) => 2,
        Some(other) => return Err(format!("the order of the Birch-Murnaghan form is 2 or 3, got {other}")),
    };
    let fewest = if order == 3 { 4 } else { 3 };
    if !(fewest..=21).contains(&v.points) {
        return Err(format!(
            "the number of volumes must be between {fewest} and 21 for the order {order}, got {}",
            v.points
        ));
    }
    // two decimals, as the names of the struct files carry them
    let changes: Vec<f64> = (0..v.points)
        .map(|n| -v.range_percent + 2.0 * v.range_percent * f64::from(n) / f64::from(v.points - 1))
        .map(|c| (c * 100.0).round() / 100.0 + 0.0)
        .collect();
    if changes.windows(2).any(|w| w[1] - w[0] < 0.005) {
        return Err("the volumes lie closer than 0.01 per cent: fewer volumes or a wider range".into());
    }
    let mut out = vec![
        "-volumes".to_string(),
        changes.iter().map(f64::to_string).collect::<Vec<_>>().join(","),
        "-eos".to_string(),
        order.to_string(),
    ];
    match v.refinements {
        None => {}
        Some(n @ 0..=5) => out.extend(["-refine".to_string(), n.to_string()]),
        Some(n) => return Err(format!("the refinements are 0 to 5, got {n}")),
    }
    match v.tolerance_percent {
        None => {}
        Some(t) if (0.01..=5.0).contains(&t) => out.extend(["-vtol".to_string(), t.to_string()]),
        Some(t) => {
            return Err(format!(
                "the tolerance of the volume must be between 0.01 and 5 per cent, got {t}"
            ))
        }
    }
    Ok(Some(out))
}

/// Body of `POST /jobs`.
#[derive(Debug, Deserialize)]
pub struct NewCalculation {
    /// The project it belongs to.
    pub project_id: String,
    /// Name for the list of jobs.
    pub name: String,
    /// Text of the WIEN2k struct file. Without it the calculation starts from the structure of the project.
    #[serde(default)]
    pub struct_file: Option<String>,
    /// The choices; all optional.
    #[serde(default)]
    pub settings: Option<CalculationSettings>,
}

/// Body of `POST /jobs/{id}/postprocess`: what a calculation that has converged is asked to do afterwards.
/// The fields are those of [`CalculationSettings`] with the same names and the same meaning.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PostProcessing {
    /// The band structure along a path through the Brillouin zone.
    #[serde(default)]
    pub band_structure: bool,
    /// The corners of the path; without it the usual path of the lattice.
    #[serde(default)]
    pub band_path: Option<String>,
    /// About how many k-points the path has.
    #[serde(default)]
    pub band_points: Option<u32>,
    /// The inequivalent atom whose partial charge weights the bands.
    #[serde(default)]
    pub band_weight_atom: Option<u32>,
    /// Which part of the charge of that atom.
    #[serde(default)]
    pub band_weight_part: Option<String>,
    /// The densities of states.
    #[serde(default)]
    pub density_of_states: bool,
    /// k-points of a mesh for the densities of states alone.
    #[serde(default)]
    pub dos_kpoints: Option<u64>,
    /// After a cycle that converged also the optical spectra (`wienx optics`): the dielectric function from the
    /// transitions between the bands on a dense k-mesh of their own, with conductivity, absorption, loss
    /// function, refraction and reflectivity. Needs `optics_kpoints`.
    #[serde(default)]
    pub optical_spectra: bool,
    /// k-points in the whole Brillouin zone of the mesh of the optical spectra, 10 to 1000000. Nothing is
    /// assumed for it.
    #[serde(default)]
    pub optics_kpoints: Option<u64>,
    /// The states are taken up to this many Ry above the Fermi energy, 0.5 to 50 (default 4): so far the
    /// spectra are complete.
    #[serde(default)]
    pub optics_above_fermi_ry: Option<f64>,
    /// Lorentzian broadening of the spectra in eV, 0 to 5 (default 0.1, as the template of `kram`).
    #[serde(default)]
    pub optics_broadening_ev: Option<f64>,
    /// Shift of the transitions to higher energies in eV, 0 to 20 (scissors operator; default none). Not for a
    /// metal.
    #[serde(default)]
    pub optics_shift_ev: Option<f64>,
    /// Damping of the Drude term of a metal in eV, 0.001 to 5. With it the electrons at the Fermi energy are
    /// added to the spectra with the calculated plasma frequency; without it the spectra hold the transitions
    /// between the bands only. Not calculated: a number of the user. For an insulator the engine refuses it.
    #[serde(default)]
    pub optics_drude_ev: Option<f64>,
    /// The transitions are summed on a mesh this many times finer along each reciprocal vector than the
    /// k-points of the spectra, 2 to 15, with the bands and matrix elements between them from k·p
    /// (`wienx optics -finer`). Without it they are summed on those k-points themselves.
    #[serde(default)]
    pub optics_finer: Option<u32>,
}

/// What the job manager is asked for: the options of `wienx bands` and of `wienx dos`.
///
/// # Errors
/// As [`band_options`] and [`dos_options`], or if neither is asked for.
pub fn post(asked: PostProcessing) -> Result<Post, String> {
    let settings = CalculationSettings {
        band_structure: asked.band_structure,
        band_path: asked.band_path,
        band_points: asked.band_points,
        band_weight_atom: asked.band_weight_atom,
        band_weight_part: asked.band_weight_part,
        density_of_states: asked.density_of_states,
        dos_kpoints: asked.dos_kpoints,
        optical_spectra: asked.optical_spectra,
        optics_kpoints: asked.optics_kpoints,
        optics_above_fermi_ry: asked.optics_above_fermi_ry,
        optics_broadening_ev: asked.optics_broadening_ev,
        optics_shift_ev: asked.optics_shift_ev,
        optics_drude_ev: asked.optics_drude_ev,
        optics_finer: asked.optics_finer,
        ..CalculationSettings::default()
    };
    let post = Post {
        bands_options: band_options(Some(&settings))?,
        dos_options: dos_options(Some(&settings))?,
        optics_options: optics_options(Some(&settings))?,
    };
    if post.bands_options.is_none() && post.dos_options.is_none() && post.optics_options.is_none() {
        return Err(
            "ask for a band structure (band_structure), for densities of states (density_of_states), for optical \
             spectra (optical_spectra) or for several of them"
                .into(),
        );
    }
    Ok(post)
}

/// A positive decimal number without exponent, at most 12 characters: what the options of the engine take.
fn decimal(text: &str, what: &str) -> Result<String, String> {
    let t = text.trim();
    let digits = t.chars().filter(char::is_ascii_digit).count();
    let well_formed = !t.is_empty()
        && t.len() <= 12
        && digits > 0
        && t.chars().all(|c| c.is_ascii_digit() || c == '.')
        && t.matches('.').count() <= 1;
    if well_formed && t.parse::<f64>().is_ok_and(|v| v > 0.0) {
        Ok(t.to_string())
    } else {
        Err(format!(
            "{what} must be a positive decimal number such as 0.0001, got '{text}'"
        ))
    }
}

/// The options of `wienx init` and of `wienx scf` for these settings.
///
/// # Errors
/// A message for the first setting that is out of range.
pub fn options(settings: Option<&CalculationSettings>) -> Result<(Vec<String>, Vec<String>), String> {
    let (mut init, mut scf) = (Vec::new(), Vec::new());
    let Some(s) = settings else { return Ok((init, scf)) };
    let add = |list: &mut Vec<String>, name: &str, value: String| list.extend([name.to_string(), value]);
    match s.precision {
        None => {}
        Some(p @ 0..=3) => add(&mut init, "-prec", p.to_string()),
        Some(p) => return Err(format!("the precision is 0, 1, 2 or 3, got {p}")),
    }
    match s.kpoints {
        None => {}
        Some(k @ 1..=1_000_000) => add(&mut init, "-numk", k.to_string()),
        Some(k) => return Err(format!("the number of k-points must be between 1 and 1000000, got {k}")),
    }
    init.extend(mesh_options(s)?);
    match s.functional.as_deref() {
        None => {}
        Some(name @ ("PBE" | "LDA" | "PBESOL")) => add(&mut init, "-vxc", name.to_string()),
        Some(other) => return Err(format!("functional '{other}' is not available; use PBE, LDA or PBESOL")),
    }
    if let Some(r) = &s.rkmax {
        let value = decimal(r, "RKmax")?;
        if !value.parse::<f64>().is_ok_and(|v| (2.0..=12.0).contains(&v)) {
            return Err(format!("RKmax must be between 2 and 12, got {value}"));
        }
        add(&mut init, "-rkmax", value);
    }
    if let Some(r) = &s.radius_reduction {
        let value = decimal(r, "the reduction of the sphere radii")?;
        if !value.parse::<f64>().is_ok_and(|v| (0.0..=50.0).contains(&v)) {
            return Err(format!(
                "the reduction of the sphere radii must be between 0 and 50 per cent, got {value}"
            ));
        }
        add(&mut init, "-red", value);
    }
    for (name, value) in sphere_options(s)?.chunks(2).map(|pair| (&pair[0], &pair[1])) {
        add(&mut init, name, value.clone());
    }
    if let Some(b) = &s.broadening {
        let value = decimal(b, "the broadening")?;
        if !value.parse::<f64>().is_ok_and(|v| v > 0.0 && v <= 0.02) {
            return Err(format!(
                "the broadening must be above 0 and at most 0.02 Ry, got {value}"
            ));
        }
        add(&mut init, "-fermit", value);
    }
    if let Some(e) = &s.energy_limit {
        add(&mut scf, "-ec", decimal(e, "the energy limit")?);
    }
    if let Some(c) = &s.charge_limit {
        add(&mut scf, "-cc", decimal(c, "the charge limit")?);
    }
    match s.max_iterations {
        None => {}
        Some(i @ 1..=500) => add(&mut scf, "-i", i.to_string()),
        Some(i) => return Err(format!("the number of iterations must be between 1 and 500, got {i}")),
    }
    if s.spin_polarized {
        // the cycle would find the two densities by itself; with the option it stops if they are missing
        init.push("-sp".to_string());
        scf.push("-sp".to_string());
    }
    if let Some(m) = &s.moments {
        if !s.spin_polarized {
            return Err("starting moments were given, but the calculation is not spin-polarized".into());
        }
        if m.is_empty() || m.len() > 1000 || !m.chars().all(|c| matches!(c, 'u' | 'd' | 'n')) {
            return Err(format!(
                "the starting moments must be one letter for each atom, u, d or n, got '{}'",
                m.chars().take(40).collect::<String>()
            ));
        }
        add(&mut init, "-moments", m.clone());
    }
    if let Some(m) = &s.fixed_moment {
        if !s.spin_polarized {
            return Err("a fixed spin moment was given, but the calculation is not spin-polarized".into());
        }
        let t = m.trim();
        let digits = t.strip_prefix('-').unwrap_or(t);
        let well_formed = !digits.is_empty()
            && t.len() <= 12
            && digits.chars().any(|c| c.is_ascii_digit())
            && digits.chars().all(|c| c.is_ascii_digit() || c == '.')
            && digits.matches('.').count() <= 1;
        if !well_formed || !t.parse::<f64>().is_ok_and(|v| v.abs() <= 1000.0) {
            return Err(format!(
                "the fixed spin moment must be a decimal number of Bohr magnetons such as 2.2, got '{}'",
                m.chars().take(40).collect::<String>()
            ));
        }
        add(&mut scf, "-fsm", t.to_string());
    }
    if spin_operation(Some(s))?.is_some() {
        scf.push("-afm".to_string());
    }
    Ok((init, scf))
}

/// `-numk 0 N1 N2 N3` and `-nokshift` for the settings `kmesh` and `kmesh_shift`.
fn mesh_options(s: &CalculationSettings) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    if let Some(n) = s.kmesh {
        if s.kpoints.is_some() {
            return Err("give the k-mesh either as a number of k-points or by its divisions, not both".into());
        }
        if n.iter().any(|d| !(1..=200).contains(d)) {
            return Err(format!(
                "the divisions of the k-mesh must be between 1 and 200, got {} {} {}",
                n[0], n[1], n[2]
            ));
        }
        out.extend(["-numk".to_string(), "0".to_string()]);
        out.extend(n.iter().map(u32::to_string));
    }
    if s.kmesh_shift == Some(false) {
        out.push("-nokshift".to_string());
    }
    Ok(out)
}

/// What `POST /jobs/{id}/phonons/spectra` is asked: how the lines of a phonon calculation are drawn.
#[derive(Clone, Debug, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct VibrationalSpectra {
    /// Full width at half maximum of every line in THz (the engine takes 0.15 if it is missing).
    pub width_thz: Option<f64>,
    /// Wavelength of the light of a Raman experiment in nm: the Raman spectrum is then made of Stokes
    /// intensities.
    pub laser_nm: Option<f64>,
    /// Temperature of the Stokes intensities in K (the engine takes 300).
    pub temperature_k: Option<f64>,
}

/// The options of `wienx spectra` for a request.
///
/// # Errors
/// A message for a number out of range or a temperature without light.
pub fn spectra_options(asked: &VibrationalSpectra) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    if let Some(width) = asked.width_thz {
        if !(0.001..=30.0).contains(&width) {
            return Err(format!(
                "the width of the lines must be between 0.001 and 30 THz, got {width}"
            ));
        }
        out.extend(["-width".to_string(), width.to_string()]);
    }
    match (asked.laser_nm, asked.temperature_k) {
        (None, Some(_)) => return Err("a temperature needs the wavelength of the light as well".into()),
        (None, None) => {}
        (Some(laser), temperature) => {
            if !(100.0..=20_000.0).contains(&laser) {
                return Err(format!(
                    "the wavelength of the light must be between 100 and 20000 nm, got {laser}"
                ));
            }
            out.extend(["-laser".to_string(), laser.to_string()]);
            if let Some(t) = temperature {
                if !(0.0..=5000.0).contains(&t) {
                    return Err(format!("the temperature must be between 0 and 5000 K, got {t}"));
                }
                out.extend(["-temperature".to_string(), t.to_string()]);
            }
        }
    }
    Ok(out)
}

/// `-rmt ATOM:ELEMENT:RADIUS,...` and `-nn F` for the settings `radii` and `nn_factor`: name and value in turn.
fn sphere_options(s: &CalculationSettings) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    if let Some(radii) = s.radii.as_deref().filter(|r| !r.is_empty()) {
        if s.radius_reduction.is_some() {
            return Err(
                "sphere radii given by hand and a reduction of the radii do not go together: the reduction sets                  all radii anew"
                    .into(),
            );
        }
        if radii.len() > 500 {
            return Err(format!("radii for {} atoms; the limit is 500", radii.len()));
        }
        let mut items = Vec::new();
        for (i, r) in radii.iter().enumerate() {
            if r.atom == 0 || radii[..i].iter().any(|before| before.atom == r.atom) {
                return Err(format!(
                    "the radii must name each atom once, by its number from 1; got atom {} {}",
                    r.atom,
                    if r.atom == 0 { "" } else { "twice" }
                ));
            }
            let element = r.element.trim();
            if element.is_empty() || element.len() > 2 || !element.chars().all(|c| c.is_ascii_alphabetic()) {
                return Err(format!(
                    "the element of atom {} must be its symbol, such as Si, got '{}'",
                    r.atom, r.element
                ));
            }
            let value = decimal(&r.radius, &format!("the sphere radius of atom {}", r.atom))?;
            if !value.parse::<f64>().is_ok_and(|v| (0.3..=5.0).contains(&v)) {
                return Err(format!(
                    "the sphere radius of atom {} must be between 0.3 and 5 bohr, got {value}",
                    r.atom
                ));
            }
            items.push(format!("{}:{element}:{value}", r.atom));
        }
        out.extend(["-rmt".to_string(), items.join(",")]);
    }
    if let Some(f) = &s.nn_factor {
        let value = decimal(f, "the factor of nn")?;
        if !value.parse::<f64>().is_ok_and(|v| (1.0..=10.0).contains(&v)) {
            return Err(format!("the factor of nn must be between 1 and 10, got {value}"));
        }
        out.extend(["-nn".to_string(), value]);
    }
    Ok(out)
}

/// `-sgroup` or `-exact T`, if the calculation finds the symmetry first.
fn symmetry_options(new: &NewCalculation) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    if finds_symmetry(new) {
        match new.settings.as_ref().and_then(|s| s.symmetry_tolerance.as_deref()) {
            Some(text) => {
                let value = decimal(text, "the symmetry tolerance")?;
                if !value.parse::<f64>().is_ok_and(|v| (0.00001..=0.01).contains(&v)) {
                    return Err(format!(
                        "the symmetry tolerance must be between 0.00001 and 0.01, got {value}"
                    ));
                }
                out.extend(["-exact".to_string(), value]);
            }
            None => out.push("-sgroup".to_string()),
        }
    }
    Ok(out)
}

/// The options of `wienx spheres` for a calculation: how the symmetry is found, whether the radii are set from
/// the distances first (always for the structure of a project, `from_structure`), the radii given by hand
/// and the factor of nn.
///
/// # Errors
/// If a setting is out of range.
pub fn spheres_options(new: &NewCalculation, from_structure: bool) -> Result<Vec<String>, String> {
    let mut out = symmetry_options(new)?;
    if from_structure || new.settings.as_ref().is_some_and(|s| s.set_radii) {
        out.push("-setrmt".to_string());
    }
    if let Some(s) = new.settings.as_ref() {
        out.extend(sphere_options(s)?);
    }
    Ok(out)
}

/// The options of `wienx kmesh` for a calculation: how the symmetry is found and which mesh is asked for.
///
/// # Errors
/// If no mesh is named (neither `kmesh` nor `kpoints`), or a setting is out of range.
pub fn kmesh_options(new: &NewCalculation) -> Result<Vec<String>, String> {
    let Some(s) = new.settings.as_ref() else {
        return Err("give the divisions of the k-mesh or a number of k-points".into());
    };
    let mut out = symmetry_options(new)?;
    match (s.kmesh, s.kpoints) {
        (None, None) => return Err("give the divisions of the k-mesh or a number of k-points".into()),
        (None, Some(k @ 1..=1_000_000)) => out.extend(["-numk".to_string(), k.to_string()]),
        (None, Some(k)) => return Err(format!("the number of k-points must be between 1 and 1000000, got {k}")),
        (Some(_), _) => {}
    }
    out.extend(mesh_options(s)?);
    Ok(out)
}

/// The operation between the spins of an antiferromagnet, as `wienx calculate -afm` takes it.
///
/// # Errors
/// If the text is neither a translation `X,Y,Z` nor three rows `R R R T`, or the other settings do not
/// describe an antiferromagnetic start.
pub fn spin_operation(settings: Option<&CalculationSettings>) -> Result<Option<String>, String> {
    let Some((s, text)) = settings.and_then(|s| s.spin_operation.as_deref().map(|t| (s, t))) else {
        return Ok(None);
    };
    if !s.spin_polarized {
        return Err("an operation between the spins was given, but the calculation is not spin-polarized".into());
    }
    if s.fixed_moment.is_some() {
        return Err("an operation between the spins does not go with a fixed spin moment".into());
    }
    if !s.moments.as_deref().is_some_and(|m| m.contains('u') && m.contains('d')) {
        return Err(
            "an operation between the spins needs starting moments with atoms up and down (moments, such as ud)".into(),
        );
    }
    if text.trim() == "auto" {
        return Ok(Some("auto".into()));
    }
    let shown: String = text.chars().take(60).collect();
    let number = |word: &str, whole: bool| -> Option<String> {
        let digits = word.strip_prefix('-').unwrap_or(word);
        let well_formed = !digits.is_empty()
            && word.len() <= 12
            && digits.chars().any(|c| c.is_ascii_digit())
            && digits.chars().all(|c| c.is_ascii_digit() || (c == '.' && !whole))
            && digits.matches('.').count() <= 1;
        let value = word.parse::<f64>().ok()?;
        (well_formed && value.abs() <= if whole { 1.0 } else { 2.0 }).then(|| word.to_string())
    };
    if text.contains(';') {
        let rows: Vec<&str> = text.split(';').map(str::trim).collect();
        let mut out = Vec::new();
        for row in &rows {
            let words: Vec<&str> = row.split_whitespace().collect();
            let numbers: Option<Vec<String>> = words.iter().enumerate().map(|(i, w)| number(w, i < 3)).collect();
            match numbers {
                Some(n) if n.len() == 4 => out.push(n.join(" ")),
                _ => out.clear(),
            }
        }
        if rows.len() != 3 || out.len() != 3 {
            return Err(format!(
                "the operation between the spins must be three rows of a rotation in whole numbers and a \
                 translation, such as '0 -1 0 0.5; 1 0 0 0.5; 0 0 1 0.5', got '{shown}'"
            ));
        }
        Ok(Some(out.join("; ")))
    } else {
        let numbers: Option<Vec<String>> = text.split(',').map(|w| number(w.trim(), false)).collect();
        match numbers {
            Some(n) if n.len() == 3 => Ok(Some(n.join(","))),
            _ => Err(format!(
                "the operation between the spins must be a translation such as 0.5,0.5,0.5 or three rows \
                 'R R R T; R R R T; R R R T', got '{shown}'"
            )),
        }
    }
}

/// The options of `wienx bands` if the settings ask for a band structure.
///
/// # Errors
/// A message if the path or the number of its k-points cannot be used, or is given without `band_structure`.
pub fn band_options(settings: Option<&CalculationSettings>) -> Result<Option<Vec<String>>, String> {
    let Some(s) = settings else { return Ok(None) };
    if !s.band_structure {
        if s.band_path.is_some() || s.band_points.is_some() || s.band_weight_atom.is_some() {
            return Err(
                "a path, a number of k-points or an atom for the bands was given, but no band structure is asked for"
                    .into(),
            );
        }
        return Ok(None);
    }
    let mut options = Vec::new();
    match s.band_points {
        None => {}
        Some(n @ 10..=2000) => options.extend(["-points".to_string(), n.to_string()]),
        Some(n) => return Err(format!("the path has between 10 and 2000 k-points, got {n}")),
    }
    if let Some(path) = s.band_path.as_deref().map(str::trim).filter(|p| !p.is_empty()) {
        let known = |c: char| c.is_ascii_alphanumeric() || " ,|/.-+_'".contains(c);
        if path.len() > 2000 || !path.chars().all(known) || path.starts_with('-') {
            return Err(
                "the path of the bands is a list of corners such as 'GAMMA 0 0 0, X 1/2 0 0 | Z 0 0 1/2, GAMMA 0 0 0'"
                    .into(),
            );
        }
        options.extend(["-corners".to_string(), path.to_string()]);
    }
    match (s.band_weight_atom, s.band_weight_part.as_deref()) {
        (None, Some(_)) => return Err("a part of the charge was given, but no atom that weights the bands".into()),
        (None, None) => {}
        (Some(atom @ 1..=9999), part) => {
            let part = part.unwrap_or("total");
            if !["total", "s", "p", "d", "f"].contains(&part) {
                return Err(format!(
                    "the part of the charge that weights the bands is total, s, p, d or f, got {part}"
                ));
            }
            options.extend(["-atom".to_string(), atom.to_string(), "-part".into(), part.into()]);
        }
        (Some(atom), _) => return Err(format!("atoms are counted from one, got {atom}")),
    }
    Ok(Some(options))
}

/// The options of `wienx optics` if the settings ask for optical spectra.
///
/// # Errors
/// A message if settings of the spectra are given without them, the k-points are missing, or a value is out of
/// range.
pub fn optics_options(settings: Option<&CalculationSettings>) -> Result<Option<Vec<String>>, String> {
    let Some(s) = settings else { return Ok(None) };
    let given = s.optics_kpoints.is_some()
        || s.optics_above_fermi_ry.is_some()
        || s.optics_broadening_ev.is_some()
        || s.optics_shift_ev.is_some()
        || s.optics_drude_ev.is_some()
        || s.optics_finer.is_some();
    if !s.optical_spectra {
        return if given {
            Err("settings of the optical spectra were given, but no optical spectra are asked for".into())
        } else {
            Ok(None)
        };
    }
    let points = match s.optics_kpoints {
        Some(n @ 10..=1_000_000) => n,
        Some(n) => {
            return Err(format!(
                "the mesh of the optical spectra has between 10 and 1000000 k-points, got {n}"
            ))
        }
        None => return Err("the optical spectra need the number of k-points of their mesh (optics_kpoints)".into()),
    };
    if s.optics_drude_ev.is_some() && s.optics_shift_ev.is_some_and(|shift| shift > 0.0) {
        return Err(
            "a shift of the transitions is for a crystal with a gap, a Drude term for a metal: give one of the two"
                .into(),
        );
    }
    let mut options = vec!["-numk".to_string(), points.to_string()];
    for (value, option, low, high, what) in [
        (
            s.optics_above_fermi_ry,
            "-de",
            0.5,
            50.0,
            "the upper limit of the states of the optical spectra, in Ry",
        ),
        (
            s.optics_broadening_ev,
            "-gamma",
            0.0,
            5.0,
            "the broadening of the optical spectra, in eV",
        ),
        (
            s.optics_shift_ev,
            "-shift",
            0.0,
            20.0,
            "the shift of the optical spectra, in eV",
        ),
        (
            s.optics_drude_ev,
            "-drude",
            0.001,
            5.0,
            "the damping of the Drude term, in eV",
        ),
    ] {
        if let Some(v) = value {
            if !(low..=high).contains(&v) {
                return Err(format!("{what}, must be between {low} and {high}, got {v}"));
            }
            options.extend([option.to_string(), v.to_string()]);
        }
    }
    match s.optics_finer {
        None => {}
        Some(m @ 2..=15) => options.extend(["-finer".to_string(), m.to_string()]),
        Some(m) => {
            return Err(format!(
                "the finer mesh of the transitions is 2 to 15 times finer than the k-points, got {m}"
            ))
        }
    }
    Ok(Some(options))
}

/// The options of `wienx dos` if the settings ask for densities of states.
///
/// # Errors
/// A message if a mesh is given without them, or its number of k-points is out of range.
pub fn dos_options(settings: Option<&CalculationSettings>) -> Result<Option<Vec<String>>, String> {
    let Some(s) = settings else { return Ok(None) };
    match (s.density_of_states, s.dos_kpoints) {
        (false, None) => Ok(None),
        (false, Some(_)) => {
            Err("k-points for the densities of states were given, but no densities of states are asked for".into())
        }
        (true, None) => Ok(Some(Vec::new())),
        (true, Some(n @ 1..=1_000_000)) => Ok(Some(vec!["-numk".into(), n.to_string()])),
        (true, Some(n)) => Err(format!(
            "the mesh for the densities of states has between 1 and 1000000 k-points, got {n}"
        )),
    }
}

/// Whether the symmetry is looked for first: as asked, else for the structure of a project only.
pub fn finds_symmetry(new: &NewCalculation) -> bool {
    let asked = new.settings.as_ref().and_then(|s| s.find_symmetry);
    asked.unwrap_or(new.struct_file.is_none())
}

/// The request for the job manager. `struct_file` is the file the engine starts from: the one given, or the
/// one written from the structure of the project (`from_structure`), whose sphere radii are provisional and
/// are therefore always set.
///
/// # Errors
/// As [`options`].
pub fn request(
    new: NewCalculation,
    struct_file: String,
    from_structure: bool,
    threads: Option<u32>,
) -> Result<Request, String> {
    let (init_options, scf_options) = options(new.settings.as_ref())?;
    let bands_options = band_options(new.settings.as_ref())?;
    let dos_options = dos_options(new.settings.as_ref())?;
    let optics_options = optics_options(new.settings.as_ref())?;
    let volume_options = volume_options(new.settings.as_ref())?;
    let position_options = position_options(new.settings.as_ref())?;
    let hubbard_options = hubbard_options(new.settings.as_ref())?;
    let phonon_options = phonon_options(new.settings.as_ref())?;
    let symmetry_tolerance = match new.settings.as_ref().and_then(|s| s.symmetry_tolerance.as_deref()) {
        None => None,
        Some(_) if !finds_symmetry(&new) => {
            return Err("a symmetry tolerance was given, but the symmetry is not looked for".into());
        }
        Some(text) => {
            let value = decimal(text, "the symmetry tolerance")?;
            if !value.parse::<f64>().is_ok_and(|v| (0.00001..=0.01).contains(&v)) {
                return Err(format!(
                    "the symmetry tolerance must be between 0.00001 and 0.01, got {value}"
                ));
            }
            Some(value)
        }
    };
    Ok(Request {
        symmetry_tolerance,
        settings: None,
        spin_operation: spin_operation(new.settings.as_ref())?,
        find_symmetry: finds_symmetry(&new),
        from_structure,
        set_radii: from_structure || new.settings.as_ref().is_some_and(|s| s.set_radii),
        project_id: new.project_id,
        name: new.name,
        struct_file,
        init_options,
        scf_options,
        threads,
        bands_options,
        dos_options,
        optics_options,
        volume_options,
        position_options,
        hubbard_options,
        phonon_options,
    })
}

/// A job for the list: its manifest and the short form of its progress.
pub fn summary(job: &Job, progress: &Progress) -> Value {
    let last = progress.iterations.last();
    let field = |key: &str| last.and_then(|i| i.get(key)).cloned().unwrap_or(Value::Null);
    json!({
        "job": job,
        "elapsed_seconds": job.elapsed_seconds(),
        "can_continue": job.can_continue(),
        "can_post_process": job.can_post_process(),
        "post_processing": job.post.is_some(),
        "estimated_memory_bytes": progress.estimated_memory_bytes,
        "stage": progress.stage,
        "program": progress.program,
        "cycle": progress.cycle,
        "iterations": progress.iterations.len(),
        "volumes": job.volume_options.as_ref().map(|_| progress.volumes.iter().filter(|v| v["state"] == "finished").count()),
        "displacements": job.phonon_options.as_ref().map(|_| progress.displacements.iter().filter(|d| d["state"] == "finished").count()),
        "displacements_of": progress.phonopy.as_ref().and_then(|p| p.get("displacements")).cloned().unwrap_or(Value::Null),
        "geometries": job.position_options.as_ref().map(|_| progress.geometries.iter().filter(|g| g["state"] == "finished").count()),
        "largest_force": field("largest_force"),
        "energy": field("energy"),
        "distance": field("distance"),
        "result": progress.end.as_ref().and_then(|e| e.get("result")).cloned().unwrap_or(Value::Null),
    })
}

/// All jobs, newest first, optionally those of one project.
pub fn list(manager: &Manager, project: Option<&str>) -> Vec<Value> {
    manager
        .list()
        .iter()
        .filter(|j| project.is_none_or(|p| j.project_id == p))
        .map(|j| summary(j, &manager.progress(&j.id).unwrap_or_default()))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn settings(body: Value) -> CalculationSettings {
        serde_json::from_value(body).unwrap()
    }

    #[test]
    fn the_k_mesh_by_divisions_becomes_numk_0() {
        let (init, _) = options(Some(&settings(json!({ "precision": 1, "kmesh": [12, 12, 1] })))).unwrap();
        assert_eq!(init, ["-prec", "1", "-numk", "0", "12", "12", "1"]);
        let (init, _) = options(Some(&settings(json!({ "kmesh": [4, 4, 4], "kmesh_shift": false })))).unwrap();
        assert_eq!(init, ["-numk", "0", "4", "4", "4", "-nokshift"]);
        let (init, _) = options(Some(&settings(json!({ "kpoints": 100, "kmesh_shift": true })))).unwrap();
        assert_eq!(init, ["-numk", "100"]);
        for bad in [
            json!({ "kmesh": [4, 4, 0] }),
            json!({ "kmesh": [4, 4, 201] }),
            json!({ "kmesh": [4, 4, 4], "kpoints": 64 }),
        ] {
            assert!(options(Some(&settings(bad))).is_err());
        }
        assert!(serde_json::from_value::<CalculationSettings>(json!({ "kmesh": [4, 4] })).is_err());

        // the preview: the symmetry as the calculation would find it, then the mesh
        let new = |body: Value| serde_json::from_value::<NewCalculation>(body).unwrap();
        let of_project = new(json!({ "project_id": "p", "name": "n", "settings": { "kmesh": [6, 6, 2] } }));
        assert_eq!(
            kmesh_options(&of_project).unwrap(),
            ["-sgroup", "-numk", "0", "6", "6", "2"]
        );
        let of_file = new(json!({ "project_id": "p", "name": "n", "struct_file": "x",
            "settings": { "kpoints": 500, "kmesh_shift": false } }));
        assert_eq!(kmesh_options(&of_file).unwrap(), ["-numk", "500", "-nokshift"]);
        let exact = new(json!({ "project_id": "p", "name": "n",
            "settings": { "kmesh": [2, 2, 2], "symmetry_tolerance": "0.0001" } }));
        assert_eq!(
            kmesh_options(&exact).unwrap(),
            ["-exact", "0.0001", "-numk", "0", "2", "2", "2"]
        );
        assert!(kmesh_options(&new(json!({ "project_id": "p", "name": "n" }))).is_err());
        assert!(kmesh_options(&new(json!({ "project_id": "p", "name": "n", "settings": {} }))).is_err());
    }

    #[test]
    fn radii_by_hand_and_the_factor_of_nn_become_options_of_the_initialisation() {
        let radii =
            json!([{ "atom": 1, "element": "Ti", "radius": "1.95" }, { "atom": 2, "element": "O", "radius": "1.70" }]);
        let (init, _) = options(Some(&settings(json!({ "radii": radii, "nn_factor": "2.5" })))).unwrap();
        assert_eq!(init, ["-rmt", "1:Ti:1.95,2:O:1.70", "-nn", "2.5"]);
        let (init, _) = options(Some(&settings(json!({ "radii": [] })))).unwrap();
        assert!(init.is_empty());
        for (bad, told) in [
            (json!({ "radii": radii, "radius_reduction": "3" }), "do not go together"),
            (
                json!({ "radii": [{ "atom": 0, "element": "Ti", "radius": "2" }] }),
                "each atom once",
            ),
            (
                json!({ "radii": [{ "atom": 1, "element": "Ti", "radius": "2" }, { "atom": 1, "element": "Ti", "radius": "2" }] }),
                "twice",
            ),
            (
                json!({ "radii": [{ "atom": 1, "element": "Ti,2:O", "radius": "2" }] }),
                "its symbol",
            ),
            (
                json!({ "radii": [{ "atom": 1, "element": "Ti", "radius": "0.1" }] }),
                "between 0.3 and 5 bohr",
            ),
            (
                json!({ "radii": [{ "atom": 1, "element": "Ti", "radius": "2:3" }] }),
                "positive decimal number",
            ),
            (json!({ "nn_factor": "0.5" }), "between 1 and 10"),
            (json!({ "nn_factor": "two" }), "positive decimal number"),
        ] {
            let message = options(Some(&settings(bad.clone()))).unwrap_err();
            assert!(message.contains(told), "{bad}: {message}");
        }
        // the preview: symmetry and radii as the calculation would have them
        let new = |body: Value| serde_json::from_value::<NewCalculation>(body).unwrap();
        let of_project = new(json!({ "project_id": "p", "name": "n", "settings": { "radii": radii } }));
        assert_eq!(
            spheres_options(&of_project, true).unwrap(),
            ["-sgroup", "-setrmt", "-rmt", "1:Ti:1.95,2:O:1.70"]
        );
        let of_file =
            new(json!({ "project_id": "p", "name": "n", "struct_file": "x", "settings": { "nn_factor": "3" } }));
        assert_eq!(spheres_options(&of_file, false).unwrap(), ["-nn", "3"]);
        let bare = new(json!({ "project_id": "p", "name": "n", "struct_file": "x" }));
        assert!(spheres_options(&bare, false).unwrap().is_empty());
    }

    #[test]
    fn an_optimization_of_positions_becomes_the_options_of_calculate() {
        let of = |body: Value| position_options(Some(&settings(body)));
        assert_eq!(of(json!({})).unwrap(), None);
        // the defaults: BFGS and 0.05 eV/Å, which the engine takes in mRy/bohr
        assert_eq!(
            of(json!({ "position_optimization": {} })).unwrap().unwrap(),
            ["-positions", "bfgs", "-fmax", "1.9447"]
        );
        let all = of(
            json!({ "position_optimization": { "method": "cg", "force_threshold_ev_angstrom": 0.01,
            "max_steps": 25, "max_displacement_bohr": 0.1, "fixed_atoms": [3, 1, 3], "fixed_layer": [0, 0.25] } }),
        )
        .unwrap()
        .unwrap();
        assert_eq!(
            all,
            [
                "-positions",
                "cg",
                "-fmax",
                "0.3889",
                "-steps",
                "25",
                "-maxstep",
                "0.1",
                "-fix",
                "1,3",
                "-fixz",
                "0,0.25"
            ]
        );
        for (body, word) in [
            (json!({ "method": "newton" }), "method"),
            (json!({ "force_threshold_ev_angstrom": 0.0 }), "threshold"),
            (json!({ "force_threshold_ev_angstrom": 2.0 }), "threshold"),
            (json!({ "max_steps": 0 }), "geometries"),
            (json!({ "max_displacement_bohr": 1.5 }), "largest step"),
            (json!({ "fixed_atoms": [0] }), "from one"),
            (json!({ "fixed_layer": [0.5, 0.2] }), "layer"),
        ] {
            let message = of(json!({ "position_optimization": body })).unwrap_err();
            assert!(message.contains(word), "{message}");
        }
        let message =
            of(json!({ "spin_polarized": true, "fixed_moment": "2", "position_optimization": {} })).unwrap_err();
        assert!(message.contains("fixed spin moment"), "{message}");
        assert!(
            serde_json::from_value::<CalculationSettings>(json!({ "position_optimization": { "steps": 3 } })).is_err()
        );
    }

    #[test]
    fn a_request_for_spectra_becomes_the_options_of_the_engine() {
        let of = |v: serde_json::Value| spectra_options(&serde_json::from_value::<VibrationalSpectra>(v).unwrap());
        assert_eq!(of(json!({})).unwrap(), Vec::<String>::new());
        assert_eq!(of(json!({ "width_thz": 0.3 })).unwrap(), ["-width", "0.3"]);
        assert_eq!(
            of(json!({ "width_thz": 0.3, "laser_nm": 532, "temperature_k": 77 })).unwrap(),
            ["-width", "0.3", "-laser", "532", "-temperature", "77"]
        );
        assert!(of(json!({ "width_thz": 0 })).unwrap_err().contains("0.001 and 30"));
        assert!(of(json!({ "laser_nm": 50 })).unwrap_err().contains("100 and 20000"));
        assert!(of(json!({ "temperature_k": 300 }))
            .unwrap_err()
            .contains("needs the wavelength"));
        assert!(of(json!({ "laser_nm": 532, "temperature_k": -1 }))
            .unwrap_err()
            .contains("0 and 5000"));
        assert!(serde_json::from_value::<VibrationalSpectra>(json!({ "width": 1 })).is_err());
    }

    #[test]
    fn phonons_become_the_options_of_calculate() {
        let of = |body: Value| phonon_options(Some(&settings(body)));
        assert_eq!(of(json!({})).unwrap(), None);
        assert_eq!(
            of(json!({ "phonons": { "supercell": [2, 2, 2] } })).unwrap().unwrap(),
            ["-phonons", "2,2,2"]
        );
        assert_eq!(
            of(
                json!({ "spin_polarized": true, "phonons": { "supercell": [2, 2, 1], "displacement_angstrom": 0.02,
                "q_mesh": [8, 8, 4], "max_temperature": 600.0 } })
            )
            .unwrap()
            .unwrap(),
            [
                "-phonons",
                "2,2,1",
                "-displacement",
                "0.02",
                "-qmesh",
                "8,8,4",
                "-tmax",
                "600"
            ]
        );
        assert_eq!(
            of(json!({ "phonons": { "supercell": [2, 2, 2], "born_charges": { "k_mesh": [4, 4, 6] } } }))
                .unwrap()
                .unwrap(),
            ["-phonons", "2,2,2", "-born", "4,4,6"]
        );
        // several displaced cells at the same time; one is what the engine does anyway
        assert_eq!(
            of(json!({ "phonons": { "supercell": [2, 2, 2], "cells_at_once": 4 } }))
                .unwrap()
                .unwrap(),
            ["-phonons", "2,2,2", "-at-once", "4"]
        );
        assert_eq!(
            of(json!({ "phonons": { "supercell": [2, 2, 2], "cells_at_once": 1 } }))
                .unwrap()
                .unwrap(),
            ["-phonons", "2,2,2"]
        );
        assert!(
            of(json!({ "phonons": { "supercell": [2, 2, 2], "cells_at_once": 17 } }))
                .unwrap_err()
                .contains("1 to 16")
        );
        assert_eq!(
            of(json!({ "phonons": { "supercell": [2, 2, 2],
                "born_charges": { "k_mesh": [4, 4, 4], "dielectric": [10.9] } } }))
            .unwrap()
            .unwrap(),
            ["-phonons", "2,2,2", "-born", "4,4,4", "-epsilon", "10.9"]
        );
        assert_eq!(
            of(json!({ "phonons": { "supercell": [2, 2, 2],
                "born_charges": { "k_mesh": [4, 4, 4], "dielectric_calculated": {} } } }))
            .unwrap()
            .unwrap(),
            ["-phonons", "2,2,2", "-born", "4,4,4", "-epsilon", "calculated"]
        );
        assert_eq!(
            of(json!({ "phonons": { "supercell": [1, 1, 1],
                "raman": { "k_points": 1000, "above_fermi_ry": 3.0, "finer": 3 } } }))
            .unwrap()
            .unwrap(),
            [
                "-phonons",
                "1,1,1",
                "-raman",
                "1000",
                "-raman-de",
                "3",
                "-raman-finer",
                "3"
            ]
        );
        assert_eq!(
            of(
                json!({ "phonons": { "supercell": [2, 2, 2], "born_charges": { "k_mesh": [4, 4, 4],
                "dielectric_calculated": { "k_points": 8000, "above_fermi_ry": 3.5 } } } })
            )
            .unwrap()
            .unwrap(),
            [
                "-phonons",
                "2,2,2",
                "-born",
                "4,4,4",
                "-epsilon",
                "calculated",
                "-epsilon-k",
                "8000",
                "-epsilon-de",
                "3.5"
            ]
        );
        for (body, word) in [
            (
                json!({ "phonons": { "supercell": [2, 2, 2], "born_charges": { "k_mesh": [4, 4, 0] } } }),
                "1 to 24",
            ),
            (
                json!({ "phonons": { "supercell": [2, 2, 2],
                    "born_charges": { "k_mesh": [4, 4, 4], "dielectric": [0.5] } } }),
                "dielectric tensor",
            ),
            (
                json!({ "phonons": { "supercell": [2, 2, 2],
                    "born_charges": { "k_mesh": [4, 4, 4], "dielectric": [5.0, 6.0] } } }),
                "dielectric tensor",
            ),
            (
                json!({ "phonons": { "supercell": [2, 2, 2], "born_charges": { "k_mesh": [4, 4, 4],
                    "dielectric": [5.0], "dielectric_calculated": {} } } }),
                "not both",
            ),
            (
                json!({ "phonons": { "supercell": [2, 2, 2], "born_charges": { "k_mesh": [4, 4, 4],
                    "dielectric_calculated": { "k_points": 5 } } } }),
                "10 to 1000000",
            ),
            (
                json!({ "phonons": { "supercell": [2, 2, 2], "born_charges": { "k_mesh": [4, 4, 4],
                    "dielectric_calculated": { "above_fermi_ry": 100.0 } } } }),
                "0.5 to 50",
            ),
            (
                json!({ "phonons": { "supercell": [2, 2, 2], "raman": { "k_points": 5 } } }),
                "10 to 1000000",
            ),
            (
                json!({ "phonons": { "supercell": [2, 2, 2], "raman": { "k_points": 500, "finer": 1 } } }),
                "2 to 15",
            ),
            (
                json!({ "phonons": { "supercell": [2, 2, 2], "raman": { "k_points": 500, "above_fermi_ry": 0.1 } } }),
                "0.5 to 50",
            ),
            (json!({ "phonons": { "supercell": [0, 2, 2] } }), "1 to 6"),
            (
                json!({ "phonons": { "supercell": [2, 2, 2], "displacement_angstrom": 1.0 } }),
                "0.001 and 0.2",
            ),
            (
                json!({ "phonons": { "supercell": [2, 2, 2], "q_mesh": [0, 1, 1] } }),
                "1 to 60",
            ),
            (
                json!({ "phonons": { "supercell": [2, 2, 2], "max_temperature": 1.0 } }),
                "10 and 5000",
            ),
            (
                json!({ "phonons": { "supercell": [2, 2, 2] }, "band_structure": true }),
                "band structure",
            ),
            (
                json!({ "phonons": { "supercell": [2, 2, 2] }, "position_optimization": {} }),
                "optimize first",
            ),
            (
                json!({ "phonons": { "supercell": [2, 2, 2] }, "volume_optimization": { "range_percent": 6, "points": 5 } }),
                "volume",
            ),
            (
                json!({ "spin_polarized": true, "moments": "ud", "phonons": { "supercell": [2, 2, 2] } }),
                "starting moments",
            ),
            (
                json!({ "spin_polarized": true, "phonons": { "supercell": [2, 2, 2] },
                    "hubbard": { "shells": [{ "atom": 1, "shell": "d", "u_ev": 8.0 }] } }),
                "name the element",
            ),
        ] {
            let message = of(body.clone()).unwrap_err();
            assert!(message.contains(word), "{body}: {message}");
        }
    }

    #[test]
    fn hubbard_u_becomes_the_options_of_calculate() {
        let of = |body: Value| hubbard_options(Some(&settings(body)));
        assert_eq!(of(json!({ "spin_polarized": true })).unwrap(), None);
        assert_eq!(
            of(json!({ "spin_polarized": true, "hubbard": { "double_counting": "amf", "shells": [
                { "element": "Ni", "shell": "d", "u_ev": 8.0, "j_ev": 0.95 }, { "atom": 3, "shell": "f", "u_ev": 6.5 }] } }))
            .unwrap()
            .unwrap(),
            ["-hubbard", "Ni:d:8:0.95;3:f:6.5:0", "-dc", "amf"]
        );
        let shell = json!({ "element": "Ni", "shell": "d", "u_ev": 8.0 });
        assert_eq!(
            of(json!({ "spin_polarized": true, "hubbard": { "shells": [shell] } }))
                .unwrap()
                .unwrap()[3],
            "fll"
        );
        for (body, word) in [
            (json!({ "hubbard": { "shells": [shell] } }), "spin-polarized"),
            (
                json!({ "spin_polarized": true, "fixed_moment": "2", "hubbard": { "shells": [shell] } }),
                "fixed spin moment",
            ),
            (
                json!({ "spin_polarized": true, "spin_operation": "auto", "hubbard": { "shells": [shell] } }),
                "between the spins",
            ),
            (
                json!({ "spin_polarized": true, "hubbard": { "shells": [] } }),
                "at least one",
            ),
            (
                json!({ "spin_polarized": true, "hubbard": { "double_counting": "lda", "shells": [shell] } }),
                "fll, amf or hmf",
            ),
            (
                json!({ "spin_polarized": true, "hubbard": { "shells": [{ "shell": "d", "u_ev": 8.0 }] } }),
                "one of them",
            ),
            (
                json!({ "spin_polarized": true, "hubbard": { "shells": [{ "element": "Ni", "atom": 1, "shell": "d", "u_ev": 8.0 }] } }),
                "one of them",
            ),
            (
                json!({ "spin_polarized": true, "hubbard": { "shells": [{ "element": "Ni;x", "shell": "d", "u_ev": 8.0 }] } }),
                "symbol",
            ),
            (
                json!({ "spin_polarized": true, "hubbard": { "shells": [{ "element": "Ni", "shell": "p", "u_ev": 8.0 }] } }),
                "d or f",
            ),
            (
                json!({ "spin_polarized": true, "hubbard": { "shells": [{ "element": "Ni", "shell": "d", "u_ev": 0.0 }] } }),
                "above 0",
            ),
            (
                json!({ "spin_polarized": true, "hubbard": { "shells": [{ "element": "Ni", "shell": "d", "u_ev": 0.6, "j_ev": 0.9 }] } }),
                "between 0 and U",
            ),
            (
                json!({ "spin_polarized": true, "hubbard": { "shells": [shell, { "element": "ni", "shell": "d", "u_ev": 2.0 }] } }),
                "twice",
            ),
        ] {
            let message = of(body.clone()).unwrap_err();
            assert!(message.contains(word), "{body}: {message}");
        }
        assert!(serde_json::from_value::<CalculationSettings>(json!({ "hubbard": { "shells": [], "u": 3 } })).is_err());
    }

    #[test]
    fn a_series_of_ratios_becomes_the_options_of_calculate() {
        let of = |body: Value| volume_options(Some(&settings(body)));
        let plain = of(json!({ "shape_optimization": { "range_percent": 4, "points": 5 } }));
        assert_eq!(plain.unwrap().unwrap(), ["-coa", "-4,-2,0,2,4"]);
        let all = of(
            json!({ "shape_optimization": { "range_percent": 3, "points": 3, "refinements": 2,
            "tolerance_percent": 0.05 } }),
        );
        assert_eq!(
            all.unwrap().unwrap(),
            ["-coa", "-3,0,3", "-refine", "2", "-ctol", "0.05"]
        );
        for (body, word) in [
            (json!({ "range_percent": 4, "points": 2 }), "between 3 and 21"),
            (json!({ "range_percent": 20, "points": 5 }), "between 0.5 and 15"),
            (json!({ "range_percent": 4, "points": 5, "refinements": 6 }), "0 to 5"),
            (
                json!({ "range_percent": 4, "points": 5, "tolerance_percent": 9 }),
                "0.01 and 5",
            ),
        ] {
            let refused = of(json!({ "shape_optimization": body })).unwrap_err();
            assert!(refused.contains(word), "{refused}");
        }
        // b/a instead of c/a: its own option; not on a grid, and nothing else is a ratio
        let other = of(json!({ "shape_optimization": { "range_percent": 4, "points": 3, "ratio": "b/a" } }));
        assert_eq!(other.unwrap().unwrap(), ["-boa", "-4,0,4"]);
        let named = of(json!({ "shape_optimization": { "range_percent": 4, "points": 3, "ratio": "c/a" } }));
        assert_eq!(named.unwrap().unwrap(), ["-coa", "-4,0,4"]);
        let wrong = of(json!({ "shape_optimization": { "range_percent": 4, "points": 3, "ratio": "c/b" } }));
        assert!(wrong.unwrap_err().contains("c/a or b/a"));
        let on_grid = of(
            json!({ "shape_optimization": { "range_percent": 4, "points": 3, "ratio": "b/a" },
            "volume_optimization": { "range_percent": 4, "points": 3 } }),
        );
        assert!(on_grid.unwrap_err().contains("for c/a only"));
        // the positions may be optimized at every point of a grid: the options of the grid are the same
        let relaxed = of(json!({ "shape_optimization": { "range_percent": 4, "points": 3 },
            "volume_optimization": { "range_percent": 4, "points": 3 }, "position_optimization": {} }));
        assert_eq!(relaxed.unwrap().unwrap(), ["-volumes", "-4,0,4", "-coa", "-4,0,4"]);
        // with a series of volumes: a grid, every volume at every ratio
        let both = of(
            json!({ "shape_optimization": { "range_percent": 4, "points": 3, "tolerance_percent": 0.2 },
            "volume_optimization": { "range_percent": 6, "points": 5, "refinements": 2 } }),
        );
        assert_eq!(
            both.unwrap().unwrap(),
            [
                "-volumes",
                "-6,-3,0,3,6",
                "-coa",
                "-4,0,4",
                "-refine",
                "2",
                "-ctol",
                "0.2"
            ]
        );
        for (volumes, ratios, extra, word) in [
            (
                json!({ "range_percent": 6, "points": 5, "order": 2 }),
                json!({ "range_percent": 4, "points": 3 }),
                json!({}),
                "harmonic surface",
            ),
            (
                json!({ "range_percent": 20, "points": 5 }),
                json!({ "range_percent": 4, "points": 3 }),
                json!({}),
                "between 0.5 and 15",
            ),
            (
                json!({ "range_percent": 6, "points": 10 }),
                json!({ "range_percent": 4, "points": 3 }),
                json!({}),
                "between 3 and 9",
            ),
            (
                json!({ "range_percent": 6, "points": 5, "refinements": 1 }),
                json!({ "range_percent": 4, "points": 3, "refinements": 2 }),
                json!({}),
                "differ",
            ),
        ] {
            let mut body = extra;
            body["volume_optimization"] = volumes;
            body["shape_optimization"] = ratios;
            let refused = of(body).unwrap_err();
            assert!(refused.contains(word), "{refused}");
        }
    }

    #[test]
    fn a_series_of_volumes_becomes_the_options_of_calculate() {
        let of = |body: Value| volume_options(Some(&settings(body)));
        assert_eq!(of(json!({})).unwrap(), None);
        let plain = of(json!({ "volume_optimization": { "range_percent": 6, "points": 5 } }))
            .unwrap()
            .unwrap();
        assert_eq!(plain, ["-volumes", "-6,-3,0,3,6", "-eos", "3"]);
        let all = of(
            json!({ "volume_optimization": { "range_percent": 2.5, "points": 3, "order": 2, "refinements": 0,
            "tolerance_percent": 0.05 } }),
        );
        assert_eq!(
            all.unwrap().unwrap(),
            ["-volumes", "-2.5,0,2.5", "-eos", "2", "-refine", "0", "-vtol", "0.05"]
        );
        // seven volumes over ten per cent: two decimals
        let seven = of(json!({ "volume_optimization": { "range_percent": 10, "points": 7 } }))
            .unwrap()
            .unwrap();
        assert_eq!(seven[1], "-10,-6.67,-3.33,0,3.33,6.67,10");
        for (body, word) in [
            (json!({ "range_percent": 6, "points": 3 }), "between 4 and 21"),
            (json!({ "range_percent": 6, "points": 22 }), "between 4 and 21"),
            (json!({ "range_percent": 0.1, "points": 5 }), "between 0.5 and 30"),
            (json!({ "range_percent": 6, "points": 5, "order": 4 }), "2 or 3"),
            (json!({ "range_percent": 6, "points": 5, "refinements": 6 }), "0 to 5"),
            (
                json!({ "range_percent": 6, "points": 5, "tolerance_percent": 0 }),
                "between 0.01 and 5",
            ),
        ] {
            let message = of(json!({ "volume_optimization": body })).unwrap_err();
            assert!(message.contains(word), "{message}");
        }
        let afm = of(
            json!({ "spin_polarized": true, "moments": "ud", "spin_operation": "0.5,0.5,0.5",
            "volume_optimization": { "range_percent": 6, "points": 5 } }),
        );
        assert!(afm.unwrap_err().contains("operation between the spins"));
        // the reduction of the spheres is an option of the initialisation
        let (init, _) = options(Some(&settings(json!({ "radius_reduction": "5" })))).unwrap();
        assert_eq!(init, ["-red", "5"]);
        assert!(options(Some(&settings(json!({ "radius_reduction": "60" })))).is_err());
        // and the request carries the series
        let new = NewCalculation {
            project_id: "p".into(),
            name: "n".into(),
            struct_file: None,
            settings: Some(settings(
                json!({ "volume_optimization": { "range_percent": 6, "points": 5 } }),
            )),
        };
        assert_eq!(
            request(new, String::new(), true, None).unwrap().volume_options.unwrap()[0],
            "-volumes"
        );
    }

    #[test]
    fn settings_become_the_options_of_the_engine() {
        assert_eq!(options(None).unwrap(), (vec![], vec![]));
        let s = settings(
            json!({ "precision": 0, "kpoints": 200, "functional": "LDA", "rkmax": "6.5", "broadening": "0.004",
            "energy_limit": "0.00001", "charge_limit": "0.001", "max_iterations": 30 }),
        );
        let (init, scf) = options(Some(&s)).unwrap();
        assert_eq!(
            init,
            ["-prec", "0", "-numk", "200", "-vxc", "LDA", "-rkmax", "6.5", "-fermit", "0.004"]
        );
        assert_eq!(scf, ["-ec", "0.00001", "-cc", "0.001", "-i", "30"]);
        let (init, scf) = options(Some(&settings(json!({ "spin_polarized": true, "kpoints": 100 })))).unwrap();
        assert_eq!(
            (init, scf),
            (
                vec!["-numk".to_string(), "100".into(), "-sp".into()],
                vec!["-sp".to_string()]
            )
        );
        let (init, _) = options(Some(&settings(json!({ "spin_polarized": true, "moments": "udn" })))).unwrap();
        assert_eq!(init, ["-sp", "-moments", "udn"]);
        let (_, scf) = options(Some(&settings(
            json!({ "spin_polarized": true, "fixed_moment": " 2.2 " }),
        )))
        .unwrap();
        assert_eq!(scf, ["-sp", "-fsm", "2.2"]);
        let (_, scf) = options(Some(&settings(json!({ "spin_polarized": true, "fixed_moment": "-1" })))).unwrap();
        assert_eq!(scf, ["-sp", "-fsm", "-1"]);
    }

    #[test]
    fn an_antiferromagnet_is_the_operation_between_its_spins() {
        let afm = |operation: &str, more: Value| {
            let mut body = json!({ "spin_polarized": true, "moments": "ud", "spin_operation": operation });
            for (key, value) in more.as_object().unwrap() {
                body[key] = value.clone();
            }
            settings(body)
        };
        let s = afm(" 0.5, 0.5 ,0.5", json!({}));
        assert_eq!(spin_operation(Some(&s)).unwrap().as_deref(), Some("0.5,0.5,0.5"));
        let (init, scf) = options(Some(&s)).unwrap();
        assert_eq!(init, ["-sp", "-moments", "ud"]);
        assert_eq!(scf, ["-sp", "-afm"]);
        let s = afm("0 -1 0 0.5;1 0 0  0.5 ; 0 0 1 0.5", json!({}));
        assert_eq!(
            spin_operation(Some(&s)).unwrap().as_deref(),
            Some("0 -1 0 0.5; 1 0 0 0.5; 0 0 1 0.5")
        );
        assert_eq!(
            spin_operation(Some(&afm(" auto ", json!({})))).unwrap().as_deref(),
            Some("auto")
        );
        assert!(spin_operation(Some(&afm("automatic", json!({})))).is_err());
        assert_eq!(spin_operation(None).unwrap(), None);
        assert_eq!(
            spin_operation(Some(&settings(json!({ "spin_polarized": true })))).unwrap(),
            None
        );
        for bad in [
            afm("0.5,0.5", json!({})),
            afm("0.5,0.5,0.5,0.5", json!({})),
            afm("0.5,0.5,x", json!({})),
            afm("0.5,0.5,1e0", json!({})),
            afm("0.5,0.5,-events", json!({})),
            afm("0 -1 0 0.5; 1 0 0 0.5", json!({})),
            afm("0 -1 0 0.5; 1 0 0 0.5; 0 0 1", json!({})),
            afm("0 -1 0 0.5; 1 0 0 0.5; 0 0 0.5 0.5", json!({})),
            afm("0 -3 0 0.5; 1 0 0 0.5; 0 0 1 0.5", json!({})),
            afm("0.5,0.5,0.5", json!({ "fixed_moment": "0" })),
            afm("0.5,0.5,0.5", json!({ "moments": "uu" })),
            afm("0.5,0.5,0.5", json!({ "spin_polarized": false, "moments": null })),
            settings(json!({ "spin_polarized": true, "spin_operation": "0.5,0.5,0.5" })),
        ] {
            assert!(options(Some(&bad)).is_err(), "{:?}", bad.spin_operation);
        }
    }

    #[test]
    fn densities_of_states_become_a_step_after_the_cycle() {
        let new = |body: Value| NewCalculation {
            project_id: "p".into(),
            name: "n".into(),
            struct_file: Some("s".into()),
            settings: Some(settings(body)),
        };
        let asked = request(new(json!({ "density_of_states": true })), "s".into(), false, None).unwrap();
        assert_eq!(asked.dos_options, Some(vec![]));
        assert_eq!(asked.bands_options, None);
        let plain = request(new(json!({ "kpoints": 100 })), "s".into(), false, None).unwrap();
        assert_eq!(plain.dos_options, None);
        // on a mesh of their own
        let dense = request(
            new(json!({ "density_of_states": true, "dos_kpoints": 5000 })),
            "s".into(),
            false,
            None,
        )
        .unwrap();
        assert_eq!(dense.dos_options, Some(vec!["-numk".to_string(), "5000".into()]));
        assert!(request(new(json!({ "dos_kpoints": 5000 })), "s".into(), false, None).is_err());
        assert!(request(
            new(json!({ "density_of_states": true, "dos_kpoints": 0 })),
            "s".into(),
            false,
            None
        )
        .is_err());
    }

    #[test]
    fn optical_spectra_become_the_options_of_optics() {
        let of = |settings: Value| {
            let settings: CalculationSettings = serde_json::from_value(settings).unwrap();
            optics_options(Some(&settings))
        };
        assert_eq!(of(json!({})).unwrap(), None);
        assert_eq!(
            of(json!({ "optical_spectra": true, "optics_kpoints": 3000 }))
                .unwrap()
                .unwrap(),
            ["-numk", "3000"]
        );
        assert_eq!(
            of(
                json!({ "optical_spectra": true, "optics_kpoints": 3000, "optics_above_fermi_ry": 3.5,
                "optics_broadening_ev": 0.05, "optics_shift_ev": 0.9 })
            )
            .unwrap()
            .unwrap(),
            ["-numk", "3000", "-de", "3.5", "-gamma", "0.05", "-shift", "0.9"]
        );
        assert_eq!(
            of(json!({ "optical_spectra": true, "optics_kpoints": 3000, "optics_drude_ev": 0.1 }))
                .unwrap()
                .unwrap(),
            ["-numk", "3000", "-drude", "0.1"]
        );
        assert_eq!(
            of(json!({ "optical_spectra": true, "optics_kpoints": 500, "optics_finer": 3 }))
                .unwrap()
                .unwrap(),
            ["-numk", "500", "-finer", "3"]
        );
        for wrong in [1, 16] {
            let refused = of(json!({ "optical_spectra": true, "optics_kpoints": 500, "optics_finer": wrong }));
            assert!(refused.unwrap_err().contains("2 to 15 times finer"), "{wrong}");
        }
        assert!(of(json!({ "optics_finer": 3 }))
            .unwrap_err()
            .contains("no optical spectra"));
        for (more, word) in [
            (json!({ "optics_drude_ev": 0.0 }), "between 0.001 and 5"),
            (
                json!({ "optics_drude_ev": 0.1, "optics_shift_ev": 1.0 }),
                "give one of the two",
            ),
        ] {
            let mut settings = json!({ "optical_spectra": true, "optics_kpoints": 3000 });
            settings
                .as_object_mut()
                .unwrap()
                .extend(more.as_object().unwrap().clone());
            let error = of(settings).unwrap_err();
            assert!(error.contains(word), "{word}: {error}");
        }
        for (settings, word) in [
            (json!({ "optical_spectra": true }), "need the number of k-points"),
            (json!({ "optics_kpoints": 3000 }), "no optical spectra are asked for"),
            (
                json!({ "optical_spectra": true, "optics_kpoints": 5 }),
                "between 10 and 1000000",
            ),
            (
                json!({ "optical_spectra": true, "optics_kpoints": 3000, "optics_broadening_ev": 9.0 }),
                "between 0 and 5",
            ),
            (
                json!({ "optical_spectra": true, "optics_kpoints": 3000, "optics_shift_ev": -1.0 }),
                "between 0 and 20",
            ),
            (
                json!({ "optical_spectra": true, "optics_kpoints": 3000, "optics_above_fermi_ry": 0.1 }),
                "between 0.5 and 50",
            ),
        ] {
            let error = of(settings).unwrap_err();
            assert!(error.contains(word), "{word}: {error}");
        }
        let asked: PostProcessing =
            serde_json::from_value(json!({ "optical_spectra": true, "optics_kpoints": 800 })).unwrap();
        let only = post(asked).unwrap();
        assert_eq!((only.bands_options, only.dos_options), (None, None));
        assert_eq!(only.optics_options.unwrap(), ["-numk", "800"]);
    }

    #[test]
    fn what_follows_a_converged_calculation_becomes_the_options_of_bands_and_dos() {
        let asked = |body: Value| post(serde_json::from_value::<PostProcessing>(body).unwrap());
        let both = asked(
            json!({ "band_structure": true, "band_points": 60, "band_weight_atom": 2,
            "band_weight_part": "d", "density_of_states": true, "dos_kpoints": 800 }),
        )
        .unwrap();
        assert_eq!(
            both.bands_options.unwrap(),
            ["-points", "60", "-atom", "2", "-part", "d"]
        );
        assert_eq!(both.dos_options.unwrap(), ["-numk", "800"]);
        let one = asked(json!({ "density_of_states": true })).unwrap();
        assert_eq!((one.bands_options, one.dos_options), (None, Some(vec![])));
        assert!(asked(json!({})).is_err());
        assert!(asked(json!({ "band_points": 60 })).is_err());
        assert!(asked(json!({ "density_of_states": true, "dos_kpoints": 0 })).is_err());
        // nothing of the calculation itself can be changed afterwards
        assert!(
            serde_json::from_value::<PostProcessing>(json!({ "density_of_states": true, "kpoints": 500 })).is_err()
        );
    }

    #[test]
    fn a_band_structure_becomes_the_options_of_wienx_bands() {
        assert_eq!(band_options(None).unwrap(), None);
        assert_eq!(band_options(Some(&settings(json!({ "kpoints": 100 })))).unwrap(), None);
        assert_eq!(
            band_options(Some(&settings(json!({ "band_structure": true })))).unwrap(),
            Some(vec![])
        );
        let s = settings(
            json!({ "band_structure": true, "band_points": 60, "band_path": " GAMMA 0 0 0, X 1/2 0 0 | Z 0 0 0.5, GAMMA 0 0 0 " }),
        );
        assert_eq!(
            band_options(Some(&s)).unwrap().unwrap(),
            [
                "-points",
                "60",
                "-corners",
                "GAMMA 0 0 0, X 1/2 0 0 | Z 0 0 0.5, GAMMA 0 0 0"
            ]
        );
        assert_eq!(
            band_options(Some(&settings(
                json!({ "band_structure": true, "band_weight_atom": 2, "band_weight_part": "d" })
            )))
            .unwrap()
            .unwrap(),
            ["-atom", "2", "-part", "d"]
        );
        assert_eq!(
            band_options(Some(&settings(
                json!({ "band_structure": true, "band_weight_atom": 1 })
            )))
            .unwrap()
            .unwrap(),
            ["-atom", "1", "-part", "total"]
        );
        for bad in [
            json!({ "band_points": 60 }),
            json!({ "band_path": "GAMMA 0 0 0, X 1 0 0" }),
            json!({ "band_structure": true, "band_points": 5 }),
            json!({ "band_structure": true, "band_path": "-klist" }),
            json!({ "band_structure": true, "band_path": "GAMMA 0 0 0; X 1 0 0" }),
            json!({ "band_weight_atom": 1 }),
            json!({ "band_structure": true, "band_weight_part": "p" }),
            json!({ "band_structure": true, "band_weight_atom": 0 }),
            json!({ "band_structure": true, "band_weight_atom": 1, "band_weight_part": "-insp" }),
        ] {
            assert!(band_options(Some(&settings(bad.clone()))).is_err(), "{bad}");
        }
    }

    #[test]
    fn settings_out_of_range_are_refused() {
        for bad in [
            json!({ "precision": 4 }),
            json!({ "kpoints": 0 }),
            json!({ "functional": "B3LYP" }),
            json!({ "rkmax": "20" }),
            json!({ "rkmax": "7; rm -rf" }),
            json!({ "broadening": "0" }),
            json!({ "broadening": "0.05" }),
            json!({ "energy_limit": "-0.1" }),
            json!({ "energy_limit": "1e-4" }),
            json!({ "charge_limit": "0" }),
            json!({ "max_iterations": 0 }),
            json!({ "moments": "ud" }),
            json!({ "spin_polarized": true, "moments": "" }),
            json!({ "spin_polarized": true, "moments": "u d" }),
            json!({ "spin_polarized": true, "moments": "-sp" }),
            json!({ "fixed_moment": "2" }),
            json!({ "spin_polarized": true, "fixed_moment": "" }),
            json!({ "spin_polarized": true, "fixed_moment": "2e0" }),
            json!({ "spin_polarized": true, "fixed_moment": "-NI" }),
            json!({ "spin_polarized": true, "fixed_moment": "--2" }),
        ] {
            assert!(options(Some(&settings(bad.clone()))).is_err(), "{bad}");
        }
        assert!(serde_json::from_value::<CalculationSettings>(json!({ "spin": true })).is_err());
    }

    #[test]
    fn a_structure_of_the_project_gets_symmetry_and_radii_unless_told_otherwise() {
        let new = |body: Value| serde_json::from_value::<NewCalculation>(body).unwrap();
        let of_project = request(
            new(json!({ "project_id": "p", "name": "n" })),
            "text".into(),
            true,
            None,
        )
        .unwrap();
        assert!(of_project.find_symmetry && of_project.set_radii && of_project.from_structure);
        let as_given = new(json!({ "project_id": "p", "name": "n", "settings": { "find_symmetry": false } }));
        let as_given = request(as_given, "text".into(), true, None).unwrap();
        assert!(!as_given.find_symmetry && as_given.set_radii);
        let file = request(
            new(json!({ "project_id": "p", "name": "n", "struct_file": "f" })),
            "f".into(),
            false,
            None,
        )
        .unwrap();
        assert!(!file.find_symmetry && !file.set_radii && !file.from_structure);
        let file =
            new(json!({ "project_id": "p", "name": "n", "struct_file": "f", "settings": { "find_symmetry": true } }));
        assert!(request(file, "f".into(), false, None).unwrap().find_symmetry);
        // rounded positions: a tolerance, only where the symmetry is looked for and within its range
        let with = |settings: Value| {
            request(
                new(json!({ "project_id": "p", "name": "n", "settings": settings })),
                "text".into(),
                true,
                None,
            )
        };
        let rounded = with(json!({ "symmetry_tolerance": "0.0002" })).unwrap();
        assert_eq!(rounded.symmetry_tolerance.as_deref(), Some("0.0002"));
        assert!(with(json!({ "symmetry_tolerance": "0.0002", "find_symmetry": false })).is_err());
        assert!(with(json!({ "symmetry_tolerance": "0.5" })).is_err());
        assert!(with(json!({ "symmetry_tolerance": "2e-4" })).is_err());
    }
}
