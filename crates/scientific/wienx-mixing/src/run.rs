//! `mixer` from its input files to its output files.

use crate::cell::{self, Cell};
use crate::charges::{self, Charges};
use crate::files::{self, Sum};
use crate::input::{self, Scheme};
use crate::matrices::Set;
use crate::multisecant::first::{self, Setting};
use crate::multisecant::later;
use crate::multisecant::pack::{Layout, Sphere};
use crate::multisecant::potential::Potentials;
use crate::multisecant::pseudo::{self, Geometry};
use crate::multisecant::state::{Histories, Main};
use crate::{energy, positions};
use std::f64::consts::PI;
use std::fmt::Write as _;
use wienx_core::fortran::{fixed_or_stars, scientific};
use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_math::mesh::integrate;
use wienx_math::Complex64;

/// The contents of the input files.
#[derive(Clone, Copy)]
pub struct Files<'a> {
    /// `case.struct`.
    pub structure: &'a str,
    /// `case.inm`.
    pub inm: &'a str,
    /// `case.inc`.
    pub inc: &'a str,
    /// `case.scf`, with the lines of this iteration up to `lcore`.
    pub scf: &'a str,
    /// `case.clmval`.
    pub valence: &'a str,
    /// `case.clmcor`, if there is one.
    pub core: Option<&'a str>,
    /// `case.clmsc`, if there is one: a density that is added to the valence density, harmonic by harmonic and
    /// plane wave by plane wave. In a cycle with superposed core densities it is the core density of all atoms.
    pub semicore: Option<&'a str>,
    /// Whether the file `.lcore` exists: `case.clmsc` then holds the superposed core densities, and its
    /// spherical part is reported as the core charge of each sphere.
    pub superposed_core: bool,
    /// `case.clmsum_old`: the density this iteration started from, if there is one.
    pub old: Option<&'a str>,
    /// `case.broyd1`: the state of the multisecant schemes, if the file exists.
    pub history: Option<&'a [u8]>,
    /// `case.in1`, which the multisecant schemes read and rewrite.
    pub in1: Option<&'a str>,
    /// `case.in1c`, taken in its place without inversion symmetry.
    pub in1c: Option<&'a str>,
    /// `case.broyd2`: the lists of the multisecant schemes, one entry per iteration.
    pub histories: Option<&'a [u8]>,
    /// The file of a step of the multisecant schemes (`case.broyd2NNN`), if it exists.
    pub steps: &'a dyn Fn(usize) -> Option<Vec<u8>>,
    /// Whether the file `.Restart` exists: the mark that the multisecant scheme left at a restart.
    pub restart_mark: bool,
    /// The file `.BLim`, if it exists: a step bound for one call of the multisecant scheme.
    pub step_limit: Option<&'a str>,
    /// The files of spin down in a spin-polarized calculation; the files above are then those of spin up
    /// (`case.clmvalup`, `case.clmcorup`, `case.clmscup`, `case.clmup_old`).
    pub down: Option<Down<'a>>,
    /// With an orbital potential (`mixer -orb`): the density matrices, which are mixed with the density.
    pub matrices: Option<Matrices<'a>>,
    /// `case.incup` and `case.incdn`, if a spin-polarized calculation has them.
    pub inc_of_spins: Option<(&'a str, &'a str)>,
}

/// The files of the density matrices of an orbital potential.
#[derive(Clone, Copy)]
pub struct Matrices<'a> {
    /// `case.dmatup` and `case.dmatdn` as `lapw2 -orb` wrote them.
    pub new: [Option<&'a str>; 2],
    /// `case.dmatup_old` and `case.dmatdn_old`: the mixed matrices of the iteration before.
    pub old: [Option<&'a str>; 2],
}

/// The densities of spin down.
#[derive(Clone, Copy)]
pub struct Down<'a> {
    /// `case.clmvaldn`.
    pub valence: &'a str,
    /// `case.clmcordn`, if there is one.
    pub core: Option<&'a str>,
    /// `case.clmscdn`, if there is one.
    pub semicore: Option<&'a str>,
    /// `case.clmdn_old`, if there is one.
    pub old: Option<&'a str>,
}

/// The state files that a multisecant step leaves for the next iteration.
#[derive(Debug, Clone)]
pub struct State {
    /// `case.broyd1`.
    pub main: Vec<u8>,
    /// `case.broyd2`.
    pub histories: Vec<u8>,
    /// The file of this iteration, if it is kept: its number (`case.broyd2NNN`) and its contents.
    pub step: Option<(usize, Vec<u8>)>,
    /// The number of the file of an old iteration that is to be removed.
    pub delete: Option<usize>,
    /// `case.in1` with its first line rewritten (the flag: it is `case.in1c`), from the second step on.
    pub in1: Option<(bool, String)>,
    /// Files that the original leaves in the directory for its next call after a restart from a converged
    /// density (`.BLim`, `.Restart`), with their contents.
    pub marks: Vec<(&'static str, String)>,
    /// True if the step took the bound of the file `.BLim`, which is then to be removed. The mark `.Restart`
    /// is used up by every call.
    pub used_step_limit: bool,
}

/// What `mixer` writes.
#[derive(Debug, Clone)]
pub struct Output {
    /// `case.scfm`.
    pub scf: String,
    /// `case.clmsum`.
    pub density: String,
    /// `case.clmup` and `case.clmdn` of a spin-polarized calculation.
    pub spins: Option<(String, String)>,
    /// `case.struct` with the positions at full precision, if the file did not have them yet.
    pub structure: Option<String>,
    /// Number of the iteration.
    pub iteration: i32,
    /// Total energy, Ry.
    pub energy: f64,
    /// Charge distance to the density of the iteration before (`:DIS`), if there is one.
    pub distance: Option<f64>,
    /// Share of the new density in the mixed one.
    pub factor: f64,
    /// Charges of the mixed density.
    pub charges: Charges,
    /// The state of the multisecant schemes after this step; `None` for straight mixing.
    pub state: Option<State>,
    /// True if there was no old density: the original then empties `case.broyd1`.
    pub clear_history: bool,
    /// With [`Files::matrices`]: the mixed density matrices, `case.dmatup` and `case.dmatdn`.
    pub matrices: Option<Vec<String>>,
}

/// Regularization of the multisecant methods, which the line `:MIX` shows also for straight mixing.
const REGULARIZATION: f64 = 2e-4;

fn scale(values: &mut [Complex64], factor: f64) {
    for v in values {
        *v = Complex64::new(v.re * factor, v.im * factor);
    }
}

/// One of the density files of a spin, read if it has content.
fn density(text: Option<&str>, points: &[usize], name: &str) -> Result<Option<files::Density>> {
    text.filter(|t| files::present(t))
        .map(|t| files::read(t, points, name))
        .transpose()
}

/// Runs `mixer`.
///
/// # Errors
/// If a file cannot be read, the files do not fit together, the charge is far from that of the nuclei, or the
/// input asks for something that is not available.
#[allow(clippy::too_many_lines)]
pub fn run(files: &Files<'_>) -> Result<Output> {
    let structure: Structure = files.structure.parse()?;
    let points: Vec<usize> = structure.sites.iter().map(|s| s.mesh_points).collect();
    let multiplicity: Vec<usize> = structure.sites.iter().map(|s| s.positions.len()).collect();
    let cell = Cell::new(&structure)?;
    let inversion = cell::inversion(&structure);
    let spins = if files.down.is_some() { 2 } else { 1 };
    // Names of the files for messages: `case.clmval`, or `case.clmvalup` and `case.clmvaldn`.
    let name = |base: &str, spin: usize| match (spins, spin) {
        (1, _) => format!("case.{base}"),
        (_, 0) => format!("case.{base}up"),
        _ => format!("case.{base}dn"),
    };
    let old_name = |spin: usize| match (spins, spin) {
        (1, _) => "case.clmsum_old",
        (_, 0) => "case.clmup_old",
        _ => "case.clmdn_old",
    };
    let mut w = String::new();
    let (mut warning, mut info) = (false, false);
    // The density matrices: those of the iteration before are read first. If there were none, or others, the
    // iteration is mixed straight with a small factor, and the matrices pass as they are.
    let mut matrices = None;
    let mut matrices_changed = false;
    if let Some(given) = &files.matrices {
        let mut old = Set::read(given.old, &mut w)?;
        let new = Set::read(given.new, &mut w)?;
        if new.spins.len() != old.spins.len() || new.rows() != old.rows() || !new.same_shape(&old) {
            matrices_changed = true;
            old = new.clone();
            w.push_str(":WARNING: Density Matrix or Orbital Potential has changed\n");
            warning = true;
        }
        if !new.is_empty() {
            matrices = Some((new, old));
        }
    }

    let mut places = positions::read(files.structure, &structure)?;
    if places.reset {
        w.push_str(":INFO   : Resetting atomic positions\n");
        info = true;
    }
    if places.precise {
        positions::fix_precise(&structure, &mut places.list);
    }
    positions::symmetrize(&structure, &mut places.list);
    let new_structure = (!places.precise).then(|| positions::write(files.structure, &places.list));

    let summary = energy::read(files.scf, files.inc, files.inc_of_spins, spins, &multiplicity)?;
    warning |= summary.warning;
    info |= summary.info;
    let mut input = input::read(files.inm)?;
    if matrices_changed {
        let (Scheme::Pratt(given) | Scheme::Multisecant { factor: given, .. }) = input.scheme;
        input.scheme = Scheme::Pratt(given.min(0.05));
    }

    // The files of each spin.
    let mut texts = vec![(files.valence, files.core, files.semicore, files.old)];
    if let Some(down) = &files.down {
        texts.push((down.valence, down.core, down.semicore, down.old));
    }
    let (mut valence, mut core, mut semicore, mut old) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for (spin, (v, c, s, o)) in texts.into_iter().enumerate() {
        if !files::present(v) {
            return Err(Error::Invalid(format!("{} is empty", name("clmval", spin))));
        }
        valence.push(files::read(v, &points, &name("clmval", spin))?);
        core.push(density(c, &points, &name("clmcor", spin))?);
        semicore.push(density(s, &points, &name("clmsc", spin))?);
        old.push(density(o, &points, old_name(spin))?);
    }
    if spins == 2 {
        for (list, base) in [(&core, "clmcor"), (&semicore, "clmsc")] {
            if list[0].is_some() != list[1].is_some() {
                return Err(Error::Invalid(format!(
                    "only one of {} and {} has a density: a spin-polarized calculation needs both",
                    name(base, 0),
                    name(base, 1)
                )));
            }
        }
        if old[0].is_some() != old[1].is_some() {
            return Err(Error::Invalid(
                "only one of case.clmup_old and case.clmdn_old has a density: a spin-polarized calculation needs both"
                    .into(),
            ));
        }
        if valence[0].lm != valence[1].lm {
            return Err(Error::Invalid(
                "the lattice harmonics of case.clmvalup and case.clmvaldn differ".into(),
            ));
        }
    }
    for spin in 0..spins {
        if semicore[spin].as_ref().is_some_and(|s| s.lm != valence[spin].lm) {
            return Err(Error::Invalid(format!(
                "the lattice harmonics of {} and {} differ: such files cannot be added",
                name("clmsc", spin),
                name("clmval", spin)
            )));
        }
    }
    let have_old = old[0].is_some();
    let mut factor = match (input.scheme, have_old) {
        (_, false) => 1.0,
        (Scheme::Pratt(factor), true) => factor,
        (Scheme::Multisecant { .. }, true) => 0.0,
    };
    let mut state = None;
    let mut mix_line = None;

    // The densities in the spheres: valence, with its spherical part brought to the norm of the core density,
    // plus core (half of what the file of a spin holds in a spin-polarized calculation).
    let sqfp = (4.0 * PI).sqrt();
    let share = 1.0 / spins as f64;
    let mut clm: Vec<Vec<Vec<Vec<f64>>>> = valence.iter().map(|v| v.values.clone()).collect();
    let mut nucleus = Vec::new();
    // Densities at the nucleus averaged over its Thomson sphere, per atom: valence, semi-core and core of
    // each spin.
    let mut thomson = vec![[[0.0_f64; 2]; 3]; structure.sites.len()];
    for (jatom, site) in structure.sites.iter().enumerate() {
        let r0 = site.r0;
        let (r, dx) = charges::mesh(r0, site.rmt, site.mesh_points);
        let label = format!(":CINT{:03} Core Integral Atom {:3}", jatom + 1, jatom + 1);
        // One line for the core charges: that of one density, or those of both spins and their sum.
        let core_line = |q: &[f64], w: &mut String| {
            if let [up, down] = q {
                let _ = writeln!(
                    w,
                    "{label} Up {} Dn{} Total{}",
                    fixed_or_stars(*up, 13, 8),
                    fixed_or_stars(*down, 11, 6),
                    fixed_or_stars(up + down, 13, 8)
                );
            } else {
                let _ = writeln!(w, "{label} {}", fixed_or_stars(q[0], 13, 8));
            }
        };
        let mut at = [0.0_f64; 4];
        for spin in 0..spins {
            at[0] += clm[spin][jatom][0][0] / r0.powi(2) / sqfp;
            if spins == 2 {
                thomson[jatom][0][spin] = charges::at_nucleus(&clm[spin][jatom][0], &r, site.z, dx, sqfp)?;
            }
        }
        if semicore[0].is_some() {
            let mut q = Vec::new();
            for spin in 0..spins {
                let rho = &semicore[spin].as_ref().expect("checked above").values[jatom];
                at[1] += rho[0][0] / r0.powi(2) / sqfp;
                if spins == 2 {
                    thomson[jatom][1][spin] = charges::at_nucleus(&rho[0], &r, site.z, dx, sqfp)?;
                }
                if files.superposed_core {
                    let scaled: Vec<f64> = rho[0].iter().map(|v| sqfp * v).collect();
                    q.push(integrate(&r, dx, &scaled));
                }
                for (sum, part) in clm[spin][jatom].iter_mut().zip(rho) {
                    for (a, b) in sum.iter_mut().zip(part) {
                        *a += b;
                    }
                }
            }
            if files.superposed_core {
                core_line(&q, &mut w);
            }
        }
        for spin in 0..spins {
            for v in &mut clm[spin][jatom][0] {
                *v *= sqfp;
            }
        }
        if core[0].is_some() {
            let mut q = Vec::new();
            for spin in 0..spins {
                let rho = &core[spin].as_ref().expect("checked above").values[jatom][0];
                at[2] += rho[0] / r0.powi(2) / 4.0 / PI / spins as f64;
                if spins == 2 {
                    thomson[jatom][2][spin] = charges::at_nucleus(rho, &r, site.z, dx, 0.5)?;
                }
                q.push(integrate(&r, dx, rho));
                for (a, b) in clm[spin][jatom][0].iter_mut().zip(rho) {
                    *a += share * b;
                }
            }
            if spins == 2 {
                core_line(&[q[0] * 0.5, q[1] * 0.5], &mut w);
            } else {
                core_line(&q, &mut w);
            }
        }
        for spin in 0..spins {
            at[3] += clm[spin][jatom][0][0] / r0.powi(2) / 4.0 / PI;
        }
        nucleus.push(at);
        for spin in 0..spins {
            if old[spin]
                .as_ref()
                .is_some_and(|o| o.lm[jatom] != valence[spin].lm[jatom])
            {
                return Err(Error::Invalid(format!(
                    "the lattice harmonics of atom {} differ between {} and {}: a change of the list is not \
                     available",
                    jatom + 1,
                    name("clmval", spin),
                    old_name(spin)
                )));
            }
        }
    }
    w.push_str(
        "\n       DENSITY AT NUCLEUS\n        JATOM        VALENCE       SEMI-CORE          CORE           TOTAL\n",
    );
    for (jatom, values) in nucleus.iter().enumerate() {
        let _ = write!(w, ":RTO{:03}: {:3}", jatom + 1, jatom + 1);
        for v in values {
            w.push_str(&fixed_or_stars(*v, 16, 6));
        }
        w.push('\n');
    }
    // Both spins hold the same density (a calculation that is spin-polarized in name only): the original
    // then prints as without spin polarization.
    let same = spins == 2 && thomson.iter().flatten().all(|v| (v[0] - v[1]).abs() <= 1e-12);
    if spins == 2 && !same {
        w.push_str("\n       HYPERFINE FIELDS FOR THOMSON RADIUS\n");
        for (jatom, parts) in thomson.iter().enumerate() {
            let total: [f64; 2] = std::array::from_fn(|spin| parts[0][spin] + parts[1][spin] + parts[2][spin]);
            let _ = write!(w, ":HFF{:03}:     ", jatom + 1);
            for (k, v) in parts.iter().chain([&total]).enumerate() {
                w.push_str(&fixed_or_stars((v[0] - v[1]) * 524.3, if k == 0 { 12 } else { 16 }, 3));
            }
            w.push_str(" (KGAUSS)\n");
        }
    }

    // The plane waves.
    let mut lists = Vec::new();
    for (spin, density) in valence.iter().enumerate() {
        lists.push(
            density
                .waves
                .as_ref()
                .ok_or_else(|| Error::Invalid(format!("{} has no plane waves", name("clmval", spin))))?,
        );
    }
    let vectors = &lists[0].0;
    if spins == 2 && lists[1].0 != *vectors {
        return Err(Error::Invalid(
            "the lists of plane waves of case.clmvalup and case.clmvaldn differ".into(),
        ));
    }
    let count = vectors.len();
    let mut new: Vec<Vec<Complex64>> = lists.iter().map(|l| l.1.clone()).collect();
    let mut before = vec![vec![Complex64::new(0.0, 0.0); count]; spins];
    for spin in 0..spins {
        if let Some(old) = &old[spin] {
            let (k, c) = old
                .waves
                .as_ref()
                .ok_or_else(|| Error::Invalid(format!("{} has no plane waves", old_name(spin))))?;
            if k != vectors {
                return Err(Error::Invalid(format!(
                    "the lists of plane waves of {} and {} differ: a change of the list is not available",
                    name("clmval", spin),
                    old_name(spin)
                )));
            }
            before[spin].clone_from(c);
        }
    }
    let last = spins - 1;
    let mut used = count;
    while used > 0 && lists[0].1[used - 1].norm() <= 1e-15 && lists[last].1[used - 1].norm() <= 1e-15 {
        used -= 1;
    }
    if used == 0 {
        return Err(Error::Invalid(format!(
            "{}: all plane-wave coefficients are zero",
            name("clmval", 0)
        )));
    }
    for spin in 0..spins {
        if let Some(semicore) = &semicore[spin] {
            // the list is cut by the valence density alone, as in the original ("core with .lcore converges
            // badly")
            let (k, c) = semicore
                .waves
                .as_ref()
                .ok_or_else(|| Error::Invalid(format!("{} has no plane waves", name("clmsc", spin))))?;
            if k.len() > count || k[..] != vectors[..k.len()] {
                return Err(Error::Invalid(format!(
                    "the lists of plane waves of {} and {} differ: such files cannot be added",
                    name("clmsc", spin),
                    name("clmval", spin)
                )));
            }
            for (a, b) in new[spin].iter_mut().zip(c) {
                *a += b;
            }
        }
        for v in new[spin][used..].iter_mut().chain(&mut before[spin][used..]) {
            *v = Complex64::new(0.0, 0.0);
        }
    }
    let _ = writeln!(w, ":K-LIST:Reduced k-vector list {count:8}{used:8}");

    if !inversion {
        // A star and the star of the opposite vectors hold conjugate coefficients (apart from the phase): both
        // densities are made to obey that.
        for i in 1..used {
            let (members, phases) = cell::star(&structure, vectors[i]);
            'search: for j in i.saturating_sub(50).max(1)..=i {
                for (member, phase) in members.iter().zip(&phases) {
                    if (0..3).all(|x| vectors[j][x] + member[x] == 0) {
                        for list in new.iter_mut().zip(&mut before).flat_map(|(a, b)| [a, b]) {
                            let (a, b) = (list[i], list[j]);
                            let (p, q) = (a + (b * phase).conj(), b + (a * phase).conj());
                            list[i] = Complex64::new(0.5 * p.re, 0.5 * p.im);
                            list[j] = Complex64::new(0.5 * q.re, 0.5 * q.im);
                        }
                        break 'search;
                    }
                }
            }
        }
    }
    let zero = Complex64::new(0.0, 0.0);
    for i in (0..used).rev() {
        // Tiny coefficients become zero: for the first spin each density by itself, then both densities of
        // both spins where the new one is tiny for both.
        if new[0][i].norm() < 1e-16 {
            new[0][i] = zero;
        }
        if before[0][i].norm() < 1e-16 {
            before[0][i] = zero;
        }
        if new[0][i].norm() < 1e-16 && new[last][i].norm() < 1e-16 {
            for spin in 0..spins {
                new[spin][i] = zero;
                before[spin][i] = zero;
            }
        }
        if !inversion && new[0][i].im.abs() < 1e-15 && new[last][i].im.abs() < 1e-15 {
            for spin in 0..spins {
                new[spin][i].im = 0.0;
                before[spin][i].im = 0.0;
            }
        }
    }

    // Charges and normalisation of the new density.
    let step = charges::step_function(&cell, &structure, &places.list, &vectors[..used], inversion);
    w.push_str("     \n       CHARGES OF NEW CHARGE DENSITY\n");
    let found = charges::charges(
        &cell,
        &structure,
        &step,
        &new,
        &clm,
        'N',
        summary.pseudo_charge,
        same,
        &mut w,
    );
    let (new_pseudo, new_error) = (
        found.pseudo,
        charges::charge_error(&structure, &found, input.background),
    );
    if let Some(f) = charges::normalize_waves(
        &structure,
        &found,
        input.background,
        input.renormalize,
        &mut w,
        &mut warning,
    )? {
        for list in &mut new {
            scale(&mut list[..used], f);
        }
    }

    // The density before, the distance to it, and the mixture.
    let mut mixed = vec![vec![zero; count]; spins];
    let mut distance = None;
    if have_old {
        let mut old_clm: Vec<Vec<Vec<Vec<f64>>>> = old
            .iter()
            .map(|o| o.as_ref().expect("checked above").values.clone())
            .collect();
        w.push_str("     \n       CHARGES OF OLD CHARGE DENSITY\n");
        let found = charges::charges(&cell, &structure, &step, &before, &old_clm, 'O', None, same, &mut w);
        let f = charges::renormalize(&structure, &found, input.background, input.renormalize, 2, &mut w);
        if (f - 1.0).abs() > 1e-14 {
            let _ = writeln!(w, "\n:VSOld: Total Rescaling {}", fixed_or_stars(f, 12, 8));
            for v in old_clm.iter_mut().flatten().flatten().flatten() {
                *v *= f;
            }
            for list in &mut before {
                scale(&mut list[..used], f);
            }
        }
        w.push_str("     \n       CONVERGENCE TEST\n");
        let old_error = charges::charge_error(&structure, &found, input.background);
        let old_pseudo = found.pseudo;
        let (total, each) = charges::distance_parts(&structure, &clm, &old_clm, same, &mut w);
        distance = Some(total);
        if let Scheme::Multisecant {
            factor: greed,
            memories,
        } = input.scheme
        {
            // The first step of a history (qmix9.f without memory).
            let star_size = |g: [i32; 3]| cell::star(&structure, g).0.len();
            let b = &cell.br1;
            let squared = |g: [i32; 3]| {
                let sk = [f64::from(g[0]), f64::from(g[1]), f64::from(g[2])];
                let ssk: [f64; 3] = std::array::from_fn(|i| sk[0] * b[i][0] + sk[1] * b[i][1] + sk[2] * b[i][2]);
                ssk[0] * ssk[0] + ssk[1] * ssk[1] + ssk[2] * ssk[2]
            };
            let spheres: Vec<Sphere> = structure
                .sites
                .iter()
                .zip(&clm[0])
                .map(|(site, values)| Sphere {
                    multiplicity: site.positions.len() as u32,
                    r0: site.r0,
                    dx: charges::mesh(site.r0, site.rmt, site.mesh_points).1,
                    points: site.mesh_points,
                    harmonics: values.len(),
                })
                .collect();
            let mut layout = Layout::new(
                inversion,
                spins,
                &vectors[..used],
                &star_size,
                &squared,
                cell.volume,
                spheres,
            );
            let (mut position, mut residual) = layout.pack(&before, &new, &old_clm, &clm);
            if let Some((new, old)) = &matrices {
                // the density matrices follow the density in the vector
                let (p, f) = (old.packed(&multiplicity), new.packed(&multiplicity));
                layout.matrices = p.len();
                residual.extend(f.iter().zip(&p).map(|(f, p)| f - p));
                position.extend(p);
            }
            let layout = layout;
            let atoms: usize = multiplicity.iter().sum();
            let largest = each.iter().copied().fold(-1.0_f64, f64::max);
            let squares: f64 = each
                .iter()
                .enumerate()
                .map(|(i, q)| q * q * multiplicity[i / spins] as f64)
                .sum();
            let rms = (0.5 * squares / (atoms * spins) as f64).sqrt();
            let transition = structure
                .sites
                .iter()
                .any(|s| (s.z > 20.0 && s.z <= 29.0) || (s.z > 38.0 && s.z <= 47.0) || s.z > 56.0);
            let setting = Setting {
                factor: greed,
                memories,
                distance: total.max(largest / 3.0).max(rms),
                largest,
                transition,
                charge_error: new_error + old_error,
                atoms_in_cell: atoms as u32,
                restart: files.restart_mark,
                step_limit: match files.step_limit {
                    Some(text) => Some(
                        text.split([' ', ','])
                            .find(|t| !t.trim().is_empty())
                            .and_then(|t| t.trim().replace(['d', 'D'], "e").parse::<f64>().ok())
                            .ok_or_else(|| Error::Invalid("the file .BLim does not hold a number".into()))?,
                    ),
                    None => None,
                },
            };
            let in1 = if inversion { files.in1 } else { files.in1c }.ok_or_else(|| {
                Error::Invalid(
                    "the multisecant scheme reads case.in1 (case.in1c without inversion), which is missing".into(),
                )
            })?;
            let past = files.history.and_then(Main::read);
            if let Some(main) = &past {
                // A step with the history of the earlier ones.
                let histories = Histories::read(files.histories.unwrap_or(&[]));
                let potentials = Potentials::read(files.scf, structure.sites.len());
                let taken = later::step(
                    &layout,
                    &position,
                    &residual,
                    &setting,
                    used,
                    in1,
                    &later::Past {
                        main,
                        histories: &histories,
                        step: files.steps,
                    },
                    &potentials,
                )?;
                w.push_str(&taken.text);
                layout.unpack(&taken.position, &mut mixed, &mut clm);
                if let Some((new, _)) = &mut matrices {
                    new.unpack(&taken.position[layout.length..], &multiplicity);
                }
                mix_line = Some(taken.mix_line);
                factor = taken.greed;
                state = Some(State {
                    main: taken.main.write(),
                    histories: taken.histories.write(),
                    step: taken.file,
                    delete: taken.delete,
                    in1: Some((!inversion, later::rewrite_in1(in1, &taken.in1_line))),
                    marks: Vec::new(),
                    used_step_limit: true,
                });
            } else {
                let mut taken = first::step(&layout, &position, &residual, &setting, used, in1)?;
                w.push_str(&taken.text);
                layout.unpack(&taken.position, &mut mixed, &mut clm);
                if let Some((new, _)) = &mut matrices {
                    new.unpack(&taken.position[layout.length..], &multiplicity);
                }
                if new_error + old_error <= 0.5 && (new_pseudo - old_pseudo).abs() > 0.125 {
                    let lengths: Vec<f64> = vectors[..used].iter().map(|g| squared(*g).sqrt()).collect();
                    let stars: Vec<usize> = vectors[..used].iter().map(|g| star_size(*g)).collect();
                    let radii: Vec<f64> = structure.sites.iter().map(|s| s.rmt).collect();
                    let geometry = Geometry {
                        inversion,
                        volume: cell.volume,
                        multiplicities: &multiplicity,
                        radii: &radii,
                        positions: &places.list,
                        vectors: &vectors[..used],
                        lengths: &lengths,
                        stars: &stars,
                    };
                    pseudo::compensate(&geometry, &mut mixed, &new, same, &mut w);
                    taken.main.scalars.flags[3] = true;
                }
                factor = taken.greed;
                state = Some(State {
                    main: taken.main.write(),
                    histories: taken.histories.write(),
                    step: Some((1, taken.first_file)),
                    delete: None,
                    in1: None,
                    marks: if taken.restart {
                        vec![
                            (".BLim", " 0.1D0\n".to_string()),
                            (".Restart", " Restart\n".to_string()),
                        ]
                    } else {
                        Vec::new()
                    },
                    used_step_limit: false,
                });
            }
            if !inversion {
                for v in new.iter_mut().flat_map(|list| &mut list[..used]) {
                    if v.im.abs() < 1e-15 {
                        v.im = 0.0;
                    }
                }
            }
        } else {
            if let Some((new, old)) = &mut matrices {
                new.mix(old, factor);
            }
            let rest = 1.0 - factor;
            for (new, old) in clm
                .iter_mut()
                .flatten()
                .flatten()
                .zip(old_clm.iter().flatten().flatten())
            {
                for (a, b) in new.iter_mut().zip(old) {
                    *a = *a * factor + rest * b;
                }
            }
            for spin in 0..spins {
                for i in 0..used {
                    mixed[spin][i] = Complex64::new(
                        new[spin][i].re * factor + rest * before[spin][i].re,
                        new[spin][i].im * factor + rest * before[spin][i].im,
                    );
                }
            }
        }
    } else {
        for spin in 0..spins {
            for i in 0..used {
                mixed[spin][i] = if inversion {
                    Complex64::new(new[spin][i].re, 0.0)
                } else {
                    new[spin][i]
                };
            }
        }
    }
    match mix_line {
        Some(line) => {
            let _ = writeln!(w, "{line}");
        }
        None => {
            let _ = writeln!(
                w,
                ":MIX  :  PRATT  REGULARIZATION: {} GREED:{} {:16}",
                scientific(REGULARIZATION, 9, 2),
                fixed_or_stars(factor, 8, 5),
                ""
            );
        }
    }
    w.push_str("     \n       CHARGES OF MIXED CHARGE DENSITY\n");
    let found = charges::charges(&cell, &structure, &step, &mixed, &clm, 'C', None, same, &mut w);
    let f = charges::renormalize(&structure, &found, input.background, input.renormalize, 3, &mut w);
    if (f - 1.0).abs() > 1e-14 {
        let _ = writeln!(w, "\n:VSNew: Total Rescaling {}", fixed_or_stars(f, 12, 8));
        for v in clm.iter_mut().flatten().flatten().flatten() {
            *v *= f;
        }
        for list in &mut mixed {
            scale(&mut list[..used], f);
        }
    }

    // The first stars with a coefficient, for the eye.
    w.push_str(if inversion {
        "\nPW CHANGE     H    K    L      Current       Change    Residue\n"
    } else {
        "\nPW CHANGE     H    K    L             Current                    Change               Residue\n"
    });
    for spin in 0..spins {
        if spin == 1 && same {
            break;
        }
        let tag = match (spins, spin) {
            (1, _) => "TO",
            (_, 0) => "UP",
            _ => "DN",
        };
        if spin == 1 {
            w.push_str("  \n");
        }
        let (mixed, before, new) = (&mixed[spin], &before[spin], &new[spin]);
        let mut shown = 0;
        for j in 0..count.min(120) {
            if mixed[j].norm() > 1e-12 {
                shown += 1;
                let k = vectors[j];
                let (change, residue) = (mixed[j] - before[j], new[j] - before[j]);
                let _ = write!(w, ":P{tag}{:03}:  {:5}{:5}{:5} ", j + 1, k[0], k[1], k[2]);
                let small = |v: f64| scientific(v, 11, 3);
                if inversion {
                    let _ = writeln!(
                        w,
                        "{}{}{}",
                        scientific(mixed[j].re, 15, 8),
                        small(change.re),
                        small(residue.re)
                    );
                } else {
                    let _ = writeln!(
                        w,
                        "{}{}{}{}{}{}",
                        scientific(mixed[j].re, 15, 8),
                        scientific(mixed[j].im, 15, 8),
                        small(change.re),
                        small(change.im),
                        small(residue.re),
                        small(residue.im)
                    );
                }
            }
            if shown == 12 {
                break;
            }
        }
    }
    for v in mixed.iter_mut().flat_map(|list| &mut list[..used]) {
        if v.norm() < 1e-16 {
            *v = zero;
        }
    }
    let file = |values: &[Vec<Vec<f64>>], mixed: &[Complex64], spin: usize, bare: bool| {
        files::sum(&Sum {
            iteration: summary.iteration,
            title: &structure.title,
            lattice: &structure.lattice,
            lengths: structure.lengths,
            points: points[0],
            lm: &valence[0].lm,
            values,
            vectors,
            mixed,
            old: &before[spin],
            new: &new[spin],
            used,
            inversion,
            bare,
        })
    };
    let (density, of_spins) = if spins == 2 {
        let up = file(&clm[0], &mixed[0], 0, false);
        let down = file(&clm[1], &mixed[1], 1, false);
        let mut total = clm[0].clone();
        for (a, b) in total
            .iter_mut()
            .flatten()
            .flatten()
            .zip(clm[1].iter().flatten().flatten())
        {
            *a += b;
        }
        let waves: Vec<Complex64> = mixed[0].iter().zip(&mixed[1]).map(|(a, b)| a + b).collect();
        (file(&total, &waves, 0, true), Some((up, down)))
    } else {
        (file(&clm[0], &mixed[0], 0, false), None)
    };

    // The mixed density matrices.
    let mut matrix_files = None;
    if let Some((mixed, _)) = &mut matrices {
        let (texts, marked) = mixed.write(&mut w, distance.unwrap_or(f64::INFINITY));
        warning |= marked;
        matrix_files = Some(texts);
    }

    // Energy and forces.
    let stars = if warning {
        "*WARNING**"
    } else if info {
        "**INFO****"
    } else {
        "**********"
    };
    if let Some(kinetic) = summary.kinetic {
        let _ = writeln!(
            w,
            "\n:EKIN : {stars} KINETIC ENERGY (Ry)={}\n",
            fixed_or_stars(kinetic, 22, 8)
        );
    }
    let _ = writeln!(
        w,
        "\n:ENE  : {stars} TOTAL ENERGY IN Ry ={}\n",
        fixed_or_stars(summary.total, 22, 8)
    );
    let brat = cell.force_matrix();
    let mut lattice_forces = Vec::new();
    // with the forces of the valence states (:FVA) the sums are total forces
    let total = summary.valence_forces;
    let kind = if total { " total forces\n" } else { " partial forces\n" };
    for (jatom, (site, force)) in structure.sites.iter().zip(&summary.forces).enumerate() {
        let Some(mut f) = *force else { continue };
        // A component whose lattice harmonic the atom does not have must vanish.
        let has = |l: i32, m: i32| valence[0].lm[jatom].contains(&(l, m));
        for (component, present) in [(1, has(1, 1)), (2, has(-1, 1)), (3, has(1, 0))] {
            if !present && f[component].abs() > 0.0001 {
                f[component] = 0.0;
            }
        }
        f[0] = (f[1].powi(2) + f[2].powi(2) + f[3].powi(2)).sqrt();
        let _ = write!(w, ":FOR{:03}: {:3}.ATOM", jatom + 1, jatom + 1);
        for v in f {
            w.push_str(&fixed_or_stars(v, 15, if total { 6 } else { 3 }));
        }
        w.push_str(kind);
        let mut local = site.local_rotation;
        positions::snap(&mut local);
        let inverse = cell::invert(&local)?;
        let mut global = [0.0; 3];
        for (i, g) in global.iter_mut().enumerate() {
            for j in 0..3 {
                *g += inverse[j][i] * f[j + 1];
            }
        }
        let mut along = [0.0; 3];
        for (i, a) in along.iter_mut().enumerate() {
            for j in 0..3 {
                *a += brat[j][i] * global[j];
            }
        }
        lattice_forces.push((jatom + 1, along));
    }
    if !lattice_forces.is_empty() {
        w.push_str("       TOTAL FORCE WITH RESPECT TO THE GLOBAL COORDINATE SYSTEM:\n");
    }
    // the sum over all atoms of the cell, each force turned to its atom; as in the original the count of the
    // atoms goes on only over those that have a force
    let rotations = if total {
        cell::equivalent_rotations(&structure)?
    } else {
        Vec::new()
    };
    let (mut sum, mut index) = ([0.0; 3], 0);
    for (number, f) in &lattice_forces {
        let (number, f) = (*number, *f);
        let _ = write!(w, ":FGL{number:03}: {number:3}.ATOM            ");
        for v in f {
            w.push_str(&fixed_or_stars(v, 16, 9));
        }
        w.push_str(kind);
        if total {
            for _ in 0..structure.sites[number - 1].positions.len() {
                let rotation = rotations
                    .get(index)
                    .copied()
                    .unwrap_or([[1, 0, 0], [0, 1, 0], [0, 0, 1]]);
                index += 1;
                for (j, s) in sum.iter_mut().enumerate() {
                    let mut dot = 0.0;
                    for i in 0..3 {
                        dot += f[i] * f64::from(rotation[j][i]);
                    }
                    *s += dot;
                }
            }
        }
    }
    if total {
        if inversion {
            if sum.iter().any(|s| s.abs() > 1e-8) {
                w.push_str(":FCHECK: Non Zero Sum !!!    ");
                for s in sum {
                    w.push_str(&wienx_core::fortran::scientific(s, 16, 5));
                }
                w.push('\n');
            }
        } else {
            let _ = writeln!(
                w,
                ":FCHECK:   Sum of forces     {:16.9}{:16.9}{:16.9}",
                sum[0], sum[1], sum[2]
            );
        }
    }

    Ok(Output {
        scf: w,
        density,
        spins: of_spins,
        structure: new_structure,
        iteration: summary.iteration,
        energy: summary.total,
        distance,
        factor,
        charges: found,
        state,
        clear_history: !have_old || matrices_changed,
        matrices: matrix_files,
    })
}
