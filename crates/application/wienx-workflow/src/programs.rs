//! Commands that replace WIEN2k programs. Each reads and writes the files of a case.

use crate::load;
use std::path::Path;
use std::str::FromStr;
use wienx_atomic::configuration::{self, Configuration};
use wienx_atomic::core_files::{self, Solved};
use wienx_atomic::core_states::{self, ResponseWeight};
use wienx_atomic::free_atom::{self, Nucleus};
use wienx_atomic::free_atom_files::{self, CoreCriterion, Settings};
use wienx_core::radial_file::{read_nonspherical, read_spherical};
use wienx_core::{Error, Result};
use wienx_density_functional::Functional;
use wienx_electronic_structure::kmesh::{self, Density, Reduction};
use wienx_electronic_structure::kmesh_files;
use wienx_geometry::{neighbours, nn_report};
use wienx_symmetry::report;

/// Options of the form `-name` or `-name value`.
pub(crate) struct Flags<'a>(pub(crate) Vec<&'a str>);

impl<'a> Flags<'a> {
    pub(crate) fn switch(&mut self, name: &str) -> bool {
        let found = self.0.iter().position(|a| *a == name);
        found.map(|i| self.0.remove(i)).is_some()
    }

    pub(crate) fn value<T: FromStr>(&mut self, name: &str) -> Result<Option<T>> {
        let Some(i) = self.0.iter().position(|a| *a == name) else {
            return Ok(None);
        };
        self.0.remove(i);
        if i == self.0.len() {
            return Err(Error::Invalid(format!("{name} needs a value")));
        }
        let text = self.0.remove(i);
        match text.parse() {
            Ok(v) => Ok(Some(v)),
            Err(_) => Err(Error::Invalid(format!("{name}: cannot use '{text}'"))),
        }
    }

    pub(crate) fn three<T: FromStr + Copy>(&mut self, name: &str) -> Result<Option<[T; 3]>> {
        let Some(i) = self.0.iter().position(|a| *a == name) else {
            return Ok(None);
        };
        let values: Vec<T> = self
            .0
            .iter()
            .skip(i + 1)
            .take(3)
            .filter_map(|t| t.parse().ok())
            .collect();
        let [a, b, c] = values[..] else {
            return Err(Error::Invalid(format!("{name} needs three values")));
        };
        self.0.drain(i..i + 4);
        Ok(Some([a, b, c]))
    }

    pub(crate) fn finish(self) -> Result<()> {
        match self.0.first() {
            Some(a) => Err(Error::Invalid(format!("unknown option {a}"))),
            None => Ok(()),
        }
    }
}

/// Writes a file of the case so that it is either the old or the new one, never a part: the text goes to a
/// file beside it, which then takes its place. A calculation that is ended while it writes can be continued.
pub(crate) fn write(case: &str, extension: &str, text: &str) -> Result<()> {
    replace(&format!("{case}.{extension}"), text.as_bytes())
}

/// A file that stands next to a case and belongs to it without carrying its name (`.lcore`, `.stop`, the
/// switches of the original): in the directory of the case, which is the working directory for a case named
/// without one.
pub(crate) fn beside(case: &str, name: &str) -> std::path::PathBuf {
    match Path::new(case).parent() {
        Some(directory) if !directory.as_os_str().is_empty() => directory.join(name),
        _ => std::path::PathBuf::from(name),
    }
}

/// As [`write`], for any path.
pub(crate) fn replace(path: &str, bytes: &[u8]) -> Result<()> {
    let beside = format!("{path}.writing");
    wienx_core::files::write(&beside, bytes)?;
    wienx_core::files::rename(&beside, path)
}

/// `nn`. Returns false if the equivalent atoms had to be regrouped.
/// The pairs of atoms of a struct file whose spheres overlap, with their distance in bohr.
pub(crate) fn overlaps(struct_file: &str) -> Result<Vec<(usize, usize, f64)>> {
    let s = load(struct_file)?;
    Ok(neighbours::analyse(&s, &neighbours::Options::default())?.overlaps())
}

pub fn nn(case: &str, options: &[&str]) -> Result<bool> {
    let mut flags = Flags(options.to_vec());
    let mut o = neighbours::Options {
        all_bonds: flags.switch("-add"),
        max_distance: flags.value("-dstmax")?,
        ..Default::default()
    };
    o.bond_factor = flags.value("-factor")?.unwrap_or(o.bond_factor);
    o.shell_tolerance = flags.value("-dlimit")?.unwrap_or(o.shell_tolerance);
    let first_only = flags.switch("-first");
    flags.finish()?;
    let calibration = Path::new(".latcalib");
    if calibration.exists() {
        let text = wienx_core::files::read_to_string(calibration)?;
        o.length_scale = text
            .split_whitespace()
            .next()
            .and_then(|t| t.parse().ok())
            .ok_or_else(|| Error::Invalid(".latcalib does not start with a number".into()))?;
    }

    let s = load(&format!("{case}.struct"))?;
    let a = neighbours::analyse(&s, &o)?;
    write(case, "outputnn", &nn_report::output_nn(&s, &a, &o, first_only)?)?;
    write(case, "nnshells", &nn_report::shells(&a))?;
    for w in nn_report::input_warnings(&s) {
        println!("{w}");
    }
    for (i, j, d) in a.overlaps() {
        println!(
            "ERROR: spheres of atoms {} and {} overlap, distance {d:.5}",
            i + 1,
            j + 1
        );
    }
    let original = wienx_core::files::read(format!("{case}.struct"))?;
    wienx_core::files::write(
        format!("{case}.struct_nn"),
        nn_report::struct_nn(&original, a.regrouped.as_ref()),
    )?;
    if a.regrouped.is_some() {
        println!("atoms are grouped wrongly: created {case}.struct_nn, see {case}.outputnn");
    }
    Ok(a.regrouped.is_none())
}

/// `setrmt_lapw`: sphere radii from the distances to the nearest neighbours, written to `case.struct_setrmt`.
pub fn setrmt(case: &str, options: &[&str]) -> Result<bool> {
    use wienx_init::radii;
    let mut flags = Flags(options.to_vec());
    let wishes = radii::Wishes {
        reduction: flags.value("-r")?,
        original_rule: flags.switch("-orig"),
    };
    let given: Option<String> = flags.value("-a")?;
    flags.finish()?;
    let text = read(case, "struct")?;
    let new = if let Some(list) = given {
        let new = radii::assign(&text, &list)?;
        println!(
            "file    {case}.struct_setrmt   generated with radii: {} ",
            list.split(',').map(str::trim).collect::<Vec<_>>().join(" ")
        );
        new
    } else {
        // as the script: nn with the input `-2 1d-4 20.`
        nn(case, &["-factor", "2", "-first", "-dlimit", "0.0001", "-dstmax", "20"])?;
        let chosen = radii::choose(&read(case, "outputnn")?, &wishes);
        print!("{}", chosen.report);
        let new = radii::apply(&text, &chosen.radii)?;
        println!("file    {case}.struct_setrmt   generated  ");
        new
    };
    write(case, "struct_setrmt", &new)?;
    Ok(true)
}

/// `sgroup`: space group of the structure and its struct file in the standard setting.
///
/// As `x sgroup` the analysis is repeated with a tenth of the tolerance; a different
/// report points to rounded lattice parameters or positions.
pub fn sgroup(case: &str, options: &[&str]) -> Result<bool> {
    let mut flags = Flags(options.to_vec());
    let tolerance = flags.value("-tol")?.unwrap_or(wienx_sgroup::WIEN2K_TOLERANCE);
    let exact = flags.switch("-exact");
    flags.finish()?;
    let text = read(case, "struct")?;
    if exact {
        // not a step of WIEN2k: the group is found with the tolerance given, positions and cell are made
        // exact for it, and report and struct file are those of the exact structure
        let made = wienx_sgroup::run_exact(&text, tolerance).map_err(|e| Error::Invalid(e.to_string()))?;
        for warning in &made.output.warnings {
            eprintln!("{warning}");
        }
        write(case, "outputsgroup", &made.output.report)?;
        write(case, "struct_sgroup", &made.output.struct_file)?;
        let head = made.output.struct_file.lines().nth(1).unwrap_or("").trim_end();
        println!("made exact with tolerance {tolerance}: {head}");
        println!(
            "largest changes: {:.8} of a cell edge in a position, {:.6} in an edge, {:.6} degrees in an angle",
            made.change.position, made.change.edge, made.change.angle
        );
        return Ok(true);
    }
    let found = wienx_sgroup::run(&text, tolerance).map_err(|e| Error::Invalid(e.to_string()))?;
    for warning in &found.warnings {
        eprintln!("{warning}");
    }
    write(case, "outputsgroup", &found.report)?;
    write(case, "struct_sgroup", &found.struct_file)?;
    for line in found.report.lines() {
        let point_group = line.contains("of point group") && !line.contains("this") && !line.contains("Short");
        let space_group = line.contains("space group") && !line.contains("Note");
        if point_group || space_group || line.contains("!!") {
            println!("{line}");
        }
    }
    if let Ok(finer) = wienx_sgroup::run(&text, tolerance / 10.) {
        if finer.report != found.report {
            println!(
                "WARNING: Accuracy problem in your struct file. Please check for rounding errors of lattice \
                 parameters or positions in {case}.struct or {case}.struct_sgroup"
            );
        }
    }
    Ok(true)
}

/// `symmetry`. Returns false if multiplicities and site symmetries contradict each other.
pub fn symmetry(case: &str, options: &[&str]) -> Result<bool> {
    Flags(options.to_vec()).finish()?;
    let s = load(&format!("{case}.struct"))?;
    let a = wienx_symmetry::analyse(&s)?;
    write(case, "outputs", &report::outputs(&s, &a)?)?;
    write(case, "in2_sy", &report::in2_sy(&a))?;
    let original = wienx_core::files::read(format!("{case}.struct"))?;
    wienx_core::files::write(format!("{case}.struct_st"), report::struct_st(&original, &a)?)?;
    let g = &a.space_group;
    println!("{} symmetry operations", g.operations.len());
    match g.inversion_shift {
        None => println!("no inversion"),
        Some([x, y, z]) if g.needs_shift() => {
            println!("inversion centre is not at the origin: shift all atoms by {x:.8} {y:.8} {z:.8}");
        }
        Some(_) => println!("inversion at the origin"),
    }
    let bad = a.inconsistent_sites();
    for (i, mult, order) in &bad {
        println!(
            "ERROR: atom {}: multiplicity {mult} times {order} site operations is not {}; check the struct file",
            i + 1,
            g.operations.len()
        );
    }
    Ok(bad.is_empty())
}

/// `kgen`.
pub fn kgen(case: &str, options: &[&str]) -> Result<bool> {
    let mut flags = Flags(options.to_vec());
    let densities = [
        flags.value("-n")?.map(Density::Total),
        flags.three("-div")?.map(Density::Divisions),
        flags.value("-dk")?.map(Density::Spacing),
    ];
    let mut given = densities.into_iter().flatten();
    let (Some(density), None) = (given.next(), given.next()) else {
        return Err(Error::Invalid("kgen needs exactly one of -n, -div and -dk".into()));
    };
    let shift = flags.switch("-shift");
    let hybrid = flags.switch("-hf");
    let proper = format!("{case}.ksym");
    let use_proper = flags.switch("-so") && std::fs::metadata(&proper).is_ok_and(|m| m.len() > 0);
    let reduction = match (flags.switch("-fbz"), use_proper) {
        (true, _) => Reduction::None,
        (_, true) => Reduction::OperationsOnly,
        _ => Reduction::WithTimeReversal,
    };
    flags.finish()?;

    let s = load(&if use_proper { proper } else { format!("{case}.struct") })?;
    let k = kmesh::generate(&s, density, shift, reduction)?;
    write(case, "klist", &kmesh_files::klist(&k, density))?;
    write(case, "kgen", &kmesh_files::tetrahedra(&k))?;
    write(case, "outputkgen", &kmesh_files::log(&k))?;
    if hybrid {
        write(case, "outputkgenhf", &kmesh_files::hybrid(&k, &s)?)?;
    }
    if shift && !k.shift_allowed {
        println!("the symmetry does not allow a shifted mesh: mesh is not shifted");
    }
    let [n1, n2, n3] = k.divisions;
    let [d1, d2, d3] = k.spacing();
    println!(
        "{} k-points, divisions {n1} {n2} {n3}, spacing {d1:.4} {d2:.4} {d3:.4} 1/bohr",
        k.points.len()
    );
    if n3 == 1 {
        println!("two-dimensional zone: better use TEMP than TETRA in {case}.in2");
    }
    Ok(true)
}

pub(crate) fn read(case: &str, extension: &str) -> Result<String> {
    let path = format!("{case}.{extension}");
    std::fs::read_to_string(&path).map_err(|e| Error::Invalid(format!("{path}: {e}")))
}

fn in_file<T>(case: &str, extension: &str, result: Result<T>) -> Result<T> {
    result.map_err(|e| Error::Invalid(format!("{case}.{extension}: {e}")))
}

/// `lcore`. Returns false if an energy did not converge.
pub fn lcore(case: &str, options: &[&str]) -> Result<bool> {
    let mut flags = Flags(options.to_vec());
    let spin = match (flags.switch("-up"), flags.switch("-dn")) {
        (true, true) => return Err(Error::Invalid("give either -up or -dn".into())),
        (true, false) => "up",
        (false, true) => "dn",
        (false, false) => "",
    };
    let (tau, vresp) = (flags.switch("-tau"), flags.switch("-vresp"));
    let (gllb, gap) = (flags.switch("-gllb"), flags.switch("-deltagllb"));
    flags.finish()?;
    if (gllb || gap) && !vresp {
        return Err(Error::Invalid("-gllb and -deltagllb need -vresp".into()));
    }
    let name = |extension: &str| format!("{extension}{spin}");

    let s = load(&format!("{case}.struct"))?;
    let points: Vec<usize> = s.sites.iter().map(|s| s.mesh_points).collect();
    let input = in_file(case, "inc", core_files::read_input(&read(case, "inc")?, s.sites.len()))?;
    let vsp = name("vsp");
    let (iteration, potentials) = in_file(case, &vsp, read_spherical(&read(case, &vsp)?, &points))?;
    let vns = name("vns");
    let nonspherical = if Path::new(&format!("{case}.{vns}")).exists() {
        in_file(case, &vns, read_nonspherical(&read(case, &vns)?, &points))?
    } else {
        None
    };
    let weight = if gllb || gap {
        let scf2 = name("scf2");
        in_file(case, &scf2, core_files::read_scf2(&read(case, &scf2)?, gap))?
    } else {
        ResponseWeight::Energy
    };
    let nonrelativistic = s.mode.starts_with("NREL");
    let mut solved = Vec::new();
    for (i, ((site, input), rv)) in s.sites.iter().zip(&input).zip(&potentials).enumerate() {
        let atom = core_states::solve(site, rv, input, nonrelativistic, weight)?;
        let force = nonspherical.as_ref().and_then(|v| atom.force(&v[i]));
        solved.push(Solved {
            site,
            input,
            atom,
            force,
        });
    }

    let spins = if spin.is_empty() { 1 } else { 2 };
    write(case, &name("scfc"), &core_files::scfc(&solved))?;
    write(case, &name("clmcor"), &core_files::clmcor(&solved, iteration))?;
    write(case, &name("rsplcore"), &core_files::rsplcore(&solved, spins))?;
    write(case, &name("lcorepot"), &core_files::lcorepot(&solved))?;
    write(case, &name("corewf"), &core_files::corewf(&solved))?;
    write(case, &name("outputc"), &core_files::outputc(&s, &solved))?;
    if vresp {
        write(case, &name("vrespcor"), &core_files::vrespcor(&solved, iteration))?;
    }
    if tau {
        write(case, &name("taucor"), &core_files::taucor(&solved, iteration))?;
    }
    if nonrelativistic {
        println!("note: the core part of the stress tensor (:STR_CORE) is not calculated yet; use the original lcore for stress");
    }
    let mut ok = true;
    for s in &solved {
        for x in s.atom.shells.iter().filter(|x| !x.converged) {
            println!("WARNING: energy of {} {} is not converged", s.site.name, x.shell);
            ok = false;
        }
    }
    Ok(ok)
}

/// `lstart`. Returns false if an atom did not become self-consistent.
pub fn lstart(case: &str, options: &[&str]) -> Result<bool> {
    let mut flags = Flags(options.to_vec());
    let settings = Settings {
        functional: flags.value("-xc")?.unwrap_or(Functional::Pbe),
        criterion: CoreCriterion::from_number(flags.value("-ecut")?.unwrap_or(-6.0))?,
        kinetic: flags.switch("-tau"),
        hdlo: flags.switch("-hdlo"),
    };
    let (half, sigma) = (flags.switch("-half"), flags.switch("-sigma"));
    flags.finish()?;

    let s = load(&format!("{case}.struct"))?;
    let inst = if half { "inst_half" } else { "inst" };
    let mut text = read(case, inst)?;
    if sigma {
        text = Configuration::plot_open_shells(&text);
    }
    let atoms = in_file(case, inst, configuration::read(&text))?;
    if atoms.len() != s.sites.len() {
        return Err(Error::Invalid(format!(
            "{case}.{inst} describes {} atoms but {case}.struct has {}",
            atoms.len(),
            s.sites.len()
        )));
    }
    let mut solved = Vec::new();
    for (site, configuration) in s.sites.iter().zip(&atoms) {
        let nucleus = Nucleus {
            z: site.z,
            r0: site.r0,
            rmt: site.rmt,
            points: site.mesh_points,
        };
        let nonrelativistic = s.mode.starts_with("NREL");
        let atom = free_atom::solve(&nucleus, configuration, settings.functional, nonrelativistic)?;
        solved.push(free_atom_files::Solved {
            site,
            configuration,
            atom,
        });
    }
    let output = free_atom_files::output(&solved, &settings, &format!("{case}.{inst}"));
    for (extension, contents) in &output.files {
        let suffix = match *extension {
            "rspup" | "rspdn" | "rsp" | "rsigma" | "potup" | "potdn" if half => "_half",
            _ => "",
        };
        write(case, &format!("{extension}{suffix}"), contents)?;
    }
    print!("{}", output.summary);
    let mut ok = true;
    for a in solved.iter().filter(|a| !a.atom.converged) {
        println!("WARNING: atom {} did not become self-consistent", a.site.name);
        ok = false;
    }
    Ok(ok)
}

/// The Coulomb potential: the first stage of `lapw0`.
pub fn coulomb(case: &str, options: &[&str]) -> Result<bool> {
    Flags(options.to_vec()).finish()?;
    // The original reads experimental switches from this file; some change the integration.
    if beside(case, "LDMTest").exists() {
        return Err(Error::Invalid(
            "the file LDMTest selects test modes of lapw0 that are not available; remove it".into(),
        ));
    }
    let s = load(&format!("{case}.struct"))?;
    let system = wienx_potential::System::new(&s)?;
    let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
    let density = wienx_potential::density::read(&read(case, "clmsum")?, &points).map_err(|e| match e {
        Error::Parse { line, message } => Error::Invalid(format!("{case}.clmsum, line {line}: {message}")),
        other => other,
    })?;
    let inm = if Path::new(&format!("{case}.inm")).exists() {
        read(case, "inm")?
    } else {
        String::new()
    };
    let settings = wienx_potential::files::settings(&read(case, "in0")?, &inm)?;
    let potential = wienx_potential::coulomb(&system, &density, settings)?;
    write(
        case,
        "vcoul",
        &wienx_potential::files::vcoul(&system, &density, &potential),
    )?;
    println!("pseudo-charge order NCON = {}", settings.ncon);
    if settings.background != 0.0 {
        println!(
            "charged cell: {} electrons compensated by a uniform background",
            settings.background
        );
    }
    for (atom, v) in system.atoms.iter().zip(&potential.at_surface) {
        println!("{:<10} Coulomb potential on the sphere surface {v:12.5e} Ry", atom.name);
    }
    if let Some(c) = potential.convergence {
        println!("mean magnitude of the last ten plane-wave coefficients {c:10.3e} Ry");
        if c > 1e-5 {
            println!("warning: the plane-wave series is not well converged; increase GMAX or decrease NCON");
        }
    }
    Ok(true)
}

/// `lapw0`, without spin polarization or, if `case.clmup` and `case.clmdn` are there, with it.
pub fn lapw0(case: &str, options: &[&str]) -> Result<bool> {
    Flags(options.to_vec()).finish()?;
    // The original takes experimental switches from these files.
    for (file, what) in [
        ("LDMTest", "selects test modes of lapw0"),
        (".rho_min", "changes the limits of the low-density average"),
        (".xcpot1q", "selects another integration in the spheres"),
    ] {
        if beside(case, file).exists() {
            return Err(Error::Invalid(format!(
                "the file {file} {what}, which is not available; remove it"
            )));
        }
    }
    // The original takes an external magnetic field from the first line of this file (mode 3 of orb).
    if let Ok(orbital) = std::fs::read_to_string(format!("{case}.vorbup")) {
        let first = orbital.lines().next().unwrap_or("");
        if first.split([' ', ',', '\t']).find(|t| !t.is_empty()) == Some("3") {
            return Err(Error::Invalid(format!(
                "{case}.vorbup asks for an external magnetic field, which is not available"
            )));
        }
    }
    let in0 = read(case, "in0")?;
    let mode = wienx_potential::files::read_mode(&in0);
    if !matches!(mode.switch.as_str(), "TOT" | "KXC" | "POT") {
        return Err(Error::Invalid(format!(
            "{case}.in0: the mode {:?} is not available (TOT, KXC and POT are)",
            mode.switch
        )));
    }
    for (set, what) in [
        (mode.exact_exchange, "HYBR or EECE"),
        (mode.staggered_field, "a staggered field"),
        (mode.electric_field, "an electric field"),
    ] {
        if set {
            return Err(Error::Invalid(format!("{case}.in0: {what} is not available")));
        }
    }
    let functional = in_file(case, "in0", wienx_potential::files::read_functional(&in0))?;
    let luse = in_file(case, "in0", wienx_potential::files::read_luse(&in0))?;
    let request = wienx_potential::files::read_mesh(&in0);
    let s = load(&format!("{case}.struct"))?;
    let system = wienx_potential::System::new(&s)?;
    let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
    let density_of = |extension: &str| -> Result<wienx_potential::Density> {
        wienx_potential::density::read(&read(case, extension)?, &points).map_err(|e| match e {
            Error::Parse { line, message } => Error::Invalid(format!("{case}.{extension}, line {line}: {message}")),
            other => other,
        })
    };
    let density = density_of("clmsum")?;
    // Spin-polarized, as the original decides it: both spin densities are there and not empty.
    let there = |extension: &str| std::fs::metadata(format!("{case}.{extension}")).is_ok_and(|m| m.len() > 0);
    let spin_densities = if there("clmup") && there("clmdn") {
        Some((density_of("clmup")?, density_of("clmdn")?))
    } else {
        None
    };
    let spins = spin_densities
        .as_ref()
        .map(|(up, down)| wienx_potential::Spins { up, down });
    let inm = if Path::new(&format!("{case}.inm")).exists() {
        read(case, "inm")?
    } else {
        String::new()
    };
    let request = wienx_potential::Request {
        settings: wienx_potential::files::settings(&in0, &inm)?,
        functional,
        luse,
        mesh: request,
        energy: mode.switch != "POT",
        components: mode.switch == "KXC",
    };
    let p = wienx_potential::potential(&system, &density, spins, &request)?;
    let iteration = if density.iteration + 1 > 999 {
        1
    } else {
        density.iteration + 1
    };
    {
        use wienx_potential::files;
        write(case, "vcoul", &files::vcoul(&system, &density, &p.coulomb))?;
        // one set of files without spin polarization; with it the potentials of spin up and spin down
        let mut sets = vec![(
            [
                "r2v",
                "vtotal",
                if p.down.is_some() { "vspup" } else { "vsp" },
                if p.down.is_some() { "vnsup" } else { "vns" },
            ],
            &p.spheres,
            &p.mesh,
            &p.stepped,
        )];
        if let Some(down) = &p.down {
            sets.push((
                ["r2vdn", "vtotaldn", "vspdn", "vnsdn"],
                &down.spheres,
                &down.mesh,
                &down.stepped,
            ));
        }
        for ([r2v, vtotal, vsp, vns], spheres, mesh, stepped) in sets {
            write(case, r2v, &files::r2v(&system, &density, iteration, spheres, mesh))?;
            write(
                case,
                vtotal,
                &files::vtotal(&system, &density, &p.coulomb, spheres, mesh),
            )?;
            write(case, vsp, &files::vsp(&system, iteration, &p.coulomb, spheres))?;
            write(case, vns, &files::vns(&system, &density, &p.coulomb, spheres, stepped))?;
        }
        let header = wienx_potential::scf::Header {
            title: &s.title,
            lattice: &s.lattice,
            lengths: s.lengths,
            angles: s.angles,
            mode: &s.mode,
            iteration,
            luse,
            factor: request.mesh.factor,
        };
        write(
            case,
            "scf0",
            &wienx_potential::scf::scf0(&header, &system, &request, &p, &density.vectors),
        )?;
    }
    println!(
        "functional {functional:?}, angular rule of {} directions",
        p.spheres.directions.iter().max().copied().unwrap_or(0)
    );
    println!(
        "mesh {} x {} x {}, {} points of low density averaged",
        p.mesh.size[0], p.mesh.size[1], p.mesh.size[2], p.mesh.low_density_points
    );
    for (atom, v) in system.atoms.iter().zip(&p.coulomb.at_surface) {
        println!("{:<10} Coulomb potential on the sphere surface {v:12.5e} Ry", atom.name);
    }
    if p.down.is_some() {
        println!("spin-polarized: potentials of spin up and spin down");
    }
    for (i, sigma) in p.spheres.sigma.iter().enumerate() {
        print!(
            "atom {:3}: deviation of the fitted exchange-correlation potential {sigma:14.7e}",
            i + 1
        );
        match &p.down {
            Some(down) => println!(" (up) {:14.7e} (down)", down.spheres.sigma[i]),
            None => println!(),
        }
    }
    if p.coulomb.convergence.is_some_and(|c| c > 1e-5) {
        println!("warning: the plane-wave series is not well converged; increase GMAX or decrease NCON");
    }
    if let Some(energy) = &p.energy {
        println!("density integral {:22.8} Ry", energy.density_integral);
        if request.components {
            println!("rho*V_eff        {:22.8} Ry", energy.effective);
            println!("xc energy        {:22.8} Ry", energy.exchange_correlation);
        }
        if p.coulomb.background_density.abs() > 1e-14 {
            println!("background       {:20.6}", energy.background);
        }
    }
    Ok(true)
}

/// `orb -up` or `orb -dn`: the LDA+U potential of one spin from the density matrices of both,
/// `case.vorbup` and `case.scforbup` (or `dn`).
pub fn orb(case: &str, options: &[&str]) -> Result<bool> {
    use wienx_orbital::run::Spin;
    let mut flags = Flags(options.to_vec());
    let spin = match (flags.switch("-up"), flags.switch("-dn")) {
        (true, false) => Spin::Up,
        (false, true) => Spin::Down,
        _ => {
            return Err(Error::Invalid(
                "orb needs -up or -dn: the orbital potential is made for one spin of a spin-polarized calculation"
                    .into(),
            ))
        }
    };
    if flags.switch("-ud") {
        return Err(Error::Invalid(
            "orb -ud (the part between the spins, for spin-orbit coupling) is not available yet".into(),
        ));
    }
    flags.finish()?;
    let s = load(&format!("{case}.struct"))?;
    let multiplicities: Vec<usize> = s.sites.iter().map(|site| site.positions.len()).collect();
    let (own, other) = if spin == Spin::Up { ("up", "dn") } else { ("dn", "up") };
    let made = wienx_orbital::run::orb(
        &read(case, "inorb")?,
        &read(case, &format!("dmat{own}"))?,
        &read(case, &format!("dmat{other}"))?,
        &multiplicities,
        spin,
    )
    .map_err(|e| Error::Invalid(format!("{case}: {e}")))?;
    wienx_core::files::write(format!("{case}.vorb{own}"), &made.potential)?;
    wienx_core::files::write(format!("{case}.scforb{own}"), &made.record)?;
    for correction in &made.corrections {
        println!(":EORB:{correction:13.8}");
    }
    println!("{case}.vorb{own} and {case}.scforb{own} written");
    Ok(true)
}

/// `x w2w` of WIEN2k in its mode `MMN`: the overlaps of the periodic parts of the wave functions at
/// neighbouring k-points, `case.mmn`.
pub fn w2w(case: &str, options: &[&str]) -> Result<bool> {
    use wienx_electronic_structure::overlap;
    use wienx_electronic_structure::valence::vector::Source;
    let mut flags = Flags(options.to_vec());
    let complex = flags.switch("-c");
    let spin = match (flags.switch("-up"), flags.switch("-dn")) {
        (true, true) => return Err(Error::Invalid("give either -up or -dn".into())),
        (true, false) => "up",
        (false, true) => "dn",
        (false, false) => "",
    };
    // the largest angular momentum of the wave functions in the spheres; w2w of WIEN2k has 5
    let lmax: usize = flags.value("-lmax")?.unwrap_or(5);
    flags.finish()?;
    let s = load(&format!("{case}.struct"))?;
    let window = overlap::window(&read(case, "inwf")?)?;
    let (neighbours, pairs) = overlap::pairs(&read(case, "nnkp")?)?;
    let vector = format!("{case}.vector{spin}");
    let made = overlap::overlaps(
        &s,
        &read(case, if complex { "in1c" } else { "in1" })?,
        &read(case, &format!("vsp{spin}"))?,
        Source::File(Path::new(&vector)),
        complex,
        window,
        lmax,
        &pairs,
    )
    .map_err(|e| Error::Invalid(format!("{case}: {e}")))?;
    let points = pairs.len() / neighbours;
    write(
        case,
        &format!("mmn{spin}"),
        &overlap::mmn(&s.title, points, neighbours, &pairs, &made),
    )?;
    println!(
        "{case}.mmn{spin} written: {} bands, {points} k-points, {neighbours} neighbours each",
        window.last - window.first + 1
    );
    Ok(true)
}

/// `joint`: the imaginary part of the dielectric function from the matrix elements of `optic`.
pub fn joint(case: &str, options: &[&str]) -> Result<bool> {
    use wienx_electronic_structure::dielectric;
    use wienx_electronic_structure::valence::{lattice::Geometry, tetrahedron};
    let mut flags = Flags(options.to_vec());
    let spin = match (flags.switch("-up"), flags.switch("-dn")) {
        (true, true) => return Err(Error::Invalid("give either -up or -dn".into())),
        (true, false) => "up",
        (false, true) => "dn",
        (false, false) => "",
    };
    let as_original = flags.switch("-as-wien2k");
    flags.finish()?;
    let s = load(&format!("{case}.struct"))?;
    let volume = Geometry::new(&s, &wienx_potential::System::new(&s)?)?.volume;
    let input = in_file(case, "injoint", dielectric::JointInput::read(&read(case, "injoint")?))?;
    let weight = format!("weight{spin}");
    let occupation = in_file(case, &weight, dielectric::Occupation::read(&read(case, &weight)?))?;
    let tetrahedra = in_file(
        case,
        "kgen",
        tetrahedron::read(&read(case, "kgen")?, occupation.states.len()),
    )?;
    if let Some((damping, by_band)) = &input.intraband {
        // switch 6 or 7: the plasma frequency from the diagonal elements, and the Drude curves for the damping
        let diagonal = format!("mat_diag{spin}");
        let products = in_file(
            case,
            &diagonal,
            dielectric::Products::read_diagonal(&read(case, &diagonal)?),
        )?;
        let found = dielectric::intraband(&input, &products, &occupation, &tetrahedra, volume)
            .map_err(|e| Error::Invalid(format!("{case}: {e}")))?;
        // the damping of the components that are used: the columns of the same number
        let used: Vec<f64> = products
            .heads
            .iter()
            .zip(damping)
            .filter(|(head, _)| matches!(head.get(4..8), Some("x><x" | "y><y" | "z><z")))
            .map(|(_, g)| *g)
            .collect();
        let text = found.output(&used, *by_band, !spin.is_empty());
        for (extension, content) in [
            ("outputjoint", text.clone()),
            ("joint", found.joint_file(&input, &used)),
            ("sigma_intra", found.sigma_file(&input, &used, as_original)),
        ] {
            let name = format!("{case}.{extension}{spin}");
            std::fs::write(&name, content).map_err(|e| Error::Invalid(format!("{name} cannot be written: {e}")))?;
        }
        print!("{text}");
        println!(
            "{case}.joint{spin} and {case}.sigma_intra{spin} hold the Drude term of this plasma frequency and the \
             damping of case.injoint{}",
            if spin.is_empty() {
                String::new()
            } else {
                format!("; this is spin {spin} alone: the squares of the two spins add up")
            }
        );
        return Ok(true);
    }
    if as_original {
        return Err(Error::Invalid(
            "-as-wien2k is for switch 6 or 7 of case.injoint (the conductivity of case.sigma_intra)".into(),
        ));
    }
    let symmat = format!("symmat{spin}");
    let products = in_file(case, &symmat, dielectric::Products::read(&read(case, &symmat)?))?;
    let found = dielectric::joint(&input, &products, &occupation, &tetrahedra, volume)
        .map_err(|e| Error::Invalid(format!("{case}: {e}")))?;
    let name = format!("{case}.joint{spin}");
    std::fs::write(&name, found.file()).map_err(|e| Error::Invalid(format!("{name} cannot be written: {e}")))?;
    println!(
        "{name} written: {} on {} energies up to {:.4}{}, bands {} to {} (the lower one of a pair up to {}), \
         {} tetrahedra",
        found.heads.join(" "),
        found.energies.len(),
        found.energies.last().copied().unwrap_or(0.0),
        if found.unit == dielectric::Unit::Ev {
            " eV"
        } else {
            " Ry"
        },
        found.bands.0,
        found.bands.1,
        found.bands.2,
        tetrahedra.list.len()
    );
    Ok(true)
}

/// `kram`: the real part of the dielectric function by the Kramers-Kronig relation, and what follows from both.
pub fn kram(case: &str, options: &[&str]) -> Result<bool> {
    use wienx_electronic_structure::dielectric;
    let mut flags = Flags(options.to_vec());
    let spin = match (flags.switch("-up"), flags.switch("-dn")) {
        (true, true) => return Err(Error::Invalid("give either -up or -dn".into())),
        (true, false) => "up",
        (false, true) => "dn",
        (false, false) => "",
    };
    let as_original = flags.switch("-as-wien2k");
    flags.finish()?;
    let mut input = in_file(case, "inkram", dielectric::KramInput::read(&read(case, "inkram")?))?;
    match &mut input.intraband {
        Some(drude) => drude.as_original = as_original,
        None if as_original => {
            return Err(Error::Invalid(
                "-as-wien2k is for a Drude term (third line of case.inkram 1): the absorption coefficient as kram \
                 of WIEN2k writes it"
                    .into(),
            ))
        }
        None => {}
    }
    let name = format!("joint{spin}");
    let joint = in_file(case, &name, dielectric::Joint::read(&read(case, &name)?))?;
    let spectra = dielectric::kram(input, &joint).map_err(|e| Error::Invalid(format!("{case}: {e}")))?;
    for (extension, text) in [
        ("epsilon", spectra.epsilon_file()),
        ("sigmak", spectra.sigma_file()),
        ("absorp", spectra.absorption_file()),
        ("eloss", spectra.loss_file()),
        ("refraction", spectra.refraction_file()),
        ("reflectivity", spectra.reflectivity_file()),
        ("sumrules", spectra.sum_rules_file()),
    ] {
        let name = format!("{case}.{extension}{spin}");
        std::fs::write(&name, text).map_err(|e| Error::Invalid(format!("{name} cannot be written: {e}")))?;
    }
    println!(
        "{case}.epsilon{spin}, .sigmak{spin}, .absorp{spin}, .eloss{spin}, .refraction{spin}, .reflectivity{spin} \
         and .sumrules{spin} written: {} energies, broadening {:.6}, shift {:.4}",
        spectra.energies.len(),
        spectra.broadening,
        spectra.shift
    );
    for (component, rules) in spectra.components.iter().zip(&spectra.sum_rules) {
        if let Some(rule) = rules.last() {
            println!(
                "sum rules of {component}: Int sigma dw = {:.6} electrons, Int eloss w dw = {:.6} electrons, \
                 Int eloss / w dw = {:.6} (pi/2 = 1.570796)",
                rule[0], rule[1], rule[2]
            );
        }
    }
    for (column, head) in joint.heads.iter().enumerate() {
        if head.starts_with("Im") && joint.energies[0].abs() < 1e-12 {
            let diagonal = matches!(&head[7..], "xx" | "yy" | "zz");
            let limit = dielectric::static_part(&joint, column)? + if diagonal { 1.0 } else { 0.0 };
            println!(
                "static limit of Re_eps_{} without broadening: {limit:.6} (from the transitions up to {:.4})",
                &head[7..],
                joint.energies.last().copied().unwrap_or(0.0)
            );
        }
    }
    Ok(true)
}

/// `x optic` of WIEN2k without spin-orbit coupling: the momentum matrix elements between the bands of every
/// k-point, as the symmetrized products of `case.symmat` (and `case.mat_diag` for a band with itself) and, with
/// `ON` in `case.inop`, as the complex elements of `case.mommat2`.
pub fn optic(case: &str, options: &[&str]) -> Result<bool> {
    use std::io::Write as _;
    use wienx_electronic_structure::momentum;
    use wienx_electronic_structure::valence::vector::Source;
    let mut flags = Flags(options.to_vec());
    let complex = flags.switch("-c");
    let spin = match (flags.switch("-up"), flags.switch("-dn")) {
        (true, true) => return Err(Error::Invalid("give either -up or -dn".into())),
        (true, false) => "up",
        (false, true) => "dn",
        (false, false) => "",
    };
    if flags.switch("-so") {
        return Err(Error::Invalid(
            "optic with spin-orbit coupling: the matrix elements between spinors are not available".into(),
        ));
    }
    let as_optic = flags.switch("-as-wien2k");
    flags.finish()?;
    let s = load(&format!("{case}.struct"))?;
    let mut input = in_file(case, "inop", momentum::Input::read(&read(case, "inop")?))?;
    input.as_optic = as_optic;
    let operations = momentum::operations(&s)?;
    let open = |extension: &str| -> Result<std::io::BufWriter<std::fs::File>> {
        let name = format!("{case}.{extension}{spin}");
        std::fs::File::create(&name)
            .map(std::io::BufWriter::new)
            .map_err(|e| Error::Invalid(format!("{name} cannot be written: {e}")))
    };
    let failed = |e: std::io::Error| Error::Invalid(format!("{case}: a file of optic cannot be written: {e}"));
    let (mut symmat, mut diagonal) = (open("symmat")?, open("mat_diag")?);
    let mut plain = if input.elements { Some(open("mommat2")?) } else { None };
    let head = momentum::head(&input.columns);
    symmat.write_all(head.as_bytes()).map_err(failed)?;
    diagonal.write_all(head.as_bytes()).map_err(failed)?;
    if let Some(file) = plain.as_mut() {
        file.write_all(momentum::head_of_elements().as_bytes())
            .map_err(failed)?;
    }
    let vector = format!("{case}.vector{spin}");
    let (mut pairs, mut bands) = (0, 0);
    let points = momentum::elements(
        &s,
        &read(case, if complex { "in1c" } else { "in1" })?,
        &read(case, &format!("vsp{spin}"))?,
        Source::File(Path::new(&vector)),
        complex,
        &input,
        |found| {
            let (a, b, c) = momentum::records(&found, &input, &operations);
            symmat.write_all(a.as_bytes()).map_err(failed)?;
            diagonal.write_all(b.as_bytes()).map_err(failed)?;
            if let (Some(file), Some(text)) = (plain.as_mut(), c) {
                file.write_all(text.as_bytes()).map_err(failed)?;
            }
            pairs += found.p.len();
            bands = bands.max(found.last - found.first + 1);
            Ok(())
        },
    )
    .map_err(|e| Error::Invalid(format!("{case}: {e}")))?;
    symmat.flush().map_err(failed)?;
    diagonal.flush().map_err(failed)?;
    if let Some(file) = plain.as_mut() {
        file.flush().map_err(failed)?;
    }
    if points == 0 {
        return Err(Error::Invalid(format!(
            "{vector} holds none of the k-points that {case}.inop asks for"
        )));
    }
    println!(
        "{case}.symmat{spin} and {case}.mat_diag{spin} written: {points} k-points, at most {bands} bands, {pairs} pairs of bands{}",
        if input.elements { format!("; the complex elements are in {case}.mommat2{spin}") } else { String::new() }
    );
    Ok(true)
}

/// The rules of `case.inclmcopy`.
fn spin_rules(case: &str) -> Result<wienx_density::spin_copy::Rules> {
    in_file(case, "inclmcopy", read(case, "inclmcopy")?.parse())
}

/// `afminput`: the rules of an antiferromagnet, `case.inclmcopy_st` (and `case.inclmcopy` if there is none).
pub fn afminput(case: &str, options: &[&str]) -> Result<bool> {
    use wienx_density::spin_rules::{self, FromSupergroup, Operation};
    let mut flags = Flags(options.to_vec());
    let shift: Option<String> = flags.value("-shift")?;
    let given: Option<String> = flags.value("-op")?;
    let search = flags.switch("-find");
    flags.finish()?;
    if search && (shift.is_some() || given.is_some()) {
        return Err(Error::Invalid(
            "-find looks for the operation: do not give -shift or -op with it".into(),
        ));
    }
    let numbers = |text: &str, count: usize, what: &str| -> Result<Vec<f64>> {
        let values: Vec<f64> = text
            .split([' ', ',', ';', '\n', '\t'])
            .filter(|w| !w.is_empty())
            .map(|w| w.parse::<f64>().ok().filter(|v| v.is_finite()))
            .collect::<Option<_>>()
            .ok_or_else(|| Error::Invalid(format!("{what}: '{text}' is not a list of numbers")))?;
        if values.len() == count {
            Ok(values)
        } else {
            Err(Error::Invalid(format!(
                "{what}: {count} numbers are needed, {} are given",
                values.len()
            )))
        }
    };
    let s = load(&format!("{case}.struct"))?;
    let filled = |ending: &str| std::fs::metadata(format!("{case}.{ending}")).is_ok_and(|m| m.len() > 0);
    let harmonics = in_file(
        case,
        "clmup",
        spin_rules::harmonics(&read(case, "clmup")?, s.sites.len()),
    )?;
    let mut found = None;
    let between = if search || (given.is_none() && shift.is_none() && !filled("struct_supergroup")) {
        let up = in_file(case, "clmup", spin_rules::spherical(&read(case, "clmup")?, &s))?;
        let dn = in_file(case, "clmdn", spin_rules::spherical(&read(case, "clmdn")?, &s))?;
        let (operation, text) = spin_rules::find(&s, &harmonics, &up, &dn)?;
        println!("the operation between the spins, found from the structure and the two densities:");
        for i in 0..3 {
            let r = operation.rotation[i];
            println!("{:3}{:3}{:3}{:10.5}", r[0], r[1], r[2], operation.translation[i]);
        }
        found = Some(text);
        operation
    } else if let Some(text) = given {
        if shift.is_some() {
            return Err(Error::Invalid("give either -op or -shift".into()));
        }
        let v = numbers(&text, 12, "-op")?;
        let mut rotation = [[0; 3]; 3];
        let mut translation = [0.0; 3];
        for i in 0..3 {
            for j in 0..3 {
                let x = v[4 * i + j];
                if x.fract() != 0.0 || x.abs() > 2.0 {
                    return Err(Error::Invalid(format!(
                        "-op: the rotation is given in lattice coordinates, with whole numbers; {x} is none"
                    )));
                }
                rotation[i][j] = x as i32;
            }
            translation[i] = v[4 * i + 3];
        }
        Operation { rotation, translation }
    } else if filled("struct_supergroup") {
        let supergroup = load(&format!("{case}.struct_supergroup"))?;
        match in_file(case, "struct_supergroup", spin_rules::from_supergroup(&s, &supergroup))? {
            FromSupergroup::Found(operation) => {
                if shift.is_some() {
                    return Err(Error::Invalid(format!(
                        "-shift: {case}.struct_supergroup has more operations than {case}.struct, and the \
                         operation between the spins is taken from it; give -op to set another one"
                    )));
                }
                println!("the operation between the spins, from {case}.struct_supergroup:");
                for i in 0..3 {
                    let r = operation.rotation[i];
                    println!("{:4}{:4}{:4}{:10.5}", r[0], r[1], r[2], operation.translation[i]);
                }
                operation
            }
            FromSupergroup::TranslationNeeded => {
                let Some(text) = shift else {
                    return Err(Error::Invalid(format!(
                        "{case}.struct_supergroup has as many operations as {case}.struct: the two spins are \
                         connected by a translation, to be given with -shift X,Y,Z (0.5,0.5,0.5 for bcc Cr)"
                    )));
                };
                let v = numbers(&text, 3, "-shift")?;
                Operation::shift([v[0], v[1], v[2]])
            }
        }
    } else if let Some(text) = shift {
        let v = numbers(&text, 3, "-shift")?;
        Operation::shift([v[0], v[1], v[2]])
    } else {
        return Err(Error::Invalid(
            "the operation between the spins is neither given nor looked for".into(),
        ));
    };
    let text = match found {
        Some(text) => text,
        None => spin_rules::rules(&s, &harmonics, &between)?,
    };
    wienx_core::files::write(format!("{case}.inclmcopy_st"), &text)?;
    println!("{case}.inclmcopy_st written");
    if filled("inclmcopy") {
        if std::fs::read(format!("{case}.inclmcopy")).is_ok_and(|old| old != text.as_bytes()) {
            println!("{case}.inclmcopy is there and differs; it is left as it is");
        }
    } else {
        wienx_core::files::write(format!("{case}.inclmcopy"), &text)?;
        println!("{case}.inclmcopy written");
    }
    Ok(true)
}

/// `clmcopy`: in an antiferromagnet, the density and the record of spin down from those of spin up. Without
/// option the valence density (`case.clmvalup` to `case.clmvaldn`), with `-sum` the whole density of a spin
/// (`case.clmup` to `case.clmdn`); `case.scf2up` becomes `case.scf2dn` either way.
pub fn clmcopy(case: &str, options: &[&str]) -> Result<bool> {
    let mut flags = Flags(options.to_vec());
    let name = if flags.switch("-sum") { "clm" } else { "clmval" };
    for unsupported in ["-vresp", "-tau"] {
        if flags.switch(unsupported) {
            return Err(Error::Invalid(format!(
                "clmcopy {unsupported} is not available yet; use the original clmcopy for it"
            )));
        }
    }
    flags.finish()?;
    if std::fs::metadata(format!("{case}.dmatup")).is_ok_and(|m| m.len() > 0) {
        return Err(Error::Invalid(format!(
            "{case}.dmatup holds a density matrix, and clmcopy cannot turn density matrices yet; use the \
             original clmcopy for a calculation with orbital potentials"
        )));
    }
    let rules = spin_rules(case)?;
    let s = load(&format!("{case}.struct"))?;
    let (up, down) = (format!("{name}up"), format!("{name}dn"));
    let density = in_file(
        case,
        &up,
        wienx_density::spin_copy::density(&rules, &s, &read(case, &up)?),
    )?;
    wienx_core::files::write(format!("{case}.{down}"), density)?;
    println!("{case}.{down} written");
    if let Ok(record) = std::fs::read(format!("{case}.scf2up")) {
        let record = wienx_density::spin_copy::record(&rules, s.sites.len(), &String::from_utf8_lossy(&record));
        wienx_core::files::write(format!("{case}.scf2dn"), record)?;
        println!("{case}.scf2dn written");
    }
    Ok(true)
}

/// `struct_afm_check`: whether the operation of `case.inclmcopy` turns the atoms of each pair into each other;
/// writes `case.outputstruct_afm_check` and `case.struct_afm_check`, the structure with the positions made so.
/// The result is true if the structure can stay as it is.
pub fn struct_afm_check(case: &str) -> Result<bool> {
    let rules = spin_rules(case)?;
    let text = read(case, "struct")?;
    let s = load(&format!("{case}.struct"))?;
    let found = in_file(
        case,
        "inclmcopy",
        wienx_density::spin_copy::check_positions(&rules, &s, &text),
    )?;
    print!("{}", found.report);
    wienx_core::files::write(format!("{case}.outputstruct_afm_check"), &found.report)?;
    let fits = found.adapted.is_none();
    wienx_core::files::write(
        format!("{case}.struct_afm_check"),
        found.adapted.as_deref().unwrap_or(&text),
    )?;
    if !fits {
        println!("{case}.struct_afm_check holds the structure with the positions that the operation gives");
    }
    Ok(fits)
}

/// `dstart`.
pub fn dstart(case: &str, options: &[&str]) -> Result<bool> {
    let mut flags = Flags(options.to_vec());
    let spin = match (flags.switch("-up"), flags.switch("-dn")) {
        (true, true) => return Err(Error::Invalid("give either -up or -dn".into())),
        (true, false) => "up",
        (false, true) => "dn",
        (false, false) => "",
    };
    let mode = wienx_density::Mode {
        fft_only: flags.switch("-fft"),
        core: flags.switch("-lcore"),
    };
    let supercell = flags.switch("-super");
    for unsupported in ["-half", "-tau", "-p"] {
        if flags.switch(unsupported) {
            return Err(Error::Invalid(format!(
                "dstart {unsupported} is not available yet; use the original dstart for it"
            )));
        }
    }
    flags.finish()?;
    // The original switches to other fits of the density tail if one of these files exists.
    if let Some(file) = ["LDM_L1", "LDM_L2", "LDM_L3"].iter().find(|f| Path::new(f).exists()) {
        return Err(Error::Invalid(format!(
            "the file {file} selects a mode of dstart that is not available; remove it or use the original dstart"
        )));
    }

    let s = load(&format!("{case}.struct"))?;
    // Complex cases have in1c and in2c.
    let either = |extension: &str| -> Result<(String, String)> {
        let complex = format!("{extension}c");
        let name = if Path::new(&format!("{case}.{extension}")).exists()
            || !Path::new(&format!("{case}.{complex}")).exists()
        {
            extension.to_string()
        } else {
            complex
        };
        Ok((read(case, &name)?, name))
    };
    let in0 = read(case, "in0")?;
    let (in1, in1_name) = either("in1")?;
    let (in2, in2_name) = either("in2")?;
    let rsp_name = format!("rsp{}{spin}", if mode.core { "lcore" } else { "" });
    let rsp = read(case, &rsp_name)?;
    let indstart = if Path::new(&format!("{case}.indstart")).exists() {
        read(case, "indstart")?
    } else {
        String::new()
    };
    let input = wienx_density::files::input(&s, &in0, &in1, &in2, &rsp, &indstart).map_err(|e| match e {
        Error::Parse { line, message } => Error::Invalid(format!(
            "{case}.in0, {in1_name}, {in2_name}, {rsp_name} or indstart, line {line}: {message}"
        )),
        other => other,
    })?;
    let start = wienx_density::run(&input, mode)?;

    write(case, "in0_std", &start.in0_std)?;
    write(case, &format!("outputd{spin}"), &start.report)?;
    println!("FFT mesh for lapw0: {} {} {}", start.fft[0], start.fft[1], start.fft[2]);
    let Some(density) = &start.density else { return Ok(true) };
    let extension = match (mode.core, spin) {
        (true, _) => format!("clmsc{spin}"),
        (false, "") => "clmsum".to_string(),
        (false, _) => format!("clm{spin}"),
    };
    if supercell {
        let path = format!(
            "new_super.{}",
            if spin.is_empty() {
                "clmsum".to_string()
            } else {
                format!("clm{spin}")
            }
        );
        wienx_core::files::write(&path, density)?;
    } else {
        write(case, &extension, density)?;
    }
    for (i, q) in start.sphere_charges.iter().enumerate() {
        println!("charge in sphere {:3}: {q:12.6}", i + 1);
    }
    if let Some(q) = start.interstitial_charge {
        println!("interstitial charge: {q:12.6}");
    }
    if let Some(f) = start.normalisation {
        println!("plane waves scaled by {f:.9} for a neutral cell");
    }
    Ok(true)
}

/// `lapw1`: eigenvalues and eigenvectors of every k-point. `-c` selects the complex version (`lapw1c`), which
/// reads `CASE.in1c`.
pub fn lapw1(case: &str, options: &[&str]) -> Result<bool> {
    use wienx_electronic_structure::lapw::run;
    let mut flags = Flags(options.to_vec());
    let complex = flags.switch("-c");
    let nohns = flags.switch("-nohns");
    // The k-points of a path through the Brillouin zone instead of those of the mesh, as `x lapw1 -band`.
    let band = flags.switch("-band");
    // The potential of one spin and the files named after it, as `x lapw1 -up` and `-dn` name them.
    let spin = match (flags.switch("-up"), flags.switch("-dn")) {
        (true, true) => return Err(Error::Invalid("give either -up or -dn".into())),
        (true, false) => "up",
        (false, true) => "dn",
        (false, false) => "",
    };
    // The orbital potential of this spin is added (x lapw1 -orb); without a file of it only the mark in
    // case.energy says so.
    let orbital = flags.switch("-orb");
    // The upper limit of the eigenvalues above the Fermi energy, in place of the one in case.in1.
    let above: Option<f64> = flags.value("-de")?;
    if above.is_some_and(|de| de.is_nan() || de <= 0.0 || de > 100.0) {
        return Err(Error::Invalid(
            "-de: the upper limit of the eigenvalues in Ry above the Fermi energy, such as 3.0".into(),
        ));
    }
    flags.finish()?;
    let there = |extension: &str| std::fs::metadata(format!("{case}.{extension}")).is_ok_and(|m| m.len() > 0);
    if there("vtau") {
        return Err(Error::Invalid(format!(
            "{case}.vtau exists: meta-GGA potentials is not available in lapw1 yet"
        )));
    }
    if orbital && spin.is_empty() {
        return Err(Error::Invalid(
            "lapw1 -orb needs -up or -dn: orbital potentials belong to a spin-polarized calculation".into(),
        ));
    }
    if spin.is_empty() && !there("vsp") && there("vspup") {
        return Err(Error::Invalid(format!(
            "{case}.vsp is not there but {case}.vspup is: the calculation is spin-polarized, give -up or -dn"
        )));
    }
    let name = |extension: &str| format!("{extension}{spin}");
    let structure = load(&format!("{case}.struct"))?;
    let in1 = read(case, if complex { "in1c" } else { "in1" })?;
    let vns_path = format!("{case}.{}", name("vns"));
    let vns = if Path::new(&vns_path).exists() {
        read(case, &name("vns"))?
    } else {
        String::new()
    };
    let vorb = if orbital && there(&name("vorb")) {
        read(case, &name("vorb"))?
    } else {
        String::new()
    };
    let request = run::Request {
        structure: &structure,
        vorb: orbital.then_some(vorb.as_str()),
        in1: &in1,
        vsp: &read(case, &name("vsp"))?,
        vns: &vns,
        klist: &read(case, if band { "klist_band" } else { "klist" })?,
        nohns,
        above,
        at_once: crate::estimate::at_once(),
    };
    // The eigenvectors go to the file k-point by k-point: in memory they would be the largest thing lapw1
    // holds when there are many k-points.
    let vector_path = format!("{case}.{}", name("vector"));
    let named = |e: std::io::Error| {
        Error::Io(std::io::Error::new(
            e.kind(),
            format!("{vector_path}: cannot be written: {e}"),
        ))
    };
    let mut vector = std::io::BufWriter::with_capacity(1 << 20, std::fs::File::create(&vector_path).map_err(named)?);
    let out = run::run_into(&request, complex, &mut vector)?;
    std::io::Write::flush(&mut vector).map_err(named)?;
    drop(vector);
    write(case, &name("output1"), &out.output)?;
    write(case, &name("scf1"), &out.scf)?;
    write(case, &name("energy"), &out.energy)?;
    wienx_core::files::write(format!("{case}.{}", name("nsh")), &out.nsh)?;
    let total: usize = out.eigenvalues.iter().sum();
    println!(
        "lapw1: {} k-points, {} eigenvalues ({} to {} per k-point)",
        out.k_points,
        total,
        out.eigenvalues.iter().min().copied().unwrap_or(0),
        out.eigenvalues.iter().max().copied().unwrap_or(0)
    );
    Ok(true)
}

/// `lapwso`: spin-orbit coupling in second variation, from the eigenstates of `lapw1`. Without spin
/// polarization it reads `CASE.vector`, `CASE.energy` and `CASE.vsp` and writes `CASE.vectorso` and
/// `CASE.energyso`; with `-up` it reads the files of both spins (`CASE.vectordn`, `CASE.vectorup` and so on) and
/// writes `CASE.vectorsoup` and `CASE.energysoup`. In both cases `CASE.vectorsodn`, `CASE.energysodn`,
/// `CASE.normsodn`, `CASE.normsoup`, `CASE.energydum`, `CASE.outputso` and `CASE.scfso` are written too, as by
/// the original.
pub fn lapwso(case: &str, options: &[&str]) -> Result<bool> {
    use wienx_electronic_structure::spin_orbit::run;
    use wienx_electronic_structure::valence::vector::Source;
    let mut flags = Flags(options.to_vec());
    let complex = flags.switch("-c");
    let polarized = flags.switch("-up");
    if flags.switch("-orb") {
        return Err(Error::Invalid(
            "-orb: orbital potentials are not available in lapwso yet".into(),
        ));
    }
    flags.finish()?;
    let there = |extension: &str| std::fs::metadata(format!("{case}.{extension}")).is_ok_and(|m| m.len() > 0);
    if !polarized && !there("vsp") && there("vspup") {
        return Err(Error::Invalid(format!(
            "{case}.vsp is not there but {case}.vspup is: the calculation is spin-polarized, give -up"
        )));
    }
    let spins: &[&str] = if polarized { &["dn", "up"] } else { &[""] };
    let structure = load(&format!("{case}.struct"))?;
    let in1 = read(case, if complex { "in1c" } else { "in1" })?;
    let inso = read(case, "inso")?;
    let (mut vsp, mut energy, mut paths) = (Vec::new(), Vec::new(), Vec::new());
    for spin in spins {
        vsp.push(read(case, &format!("vsp{spin}"))?);
        energy.push(read(case, &format!("energy{spin}"))?);
        let path = format!("{case}.vector{spin}");
        if !Path::new(&path).exists() {
            return Err(Error::Invalid(format!(
                "{path} is not there: run lapw1{} first",
                if spin.is_empty() {
                    String::new()
                } else {
                    format!(" -{spin}")
                }
            )));
        }
        paths.push(path);
    }
    let files = run::Files {
        in1: &in1,
        inso: &inso,
        vsp: vsp.iter().map(String::as_str).collect(),
        energy: energy.iter().map(String::as_str).collect(),
        vector: paths.iter().map(|p| Source::File(Path::new(p))).collect(),
        complex,
        threads: crate::estimate::threads(),
    };
    let up = if polarized { "up" } else { "" };
    let names = [format!("{case}.vectorsodn"), format!("{case}.vectorso{up}")];
    let named = |path: &str, e: std::io::Error| {
        Error::Io(std::io::Error::new(e.kind(), format!("{path}: cannot be written: {e}")))
    };
    let mut writers = Vec::new();
    for name in &names {
        let file = std::fs::File::create(name).map_err(|e| named(name, e))?;
        writers.push(std::io::BufWriter::with_capacity(1 << 20, file));
    }
    let [low, high] = &mut writers[..] else {
        unreachable!("two files")
    };
    let out = in_file(case, "inso", run::run(&structure, &files, [low, high]))?;
    for (writer, name) in writers.iter_mut().zip(&names) {
        std::io::Write::flush(writer).map_err(|e| named(name, e))?;
    }
    drop(writers);
    write(case, "outputso", &out.output)?;
    write(case, "scfso", &out.scf)?;
    write(case, "energysodn", &out.energy[0])?;
    write(case, &format!("energyso{up}"), &out.energy[1])?;
    write(case, "energydum", &out.energy_dummy)?;
    write(case, "normsodn", &out.norms[0])?;
    write(case, "normsoup", &out.norms[1])?;
    println!(
        "lapwso: {} k-points, {} to {} eigenvalues per k-point",
        out.eigenvalues.len(),
        out.eigenvalues.iter().min().copied().unwrap_or(0),
        out.eigenvalues.iter().max().copied().unwrap_or(0)
    );
    Ok(true)
}

/// `spaghetti`: the band structure along the path of `CASE.klist_band`, from the output of `lapw1 -band`.
/// Writes `CASE.spaghetti_ene` and `CASE.bands.agr` (with `-up` or `-dn`: `CASE.spaghettiup_ene`,
/// `CASE.bandsup.agr` from `CASE.output1up`).
pub fn spaghetti(case: &str, options: &[&str]) -> Result<bool> {
    let mut flags = Flags(options.to_vec());
    let spin = match (flags.switch("-up"), flags.switch("-dn")) {
        (true, true) => return Err(Error::Invalid("give either -up or -dn".into())),
        (true, false) => "up",
        (false, true) => "dn",
        (false, false) => "",
    };
    flags.finish()?;
    spaghetti_of(case, spin).map(|_| true)
}

/// The band structure of one spin (`"up"`, `"dn"` or `""`): writes its two files and returns what they hold.
pub(crate) fn spaghetti_of(case: &str, spin: &str) -> Result<wienx_electronic_structure::bands::Files> {
    let output1 = format!("output1{spin}");
    let name = Path::new(case).file_name().and_then(|n| n.to_str()).unwrap_or(case);
    // the partial charges are read only if case.insp names atoms
    let qtl = std::fs::read_to_string(format!("{case}.qtl{spin}")).ok();
    let files = in_file(
        case,
        &output1,
        wienx_electronic_structure::bands::spaghetti(
            &read(case, "struct")?,
            &read(case, "insp")?,
            &read(case, &output1)?,
            name,
            qtl.as_deref(),
        ),
    )?;
    if let Some((band, k)) = files.weights_cut {
        eprintln!(
            "spaghetti: {case}.qtl{spin} does not fit the k-points of the path (band {band}, k-point {k}): the \
             bands from there on are not weighted; run lapw2 -band after lapw1 -band"
        );
    }
    write(case, &format!("spaghetti{spin}_ene"), &files.energies)?;
    write(case, &format!("bands{spin}.agr"), &files.xmgrace)?;
    // with case.irrep of the program irrep: the lines that follow the symmetry of the bands
    let irrep = std::fs::read_to_string(format!("{case}.irrep{spin}"))
        .ok()
        .filter(|t| !t.is_empty());
    if let Some(irrep) = &irrep {
        let links = in_file(
            case,
            &format!("irrep{spin}"),
            wienx_electronic_structure::bands::links(&read(case, &output1)?, Some(irrep)),
        )?;
        let mut text = String::from("# k-point, eigenvalue, eigenvalue of the next k-point that the band goes on as\n");
        for (k, line) in links.to.iter().enumerate() {
            for (band, target) in line.iter().enumerate() {
                if let Some(target) = target {
                    text += &format!("{:6}{:6}{:6}\n", k + 1, band + 1, target + 1);
                }
            }
        }
        write(case, &format!("spaghetti{spin}_links"), &text)?;
    }
    println!(
        "spaghetti: {} bands at {} k-points on {} lines of the path",
        files.bands.len(),
        files.distance.len(),
        files.ticks.len().saturating_sub(1 + files.jumps.len())
    );
    Ok(files)
}

/// Date and time in UTC from the system clock, as `irrep` heads its files: `2026-12-26  13:23:43`.
fn stamp() -> String {
    let seconds = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs());
    let (days, rest) = (seconds / 86_400, seconds % 86_400);
    // days since 1970-01-01 to a date of the Gregorian calendar (the era of 400 years starts on 1 March)
    let z = days + 719_468;
    let (era, day_of_era) = (z / 146_097, z % 146_097);
    let year_of_era = (day_of_era - day_of_era / 1460 + day_of_era / 36_524 - day_of_era / 146_096) / 365;
    let day_of_year = day_of_era - (365 * year_of_era + year_of_era / 4 - year_of_era / 100);
    let m = (5 * day_of_year + 2) / 153;
    let day = day_of_year - (153 * m + 2) / 5 + 1;
    let month = if m < 10 { m + 3 } else { m - 9 };
    let year = year_of_era + era * 400 + u64::from(month <= 2);
    format!(
        "{year:04}-{month:02}-{day:02}  {:02}:{:02}:{:02}",
        rest / 3600,
        rest % 3600 / 60,
        rest % 60
    )
}

/// `irrep`: the irreducible representations of the eigenstates at the k-points of `CASE.vector` (with `-up` or
/// `-dn`: of `CASE.vectorup`, `CASE.vectordn`), without spin-orbit coupling. Writes `CASE.irrep` and
/// `CASE.outputir` (`CASE.irrepup`, `CASE.outputirup` and so on). As for the original, the eigenvectors are
/// those of `lapw1c` if `CASE.in1c` exists.
pub fn irrep(case: &str, options: &[&str]) -> Result<bool> {
    let mut flags = Flags(options.to_vec());
    let spin = match (flags.switch("-up"), flags.switch("-dn")) {
        (true, true) => return Err(Error::Invalid("give either -up or -dn".into())),
        (true, false) => "up",
        (false, true) => "dn",
        (false, false) => "",
    };
    flags.finish()?;
    irrep_of(case, spin).map(|_| true)
}

/// The irreducible representations of one spin (`"up"`, `"dn"` or `""`): writes the two files and returns what
/// they hold.
pub(crate) fn irrep_of(case: &str, spin: &str) -> Result<wienx_electronic_structure::irreps::Files> {
    use wienx_electronic_structure::valence::vector::Source;
    let started = std::time::Instant::now();
    let there = |extension: &str| std::fs::metadata(format!("{case}.{extension}")).is_ok_and(|m| m.len() > 0);
    let (real, complex) = (there("in1") || there("in1s"), there("in1c") || there("in1cs"));
    if !real && !complex {
        return Err(Error::Invalid(format!(
            "{case}.in1 or {case}.in1c is needed: irrep takes the eigenvectors for complex if {case}.in1c exists"
        )));
    }
    if real && complex {
        eprintln!(
            "irrep: both {case}.in1 and {case}.in1c exist: the eigenvectors are taken for complex; if they are \
             real, remove {case}.in1c"
        );
    }
    let vector = format!("{case}.vector{spin}");
    let path = Path::new(&vector);
    if !path.is_file() {
        return Err(Error::Invalid(format!(
            "{vector} is not there: run lapw1 first (lapw1 -band for a path)"
        )));
    }
    let files = in_file(
        case,
        &format!("vector{spin}"),
        wienx_electronic_structure::irreps::irrep(
            &read(case, "struct")?,
            Source::File(path),
            complex,
            !spin.is_empty(),
            &stamp(),
        ),
    )?;
    write(case, &format!("irrep{spin}"), &files.irrep)?;
    let end = format!(
        "\n{}\n\n       TOTAL TIME:{:7.2}\n",
        "*".repeat(80),
        started.elapsed().as_secs_f64()
    );
    write(case, &format!("outputir{spin}"), &(files.output.clone() + &end))?;
    let named = files.points.iter().filter(|p| p.named).count();
    println!(
        "irrep: {} k-points, {} of them with the irreducible representations of their levels",
        files.points.len(),
        named
    );
    Ok(files)
}

/// `tetra`: densities of states from the partial charges of `lapw2 -qtl`, as `CASE.int` asks for them.
/// Writes `CASE.dos1`, `CASE.dos1ev` (further `dos2`, ... for more than seven columns) and `CASE.dossum`,
/// `CASE.dossumev`; with `-up` or `-dn` from `CASE.qtlup` into `CASE.dos1up` and so on. With `-mesh NAME` the
/// k-points are those of another mesh, whose files are named `CASE.kgen_NAME`, `CASE.klist_NAME` and
/// `CASE.qtl_NAME` (`wienx dos -numk` leaves them with the name `dos`).
pub fn tetra(case: &str, options: &[&str]) -> Result<bool> {
    let mut flags = Flags(options.to_vec());
    let mesh: Option<String> = flags.value("-mesh")?;
    let spin = match (flags.switch("-up"), flags.switch("-dn")) {
        (true, true) => return Err(Error::Invalid("give either -up or -dn".into())),
        (true, false) => "up",
        (false, true) => "dn",
        (false, false) => "",
    };
    flags.finish()?;
    tetra_of(case, spin, mesh.as_deref()).map(|_| true)
}

/// The densities of states of one spin (`"up"`, `"dn"` or `""`): writes the files and returns what they hold.
pub(crate) fn tetra_of(
    case: &str,
    spin: &str,
    mesh: Option<&str>,
) -> Result<wienx_electronic_structure::dos::Densities> {
    let of_mesh = mesh.map(|name| format!("_{name}")).unwrap_or_default();
    let klist = std::fs::read_to_string(format!("{case}.klist{of_mesh}")).ok();
    let result = wienx_electronic_structure::dos::tetra(
        &read(case, "int")?,
        &read(case, &format!("kgen{of_mesh}"))?,
        &read(case, &format!("qtl{spin}{of_mesh}"))?,
        klist.as_deref(),
    )?;
    for (name, text) in &result.files {
        write(case, &format!("{name}{spin}"), text)?;
    }
    println!(
        "tetra: {} densities of states at {} energies",
        result.headings.len(),
        result.energies.len()
    );
    Ok(result)
}

/// `lapw2`: so far the part that ends with the Fermi energy and the weights of the states (`-fermi`, the mode
/// `FERMI` of the original). `-c` reads `CASE.in2c`.
pub fn lapw2(case: &str, options: &[&str]) -> Result<bool> {
    use wienx_electronic_structure::valence::{
        bands, density::SpinOrbit, fermi, input, output::Linearization, run, tetrahedron,
    };
    let mut flags = Flags(options.to_vec());
    // -so, as for x lapw2 of WIEN2k: the states of lapwso, which are always complex
    let spin_orbit = flags.switch("-so");
    let complex = flags.switch("-c") || spin_orbit;
    let only_fermi = flags.switch("-fermi");
    // -band, as for x lapw2 of WIEN2k: the partial charges at the k-points of a path, which have no tetrahedra
    let on_path = flags.switch("-band");
    let partial_charges = flags.switch("-qtl") || on_path;
    // One spin of a spin-polarized calculation: its files are named after it, and the eigenvalues of the other
    // spin are read too, for the Fermi energy.
    let (spin, other) = match (flags.switch("-up"), flags.switch("-dn")) {
        (true, true) => return Err(Error::Invalid("give either -up or -dn".into())),
        (true, false) => ("up", "dn"),
        (false, true) => ("dn", "up"),
        (false, false) => ("", ""),
    };
    // -orb, as for x lapw2 of WIEN2k: the density matrix of the shells named in case.indm is written, for
    // the orbital potential
    let orbital = flags.switch("-orb");
    flags.finish()?;
    if orbital && spin.is_empty() {
        return Err(Error::Invalid(
            "lapw2 -orb needs -up or -dn: the density matrix is written in a spin-polarized calculation only".into(),
        ));
    }
    if orbital && spin_orbit {
        return Err(Error::Invalid(
            "lapw2 -orb with -so is not available: with spin-orbit coupling the original takes the density matrix \
             from lapwdm, which is not migrated"
                .into(),
        ));
    }
    if spin_orbit && partial_charges {
        return Err(Error::Invalid(
            "the partial charges of states with spin-orbit coupling (-so with -qtl or -band) are not available yet"
                .into(),
        ));
    }
    let there = |extension: &str| std::fs::metadata(format!("{case}.{extension}")).is_ok_and(|m| m.len() > 0);
    if spin.is_empty() && !there("energy") && there("energyup") {
        return Err(Error::Invalid(format!(
            "{case}.energy is not there but {case}.energyup is: the calculation is spin-polarized, give -up or -dn"
        )));
    }
    let name = |extension: &str| format!("{extension}{spin}");
    // the files of lapwso: case.vectorso, case.energyso (with up or dn), and for the other spin the file that
    // stands for no states at all, so that a state holds one electron
    let so = if spin_orbit { "so" } else { "" };
    let of_states = |extension: &str| format!("{extension}{so}{spin}");
    let energy_other = if spin_orbit {
        Some(read(case, "energydum")?)
    } else if spin.is_empty() {
        None
    } else {
        Some(read(case, &format!("energy{other}"))?)
    };
    // the share of this spin in every state; without spin polarization lapwso writes no case.normso and
    // every share counts as one, as in the original
    let norms = if spin_orbit {
        std::fs::read_to_string(format!("{case}.{}", of_states("norm"))).unwrap_or_default()
    } else {
        String::new()
    };
    // the basis is the one lapw1 worked with: case.in1c only without inversion symmetry
    let in1_extension = if !spin_orbit {
        if complex {
            "in1c"
        } else {
            "in1"
        }
    } else if there("in1c") && !there("in1") {
        "in1c"
    } else {
        "in1"
    };
    let structure = load(&format!("{case}.struct"))?;
    let atoms = structure.sites.len();
    let extension = if complex { "in2c" } else { "in2" };
    let mut input = in_file(case, extension, input::read(&read(case, extension)?, atoms))?;
    if on_path {
        input.method = "ROOT ".into();
    }
    let report = |out: &fermi::Occupation| match out.gap {
        Some(gap) => println!(
            "lapw2: Fermi energy {:.10} Ry, {} occupied bands, gap {gap:.6} Ry",
            out.fermi, out.occupied_bands
        ),
        None => println!(
            "lapw2: Fermi energy {:.10} Ry, {} bands occupied at least in part, metal",
            out.fermi, out.occupied_bands
        ),
    };
    if only_fermi || input.mode == "FERMI" {
        let bands = bands::read(&read(case, &of_states("energy"))?, atoms)?;
        let other = match &energy_other {
            Some(text) => Some(bands::read(text, atoms)?),
            None => None,
        };
        let tetrahedra = tetrahedron::read(&read(case, "kgen")?, bands.points())?;
        let paired = spin_orbit && spin.is_empty();
        let out = fermi::occupation_of_states(&input, &bands, other.as_ref(), &tetrahedra, paired)?;
        write(case, &name("scf2"), &out.scf)?;
        write(case, &name("weight"), &out.weight_file)?;
        report(&out);
        return Ok(true);
    }
    let vector = format!("{case}.{}", of_states("vector"));
    let (in1, energy, kgen, vsp) = (
        read(case, in1_extension)?,
        read(case, &of_states("energy"))?,
        // the k-points of a path have no tetrahedra
        if on_path { String::new() } else { read(case, "kgen")? },
        read(case, &name("vsp"))?,
    );
    // for the force of the valence states: the non-spherical potential and what lapw1 left of it; without
    // them only the term on the surfaces of the spheres is formed, as in the original
    let for_forces = if input.mode == "FOR" {
        Some((
            std::fs::read_to_string(format!("{case}.{}", name("vns"))).unwrap_or_default(),
            std::fs::read(format!("{case}.{}", name("nsh"))).unwrap_or_default(),
        ))
    } else {
        None
    };
    let indm = if orbital && !partial_charges {
        Some(read(case, if complex { "indmc" } else { "indm" })?)
    } else {
        None
    };
    // the potential that lapw1 -orb had in its Hamiltonian; none in the first iteration of a cycle
    let potential = if orbital && input.mode == "FOR" {
        std::fs::read_to_string(format!("{case}.{}", name("vorb")))
            .ok()
            .filter(|t| !t.trim().is_empty())
    } else {
        None
    };
    let files = run::Files {
        orbital: potential.as_deref(),
        density_matrix: indm.as_deref(),
        in1: &in1,
        energy: &energy,
        energy_other: energy_other.as_deref(),
        kgen: &kgen,
        vsp: &vsp,
        forces: for_forces.as_ref().map(|(vns, nsh)| (vns.as_str(), nsh.as_slice())),
        vector: wienx_electronic_structure::valence::vector::Source::File(Path::new(&vector)),
        complex,
        threads: crate::estimate::threads(),
        spin_orbit: spin_orbit.then_some(SpinOrbit {
            norms: &norms,
            polarized: !spin.is_empty(),
        }),
    };
    if partial_charges || input.mode == "QTL" {
        // the charges of every state for the densities of states; the files of the density stay as they are
        let text = run::partial_charges(&structure, &input, &files, !spin.is_empty())?;
        write(case, &name("qtl"), &text)?;
        println!(
            "lapw2: partial charges of every state written to {case}.{}",
            name("qtl")
        );
        return Ok(true);
    }
    let out = run::total(&structure, &input, &files)?;
    write(case, &name("scf2"), &out.scf)?;
    write(case, &name("weight"), &out.occupation.weight_file)?;
    write(case, &name("clmval"), &out.density)?;
    if let Some(text) = &out.density_matrix {
        write(case, &name("dmat"), text)?;
    }
    report(&out.occupation);
    if let Some(forces) = &out.forces {
        let largest = |f: &[[f64; 3]]| f.iter().flatten().fold(0.0f64, |a, x| a.max(x.abs()));
        match &forces.valence {
            Some(valence) => println!(
                "lapw2: force of the valence states, largest component {:.6} mRy/bohr in the spheres and {:.6} on \
                 their surfaces",
                largest(valence),
                largest(&forces.surface)
            ),
            None => println!(
                "lapw2: {case}.{} or {case}.{} is empty: only the surface term of the force is given",
                name("vns"),
                name("nsh")
            ),
        }
    }
    println!(
        "lapw2: {:.6} valence electrons, sum of eigenvalues {:.9} Ry, charge in the spheres {}",
        out.electrons,
        out.eigenvalue_sum,
        out.charges
            .iter()
            .map(|c| format!("{c:.4}"))
            .collect::<Vec<_>>()
            .join(" ")
    );
    if out.linearization == Linearization::Ghostbands && input.qtl_check >= 0 {
        return Err(Error::Invalid(format!(
            "QTL-B = {:.2}: the energy derivative carries too much charge in one band (ghost bands?); see {case}.scf2",
            out.derivative_share
        )));
    }
    Ok(true)
}

/// `mixer`: total density of this iteration mixed with the one before, and the total energy.
pub fn mixer(case: &str, options: &[&str]) -> Result<bool> {
    use wienx_mixing::run;
    let mut flags = Flags(options.to_vec());
    // -orb, as for x mixer of WIEN2k: the density matrices of lapw2 -orb are mixed with the density
    let orbital = flags.switch("-orb");
    flags.finish()?;
    // As the script of the original: the calculation is spin-polarized if there is a valence density of spin up.
    let filled = |extension: &str| std::fs::metadata(format!("{case}.{extension}")).is_ok_and(|m| m.len() > 0);
    let polarized = filled("clmvalup");
    if !polarized && filled("clmvaldn") {
        return Err(Error::Invalid(format!(
            "{case}.clmvaldn exists, but {case}.clmvalup does not: a spin-polarized calculation needs both"
        )));
    }
    let optional = |extension: &str| std::fs::read_to_string(format!("{case}.{extension}")).ok();
    let (structure, inm, inc, scf, valence) = (
        read(case, "struct")?,
        read(case, "inm")?,
        read(case, "inc")?,
        read(case, "scf")?,
        read(case, if polarized { "clmvalup" } else { "clmval" })?,
    );
    let (core, semicore, old) = if polarized {
        (optional("clmcorup"), optional("clmscup"), optional("clmup_old"))
    } else {
        (optional("clmcor"), optional("clmsc"), optional("clmsum_old"))
    };
    let down = if polarized {
        Some((
            read(case, "clmvaldn")?,
            optional("clmcordn"),
            optional("clmscdn"),
            optional("clmdn_old"),
        ))
    } else {
        None
    };
    let inc_of_spins = if polarized {
        optional("incup").zip(optional("incdn"))
    } else {
        None
    };
    let history = std::fs::read(format!("{case}.broyd1")).ok();
    let histories = std::fs::read(format!("{case}.broyd2")).ok();
    let (in1, in1c) = (optional("in1"), optional("in1c"));
    let steps = |number: usize| std::fs::read(format!("{case}.broyd2{number:03}")).ok();
    // Files by which the user steers single steps of the original's multisecant mixer. This program does not act
    // on them; the two that the mixer leaves for its own next call at a restart are passed on below.
    let multisecant = inm.lines().next().is_some_and(|l| l.starts_with("MS"));
    for name in [
        ".restart",
        ".msec",
        ".pratt",
        ".pmsec",
        ".fast",
        ".push",
        ".pull",
        ".Climit",
        ".CTOlimit",
        ".PWlimit",
        ".Beta",
        ".Pseudo",
        ".NoPseudo",
    ] {
        if multisecant && beside(case, name).exists() {
            return Err(Error::Invalid(format!(
                "the control file {name} of the original mixer is present in this directory; such files are not acted on by this program: remove it"
            )));
        }
    }
    let restart_mark = multisecant && beside(case, ".Restart").exists();
    let step_limit = if multisecant {
        std::fs::read_to_string(beside(case, ".BLim")).ok()
    } else {
        None
    };

    if orbital && !polarized {
        return Err(Error::Invalid(
            "mixer -orb: density matrices belong to a spin-polarized calculation".into(),
        ));
    }
    let matrices: [Option<String>; 4] =
        ["dmatup", "dmatdn", "dmatup_old", "dmatdn_old"].map(|extension| optional(extension).filter(|_| orbital));
    let out = run::run(&run::Files {
        structure: &structure,
        inm: &inm,
        inc: &inc,
        scf: &scf,
        valence: &valence,
        core: core.as_deref(),
        semicore: semicore.as_deref(),
        superposed_core: beside(case, ".lcore").exists(),
        old: old.as_deref(),
        history: history.as_deref(),
        in1: in1.as_deref(),
        in1c: in1c.as_deref(),
        histories: histories.as_deref(),
        steps: &steps,
        restart_mark,
        step_limit: step_limit.as_deref(),
        down: down.as_ref().map(|(valence, core, semicore, old)| run::Down {
            valence,
            core: core.as_deref(),
            semicore: semicore.as_deref(),
            old: old.as_deref(),
        }),
        inc_of_spins: inc_of_spins.as_ref().map(|(up, down)| (up.as_str(), down.as_str())),
        matrices: orbital.then_some(run::Matrices {
            new: [matrices[0].as_deref(), matrices[1].as_deref()],
            old: [matrices[2].as_deref(), matrices[3].as_deref()],
        }),
    })?;
    if let Some(texts) = &out.matrices {
        for (text, spin) in texts.iter().zip(["up", "dn"]) {
            write(case, &format!("dmat{spin}"), text)?;
        }
    }
    if out.clear_history {
        // As the original: without an old density a history of the multisecant mixer ends here.
        wienx_core::files::write(format!("{case}.broyd1"), b"")?;
    }
    if let Some(state) = &out.state {
        wienx_core::files::write(format!("{case}.broyd1"), &state.main)?;
        wienx_core::files::write(format!("{case}.broyd2"), &state.histories)?;
        if let Some((number, bytes)) = &state.step {
            wienx_core::files::write(format!("{case}.broyd2{number:03}"), bytes)?;
        }
        if let Some(number) = state.delete {
            let _ = std::fs::remove_file(format!("{case}.broyd2{number:03}"));
        }
        if restart_mark {
            wienx_core::files::remove(beside(case, ".Restart"))?;
        }
        if state.used_step_limit && step_limit.is_some() {
            wienx_core::files::remove(beside(case, ".BLim"))?;
        }
        for (name, text) in &state.marks {
            wienx_core::files::write(beside(case, name), text)?;
        }
        if let Some((complex, text)) = &state.in1 {
            write(case, if *complex { "in1c" } else { "in1" }, text)?;
        }
    }
    if let Some((up, down)) = &out.spins {
        write(case, "clmup", up)?;
        write(case, "clmdn", down)?;
    }
    write(case, "clmsum", &out.density)?;
    write(case, "scfm", &out.scf)?;
    if let Some(text) = &out.structure {
        // As the original does: the positions are kept with all their digits for the next iteration.
        write(case, "struct", text)?;
    }
    match out.distance {
        Some(distance) => println!(
            "mixer: iteration {}, total energy {:.8} Ry, charge distance {distance:.7}, {:.0} % of the new density{}",
            out.iteration,
            out.energy,
            100.0 * out.factor,
            out.charges
                .moment
                .map_or(String::new(), |m| format!(", spin moment {m:.5}"))
        ),
        None => println!(
            "mixer: iteration {}, total energy {:.8} Ry, no density of an iteration before",
            out.iteration, out.energy
        ),
    }
    Ok(true)
}

/// The five programs of the cycle, each on the files of the case.
struct Cycle {
    /// With an orbital potential: `lapw1`, `lapw2` and `mixer` run with `-orb`.
    orbital: bool,
}

impl wienx_scf::cycle::Programs for Cycle {
    fn run(
        &mut self,
        step: wienx_scf::cycle::Step,
        case: &str,
        complex: bool,
        spin: Option<wienx_scf::cycle::Spin>,
    ) -> Result<()> {
        use wienx_scf::cycle::{Spin, Step};
        let mut options: Vec<&str> = Vec::new();
        if step == Step::CoreSuperposition {
            options.push("-lcore");
        }
        if !matches!(step, Step::Lapw0 | Step::Mixer | Step::SpinDown | Step::SpinDownTotal) {
            match spin {
                Some(Spin::Up) => options.push("-up"),
                Some(Spin::Down) => options.push("-dn"),
                None => {}
            }
        }
        if complex && matches!(step, Step::Lapw1 | Step::Lapw2) {
            options.push("-c");
        }
        if self.orbital && matches!(step, Step::Lapw1 | Step::Lapw2 | Step::Mixer) {
            options.push("-orb");
        }
        let done = match step {
            Step::Lapw0 => lapw0(case, &options),
            Step::Orb => orb(case, &options),
            Step::Lapw1 => lapw1(case, &options),
            Step::Lapw2 => lapw2(case, &options),
            Step::Lcore => lcore(case, &options),
            Step::CoreSuperposition => dstart(case, &options),
            Step::Mixer => mixer(case, &options),
            Step::SpinDown => clmcopy(case, &options),
            Step::SpinDownTotal => clmcopy(case, &["-sum"]),
        }?;
        if done {
            Ok(())
        } else {
            Err(Error::Invalid(format!("{} did not finish", step.name())))
        }
    }
}

pub fn scf(case: &str, options: &[&str]) -> Result<bool> {
    Ok(matches!(
        scf_reporting(case, options, &mut |_| {})?.end,
        wienx_scf::cycle::End::Converged
    ))
}

/// The cycle of [`scf`]; every event is also handed to `report`.
pub(crate) fn scf_reporting(
    case: &str,
    options: &[&str],
    report: &mut dyn FnMut(&wienx_scf::cycle::Event),
) -> Result<wienx_scf::cycle::Summary> {
    use wienx_scf::cycle::{self, End, Event, Settings};
    let mut flags = Flags(options.to_vec());
    let energy: Option<String> = flags.value("-ec")?;
    let charge: Option<String> = flags.value("-cc")?;
    // the forces: limit in mRy/bohr, as run_lapw -fc
    let force: Option<String> = flags.value("-fc")?;
    let iterations: Option<u32> = flags.value("-i")?;
    let keep_history = flags.switch("-NI");
    let asked_for_spins = flags.switch("-sp");
    // a fixed spin moment of the cell, as runfsm_lapw -m
    let fixed_moment: Option<String> = flags.value("-fsm")?;
    // an antiferromagnet: spin down from spin up, as runafm_lapw
    let antiferromagnetic = flags.switch("-afm");
    // an orbital potential (LDA+U), as runsp_lapw -orb
    let orbital = flags.switch("-orb");
    flags.finish()?;
    // a band structure or densities of states that were ended from outside left the files of the k-mesh aside
    crate::bands::bring_back(case)?;
    // The calculation is spin-polarized if the densities of both spins are there (as lapw0 and mixer decide).
    let filled = |ending: &str| std::fs::metadata(format!("{case}.{ending}")).is_ok_and(|m| m.len() > 0);
    let spin_polarized = filled("clmup") && filled("clmdn");
    if asked_for_spins && !spin_polarized {
        return Err(Error::Invalid(format!(
            "-sp: a spin-polarized calculation starts from the densities {case}.clmup and {case}.clmdn, which are \
             missing or empty (dstart -up and dstart -dn write them)"
        )));
    }
    if spin_polarized {
        println!("spin-polarized calculation: {case}.clmup and {case}.clmdn hold the densities of the two spins");
    }
    if !keep_history && Path::new(&format!("{case}.broyd1")).exists() {
        // As run_lapw: a history of the mixer from an earlier run is not continued, unless -NI is given.
        let prefix = format!("{case}.broyd");
        for entry in std::fs::read_dir(".")?.flatten() {
            if entry.file_name().to_string_lossy().starts_with(&prefix) {
                wienx_core::files::remove(entry.path())?;
            }
        }
        println!("{case}.broyd* files of an earlier run removed (use -NI to continue their history)");
    }
    let defaults = Settings::with_limits(energy, charge, force);
    let settings = Settings {
        iterations: iterations.unwrap_or(defaults.iterations),
        command: format!("wienx scf {case} {}", options.join(" ")).trim_end().to_string(),
        version: format!("WienX {}", env!("CARGO_PKG_VERSION")),
        spin_polarized,
        fixed_moment,
        antiferromagnetic,
        orbital,
        ..defaults
    };
    if antiferromagnetic {
        if !spin_polarized {
            return Err(Error::Invalid(format!(
                "-afm: an antiferromagnetic calculation starts from the densities {case}.clmup and {case}.clmdn, \
                 which are missing or empty"
            )));
        }
        if !filled("inclmcopy") {
            return Err(Error::Invalid(format!(
                "-afm: {case}.inclmcopy is missing or empty; it names the atoms that change places between the \
                 two spins and the operation that does it (afminput of WIEN2k writes it)"
            )));
        }
        // as runafm_lapw: positions that the operation does not turn into each other exactly are made so
        if !struct_afm_check(case)? {
            wienx_core::files::copy(format!("{case}.struct_afm_check"), format!("{case}.struct"))?;
            println!("{case}.struct: positions adapted to the symmetry between the spins");
        }
    }
    let mut observe = |event: &Event| {
        report(event);
        match event {
            Event::Cycle { number, left } => println!("\ncycle {number} ({left} to go)"),
            Event::Iteration(i) => println!(
                "cycle {}: energy {} Ry, charge distance {}; energy test {}, charge test {}",
                i.number,
                i.energy.as_deref().unwrap_or("-"),
                i.distance.as_deref().unwrap_or("-"),
                i.energy_test.words(),
                i.charge_test.words()
            ),
            Event::Started(..) | Event::Finished(..) => {}
        }
        match event {
            Event::Iteration(i) if !i.forces.is_empty() => {
                if let Some(test) = &i.force_test {
                    println!("         force test before this cycle: {}", test.words());
                }
                let kind = if i.forces.iter().all(|f| f.total) {
                    "total"
                } else {
                    "partial"
                };
                let largest = i.forces.iter().map(|f| f.local[0]).fold(0.0f64, f64::max);
                println!("         {kind} forces, the largest {largest:.3} mRy/bohr");
            }
            _ => {}
        }
    };
    let summary = cycle::run(case, &settings, &mut Cycle { orbital }, &mut observe)?;
    let count = summary.iterations.len();
    match summary.end {
        End::Converged => println!("\nconverged after {count} iterations"),
        End::Stopped => println!("\nstopped by the file .stop after {count} iterations"),
        End::EnergyNotConverged => println!("\nenergy in SCF NOT CONVERGED after {count} iterations"),
        End::ChargeNotConverged => println!("\ncharge in SCF NOT CONVERGED after {count} iterations"),
        End::ForceNotConverged => println!("\nforces in SCF NOT CONVERGED after {count} iterations"),
    }
    Ok(summary)
}

pub fn testconv(case: &str, options: &[&str]) -> Result<bool> {
    use wienx_scf::convergence;
    let mut flags = Flags(options.to_vec());
    let label: String = flags.value("-p")?.unwrap_or_else(|| ":ENE".into());
    let limit: String = flags.value("-c")?.unwrap_or_else(|| "0.0001".into());
    flags.finish()?;
    let scf = String::from_utf8_lossy(&wienx_core::files::read(format!("{case}.scf"))?).into_owned();
    let test = match label.as_str() {
        ":ENE" => convergence::energy(&scf, &limit)?,
        ":DIS" => convergence::charge(&scf, &limit)?,
        other => {
            return Err(Error::Invalid(format!(
                "testconv -p {other} is not available, only :ENE and :DIS"
            )))
        }
    };
    // Without any value in the record the original prints the limit in the place of the last value.
    println!("{} {}", test.words(), test.last.as_deref().unwrap_or(&limit));
    Ok(true)
}
