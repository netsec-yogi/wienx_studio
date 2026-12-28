//! The densities of states of a converged calculation in one step: the partial charges of every state
//! (`lapw2 -qtl`) and `tetra` for every spin, with a `case.int` that asks for the total and for the s, p and d
//! parts of every atom. With `-numk` on a k-mesh of its own, denser than the one of the cycle, whose files are
//! left as they are. On that mesh `lapw1` is asked for more eigenvalues if the curves would otherwise end
//! below the energy asked for: `tetra` ends them where the highest band that every k-point has begins.

use crate::programs::{self, read, write, Flags};
use serde_json::{json, Value};
use std::path::Path;
use wienx_core::{Error, Result};
use wienx_electronic_structure::valence::output::columns;

/// Rydberg in eV as `tetra` has it.
const RYDBERG_EV: f64 = 13.605698;
/// What `lapw1` and `lapw2 -qtl` write for a k-mesh, for every spin.
const MESH_FILES: [&str; 6] = ["energy", "vector", "output1", "scf1", "nsh", "qtl"];
/// Most densities of one run of `tetra`.
const MOST: usize = 51;
/// By how much the upper limit of the eigenvalues is raised when the curves would end too early, in Ry, and
/// how many times at most.
const RAISE: (f64, usize) = (1.5, 3);
/// How far above the upper end of the curves the highest common band must begin, in Ry: the Fermi energy of
/// the new mesh is not known before `lapw2` has run on it.
const MARGIN: f64 = 0.02;

fn filled(case: &str, extension: &str) -> bool {
    std::fs::metadata(format!("{case}.{extension}")).is_ok_and(|m| m.len() > 0)
}

/// The options of `dos`.
struct Asked {
    /// Lower and upper end in eV relative to the Fermi energy.
    window: (f64, f64),
    /// Step and width of the smoothing in eV.
    step: f64,
    smoothing: f64,
    keep_int: bool,
    /// k-points in the whole zone of a mesh for the densities of states alone, and whether it is shifted.
    dense: Option<u64>,
    shift: bool,
    /// The upper limit of the eigenvalues of `lapw1` on that mesh in Ry above the Fermi energy; without it
    /// the one of `case.in1`, raised as far as the curves need it.
    above: Option<f64>,
    /// With the orbital potential of a calculation with Hubbard U (it matters on a mesh of its own).
    orbital: bool,
}

fn asked(options: &[&str]) -> Result<Asked> {
    let mut flags = Flags(options.to_vec());
    let low: f64 = flags.value("-emin")?.unwrap_or(-14.0);
    let high: f64 = flags.value("-emax")?.unwrap_or(8.0);
    let step: f64 = flags.value("-step")?.unwrap_or(0.027);
    let smoothing: f64 = flags.value("-smooth")?.unwrap_or(0.04);
    let keep_int = flags.switch("-int");
    let dense: Option<u64> = flags.value("-numk")?;
    let shift = flags.switch("-shift");
    let above: Option<f64> = flags.value("-de")?;
    let orbital = flags.switch("-orb");
    flags.finish()?;
    if above.is_some() && dense.is_none() {
        return Err(Error::Invalid(
            "-de belongs to -numk: only on a mesh of its own does dos run lapw1".into(),
        ));
    }
    if above.is_some_and(|de| de.is_nan() || de <= 0.0 || de > 100.0) {
        return Err(Error::Invalid(
            "-de: the upper limit of the eigenvalues in Ry above the Fermi energy, such as 3.0".into(),
        ));
    }
    if dense.is_some_and(|n| !(1..=10_000_000).contains(&n)) {
        return Err(Error::Invalid(
            "-numk: between 1 and 10000000 k-points in the whole zone".into(),
        ));
    }
    if shift && dense.is_none() {
        return Err(Error::Invalid(
            "-shift belongs to -numk, the mesh for the densities of states".into(),
        ));
    }
    if low.is_nan() || high.is_nan() || low >= high {
        return Err(Error::Invalid(
            "-emin must be below -emax (eV relative to the Fermi energy)".into(),
        ));
    }
    if step.is_nan() || step < 0.001 || (high - low) / step > 20000.0 {
        return Err(Error::Invalid(
            "-step: at least 0.001 eV and at most 20000 steps between -emin and -emax".into(),
        ));
    }
    if smoothing.is_nan() || !(0.0..=5.0).contains(&smoothing) {
        return Err(Error::Invalid("-smooth: a width between 0 and 5 eV".into()));
    }
    Ok(Asked {
        window: (low, high),
        step,
        smoothing,
        keep_int,
        dense,
        shift,
        above,
        orbital,
    })
}

/// The upper limit of the eigenvalues above the Fermi energy in the last line of `case.in1`.
fn limit_of(in1: &str) -> Option<f64> {
    let line = in1.lines().find(|l| l.starts_with("K-VECTORS FROM UNIT"))?;
    line.get(20..)?.split_whitespace().nth(2)?.parse().ok()
}

/// Where `tetra` will end the curves of this spin: the lowest energy of the highest band that every k-point
/// has, in Ry.
fn end_of_curves(case: &str, spin: &str, atoms: usize) -> Result<f64> {
    let bands = wienx_electronic_structure::valence::bands::read(&read(case, &format!("energy{spin}"))?, atoms)?;
    let common = bands.counts.iter().copied().min().unwrap_or(0);
    Ok(if common == 0 {
        f64::NEG_INFINITY
    } else {
        bands.lowest[common - 1]
    })
}

/// Whether `dos` understands these options; nothing is written.
pub(crate) fn check(options: &[&str]) -> Result<()> {
    asked(options).map(|_| ())
}

/// One density asked for: the atom (0: all states), its name and the part of its charge.
struct Column {
    atom: usize,
    /// Equivalent atoms that the total of an atom counts (its parts are those of one atom).
    multiplicity: usize,
    name: String,
    part: &'static str,
    column: usize,
}

/// The total and, for every atom, its total and its s, p and d parts; for more atoms than `tetra` takes
/// columns for only the totals of the atoms, of as many as fit.
fn wanted(structure: &wienx_crystal::Structure) -> Result<Vec<Column>> {
    let mut all = vec![Column {
        atom: 0,
        multiplicity: 1,
        name: String::new(),
        part: "total",
        column: 1,
    }];
    let atoms = structure.sites.len();
    let parts: &[(&str, &str)] = if 4 * atoms < MOST {
        &[("total", "tot"), ("s", "0"), ("p", "1"), ("d", "2")]
    } else {
        &[("total", "tot")]
    };
    for (i, site) in structure.sites.iter().enumerate().take(MOST - 1) {
        let (_, headings) = columns(site.isplit).ok_or_else(|| {
            Error::Invalid(format!(
                "atom {}: the partial charges of ISPLIT = {} are not available",
                i + 1,
                site.isplit
            ))
        })?;
        for (part, heading) in parts {
            if let Some(place) = headings.split(',').position(|h| h == *heading) {
                all.push(Column {
                    atom: i + 1,
                    multiplicity: if *part == "total" { site.positions.len() } else { 1 },
                    name: site.name.trim().to_string(),
                    part,
                    column: place + 1,
                });
            }
        }
    }
    Ok(all)
}

/// `case.int` for these densities on a mesh in Ry.
fn int(title: &str, mesh: (f64, f64, f64), smoothing: f64, wanted: &[Column]) -> String {
    let mut text = format!(
        "{title}\n{:9.5} {:8.5} {:9.5} {smoothing:8.5}   # EMIN, DE, EMAX, Gauss-broadening(>de)\n\
         {:3}    N   0.000           # NUMBER OF DOS-CASES below, G/L/B broadening (Ry)\n",
        mesh.0,
        mesh.1,
        mesh.2,
        wanted.len()
    );
    for c in wanted {
        let label = if c.atom == 0 {
            "total".to_string()
        } else {
            format!("{} {}", c.name, c.part)
        };
        text.push_str(&format!("{:5}{:5}   {label}\n", c.atom, c.column));
    }
    text.push_str("SUM: 0 2                     # NUMBER OF SUMMATIONS, max-nr-of summands\n");
    text
}

/// `dos`: the densities of states of a converged calculation.
pub fn dos(case: &str, options: &[&str]) -> Result<bool> {
    let Asked {
        window: (low, high),
        step,
        smoothing,
        keep_int,
        dense,
        shift,
        above,
        orbital,
    } = asked(options)?;
    crate::bands::bring_back(case)?;
    let spin_polarized = filled(case, "vspup") && filled(case, "vspdn");
    if orbital && !(spin_polarized && filled(case, "vorbup") && filled(case, "vorbdn")) {
        return Err(Error::Invalid(format!(
            "-orb: {case}.vorbup and {case}.vorbdn are not there: the orbital potential of a calculation with \
             Hubbard U (scf -orb) is needed"
        )));
    }
    let spins: &[&str] = if spin_polarized { &["up", "dn"] } else { &[""] };
    for spin in spins {
        // on a mesh of its own the eigenvectors are computed here
        let needed: &[&str] = if dense.is_some() {
            &["vsp"]
        } else {
            &["vsp", "vector", "energy"]
        };
        for extension in needed {
            if !filled(case, &format!("{extension}{spin}")) {
                return Err(Error::Invalid(format!(
                    "{case}.{extension}{spin} is not there: the densities of states need the potential and the \
                     eigenvectors of a converged calculation"
                )));
            }
        }
    }
    let structure = crate::load(&format!("{case}.struct"))?;
    let wanted = wanted(&structure)?;
    let complex = Path::new(&format!("{case}.in1c")).exists();
    let of = |first: Option<&str>, spin: &str| {
        let mut options: Vec<String> = first.into_iter().map(String::from).collect();
        if complex {
            options.push("-c".into());
        }
        if !spin.is_empty() {
            options.push(format!("-{spin}"));
        }
        options
    };
    let run = |program: fn(&str, &[&str]) -> Result<bool>, options: Vec<String>| {
        program(case, &options.iter().map(String::as_str).collect::<Vec<_>>())
    };
    // a mesh of its own: the files of the mesh of the cycle are set aside and brought back at the end, also
    // after an error; what the densities of states are made from gets names that end in _dos
    let mesh = dense.map(|_| "dos");
    let mut limit: Option<f64> = None;
    let aside = match dense {
        None => None,
        Some(points) => {
            let mut names: Vec<String> = ["klist", "kgen", "outputkgen"]
                .iter()
                .map(|e| format!("{case}.{e}"))
                .collect();
            for spin in spins {
                names.extend(MESH_FILES.iter().map(|e| format!("{case}.{e}{spin}")));
            }
            let aside = crate::bands::Aside::files(&names)?;
            let points = points.to_string();
            let mut options = vec!["-n", points.as_str()];
            if shift {
                options.push("-shift");
            }
            programs::kgen(case, &options)?;
            // the Fermi energy of the cycle tells how far up the eigenvalues must reach
            let level = read(case, "scf").ok().and_then(|scf| {
                let line = scf.lines().rev().find(|l| l.starts_with(":FER"))?;
                line.split_whitespace().last()?.parse::<f64>().ok()
            });
            let in1 = read(case, if complex { "in1c" } else { "in1" })?;
            let in_file = limit_of(&in1);
            // without a cycle in this directory: the Fermi energy lapw1 itself counts from
            let level = level.or_else(|| {
                let first = in1.lines().next()?;
                let after = &first[first.find("EF=")? + 3..];
                after.split_whitespace().next()?.parse::<f64>().ok()
            });
            limit = above.or(in_file);
            let mut raised = 0;
            loop {
                for spin in spins {
                    let mut options = of(None, spin);
                    if let Some(de) = limit.filter(|de| Some(*de) != in_file) {
                        options.extend(["-de".to_string(), de.to_string()]);
                    }
                    if orbital {
                        options.push("-orb".into());
                    }
                    run(programs::lapw1, options)?;
                }
                let (Some(level), Some(now), None) = (level, limit, above) else {
                    break;
                };
                let mut end = f64::INFINITY;
                for spin in spins {
                    end = end.min(end_of_curves(case, spin, structure.sites.len())?);
                }
                if end >= level + high / RYDBERG_EV + MARGIN || raised == RAISE.1 {
                    break;
                }
                raised += 1;
                limit = Some(now + RAISE.0);
                println!(
                    "dos: with eigenvalues up to {now} Ry above the Fermi energy the curves would end at {:.2} eV \
                     (there the highest band that every k-point has begins): lapw1 once more, up to {} Ry",
                    (end - level) * RYDBERG_EV,
                    now + RAISE.0
                );
            }
            Some(aside)
        }
    };
    for spin in spins {
        run(programs::lapw2, of(Some("-qtl"), spin))?;
        if dense.is_some() {
            std::fs::rename(format!("{case}.qtl{spin}"), format!("{case}.qtl{spin}_dos"))?;
        }
    }
    let k_points = read(case, "klist")?
        .lines()
        .take_while(|l| !l.starts_with("END"))
        .count();
    if dense.is_some() {
        for extension in ["klist", "kgen"] {
            std::fs::rename(format!("{case}.{extension}"), format!("{case}.{extension}_dos"))?;
        }
        let _ = std::fs::remove_file(format!("{case}.outputkgen"));
        for spin in spins {
            for extension in MESH_FILES.iter().filter(|e| **e != "qtl") {
                let _ = std::fs::remove_file(format!("{case}.{extension}{spin}"));
            }
        }
    }
    drop(aside);
    let of_mesh = mesh.map(|name| format!("_{name}")).unwrap_or_default();
    // the Fermi energy as tetra will read it from the file of the partial charges
    let level = read(case, &format!("qtl{}{of_mesh}", spins[0]))?
        .lines()
        .nth(2)
        .and_then(|l| l.get(56..66))
        .and_then(|t| t.trim().parse::<f64>().ok())
        .ok_or_else(|| Error::Invalid(format!("{case}.qtl{}{of_mesh} holds no Fermi energy", spins[0])))?;
    if keep_int {
        if !filled(case, "int") {
            return Err(Error::Invalid(format!("-int: {case}.int is not there")));
        }
    } else {
        let mesh = (level + low / RYDBERG_EV, step / RYDBERG_EV, level + high / RYDBERG_EV);
        write(
            case,
            "int",
            &int(structure.title.trim(), mesh, smoothing / RYDBERG_EV, &wanted),
        )?;
    }
    let mut drawn: Vec<Value> = Vec::new();
    for spin in spins {
        let found = programs::tetra_of(case, spin, mesh)?;
        let fermi = f64::from(found.fermi);
        let round = |x: f64| (x * 1.0e5).round() / 1.0e5;
        let columns: Vec<Value> = found
            .columns
            .iter()
            .enumerate()
            .map(|(n, values)| {
                // with a case.int of the user the columns are known by their headings only
                let known = (!keep_int).then(|| &wanted[n]);
                json!({
                    "heading": found.headings[n].trim(),
                    "atom": known.map(|c| c.atom),
                    "name": known.filter(|c| c.atom > 0).map(|c| c.name.clone()),
                    "part": known.map(|c| c.part),
                    "atoms_counted": known.map(|c| c.multiplicity),
                    "density": values.iter().map(|v| round(v / RYDBERG_EV)).collect::<Vec<_>>(),
                })
            })
            .collect();
        drawn.push(json!({
            "spin": if spin.is_empty() { Value::Null } else { json!(spin) },
            "energies": found.energies.iter().map(|e| round((f64::from(*e) - fermi) * RYDBERG_EV)).collect::<Vec<_>>(),
            "columns": columns,
        }));
    }
    let all = json!({
        "unit": "eV",
        "density_unit": if spin_polarized { "states/eV per spin" } else { "states/eV" },
        "fermi_energy_ry": level,
        "k_points": k_points,
        "own_mesh": dense.is_some(),
        "window": [low, high],
        "eigenvalues_above_fermi_ry": limit,
        "spins": drawn,
    });
    write(case, "dos.json", &format!("{all}\n"))?;
    println!("dos: {case}.dos.json holds the densities of states for a plot (eV relative to the Fermi energy)");
    Ok(true)
}

#[cfg(test)]
mod tests {
    #[test]
    fn the_limit_of_the_eigenvalues_is_read_from_the_last_line_of_case_in1() {
        let in1 =
            "WFFIL  EF=0.5   (WFFIL, WFPRI, ENFIL, SUPWF)\n  7.00       10    4 (R-MT*K-MAX; MAX L IN WF, V-NMT\n\
                   K-VECTORS FROM UNIT:4   -9.0       1.5    10   emin / de (emax=Ef+de) / nband\n";
        assert_eq!(super::limit_of(in1), Some(1.5));
        assert_eq!(super::limit_of("WFFIL\n"), None);
    }
}
