//! The densities of states of a converged calculation in one step: the partial charges of every state
//! (`lapw2 -qtl`) and `tetra` for every spin, with a `case.int` that asks for the total and for the s, p and d
//! parts of every atom.

use crate::programs::{self, read, write, Flags};
use serde_json::{json, Value};
use std::path::Path;
use wienx_core::{Error, Result};
use wienx_electronic_structure::valence::output::columns;

/// Rydberg in eV as `tetra` has it.
const RYDBERG_EV: f64 = 13.605698;
/// Most densities of one run of `tetra`.
const MOST: usize = 51;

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
}

fn asked(options: &[&str]) -> Result<Asked> {
    let mut flags = Flags(options.to_vec());
    let low: f64 = flags.value("-emin")?.unwrap_or(-14.0);
    let high: f64 = flags.value("-emax")?.unwrap_or(8.0);
    let step: f64 = flags.value("-step")?.unwrap_or(0.027);
    let smoothing: f64 = flags.value("-smooth")?.unwrap_or(0.04);
    let keep_int = flags.switch("-int");
    flags.finish()?;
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
    } = asked(options)?;
    let spin_polarized = filled(case, "vspup") && filled(case, "vspdn");
    let spins: &[&str] = if spin_polarized { &["up", "dn"] } else { &[""] };
    for spin in spins {
        for extension in ["vsp", "vector", "energy"] {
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
    let mut drawn: Vec<Value> = Vec::new();
    let mut level = 0.0;
    for (i, spin) in spins.iter().enumerate() {
        let mut options = vec!["-qtl"];
        if complex {
            options.push("-c");
        }
        let of_spin = format!("-{spin}");
        if !spin.is_empty() {
            options.push(&of_spin);
        }
        programs::lapw2(case, &options)?;
        if i == 0 {
            // the Fermi energy as tetra will read it from the file of the partial charges
            let qtl = read(case, &format!("qtl{spin}"))?;
            level = qtl
                .lines()
                .nth(2)
                .and_then(|l| l.get(56..66))
                .and_then(|t| t.trim().parse::<f64>().ok())
                .ok_or_else(|| Error::Invalid(format!("{case}.qtl{spin} holds no Fermi energy")))?;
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
        }
        let found = programs::tetra_of(case, spin)?;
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
        "spins": drawn,
    });
    write(case, "dos.json", &format!("{all}\n"))?;
    println!("dos: {case}.dos.json holds the densities of states for a plot (eV relative to the Fermi energy)");
    Ok(true)
}
