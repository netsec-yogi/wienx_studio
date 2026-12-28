//! The band structure of a converged calculation in one step: the path of k-points, `lapw1 -band` for every
//! spin and `spaghetti`, without losing the eigenvalues of the k-mesh that the cycle needs to continue. With
//! atoms given also `lapw2 -band` for the partial charges that weight the bands.

use crate::programs::{self, read, write, Flags};
use serde_json::{json, Value};
use std::path::Path;
use wienx_core::{Error, Result};
use wienx_electronic_structure::bands;

/// Files of `lapw1` that a run over the path replaces; they are set aside and brought back.
const OF_THE_MESH: [&str; 5] = ["energy", "vector", "output1", "scf1", "nsh"];
/// The partial charges of the k-mesh (of `wienx dos`), which `lapw2 -band` replaces.
const CHARGES: &str = "qtl";

fn filled(case: &str, extension: &str) -> bool {
    std::fs::metadata(format!("{case}.{extension}")).is_ok_and(|m| m.len() > 0)
}

/// The text of `case.klist_band` for the corners given, or for the usual path: that of the lattice, with the
/// lines that a crystal of lower symmetry than its lattice needs besides unless `lattice_only` is set. Also
/// the names of the lines that were added.
fn path_of(structure: &str, given: Option<&str>, points: usize, lattice_only: bool) -> Result<(String, Vec<String>)> {
    let mut added = Vec::new();
    let pieces = match given {
        Some(text) => bands::corners(text)?,
        None => {
            let of_lattice = bands::standard(structure)?;
            let path = if lattice_only {
                of_lattice.clone()
            } else {
                bands::usual(structure)?
            };
            if let (Some(all), Some(lattice)) = (&path, &of_lattice) {
                added = all[lattice.len().min(all.len())..]
                    .iter()
                    .map(|piece| piece.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join(" - "))
                    .collect();
            }
            path
        }
        .ok_or_else(|| {
            Error::Invalid(
                "there is no usual path for this lattice (WienX knows those of the lattices P, F, B, CXY, CXZ, \
                 CYZ, H and R of WIEN2k): give the corners, such as 'GAMMA 0 0 0, X 1/2 0 0 | Z 0 0 1/2, GAMMA 0 0 0'"
                    .into(),
            )
        })?,
    };
    if !(2..=5000).contains(&points) {
        return Err(Error::Invalid(
            "-points: between 2 and 5000 k-points on the path".into(),
        ));
    }
    Ok((bands::klist(structure, &pieces, points)?, added))
}

fn write_path(case: &str, given: Option<&str>, points: usize, lattice_only: bool) -> Result<usize> {
    let (text, added) = path_of(&read(case, "struct")?, given, points, lattice_only)?;
    write(case, "klist_band", &text)?;
    if !added.is_empty() {
        println!(
            "the crystal has less symmetry than its lattice: after the usual path of the lattice come {}, which \
             the lattice does not tell from lines of that path but which {} for this crystal (' marks a corner \
             that is such an image; -lattice leaves them out)",
            added.join(", "),
            if added.len() == 1 {
                "is another line"
            } else {
                "are other lines"
            }
        );
    }
    Ok(text.lines().count() - 1)
}

/// `kpath`: writes `CASE.klist_band`.
pub fn kpath(case: &str, options: &[&str]) -> Result<bool> {
    let mut flags = Flags(options.to_vec());
    let points: usize = flags.value("-points")?.unwrap_or(100);
    let given: Option<String> = flags.value("-corners")?;
    let lattice_only = flags.switch("-lattice");
    flags.finish()?;
    if lattice_only && given.is_some() {
        return Err(Error::Invalid(
            "-lattice is for the usual path; do not give -corners as well".into(),
        ));
    }
    let n = write_path(case, given.as_deref(), points, lattice_only)?;
    println!("kpath: {n} k-points in {case}.klist_band");
    Ok(true)
}

/// The atoms whose partial charges weight the bands, the part of the charge and the factor for the size of
/// the points in the files of `spaghetti`.
#[derive(Clone, Debug, PartialEq)]
struct Weight {
    atoms: Vec<usize>,
    part: String,
    size: f64,
}

/// The column of `case.qtl` for a part of the charge (`total`, `s`, `p`, `d`, `f`, or a heading of the list
/// of the atom such as `PX`, `DZ2`, `D-eg`), which must be the same for all atoms given.
fn column_of(structure: &wienx_crystal::Structure, weight: &Weight) -> Result<usize> {
    let heading = match weight.part.as_str() {
        "total" => "tot",
        "s" => "0",
        "p" => "1",
        "d" => "2",
        "f" => "3",
        other => other,
    };
    let mut found = None;
    for atom in &weight.atoms {
        let site = structure.sites.get(atom.wrapping_sub(1)).ok_or_else(|| {
            Error::Invalid(format!(
                "-atom {atom}: the struct file has the inequivalent atoms 1 to {}",
                structure.sites.len()
            ))
        })?;
        let (_, headings) = wienx_electronic_structure::valence::output::columns(site.isplit).ok_or_else(|| {
            Error::Invalid(format!(
                "atom {atom}: the partial charges of ISPLIT = {} are not available",
                site.isplit
            ))
        })?;
        let column = headings.split(',').position(|h| h == heading).ok_or_else(|| {
            Error::Invalid(format!(
                "-part {}: atom {atom} has the parts total, s, p, d, f and {}",
                weight.part,
                headings
                    .split(',')
                    .filter(|h| h.len() > 1 && *h != "tot")
                    .collect::<Vec<_>>()
                    .join(", ")
            ))
        })? + 1;
        if found.is_some_and(|c| c != column) {
            return Err(Error::Invalid(format!(
                "-part {}: the atoms given have this part in different columns of case.qtl (their ISPLIT \
                 differs); weight the bands by one of them",
                weight.part
            )));
        }
        found = Some(column);
    }
    found.ok_or_else(|| Error::Invalid("-atom: no atom given".into()))
}

/// `case.insp` as the template of WIEN2k, with the Fermi energy and the energy range, and with the atoms
/// whose charges weight the bands.
fn insp(fermi: &str, low: f64, high: f64, weight: Option<(&Weight, usize)>) -> String {
    let atoms = match weight {
        None => "0      1    0.2                    # jatom, jcol, size  of heavier plotting\n".to_string(),
        Some((weight, column)) => weight
            .atoms
            .iter()
            .map(|atom| {
                format!(
                    "{atom:<6} {column:<4} {:<22} # jatom, jcol, size  of heavier plotting\n",
                    weight.size
                )
            })
            .collect(),
    };
    format!(
        "### Figure configuration\n 5.0   3.0                         # paper offset of plot\n\
         10.0  15.0   3.0                   # xsize,ysize [cm], linebreak-parameter\n \
         1.0   4                           # major ticks, minor ticks\n \
         1.0   1    1                      # character height, font switch, header (0/1)\n \
         1.1   2    4                      # line width, line switch, color switch\n\
         ### Data configuration\n\
         {low:.3} {high:.3} 2                # energy range, energy switch (1:Ry, 2:eV)\n\
         1      {fermi}                     # Fermi switch,  Fermi-level (in Ry units)\n\
         1   999                            # number of bands for heavier plotting   1,1\n\
         {atoms}"
    )
}

/// Sets the files of the k-mesh aside and brings them back when it is dropped, also after an error.
pub(crate) struct Aside {
    pairs: Vec<(String, String)>,
}

/// Ending of the name under which a file of the k-mesh waits while another run uses its name.
const KEPT: &str = ".of_the_mesh";

/// Brings back the files of the k-mesh that a run left set aside because it was ended from outside (it could
/// not bring them back itself); what that run had begun to write under their names is replaced. Returns how
/// many files came back.
pub(crate) fn bring_back(case: &str) -> Result<usize> {
    let path = Path::new(case);
    let directory = match path.parent() {
        Some(d) if !d.as_os_str().is_empty() => d,
        _ => Path::new("."),
    };
    let Some(name) = path.file_name().and_then(|n| n.to_str()) else {
        return Ok(0);
    };
    let Ok(entries) = std::fs::read_dir(directory) else {
        return Ok(0);
    };
    let mut back = 0;
    for entry in entries.flatten() {
        let kept = entry.file_name().to_string_lossy().into_owned();
        let Some(file) = kept.strip_suffix(KEPT) else { continue };
        if file.strip_prefix(name).is_some_and(|rest| rest.starts_with('.')) {
            std::fs::rename(directory.join(&kept), directory.join(file))
                .map_err(|e| Error::Invalid(format!("{kept}: cannot be brought back as {file}: {e}")))?;
            back += 1;
        }
    }
    if back > 0 {
        eprintln!("{back} files of the k-mesh that an ended run had set aside were brought back");
    }
    Ok(back)
}

impl Aside {
    /// Sets these files aside, as far as they exist. Files that an ended run left set aside come back first.
    pub(crate) fn files(names: &[String]) -> Result<Self> {
        let mut pairs = Vec::new();
        for file in names {
            let kept = format!("{file}{KEPT}");
            if Path::new(&kept).exists() {
                std::fs::rename(&kept, file)
                    .map_err(|e| Error::Invalid(format!("{kept}: cannot be brought back as {file}: {e}")))?;
            }
            if Path::new(file).exists() {
                std::fs::rename(file, &kept)
                    .map_err(|e| Error::Invalid(format!("{file}: cannot be set aside: {e}")))?;
                pairs.push((file.clone(), kept));
            }
        }
        Ok(Self { pairs })
    }

    fn new(case: &str, spins: &[&str], charges: bool) -> Result<Self> {
        let names: Vec<String> = spins
            .iter()
            .flat_map(|spin| {
                OF_THE_MESH
                    .into_iter()
                    .chain(charges.then_some(CHARGES))
                    .map(move |extension| format!("{case}.{extension}{spin}"))
            })
            .collect();
        Self::files(&names)
    }
}

impl Drop for Aside {
    fn drop(&mut self) {
        for (file, kept) in &self.pairs {
            if let Err(e) = std::fs::rename(kept, file) {
                eprintln!("{kept}: cannot be brought back as {file}: {e}");
            }
        }
    }
}

/// The options of `bands`.
struct Asked {
    points: usize,
    corners: Option<String>,
    keep_path: bool,
    lattice_only: bool,
    keep_insp: bool,
    /// With the orbital potential of a calculation with Hubbard U.
    orbital: bool,
    window: (f64, f64),
    weight: Option<Weight>,
}

fn asked(options: &[&str]) -> Result<Asked> {
    let mut flags = Flags(options.to_vec());
    let points: usize = flags.value("-points")?.unwrap_or(100);
    let corners: Option<String> = flags.value("-corners")?;
    let keep_path = flags.switch("-klist");
    let lattice_only = flags.switch("-lattice");
    let keep_insp = flags.switch("-insp");
    let orbital = flags.switch("-orb");
    let low: f64 = flags.value("-emin")?.unwrap_or(-14.0);
    let high: f64 = flags.value("-emax")?.unwrap_or(8.0);
    let atoms: Option<String> = flags.value("-atom")?;
    let part: Option<String> = flags.value("-part")?;
    let size: Option<f64> = flags.value("-size")?;
    flags.finish()?;
    let weight = match atoms {
        None if part.is_some() || size.is_some() => {
            return Err(Error::Invalid(
                "-part and -size belong to -atom, the atoms whose charges weight the bands".into(),
            ));
        }
        None => None,
        Some(text) => {
            let atoms = text
                .split(',')
                .map(|a| a.trim().parse::<usize>().ok().filter(|a| *a > 0))
                .collect::<Option<Vec<_>>>()
                .ok_or_else(|| Error::Invalid("-atom: numbers of inequivalent atoms, such as 1 or 1,2".into()))?;
            let size = size.unwrap_or(0.2);
            if size.is_nan() || size <= 0.0 || size > 100.0 {
                return Err(Error::Invalid("-size: a factor above 0, such as 0.2".into()));
            }
            if keep_insp {
                return Err(Error::Invalid(
                    "-insp keeps the file with its atoms; do not give -atom as well".into(),
                ));
            }
            Some(Weight {
                atoms,
                part: part.unwrap_or_else(|| "total".into()),
                size,
            })
        }
    };
    if lattice_only && (keep_path || corners.is_some()) {
        return Err(Error::Invalid(
            "-lattice is for the usual path; do not give -corners or -klist as well".into(),
        ));
    }
    if keep_path && corners.is_some() {
        return Err(Error::Invalid(
            "-klist keeps the path of the file; do not give -corners as well".into(),
        ));
    }
    if low.is_nan() || high.is_nan() || low >= high {
        return Err(Error::Invalid(
            "-emin must be below -emax (eV relative to the Fermi energy)".into(),
        ));
    }
    if !(2..=5000).contains(&points) {
        return Err(Error::Invalid(
            "-points: between 2 and 5000 k-points on the path".into(),
        ));
    }
    Ok(Asked {
        points,
        corners,
        keep_path,
        lattice_only,
        keep_insp,
        orbital,
        window: (low, high),
        weight,
    })
}

/// Whether `bands` with these options can make its path for the struct file of the case; nothing is written.
pub(crate) fn check(case: &str, options: &[&str]) -> Result<()> {
    let asked = asked(options)?;
    if !asked.keep_path {
        path_of(
            &read(case, "struct")?,
            asked.corners.as_deref(),
            asked.points,
            asked.lattice_only,
        )?;
    }
    if let Some(weight) = &asked.weight {
        column_of(&crate::load(&format!("{case}.struct"))?, weight)?;
    }
    Ok(())
}

/// The lines between the bands that are drawn (`count` bands from number `first`): per k-point but the last and
/// per band the band of the next k-point it goes on as, counted from the first band drawn; null for none.
/// `spaghetti` draws no line between two k-points that both have a name; here these are left out only where the
/// path jumps, elsewhere such neighbours are joined in the order of their energy.
fn drawn_links(links: &bands::Links, first: usize, count: usize, jumps: &[usize]) -> Value {
    let from = first.saturating_sub(1);
    let drawn = from..from + count;
    json!(links
        .to
        .iter()
        .enumerate()
        .map(|(k, line)| {
            let plain = !jumps.contains(&k) && line.iter().all(Option::is_none);
            drawn
                .clone()
                .map(|band| {
                    if plain {
                        return Some(band - from);
                    }
                    line.get(band)
                        .copied()
                        .flatten()
                        .filter(|t| drawn.contains(t))
                        .map(|t| t - from)
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>())
}

/// Per k-point its point group and the names of the irreducible representations of the bands that are drawn.
fn drawn_names(names: &[(String, Vec<String>)], first: usize, count: usize) -> Value {
    let from = first.saturating_sub(1);
    json!(names
        .iter()
        .map(|(group, names)| {
            json!({
                "group": group,
                "labels": (from..from + count).map(|band| names.get(band).cloned().unwrap_or_default()).collect::<Vec<_>>(),
            })
        })
        .collect::<Vec<_>>())
}

/// `bands`: the band structure of a converged calculation.
pub fn bands(case: &str, options: &[&str]) -> Result<bool> {
    let Asked {
        points,
        corners: given,
        keep_path,
        lattice_only,
        keep_insp,
        orbital,
        window: (low, high),
        weight,
    } = asked(options)?;
    bring_back(case)?;
    let spin_polarized = filled(case, "vspup") && filled(case, "vspdn");
    if orbital && !(spin_polarized && filled(case, "vorbup") && filled(case, "vorbdn")) {
        return Err(Error::Invalid(format!(
            "-orb: {case}.vorbup and {case}.vorbdn are not there: the orbital potential of a calculation with \
             Hubbard U (scf -orb) is needed"
        )));
    }
    if !spin_polarized && !filled(case, "vsp") {
        return Err(Error::Invalid(format!(
            "{case}.vsp is not there: the band structure needs the potential of a converged calculation"
        )));
    }
    let scf = read(case, "scf")?;
    let fermi = scf
        .lines()
        .rev()
        .find(|l| l.starts_with(":FER"))
        .and_then(|l| l.split_whitespace().last())
        .filter(|w| w.parse::<f64>().is_ok())
        .ok_or_else(|| Error::Invalid(format!("{case}.scf holds no Fermi energy (:FER): run the cycle first")))?;
    if keep_path {
        if !filled(case, "klist_band") {
            return Err(Error::Invalid(format!("-klist: {case}.klist_band is not there")));
        }
    } else {
        let n = write_path(case, given.as_deref(), points, lattice_only)?;
        println!("bands: {n} k-points on the path ({case}.klist_band)");
    }
    if keep_insp {
        if !filled(case, "insp") {
            return Err(Error::Invalid(format!("-insp: {case}.insp is not there")));
        }
    } else {
        let column = match &weight {
            Some(weight) => Some(column_of(&crate::load(&format!("{case}.struct"))?, weight)?),
            None => None,
        };
        write(case, "insp", &insp(fermi, low, high, weight.as_ref().zip(column)))?;
    }
    // with atoms in case.insp, also in a file that was kept, the partial charges on the path are needed
    let weighted = wienx_electronic_structure::bands::settings(&read(case, "insp")?)?
        .atoms
        .first()
        .is_some_and(|a| *a != 0);
    let complex = Path::new(&format!("{case}.in1c")).exists();
    let spins: &[&str] = if spin_polarized { &["up", "dn"] } else { &[""] };
    let mut drawn: Vec<Value> = Vec::new();
    let mut unit = "eV";
    let mut level = 0.0;
    let mut label = String::new();
    {
        let _aside = Aside::new(case, spins, weighted)?;
        let of = |spin: &str| {
            let mut options: Vec<String> = vec!["-band".into()];
            if complex {
                options.push("-c".into());
            }
            if !spin.is_empty() {
                options.push(format!("-{spin}"));
            }
            options
        };
        // the eigenvalues of both spins first: the Fermi energy in the head of case.qtl is found from both
        for spin in spins {
            let mut options = of(spin);
            if orbital {
                options.push("-orb".into());
            }
            programs::lapw1(case, &options.iter().map(String::as_str).collect::<Vec<_>>())?;
        }
        for spin in spins {
            if weighted {
                let options = of(spin);
                programs::lapw2(case, &options.iter().map(String::as_str).collect::<Vec<_>>())?;
            }
            // The irreducible representations of the states, by which the lines of the plot follow the symmetry
            // of the bands. Where irrep gives up there are neither names nor such lines; where only the tables
            // of spaghetti give up (the original stops there) the names stay and the bands are joined in the
            // order of their energy.
            let which = if spin.is_empty() {
                String::new()
            } else {
                format!(" for spin {spin}")
            };
            let irrep = format!("{case}.irrep{spin}");
            let mut named = match programs::irrep_of(case, spin) {
                Ok(_) => true,
                Err(e) => {
                    let _ = std::fs::remove_file(&irrep);
                    eprintln!("bands: no irreducible representations{which}: {e}");
                    false
                }
            };
            let mut followed = named;
            let _ = std::fs::remove_file(format!("{case}.spaghetti{spin}_links"));
            let files = match programs::spaghetti_of(case, spin) {
                Err(e) if named => {
                    eprintln!("bands: the bands{which} are joined in the order of their energy: {e}");
                    followed = false;
                    let aside = format!("{irrep}_aside");
                    std::fs::rename(&irrep, &aside)?;
                    let again = programs::spaghetti_of(case, spin);
                    std::fs::rename(&aside, &irrep)?;
                    again?
                }
                other => other?,
            };
            let output1 = read(case, &format!("output1{spin}"))?;
            let links = if followed {
                Some(bands::links(&output1, Some(&read(case, &format!("irrep{spin}"))?))?)
            } else {
                None
            };
            let names = if named {
                match bands::names(&read(case, &format!("irrep{spin}"))?) {
                    Ok(names) if names.len() >= files.distance.len() => Some(names),
                    _ => {
                        named = false;
                        None
                    }
                }
            } else {
                None
            };
            debug_assert!(named || names.is_none());
            if let Some((band, k)) = files.weights_cut {
                return Err(Error::Invalid(format!(
                    "{case}.qtl{spin} does not hold the charges of all states of the path (band {band}, k-point {k})"
                )));
            }
            // the output of lapw1 on the path stays, under a name of its own, and so do the partial charges;
            // the large file of vectors does not
            std::fs::rename(format!("{case}.output1{spin}"), format!("{case}.output1{spin}_band"))?;
            if weighted {
                std::fs::rename(
                    format!("{case}.{CHARGES}{spin}"),
                    format!("{case}.{CHARGES}{spin}_band"),
                )?;
            }
            if !files.in_ev {
                unit = "Ry";
                level = files.fermi;
            }
            label.clone_from(&files.weight_label);
            drawn.push(json!({
                "spin": if spin.is_empty() { Value::Null } else { json!(spin) },
                "distance": files.distance,
                "ticks": files.ticks.iter().map(|(x, name)| json!({ "distance": x, "label": name })).collect::<Vec<_>>(),
                "jumps": files.jumps,
                "first_band": files.first_band,
                "bands": files.bands,
                "weights": files.weights,
                "links": links.as_ref().map(|l| drawn_links(l, files.first_band, files.bands.len(), &files.jumps)),
                "symmetry": names.as_ref().map(|n| drawn_names(&n[..files.distance.len()], files.first_band, files.bands.len())),
            }));
        }
        for spin in spins {
            for extension in OF_THE_MESH {
                let _ = std::fs::remove_file(format!("{case}.{extension}{spin}"));
            }
        }
    }
    let asked_for = bands::settings(&read(case, "insp")?)?;
    let window = asked_for.window;
    let all = json!({
        "unit": unit,
        "fermi_level": level,
        "fermi_energy_ry": fermi.parse::<f64>().unwrap_or(0.0),
        "window": [window.0, window.1],
        "weight": if weighted { json!({ "atoms": asked_for.atoms, "part": label }) } else { Value::Null },
        "spins": drawn,
    });
    write(case, "bands.json", &format!("{all}\n"))?;
    println!("bands: {case}.bands.json holds the bands for a plot; the files of the k-mesh are as before");
    Ok(true)
}
