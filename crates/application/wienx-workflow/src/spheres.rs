//! Sphere radii given by hand, and the check of the spheres by the nearest neighbours.
//!
//! Two things that belong together but are not one: `x nn` of WIEN2k lists the neighbours of every atom up to
//! a factor times the nearest distance and says where spheres overlap, and it sets no radius; the radii are
//! in the struct file, put there by hand or by `setrmt`. Here the radii of single inequivalent atoms can be
//! given (`-rmt 1:Si:2.10,2:O:1.60`: the number of the atom in the struct file, its element as a check of that
//! number, the radius in bohr), and the spheres are checked with the neighbours as nn finds them.

use crate::programs::{self, Flags};
use serde_json::{json, Value};
use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_geometry::neighbours::{self, Analysis};
use wienx_init::radii;

/// The smallest and the largest radius that is taken, bohr.
pub(crate) const RANGE: (f64, f64) = (0.3, 5.0);
/// The factor of nn if none is given: neighbours up to twice the nearest distance, as `x nn` is run by
/// `init_lapw`.
pub(crate) const FACTOR: f64 = 2.0;
/// The factors that are taken.
pub(crate) const FACTORS: (f64, f64) = (1.0, 10.0);
/// A sphere this much smaller than the one `setrmt` would choose is pointed out.
const MUCH_SMALLER: f64 = 0.8;
/// The largest sphere this many times the smallest is pointed out.
const VERY_DIFFERENT: f64 = 2.0;
/// The largest sphere that the precisions 2 and 3 of the initialisation take.
pub(crate) const LARGEST_AT_HIGH_PRECISION: f64 = 2.35;

/// The radius of one inequivalent atom, given by hand.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Given {
    /// The number of the atom in the struct file, from 1.
    pub atom: usize,
    /// Its element, as a check that the number means the atom that was meant.
    pub element: String,
    /// The radius in bohr.
    pub radius: f64,
}

/// The symbol of the element with this nuclear charge.
fn symbol(z: f64) -> &'static str {
    let number = z.round() as usize;
    wienx_structure::elements::ELEMENTS
        .get(number.wrapping_sub(1))
        .map_or("?", |e| e.symbol)
}

/// `1:Si:2.10,2:O:1.60` as radii.
///
/// # Errors
/// What is wrong with the list: its form, a number of an atom given twice, a radius out of range.
pub(crate) fn parse(list: &str) -> Result<Vec<Given>> {
    let mut out: Vec<Given> = Vec::new();
    for item in list.split(',').map(str::trim).filter(|i| !i.is_empty()) {
        let parts: Vec<&str> = item.split(':').map(str::trim).collect();
        let [atom, element, radius] = parts[..] else {
            return Err(Error::Invalid(format!(
                "-rmt: '{item}' is not of the form ATOM:ELEMENT:RADIUS, such as 1:Si:2.10"
            )));
        };
        let atom: usize = atom
            .parse()
            .ok()
            .filter(|n| *n >= 1)
            .ok_or_else(|| Error::Invalid(format!("-rmt: '{atom}' is not the number of an atom (from 1)")))?;
        let value: f64 = radius
            .parse()
            .ok()
            .filter(|r: &f64| r.is_finite())
            .ok_or_else(|| Error::Invalid(format!("-rmt: '{radius}' is not a radius")))?;
        if !(RANGE.0..=RANGE.1).contains(&value) {
            return Err(Error::Invalid(format!(
                "-rmt: the radius of atom {atom} must be between {} and {} bohr, got {radius}",
                RANGE.0, RANGE.1
            )));
        }
        if out.iter().any(|g| g.atom == atom) {
            return Err(Error::Invalid(format!("-rmt: atom {atom} is given twice")));
        }
        out.push(Given {
            atom,
            element: element.to_string(),
            radius: value,
        });
    }
    if out.is_empty() {
        return Err(Error::Invalid("-rmt names no atom".into()));
    }
    Ok(out)
}

/// The factor of nn from the text of the option.
///
/// # Errors
/// If it is not a number from 1 to 10.
pub(crate) fn factor_of(text: &str) -> Result<f64> {
    text.parse::<f64>()
        .ok()
        .filter(|f| (FACTORS.0..=FACTORS.1).contains(f))
        .ok_or_else(|| {
            Error::Invalid(format!(
                "-nn needs the factor of the nearest-neighbour distance up to which neighbours are listed, from {} to \
                 {} (x nn of WIEN2k takes 2), got '{text}'",
                FACTORS.0, FACTORS.1
            ))
        })
}

/// Writes the radii given into `CASE.struct`; the other atoms keep theirs.
///
/// # Errors
/// If a number names no atom of the struct file or the atom of that number is of another element: the radii
/// then belong to another struct file than this one, and nothing is written.
pub(crate) fn apply(case: &str, given: &[Given]) -> Result<()> {
    let name = format!("{case}.struct");
    let structure = crate::load(&name)?;
    let text = wienx_core::files::read_to_string(&name)?;
    let mut all: Vec<String> = structure.sites.iter().map(|s| format!("{:.5}", s.rmt)).collect();
    for g in given {
        let Some(site) = structure.sites.get(g.atom - 1) else {
            return Err(Error::Invalid(format!(
                "-rmt names atom {}, the struct file has {} inequivalent atoms: the radii were given for another \
                 structure (the symmetry search may have changed the atoms)",
                g.atom,
                structure.sites.len()
            )));
        };
        if !symbol(site.z).eq_ignore_ascii_case(&g.element) {
            return Err(Error::Invalid(format!(
                "-rmt gives atom {} as {}, in the struct file it is {} ({}): the radii were given for another \
                 structure",
                g.atom,
                g.element,
                symbol(site.z),
                site.name.trim()
            )));
        }
        all[g.atom - 1] = format!("{:.5}", g.radius);
    }
    programs::replace(&name, radii::apply(&text, &all)?.as_bytes())?;
    // read back: what is in the file is what was given
    let written = crate::load(&name)?;
    for g in given {
        if (written.sites[g.atom - 1].rmt - g.radius).abs() > 1e-4 {
            return Err(Error::Invalid(format!(
                "the radius of atom {} could not be written into {name}",
                g.atom
            )));
        }
    }
    Ok(())
}

/// The neighbours of every inequivalent atom up to `factor` times its nearest distance, and its sphere against
/// them.
fn analysed(structure: &Structure, factor: f64) -> Result<Analysis> {
    neighbours::analyse(
        structure,
        &neighbours::Options {
            bond_factor: factor,
            ..Default::default()
        },
    )
}

/// What nn finds about the spheres of `CASE.struct`, as a value for the application: every inequivalent atom
/// with its radius, its nearest neighbours and how far its sphere is from theirs, the pairs that overlap, and
/// what else is worth a look. `estimates` are the radii that `setrmt` would choose, `by_hand` the numbers of
/// the atoms whose radius was given.
pub(crate) fn report(case: &str, factor: f64, estimates: Option<&[f64]>, by_hand: &[usize]) -> Result<Value> {
    let structure = crate::load(&format!("{case}.struct"))?;
    let analysis = analysed(&structure, factor)?;
    let name = |site: usize| structure.sites[site].name.trim().to_string();
    let mut overlaps = Vec::new();
    for (i, j, distance) in analysis.overlaps() {
        // nn finds a pair from both of its atoms
        if i > j && analysis.overlaps().iter().any(|o| (o.0, o.1) == (j, i)) {
            continue;
        }
        let sum = structure.sites[i].rmt + structure.sites[j].rmt;
        overlaps.push(
            json!({ "atoms": [i + 1, j + 1], "names": [name(i), name(j)], "distance": distance,
            "sum_of_radii": sum, "by": sum - distance }),
        );
    }
    let radii: Vec<f64> = structure.sites.iter().map(|s| s.rmt).collect();
    let (smallest, largest) = radii
        .iter()
        .fold((f64::INFINITY, 0.0_f64), |(low, high), r| (low.min(*r), high.max(*r)));
    let mut warnings: Vec<String> = wienx_geometry::nn_report::input_warnings(&structure);
    if largest > VERY_DIFFERENT * smallest {
        warnings.push(format!(
            "the largest sphere ({largest:.2} bohr) is more than {VERY_DIFFERENT} times the smallest ({smallest:.2}): \
             the smallest sphere decides how many plane waves RKmax stands for, and very different radii make the \
             basis uneven"
        ));
    }
    let mut atoms = Vec::new();
    for (i, site) in structure.sites.iter().enumerate() {
        let environment = analysis
            .atoms
            .iter()
            .find(|a| a.site == i && a.member == 0)
            .ok_or_else(|| Error::Invalid(format!("nn has no neighbours for atom {}", i + 1)))?;
        let nearest = environment.neighbours.first();
        let limit = nearest.map_or(0.0, |n| n.distance * factor);
        // the neighbours as nn lists them: by distance, those nearer than the factor times the nearest one
        // (a neighbour at exactly that distance is not listed, as in nn.f), those at one distance together
        let mut listed: Vec<(usize, f64, usize)> = Vec::new();
        for n in environment.neighbours.iter().take_while(|n| n.distance < limit) {
            match listed.last_mut() {
                Some(last) if last.0 == n.site && (last.1 - n.distance).abs() < 1e-4 => last.2 += 1,
                _ => listed.push((n.site, n.distance, 1)),
            }
        }
        // the coordination number: the neighbours of the first shell, all that are no farther than the nearest
        // by more than a twentieth
        let coordination = nearest.map_or(0, |first| {
            environment
                .neighbours
                .iter()
                .filter(|n| n.distance <= 1.05 * first.distance)
                .count()
        });
        let overlapping: Vec<&Value> = overlaps
            .iter()
            .filter(|o| o["atoms"][0] == i + 1 || o["atoms"][1] == i + 1)
            .collect();
        let mut messages: Vec<String> = Vec::new();
        for o in &overlapping {
            let other = if o["atoms"][0] == i + 1 {
                &o["atoms"][1]
            } else {
                &o["atoms"][0]
            };
            messages.push(format!(
                "overlaps the sphere of atom {other} by {:.4} bohr (distance {:.4}, radii together {:.4})",
                o["by"].as_f64().unwrap_or(0.0),
                o["distance"].as_f64().unwrap_or(0.0),
                o["sum_of_radii"].as_f64().unwrap_or(0.0)
            ));
        }
        let estimate = estimates.and_then(|e| e.get(i)).copied();
        let mut noted = false;
        if let Some(estimate) = estimate {
            if overlapping.is_empty() && site.rmt < MUCH_SMALLER * estimate {
                noted = true;
                messages.push(format!(
                    "much smaller than the {estimate:.2} bohr that setrmt would choose: more plane waves are needed \
                     for the same accuracy"
                ));
            }
        }
        let status = if !overlapping.is_empty() {
            "invalid"
        } else if noted {
            "warning"
        } else {
            "valid"
        };
        atoms.push(json!({
            "atom": i + 1, "name": site.name.trim(), "element": symbol(site.z), "atomic_number": site.z.round() as u32,
            "multiplicity": site.positions.len(), "rmt": site.rmt, "estimate": estimate,
            "by_hand": by_hand.contains(&(i + 1)),
            "nearest": nearest.map(|n| json!({ "atom": n.site + 1, "name": name(n.site), "distance": n.distance,
                "sum_of_radii": site.rmt + structure.sites[n.site].rmt,
                "gap": n.distance - site.rmt - structure.sites[n.site].rmt })),
            "coordination": coordination,
            "neighbours": listed.iter().map(|(site, distance, count)| json!({ "atom": site + 1, "name": name(*site),
                "distance": distance, "count": count })).collect::<Vec<_>>(),
            "status": status, "messages": messages,
        }));
    }
    Ok(json!({
        "factor": factor, "atoms": atoms, "overlaps": overlaps, "warnings": warnings,
        "valid": overlaps.is_empty(),
        "lattice": structure.lattice.trim(), "units": "bohr",
    }))
}

/// Refuses spheres that overlap, with every pair named.
///
/// # Errors
/// `Invalid` with the pairs, their distances and the sums of their radii.
pub(crate) fn checked(case: &str, factor: f64, by_hand: &[usize]) -> Result<Value> {
    let found = report(case, factor, None, by_hand)?;
    let overlaps = found["overlaps"].as_array().cloned().unwrap_or_default();
    if overlaps.is_empty() {
        return Ok(found);
    }
    let pairs: Vec<String> = overlaps
        .iter()
        .map(|o| {
            format!(
                "atoms {} ({}) and {} ({}): distance {:.4} bohr, radii together {:.4}",
                o["atoms"][0],
                o["names"][0].as_str().unwrap_or(""),
                o["atoms"][1],
                o["names"][1].as_str().unwrap_or(""),
                o["distance"].as_f64().unwrap_or(0.0),
                o["sum_of_radii"].as_f64().unwrap_or(0.0)
            )
        })
        .collect();
    Err(Error::Invalid(format!(
        "spheres overlap ({}); the radii are not changed for you: give smaller ones",
        pairs.join("; ")
    )))
}

/// The event of a calculation whose initialisation was given radii by hand or a factor for nn: the spheres as
/// the initialisation left them, with their neighbours. `None` if neither was asked for.
pub(crate) fn asked(case: &str, for_init: &[&str]) -> Result<Option<Value>> {
    let after = |option: &str| {
        for_init
            .iter()
            .position(|w| *w == option)
            .and_then(|i| for_init.get(i + 1))
            .copied()
    };
    let (given, factor) = (after("-rmt"), after("-nn"));
    if given.is_none() && factor.is_none() {
        return Ok(None);
    }
    let by_hand: Vec<usize> = match given {
        Some(list) => parse(list)?.iter().map(|g| g.atom).collect(),
        None => Vec::new(),
    };
    let factor = factor.map(factor_of).transpose()?.unwrap_or(FACTOR);
    let mut found = report(case, factor, None, &by_hand)?;
    found["event"] = json!("spheres");
    Ok(Some(found))
}

/// `wienx spheres CASE [-sgroup | -exact T] [-setrmt] [-rmt LIST] [-nn F]`: the inequivalent atoms of the struct
/// file as a calculation with these options would see them before its initialisation, each with its radius,
/// the radius `setrmt` would choose, its neighbours and whether its sphere overlaps another; and the output
/// of nn. One line of JSON at the end of the standard output. Works on the files of this directory: meant
/// for a copy of the struct file.
///
/// # Errors
/// What the symmetry search, a bad option or radii for another structure give. Overlapping spheres are no
/// error here: they are what is reported.
pub fn spheres(case: &str, options: &[&str]) -> Result<bool> {
    let mut flags = Flags(options.to_vec());
    let exact: Option<String> = flags.value("-exact")?;
    let find_symmetry = flags.switch("-sgroup") || exact.is_some();
    let set = flags.switch("-setrmt");
    let given = flags.value::<String>("-rmt")?.map(|list| parse(&list)).transpose()?;
    let factor = flags.value::<String>("-nn")?.map(|f| factor_of(&f)).transpose()?;
    flags.finish()?;
    if find_symmetry {
        crate::calculate::symmetrise(case, exact.as_deref())?;
    }
    let factor = factor.unwrap_or(FACTOR);
    // nn first, as the initialisation runs it: where it groups the atoms anew, the numbers of the atoms are
    // those after that
    let before = crate::load(&format!("{case}.struct"))?.sites.len();
    crate::init::regroup(case, factor, false)?;
    let name = format!("{case}.struct");
    let regrouped = crate::load(&name)?.sites.len() != before;
    let in_file: Vec<f64> = crate::load(&name)?.sites.iter().map(|s| s.rmt).collect();
    // what setrmt would choose, for every atom: the estimate shown beside a radius given by hand
    programs::setrmt(case, &[])?;
    let estimates: Vec<f64> = crate::load(&format!("{case}.struct_setrmt"))?
        .sites
        .iter()
        .map(|s| s.rmt)
        .collect();
    if set {
        wienx_core::files::copy(format!("{case}.struct_setrmt"), &name)?;
    }
    let by_hand: Vec<usize> = given.iter().flatten().map(|g| g.atom).collect();
    if let Some(given) = &given {
        apply(case, given)?;
    }
    let factor_text = factor.to_string();
    // nn itself, for its output as WIEN2k prints it
    programs::nn(case, &["-factor", &factor_text])?;
    let output = wienx_core::files::read_to_string(format!("{case}.outputnn"))?;
    let mut found = report(case, factor, Some(&estimates), &by_hand)?;
    found["radii_of_the_file"] = json!(in_file);
    found["radii_from"] = json!(if set { "setrmt" } else { "file" });
    found["regrouped"] = json!(regrouped);
    found["symmetry_searched"] = json!(find_symmetry);
    found["command"] = json!(format!("x nn (factor {factor_text})"));
    found["output"] = json!(output);
    println!("{found}");
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn radii_by_hand_are_read_with_the_atom_and_its_element() {
        let given = parse("1:Si:2.10, 2:O:1.6").unwrap();
        assert_eq!(
            given,
            [
                Given {
                    atom: 1,
                    element: "Si".into(),
                    radius: 2.10
                },
                Given {
                    atom: 2,
                    element: "O".into(),
                    radius: 1.6
                }
            ]
        );
        let message = |list: &str| parse(list).unwrap_err().to_string();
        assert!(message("Si:2.1").contains("ATOM:ELEMENT:RADIUS"));
        assert!(message("0:Si:2.1").contains("not the number of an atom"));
        assert!(message("1:Si:abc").contains("not a radius"));
        assert!(message("1:Si:nan").contains("not a radius"));
        assert!(message("1:Si:0.1").contains("between 0.3 and 5 bohr"));
        assert!(message("1:Si:2.1,1:Si:2.2").contains("given twice"));
        assert!(message(" , ").contains("names no atom"));
        assert_eq!(factor_of("2.5").unwrap(), 2.5);
        assert!(factor_of("0.5").unwrap_err().to_string().contains("from 1 to 10"));
        assert_eq!((symbol(14.0), symbol(8.0), symbol(300.0)), ("Si", "O", "?"));
    }
}
