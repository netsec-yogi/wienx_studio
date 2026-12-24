//! Checks of a structure, with the reason each finding matters.

use crate::{elements, CellParameters, Structure};
use serde::Serialize;

/// How serious a finding is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Severity {
    /// The structure cannot be used.
    Error,
    /// Usable, but probably not what was intended.
    Warning,
    /// Worth knowing.
    Info,
}

/// One finding.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Issue {
    /// Seriousness.
    pub severity: Severity,
    /// Stable identifier of the kind of finding.
    pub code: &'static str,
    /// What was found.
    pub message: String,
    /// Why it matters.
    pub explanation: &'static str,
    /// Indices of the sites concerned.
    pub sites: Vec<usize>,
}

/// Number of atoms of one element.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Species {
    /// Symbol.
    pub element: String,
    /// Nuclear charge.
    pub atomic_number: u32,
    /// Atoms in the cell.
    pub count: usize,
}

/// Shortest interatomic distance.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct MinDistance {
    /// Distance, Å.
    pub value: f64,
    /// The two sites; equal when an atom is closest to its own periodic image.
    pub sites: [usize; 2],
}

/// Quantities derived from a structure with a valid lattice.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Summary {
    /// Cell contents, for example `Ga4 As4`.
    pub formula: String,
    /// Number of sites.
    pub site_count: usize,
    /// Elements in order of first appearance.
    pub species: Vec<Species>,
    /// Cell parameters.
    pub cell: CellParameters,
    /// Cell volume, Å³.
    pub volume: f64,
    /// Mass density in g/cm³, when all elements are known and the cell is not empty.
    pub density: Option<f64>,
    /// Shortest distance between two atoms, periodic images included.
    pub min_distance: Option<MinDistance>,
}

/// Per-site derived data.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SiteInfo {
    /// Nuclear charge, if the element is known.
    pub atomic_number: Option<u32>,
    /// Cartesian coordinates, Å.
    pub cartesian: [f64; 3],
}

/// Result of [`validate`].
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Report {
    /// False if any issue is an error.
    pub valid: bool,
    /// Findings, errors first.
    pub issues: Vec<Issue>,
    /// Derived quantities; `None` when the lattice is unusable.
    pub summary: Option<Summary>,
    /// Derived data per site, in the order of the structure.
    pub sites: Vec<SiteInfo>,
}

/// Atomic mass unit in grams times 10²⁴ (Å³ → cm³): u / (g · 1e-24), CODATA 2018.
const U_PER_A3_IN_G_PER_CM3: f64 = 1.660_539_066_60;
/// Atoms closer than this are the same position entered twice.
const DUPLICATE: f64 = 0.01;
/// Atoms closer than this fraction of the sum of covalent radii are reported.
const CLOSE_FRACTION: f64 = 0.6;
/// Above this number of sites the pairwise distance checks are skipped.
pub const PAIR_LIMIT: usize = 4000;

fn issue(
    severity: Severity,
    code: &'static str,
    message: String,
    explanation: &'static str,
    sites: Vec<usize>,
) -> Issue {
    Issue {
        severity,
        code,
        message,
        explanation,
        sites,
    }
}

/// Check a structure.
pub fn validate(s: &Structure) -> Report {
    use Severity::{Error, Info, Warning};
    let mut issues = Vec::new();
    let lattice = &s.lattice;
    let lengths = lattice.lengths();
    let volume = lattice.signed_volume();
    let finite = lattice.vectors.iter().flatten().all(|x| x.is_finite());
    let mut lattice_ok = true;
    if !finite {
        lattice_ok = false;
        issues.push(issue(
            Error,
            "lattice_not_finite",
            "A lattice vector has a component that is not a finite number.".into(),
            "Every later step needs numeric lattice vectors.",
            vec![],
        ));
    } else if lengths.contains(&0.0) {
        lattice_ok = false;
        issues.push(issue(
            Error,
            "zero_lattice_vector",
            "A lattice vector has zero length.".into(),
            "Three independent vectors are needed to define a periodic cell.",
            vec![],
        ));
    } else if volume.abs() <= 1e-6 * lengths[0] * lengths[1] * lengths[2] {
        lattice_ok = false;
        issues.push(issue(
            Error,
            "degenerate_cell",
            format!("The lattice vectors are (nearly) coplanar; the cell volume is {volume:.3e} Å³."),
            "A cell without volume has no reciprocal lattice, so no calculation is possible.",
            vec![],
        ));
    }
    if lattice_ok {
        if volume < 0.0 {
            issues.push(issue(Warning, "left_handed_cell", "The lattice vectors form a left-handed set.".into(),
                "Most programs, WIEN2k included, expect a right-handed set; exchanging two vectors or inverting one fixes it.", vec![]));
        }
        for (name, l) in ["a", "b", "c"].iter().zip(lengths) {
            if l < 0.5 {
                issues.push(issue(
                    Warning,
                    "tiny_cell",
                    format!("Lattice vector {name} is only {l:.4} Å long."),
                    "No interatomic distance is this short; the unit may be wrong (bohr, nm or pm instead of Å).",
                    vec![],
                ));
            } else if l > 1000.0 {
                issues.push(issue(
                    Warning,
                    "huge_cell",
                    format!("Lattice vector {name} is {l:.1} Å long."),
                    "This is far beyond usual cells; the unit may be wrong (pm instead of Å).",
                    vec![],
                ));
            }
        }
        let p = CellParameters::of(lattice);
        for (name, angle) in [("alpha", p.alpha), ("beta", p.beta), ("gamma", p.gamma)] {
            if !(20.0..=160.0).contains(&angle) {
                issues.push(issue(Warning, "oblique_cell", format!("Cell angle {name} is {angle:.2} degrees."),
                    "A very oblique cell describes the same lattice as a more compact one and makes distance and symmetry searches less reliable; consider a reduced cell.", vec![]));
            }
        }
    }

    let mut species: Vec<Species> = Vec::new();
    let mut info = Vec::with_capacity(s.sites.len());
    let mut usable = vec![true; s.sites.len()];
    let mut mass = Some(0.0);
    for (i, site) in s.sites.iter().enumerate() {
        let element = elements::by_symbol(site.element.trim());
        if element.is_none() {
            mass = None;
            issues.push(issue(
                Error,
                "unknown_element",
                format!(
                    "Site {} ({}): \"{}\" is not an element symbol.",
                    i + 1,
                    site.label,
                    site.element
                ),
                "The nuclear charge of every atom must be known.",
                vec![i],
            ));
        }
        if site.fractional.iter().any(|x| !x.is_finite()) {
            usable[i] = false;
            issues.push(issue(
                Error,
                "coordinate_not_finite",
                format!(
                    "Site {} ({}) has a coordinate that is not a finite number.",
                    i + 1,
                    site.label
                ),
                "The position of every atom must be known.",
                vec![i],
            ));
        } else if site.fractional.iter().any(|&x| !(0.0..1.0).contains(&x)) {
            issues.push(issue(
                Info,
                "outside_cell",
                format!(
                    "Site {} ({}) has a fractional coordinate outside [0, 1).",
                    i + 1,
                    site.label
                ),
                "By periodicity this is the same atom as its image inside the cell; \"wrap\" moves it there.",
                vec![i],
            ));
        }
        if site.label.trim().is_empty() {
            issues.push(issue(
                Info,
                "empty_label",
                format!("Site {} has no label.", i + 1),
                "Labels identify atoms in tables and reports.",
                vec![i],
            ));
        }
        if let Some(e) = element {
            if let Some(m) = mass.as_mut() {
                *m += e.mass;
            }
            match species.iter_mut().find(|x| x.atomic_number == e.atomic_number) {
                Some(x) => x.count += 1,
                None => species.push(Species {
                    element: e.symbol.to_string(),
                    atomic_number: e.atomic_number,
                    count: 1,
                }),
            }
        }
        let cartesian = if finite && usable[i] {
            lattice.cartesian(site.fractional)
        } else {
            [f64::NAN; 3]
        };
        info.push(SiteInfo {
            atomic_number: element.map(|e| e.atomic_number),
            cartesian,
        });
    }
    if s.sites.is_empty() {
        issues.push(issue(
            Warning,
            "empty_structure",
            "The cell contains no atoms.".into(),
            "A calculation needs at least one atom.",
            vec![],
        ));
    }
    let mut labels: Vec<(&str, usize)> = s
        .sites
        .iter()
        .enumerate()
        .map(|(i, x)| (x.label.trim(), i))
        .filter(|x| !x.0.is_empty())
        .collect();
    labels.sort_unstable();
    for group in labels.chunk_by(|a, b| a.0 == b.0).filter(|g| g.len() > 1) {
        issues.push(issue(
            Warning,
            "duplicate_label",
            format!("{} sites share the label \"{}\".", group.len(), group[0].0),
            "Sites with the same label cannot be told apart in tables and reports.",
            group.iter().map(|x| x.1).collect(),
        ));
    }

    let mut min_distance: Option<MinDistance> = None;
    if lattice_ok && s.sites.len() > PAIR_LIMIT {
        issues.push(issue(
            Info,
            "distances_not_checked",
            format!(
                "With {} sites the pairwise distance checks were skipped (limit {PAIR_LIMIT}).",
                s.sites.len()
            ),
            "Duplicate positions and close contacts were not looked for.",
            vec![],
        ));
    } else if lattice_ok {
        let radius = |i: usize| elements::by_symbol(s.sites[i].element.trim()).and_then(|e| e.covalent_radius);
        // An atom and its own periodic images: the shortest lattice vector.
        let own = shortest_lattice_vector(s);
        for i in (0..s.sites.len()).filter(|&i| usable[i]) {
            if min_distance.as_ref().is_none_or(|m| own < m.value) {
                min_distance = Some(MinDistance {
                    value: own,
                    sites: [i, i],
                });
            }
            for j in (i + 1..s.sites.len()).filter(|&j| usable[j]) {
                let (p, q) = (s.sites[i].fractional, s.sites[j].fractional);
                let d = lattice.shortest_image([q[0] - p[0], q[1] - p[1], q[2] - p[2]]);
                if min_distance.as_ref().is_none_or(|m| d < m.value) {
                    min_distance = Some(MinDistance {
                        value: d,
                        sites: [i, j],
                    });
                }
                let names = format!("{} ({}) and {} ({})", i + 1, s.sites[i].label, j + 1, s.sites[j].label);
                if d < DUPLICATE {
                    issues.push(issue(Error, "duplicate_position", format!("Sites {names} are at the same position (distance {d:.4} Å)."),
                        "Two atoms cannot occupy one position; usually one site was entered twice or a symmetry expansion produced a copy.", vec![i, j]));
                } else if let (Some(a), Some(b)) = (radius(i), radius(j)) {
                    if d < CLOSE_FRACTION * (a + b) {
                        issues.push(issue(Warning, "close_contact", format!("Sites {names} are only {d:.3} Å apart; the sum of their covalent radii is {:.2} Å.", a + b),
                            "Such a short distance is physically unlikely and the atomic spheres of an LAPW calculation would have to be very small.", vec![i, j]));
                    }
                }
            }
        }
    }

    issues.sort_by_key(|i| match i.severity {
        Error => 0,
        Warning => 1,
        Info => 2,
    });
    let summary = lattice_ok.then(|| Summary {
        formula: species
            .iter()
            .map(|x| {
                if x.count == 1 {
                    x.element.clone()
                } else {
                    format!("{}{}", x.element, x.count)
                }
            })
            .collect::<Vec<_>>()
            .join(" "),
        site_count: s.sites.len(),
        species,
        cell: CellParameters::of(lattice),
        volume: volume.abs(),
        density: mass
            .filter(|_| !s.sites.is_empty())
            .map(|m| m * U_PER_A3_IN_G_PER_CM3 / volume.abs()),
        min_distance,
    });
    Report {
        valid: issues.iter().all(|i| i.severity != Error),
        issues,
        summary,
        sites: info,
    }
}

/// Length of the shortest non-zero lattice vector among combinations with coefficients −1, 0, 1.
fn shortest_lattice_vector(s: &Structure) -> f64 {
    let mut best = f64::INFINITY;
    for i in -1..=1 {
        for j in -1..=1 {
            for k in -1..=1 {
                if (i, j, k) != (0, 0, 0) {
                    let x = s.lattice.cartesian([f64::from(i), f64::from(j), f64::from(k)]);
                    best = best.min((x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt());
                }
            }
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Lattice, Site};

    fn cubic(a: f64, sites: &[(&str, [f64; 3])]) -> Structure {
        Structure {
            name: "t".into(),
            lattice: Lattice {
                vectors: [[a, 0.0, 0.0], [0.0, a, 0.0], [0.0, 0.0, a]],
            },
            sites: sites
                .iter()
                .enumerate()
                .map(|(i, (e, f))| Site {
                    label: format!("{e}{}", i + 1),
                    element: (*e).into(),
                    fractional: *f,
                })
                .collect(),
        }
    }

    fn codes(r: &Report) -> Vec<&str> {
        r.issues.iter().map(|i| i.code).collect()
    }

    #[test]
    fn rock_salt_is_valid_with_the_known_density() {
        let h = 0.5;
        let s = cubic(
            5.6402,
            &[
                ("Na", [0.0, 0.0, 0.0]),
                ("Na", [h, h, 0.0]),
                ("Na", [h, 0.0, h]),
                ("Na", [0.0, h, h]),
                ("Cl", [h, h, h]),
                ("Cl", [0.0, 0.0, h]),
                ("Cl", [0.0, h, 0.0]),
                ("Cl", [h, 0.0, 0.0]),
            ],
        );
        let r = validate(&s);
        assert!(r.valid && r.issues.is_empty(), "{:?}", r.issues);
        let m = r.summary.unwrap();
        assert_eq!(m.formula, "Na4 Cl4");
        // 4 (22.990 + 35.45) u in 5.6402^3 Å^3
        assert!((m.density.unwrap() - 2.163).abs() < 2e-3, "{:?}", m.density);
        assert!((m.min_distance.unwrap().value - 2.8201).abs() < 1e-12);
        assert!((m.volume - 5.6402f64.powi(3)).abs() < 1e-9);
    }

    #[test]
    fn defects_are_reported() {
        let mut s = cubic(
            4.0,
            &[
                ("Si", [0.0, 0.0, 0.0]),
                ("Si", [1.0, 0.0, 0.0]),
                ("Xx", [0.5, 0.5, 0.5]),
                ("O", [0.5, 0.5, 0.6]),
                ("O", [1.5, 0.2, f64::NAN]),
            ],
        );
        s.sites[3].label = "Xx3".into();
        let r = validate(&s);
        assert!(!r.valid);
        let c = codes(&r);
        for expected in [
            "duplicate_position",
            "unknown_element",
            "coordinate_not_finite",
            "outside_cell",
            "duplicate_label",
        ] {
            assert!(c.contains(&expected), "{expected} missing in {c:?}");
        }
        assert!(r.summary.unwrap().density.is_none());

        let close = validate(&cubic(4.0, &[("O", [0.0, 0.0, 0.0]), ("O", [0.1, 0.0, 0.0])]));
        assert!(close.valid && codes(&close).contains(&"close_contact"));
    }

    #[test]
    fn unusable_lattices_are_errors() {
        let mut s = cubic(4.0, &[("Si", [0.0, 0.0, 0.0])]);
        s.lattice.vectors[2] = [4.0, 4.0, 0.0];
        let r = validate(&s);
        assert!(!r.valid && r.summary.is_none() && codes(&r).contains(&"degenerate_cell"));
        s.lattice.vectors[2] = [0.0, 0.0, -4.0];
        assert!(codes(&validate(&s)).contains(&"left_handed_cell"));
        s.lattice.vectors[2] = [0.0, 0.0, f64::INFINITY];
        assert!(codes(&validate(&s)).contains(&"lattice_not_finite"));
        s.lattice.vectors[2] = [0.0; 3];
        assert!(codes(&validate(&s)).contains(&"zero_lattice_vector"));
    }

    #[test]
    fn single_atom_distance_is_the_lattice_constant() {
        let r = validate(&cubic(3.0, &[("Po", [0.0, 0.0, 0.0])]));
        let m = r.summary.unwrap().min_distance.unwrap();
        assert_eq!((m.value, m.sites), (3.0, [0, 0]));
    }
}
