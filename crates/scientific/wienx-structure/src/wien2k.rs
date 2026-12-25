//! Reading WIEN2k `case.struct` files into the general structure model.
//!
//! WIEN2k stores the conventional cell with a lattice-type letter and only the atoms of one
//! lattice point. Here the centring translations are applied so that the cell is complete. For
//! type `R` the positions refer to the rhombohedral vectors, so the primitive rhombohedral cell
//! is returned.

use crate::{cif::Import, edit::wrap, elements, Error, Lattice, Result, Site, Structure};
use wienx_core::constants::legacy::BOHR_ANGSTROM;
use wienx_geometry::lattice::{Kind, Lattice as Bravais};

/// Read a structure from the text of a `case.struct` file.
///
/// # Errors
/// If the file cannot be parsed or its lattice is inconsistent.
pub fn read_struct(text: &str) -> Result<Import> {
    let convert = |e: wienx_core::Error| match e {
        wienx_core::Error::Parse { line, message } => Error::Parse {
            format: "WIEN2k struct",
            line,
            message,
        },
        other => Error::Parse {
            format: "WIEN2k struct",
            line: 0,
            message: other.to_string(),
        },
    };
    let original: wienx_crystal::Structure = text.parse().map_err(convert)?;
    let bravais = Bravais::new(&original).map_err(convert)?;
    let vectors = bravais.coordinate_vectors().map(|v| v.map(|x| x * BOHR_ANGSTROM));
    let lattice = Lattice { vectors };
    let h = 0.5;
    let centring: &[[f64; 3]] = match bravais.kind {
        Kind::FaceCentred => &[[0.0, 0.0, 0.0], [0.0, h, h], [h, 0.0, h], [h, h, 0.0]],
        Kind::BodyCentred => &[[0.0, 0.0, 0.0], [h, h, h]],
        Kind::BaseXy => &[[0.0, 0.0, 0.0], [h, h, 0.0]],
        Kind::BaseXz => &[[0.0, 0.0, 0.0], [h, 0.0, h]],
        Kind::BaseYz => &[[0.0, 0.0, 0.0], [0.0, h, h]],
        _ => &[[0.0, 0.0, 0.0]],
    };
    let mut sites = Vec::new();
    for site in &original.sites {
        let z = site.z.round();
        let element = elements::by_number(z as u32)
            .filter(|_| z >= 1.0)
            .ok_or_else(|| Error::Parse {
                format: "WIEN2k struct",
                line: 0,
                message: format!(
                    "atom \"{}\" has nuclear charge {}, which is not an element",
                    site.name.trim(),
                    site.z
                ),
            })?;
        let label = site.name.trim();
        let label = if label.is_empty() { element.symbol } else { label };
        let total = site.positions.len() * centring.len();
        let mut copy = 0;
        for p in &site.positions {
            for t in centring {
                copy += 1;
                sites.push(Site {
                    label: if total == 1 {
                        label.to_string()
                    } else {
                        format!("{label}_{copy}")
                    },
                    element: element.symbol.to_string(),
                    fractional: std::array::from_fn(|d| wrap(p[d] + t[d])),
                });
            }
        }
    }
    let mut notes = vec![format!(
        "Lattice type {}: lengths were converted from bohr to ångström (1 bohr = {BOHR_ANGSTROM} Å).",
        original.lattice.trim()
    )];
    if centring.len() > 1 {
        notes.push(format!(
            "The {} centring translations were applied, so the conventional cell is complete.",
            centring.len()
        ));
    }
    if bravais.kind == Kind::Rhombohedral {
        notes.push("Positions of an R lattice refer to the rhombohedral vectors; the primitive rhombohedral cell is shown, not the hexagonal one.".to_string());
    }
    if original.sites.iter().any(|s| (s.z - s.z.round()).abs() > 1e-9) {
        notes.push("A nuclear charge in the file is not a whole number (virtual-crystal atom); it was rounded to the nearest element.".to_string());
    }
    notes.push("Sphere radii, radial meshes and local rotation matrices of the struct file are not part of this structure model.".to_string());
    Ok(Import {
        structure: Structure {
            name: original.title.trim().to_string(),
            lattice,
            sites,
        },
        notes,
    })
}

/// A struct file made from a structure, and what was assumed in making it.
#[derive(Debug, Clone)]
pub struct Export {
    /// Text of the `case.struct` file.
    pub text: String,
    /// What the reader should know about the file.
    pub notes: Vec<String>,
}

/// First radial mesh point in bohr for a nuclear charge, as `cif2struct` of WIEN2k chooses it.
fn first_mesh_point(z: u32) -> f64 {
    match z {
        0..=18 => 1.0e-4,
        19..=36 => 5.0e-5,
        37..=71 => 1.0e-5,
        _ => 5.0e-6,
    }
}

/// Sphere radius written before `setrmt` chooses the radii, in bohr (as `cif2struct`).
pub const PROVISIONAL_RMT: f64 = 2.0;

/// How the atoms of a struct file written by [`write_struct`] are named.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AtomNames {
    /// The element symbol and a running number (`Si1`, `Si2`): every atom stays an atom of its own,
    /// because `sgroup` and the initialisation take atoms with different names as different.
    Numbered,
    /// The element symbol alone: the form for `sgroup`, which then finds the equivalent atoms, the
    /// lattice type and the conventional cell, and numbers the atoms itself.
    Element,
}

/// Write a structure as a `case.struct` file.
///
/// The cell is written as it is, with its lengths and angles and every atom as an atom of its own:
/// lattice type `H` if the cell is hexagonal (a = b, α = β = 90°, γ = 120°), else `P`. No symmetry is
/// looked for and no smaller cell. With [`AtomNames::Numbered`] the file can go to the initialisation as
/// it is (`nn` and `symmetry` find the operations of the cell as given); with [`AtomNames::Element`] it is
/// the input of `sgroup`. Radial meshes are those `cif2struct` gives (781 points, first point by nuclear
/// charge), all sphere radii are [`PROVISIONAL_RMT`] and must be set by `setrmt` before use.
///
/// # Errors
/// If the structure has no atoms, an unknown element, a degenerate cell, or more atoms than the format holds.
pub fn write_struct(structure: &Structure, names: AtomNames) -> Result<Export> {
    let refuse = |message: String| Error::Edit(message);
    if structure.sites.is_empty() {
        return Err(refuse(
            "a structure without atoms cannot be written as a struct file".into(),
        ));
    }
    if structure.sites.len() > 999 {
        return Err(refuse(format!(
            "{} atoms: a struct file written atom by atom holds at most 999",
            structure.sites.len()
        )));
    }
    let volume = structure.lattice.signed_volume();
    if !volume.is_finite() || volume == 0.0 {
        return Err(refuse("the cell has no volume".into()));
    }
    let cell = crate::CellParameters::of(&structure.lattice);
    let lengths = [cell.a, cell.b, cell.c].map(|x| x / BOHR_ANGSTROM);
    let angles = [cell.alpha, cell.beta, cell.gamma];
    let close = |x: f64, y: f64| (x - y).abs() < 1e-6;
    let hexagonal =
        close(cell.a / cell.b, 1.0) && close(cell.alpha, 90.0) && close(cell.beta, 90.0) && close(cell.gamma, 120.0);
    let mut counts: std::collections::BTreeMap<&str, usize> = std::collections::BTreeMap::new();
    let mut sites = Vec::with_capacity(structure.sites.len());
    for (i, site) in structure.sites.iter().enumerate() {
        let element = elements::by_symbol(&site.element)
            .ok_or_else(|| refuse(format!("site {} has the unknown element \"{}\"", i + 1, site.element)))?;
        let count = counts.entry(element.symbol).or_insert(0);
        *count += 1;
        sites.push(wienx_crystal::Site {
            index: -(i as i32 + 1),
            positions: vec![site.fractional.map(wrap)],
            isplit: 15,
            // the symbol alone in the first two columns, then the number: `instgen_lapw` reads the element there
            name: match names {
                AtomNames::Numbered => format!("{:<2}{}", element.symbol, count),
                AtomNames::Element => element.symbol.to_string(),
            },
            mesh_points: 781,
            r0: first_mesh_point(element.atomic_number),
            rmt: PROVISIONAL_RMT,
            z: f64::from(element.atomic_number),
            local_rotation: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        });
    }
    let file = wienx_crystal::Structure {
        title: structure
            .name
            .chars()
            .filter(|c| c.is_ascii() && !c.is_ascii_control())
            .take(79)
            .collect(),
        lattice: if hexagonal { "H" } else { "P" }.to_string(),
        space_group: String::new(),
        mode: "RELA unit=bohr".to_string(),
        lengths,
        angles,
        sites,
        operations: Vec::new(),
    };
    let text = file
        .to_struct_file()
        .map_err(|e| refuse(format!("the struct file cannot be written: {e}")))?;
    let mut notes = vec![
        format!(
            "Lattice type {}: the cell is written as it is, {} atoms each as an atom of its own; lengths in bohr (1 bohr = {BOHR_ANGSTROM} Å).",
            file.lattice,
            file.sites.len()
        ),
        match names {
            AtomNames::Numbered => "No symmetry was looked for and no smaller cell: a centred cell is computed as the primitive lattice it is given as, which is correct but takes longer.".to_string(),
            AtomNames::Element => "Atoms carry the symbol of their element alone: the file is meant for sgroup, which finds lattice type, conventional cell and equivalent atoms.".to_string(),
        },
        format!("All sphere radii are {PROVISIONAL_RMT} bohr and must be set from the neighbour distances (setrmt) before the initialisation."),
    ];
    if volume < 0.0 {
        notes.push("The lattice vectors are left-handed; lengths and angles describe the mirror image of the cell, which has the same energy.".to_string());
    }
    Ok(Export { text, notes })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{symmetry, validate};

    fn reference(case: &str) -> String {
        let path = format!(
            "{}/../../../validation/reference/{case}/{case}.struct",
            env!("CARGO_MANIFEST_DIR")
        );
        std::fs::read_to_string(path).unwrap()
    }

    #[test]
    fn silicon_reference_case_becomes_the_diamond_cell() {
        let import = read_struct(&reference("si")).unwrap();
        let s = &import.structure;
        assert_eq!(s.sites.len(), 8);
        let report = validate(s);
        assert!(report.valid, "{:?}", report.issues);
        let summary = report.summary.unwrap();
        // Nearest-neighbour distance of the diamond structure: a √3 / 4.
        assert!((summary.min_distance.unwrap().value - summary.cell.a * 3f64.sqrt() / 4.0).abs() < 1e-9);
        let found = symmetry::analyse(s, 1e-4).unwrap();
        assert_eq!(
            (found.operation_count, found.point_group_order, found.translation_count),
            (192, 48, 4)
        );
    }

    #[test]
    fn gallium_arsenide_reference_case_has_the_zinc_blende_group() {
        let s = read_struct(&reference("gaas")).unwrap().structure;
        assert_eq!(validate(&s).summary.unwrap().formula, "Ga4 As4");
        assert_eq!(symmetry::analyse(&s, 1e-4).unwrap().point_group_order, 24);
    }

    #[test]
    fn a_structure_written_as_a_struct_file_reads_back_the_same() {
        // the conventional cell of silicon from the reference case: 8 atoms
        let diamond = read_struct(&reference("si")).unwrap().structure;
        let export = write_struct(&diamond, AtomNames::Numbered).unwrap();
        assert!(
            export
                .text
                .lines()
                .nth(1)
                .unwrap()
                .starts_with("P   LATTICE,NONEQUIV.ATOMS:  8"),
            "{}",
            export.text
        );
        assert!(
            export
                .text
                .contains("Si1        NPT=  781  R0=0.00010000 RMT=    2.0000   Z: 14.0"),
            "{}",
            export.text
        );
        assert!(export.text.contains("Si8 "));
        // for sgroup: the element alone, so that the atoms count as one sort
        let unnamed = write_struct(&diamond, AtomNames::Element).unwrap().text;
        assert_eq!(unnamed.matches("Si         NPT=  781").count(), 8, "{unnamed}");
        let back = read_struct(&export.text).unwrap().structure;
        assert_eq!(back.sites.len(), 8);
        let (old, new) = (
            crate::CellParameters::of(&diamond.lattice),
            crate::CellParameters::of(&back.lattice),
        );
        assert!(
            (old.a - new.a).abs() < 1e-6 && (new.alpha - 90.0).abs() < 1e-9,
            "{old:?} {new:?}"
        );
        for (p, q) in diamond.sites.iter().zip(&back.sites) {
            assert_eq!(p.element, q.element);
            assert!((0..3).all(|d| (p.fractional[d] - q.fractional[d]).abs() < 1e-8));
        }
        // a hexagonal cell keeps its lattice type; names carry the symbol alone in two columns
        let hexagonal = Structure {
            name: "BN".into(),
            lattice: Lattice {
                vectors: crate::CellParameters {
                    a: 2.5,
                    b: 2.5,
                    c: 6.6,
                    alpha: 90.0,
                    beta: 90.0,
                    gamma: 120.0,
                }
                .vectors()
                .unwrap(),
            },
            sites: vec![
                Site {
                    label: "B".into(),
                    element: "B".into(),
                    fractional: [1.0 / 3.0, 2.0 / 3.0, 0.25],
                },
                Site {
                    label: "N".into(),
                    element: "N".into(),
                    fractional: [-1.0 / 3.0, 1.0 / 3.0, 0.25],
                },
            ],
        };
        let text = write_struct(&hexagonal, AtomNames::Numbered).unwrap().text;
        assert!(text.lines().nth(1).unwrap().starts_with("H "), "{text}");
        assert!(
            text.contains("\nB 1        NPT=") && text.contains("\nN 1        NPT="),
            "{text}"
        );
        assert!(text.contains("X=0.66666667 Y=0.33333333"), "{text}");
        assert!(write_struct(
            &Structure {
                sites: Vec::new(),
                ..hexagonal.clone()
            },
            AtomNames::Numbered
        )
        .is_err());
        let mut unknown = hexagonal;
        unknown.sites[0].element = "Xx".into();
        assert!(write_struct(&unknown, AtomNames::Numbered).is_err());
    }

    #[test]
    fn rubbish_is_refused() {
        assert!(matches!(read_struct("not a struct file"), Err(Error::Parse { .. })));
    }
}
