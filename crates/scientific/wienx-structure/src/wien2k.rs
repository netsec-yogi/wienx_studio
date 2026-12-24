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
    fn rubbish_is_refused() {
        assert!(matches!(read_struct("not a struct file"), Err(Error::Parse { .. })));
    }
}
