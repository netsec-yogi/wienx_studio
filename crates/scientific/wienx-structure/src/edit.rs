//! Edits of a structure. Each returns a new structure and leaves the input untouched.

use crate::{elements, CellParameters, Error, Lattice, Matrix3, Result, Site, Structure};
use serde::Deserialize;

/// What to keep fixed when the lattice vectors change.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Keep {
    /// Atoms move with the cell.
    Fractional,
    /// Atoms stay where they are in space.
    Cartesian,
}

/// An edit.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[allow(missing_docs)]
pub enum Operation {
    /// New cell lengths and angles in the standard orientation; fractional coordinates are kept.
    SetCellParameters { cell: CellParameters },
    /// New lattice vectors.
    SetLatticeVectors { vectors: Matrix3, keep: Keep },
    /// Append an atom.
    AddSite {
        element: String,
        label: Option<String>,
        fractional: [f64; 3],
    },
    /// Remove an atom.
    RemoveSite { index: usize },
    /// Move an atom; exactly one of the two coordinate sets must be given.
    MoveSite {
        index: usize,
        fractional: Option<[f64; 3]>,
        cartesian: Option<[f64; 3]>,
    },
    /// Change the element of an atom.
    SetElement { index: usize, element: String },
    /// Change the label of an atom.
    SetLabel { index: usize, label: String },
    /// Rename the structure.
    Rename { name: String },
    /// Repeat the cell along a, b and c.
    Supercell { repeat: [u32; 3] },
    /// Bring all fractional coordinates into [0, 1).
    Wrap,
}

/// Largest number of sites a supercell may have.
pub const SUPERCELL_LIMIT: usize = 20_000;

fn symbol(text: &str) -> Result<&'static str> {
    elements::by_symbol(text.trim())
        .map(|e| e.symbol)
        .ok_or_else(|| Error::Edit(format!("\"{text}\" is not an element symbol")))
}

fn site(s: &mut Structure, index: usize) -> Result<&mut Site> {
    let n = s.sites.len();
    s.sites.get_mut(index).ok_or_else(|| {
        Error::Edit(format!(
            "there is no site with index {index}; the structure has {n} sites"
        ))
    })
}

fn finite(x: &[f64], what: &str) -> Result<()> {
    if x.iter().all(|v| v.is_finite()) {
        Ok(())
    } else {
        Err(Error::Edit(format!("{what} must be finite numbers")))
    }
}

/// Bring `x` into [0, 1). Values within rounding of 1 become 0.
pub fn wrap(x: f64) -> f64 {
    let w = x - x.floor();
    if w >= 1.0 || 1.0 - w < 1e-12 {
        0.0
    } else {
        w
    }
}

/// Apply an edit.
///
/// # Errors
/// If the edit cannot be carried out: unknown site or element, non-finite numbers, singular lattice.
pub fn apply(structure: &Structure, operation: &Operation) -> Result<Structure> {
    let mut s = structure.clone();
    match operation {
        Operation::SetCellParameters { cell } => s.lattice.vectors = cell.vectors()?,
        Operation::SetLatticeVectors { vectors, keep } => {
            finite(vectors.as_flattened(), "lattice vectors")?;
            let new = Lattice { vectors: *vectors };
            if *keep == Keep::Cartesian {
                for x in &mut s.sites {
                    let c = structure.lattice.cartesian(x.fractional);
                    x.fractional = new.fractional(c).ok_or_else(|| {
                        Error::Edit(
                            "the new lattice vectors are coplanar, so Cartesian positions cannot be kept".into(),
                        )
                    })?;
                }
            }
            s.lattice = new;
        }
        Operation::AddSite {
            element,
            label,
            fractional,
        } => {
            finite(fractional, "coordinates")?;
            let element = symbol(element)?;
            let label = match label.as_deref().map(str::trim).filter(|l| !l.is_empty()) {
                Some(l) => l.to_string(),
                None => (1..)
                    .map(|n| format!("{element}{n}"))
                    .find(|l| s.sites.iter().all(|x| &x.label != l))
                    .unwrap_or_default(),
            };
            s.sites.push(Site {
                label,
                element: element.to_string(),
                fractional: *fractional,
            });
        }
        Operation::RemoveSite { index } => {
            site(&mut s, *index)?;
            s.sites.remove(*index);
        }
        Operation::MoveSite {
            index,
            fractional,
            cartesian,
        } => {
            let target = match (fractional, cartesian) {
                (Some(f), None) => *f,
                (None, Some(c)) => {
                    finite(c, "coordinates")?;
                    s.lattice.fractional(*c).ok_or_else(|| {
                        Error::Edit("the lattice is singular, so Cartesian coordinates cannot be converted".into())
                    })?
                }
                _ => {
                    return Err(Error::Edit(
                        "give either fractional or Cartesian coordinates, not both or neither".into(),
                    ))
                }
            };
            finite(&target, "coordinates")?;
            site(&mut s, *index)?.fractional = target;
        }
        Operation::SetElement { index, element } => site(&mut s, *index)?.element = symbol(element)?.to_string(),
        Operation::SetLabel { index, label } => site(&mut s, *index)?.label = label.trim().to_string(),
        Operation::Rename { name } => s.name = name.trim().to_string(),
        Operation::Supercell { repeat } => {
            let n = repeat.map(|r| r as usize);
            if n.contains(&0) {
                return Err(Error::Edit("each repeat count must be at least 1".into()));
            }
            let total = n
                .iter()
                .product::<usize>()
                .checked_mul(s.sites.len())
                .filter(|&t| t <= SUPERCELL_LIMIT);
            if total.is_none() {
                return Err(Error::Edit(format!(
                    "the supercell would have more than {SUPERCELL_LIMIT} sites"
                )));
            }
            let copies = n[0] * n[1] * n[2];
            let mut sites = Vec::with_capacity(copies * s.sites.len());
            for x in &s.sites {
                let mut copy = 0;
                for i in 0..n[0] {
                    for j in 0..n[1] {
                        for k in 0..n[2] {
                            copy += 1;
                            let shift = [i, j, k];
                            sites.push(Site {
                                label: if copies == 1 {
                                    x.label.clone()
                                } else {
                                    format!("{}_{copy}", x.label)
                                },
                                element: x.element.clone(),
                                fractional: std::array::from_fn(|d| (x.fractional[d] + shift[d] as f64) / n[d] as f64),
                            });
                        }
                    }
                }
            }
            s.sites = sites;
            for (v, r) in s.lattice.vectors.iter_mut().zip(n) {
                v.iter_mut().for_each(|x| *x *= r as f64);
            }
        }
        Operation::Wrap => s
            .sites
            .iter_mut()
            .for_each(|x| x.fractional = x.fractional.map(|v| if v.is_finite() { wrap(v) } else { v })),
    }
    Ok(s)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::validate;

    fn start() -> Structure {
        Structure {
            name: "CsCl".into(),
            lattice: Lattice {
                vectors: [[4.12, 0.0, 0.0], [0.0, 4.12, 0.0], [0.0, 0.0, 4.12]],
            },
            sites: vec![
                Site {
                    label: "Cs1".into(),
                    element: "Cs".into(),
                    fractional: [0.0; 3],
                },
                Site {
                    label: "Cl1".into(),
                    element: "Cl".into(),
                    fractional: [0.5; 3],
                },
            ],
        }
    }

    #[test]
    fn supercell_keeps_density_and_distances() {
        let s = start();
        let big = apply(&s, &Operation::Supercell { repeat: [2, 1, 3] }).unwrap();
        let (a, b) = (validate(&s).summary.unwrap(), validate(&big).summary.unwrap());
        assert_eq!(big.sites.len(), 12);
        assert!((a.density.unwrap() - b.density.unwrap()).abs() < 1e-12);
        assert!((a.min_distance.unwrap().value - b.min_distance.unwrap().value).abs() < 1e-12);
        assert!((b.volume - 6.0 * a.volume).abs() < 1e-9);
        assert!(validate(&big).issues.is_empty());
    }

    #[test]
    fn moving_in_cartesian_and_fractional_agree() {
        let s = start();
        let a = apply(
            &s,
            &Operation::MoveSite {
                index: 1,
                fractional: Some([0.25, 0.5, 0.75]),
                cartesian: None,
            },
        )
        .unwrap();
        let b = apply(
            &s,
            &Operation::MoveSite {
                index: 1,
                fractional: None,
                cartesian: Some([1.03, 2.06, 3.09]),
            },
        )
        .unwrap();
        for d in 0..3 {
            assert!((a.sites[1].fractional[d] - b.sites[1].fractional[d]).abs() < 1e-14);
        }
        assert!(apply(
            &s,
            &Operation::MoveSite {
                index: 1,
                fractional: None,
                cartesian: None
            }
        )
        .is_err());
        assert!(apply(
            &s,
            &Operation::MoveSite {
                index: 9,
                fractional: Some([0.0; 3]),
                cartesian: None
            }
        )
        .is_err());
    }

    #[test]
    fn lattice_change_can_keep_positions_in_space() {
        let s = start();
        let vectors = [[8.24, 0.0, 0.0], [0.0, 4.12, 0.0], [0.0, 0.0, 4.12]];
        let kept = apply(
            &s,
            &Operation::SetLatticeVectors {
                vectors,
                keep: Keep::Cartesian,
            },
        )
        .unwrap();
        assert_eq!(kept.sites[1].fractional, [0.25, 0.5, 0.5]);
        let moved = apply(
            &s,
            &Operation::SetLatticeVectors {
                vectors,
                keep: Keep::Fractional,
            },
        )
        .unwrap();
        assert_eq!(moved.sites[1].fractional, [0.5; 3]);
        let flat = [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
        assert!(apply(
            &s,
            &Operation::SetLatticeVectors {
                vectors: flat,
                keep: Keep::Cartesian
            }
        )
        .is_err());
    }

    #[test]
    fn sites_are_added_removed_and_wrapped() {
        let s = start();
        let added = apply(
            &s,
            &Operation::AddSite {
                element: "cl".into(),
                label: None,
                fractional: [1.25, -0.25, 0.0],
            },
        )
        .unwrap();
        assert_eq!(
            (added.sites[2].label.as_str(), added.sites[2].element.as_str()),
            ("Cl2", "Cl")
        );
        let wrapped = apply(&added, &Operation::Wrap).unwrap();
        assert_eq!(wrapped.sites[2].fractional, [0.25, 0.75, 0.0]);
        assert_eq!(apply(&wrapped, &Operation::RemoveSite { index: 2 }).unwrap(), s);
        assert!(apply(
            &s,
            &Operation::AddSite {
                element: "Qq".into(),
                label: None,
                fractional: [0.0; 3]
            }
        )
        .is_err());
        assert!(apply(&s, &Operation::Supercell { repeat: [0, 1, 1] }).is_err());
        assert_eq!(wrap(-1e-17), 0.0);
    }

    #[test]
    fn operations_are_read_from_json() {
        let op: Operation = serde_json::from_str(
            r#"{"type":"set_cell_parameters","cell":{"a":3,"b":3,"c":5,"alpha":90,"beta":90,"gamma":120}}"#,
        )
        .unwrap();
        let s = apply(&start(), &op).unwrap();
        assert_eq!(s.lattice.vectors[1][0], -1.5);
        assert!(serde_json::from_str::<Operation>(r#"{"type":"wrap"}"#).is_ok());
    }
}
