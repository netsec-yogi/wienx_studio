//! Edits of a structure. Each returns a new structure and leaves the input untouched.

use crate::{elements, CellParameters, Error, Lattice, Matrix3, Result, Site, Structure};
use serde::{Deserialize, Serialize};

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
    /// Empty space along the lattice vectors: `thickness[i]` ångström are added to the distance between the
    /// faces of the cell that the i-th lattice vector connects, by lengthening that vector in its own
    /// direction. The atoms stay where they are in space; with `centre` they are moved by half of the added
    /// vector, so that the space is added in equal parts on both sides.
    AddVacuum {
        thickness: [f64; 3],
        #[serde(default)]
        centre: bool,
    },
    /// Remove several atoms at once.
    RemoveSites { indices: Vec<usize> },
    /// Append copies of atoms, moved by `shift` in units of the lattice vectors.
    DuplicateSites { indices: Vec<usize>, shift: [f64; 3] },
    /// Move several atoms by the same vector, given in units of the lattice vectors or, with `cartesian`, in
    /// ångström.
    TranslateSites {
        indices: Vec<usize>,
        shift: [f64; 3],
        #[serde(default)]
        cartesian: bool,
    },
    /// Change the element of several atoms.
    SetElements { indices: Vec<usize>, element: String },
}

/// Atoms at the same height along a lattice vector.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Layer {
    /// Mean distance of the atoms from the face of the cell through the origin, in ångström, measured along
    /// the normal of that face.
    pub height: f64,
    /// Indices of the atoms, in the order of the structure.
    pub sites: Vec<usize>,
}

/// The layers of a structure along one lattice vector.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Layers {
    /// 0, 1 or 2: the lattice vector a, b or c along which the layers are stacked.
    pub axis: usize,
    /// Distance between the two faces of the cell that this vector connects, in ångström.
    pub spacing: f64,
    /// The layers from the lowest to the highest.
    pub layers: Vec<Layer>,
}

/// Distances between opposite faces of the cell, in ångström: the volume over the area of the face spanned by
/// the other two vectors. `None` for a singular lattice.
fn heights(lattice: &Lattice) -> Option<[f64; 3]> {
    let v = &lattice.vectors;
    let volume = lattice.signed_volume().abs();
    let mut out = [0.0; 3];
    for (i, h) in out.iter_mut().enumerate() {
        let (a, b) = (v[(i + 1) % 3], v[(i + 2) % 3]);
        let n = [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ];
        let area = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        if !(area > 0.0 && volume > 0.0 && (volume / area).is_finite()) {
            return None;
        }
        *h = volume / area;
    }
    Some(out)
}

/// Groups the atoms into layers along the lattice vector `axis` (0, 1 or 2): atoms whose heights differ by no
/// more than `tolerance` ångström from a neighbour in height belong together, across the face of the cell too.
/// The coordinate along the axis is taken in [0, 1).
///
/// # Errors
/// For an axis other than 0, 1, 2, a tolerance that is not a number from 0 on, a singular lattice or
/// coordinates that are not finite.
pub fn layers(structure: &Structure, axis: usize, tolerance: f64) -> Result<Layers> {
    if axis > 2 {
        return Err(Error::Edit(
            "the axis of the layers must be 0, 1 or 2 (a, b or c)".into(),
        ));
    }
    if !(tolerance.is_finite() && tolerance >= 0.0) {
        return Err(Error::Edit(
            "the tolerance of the layers must be a number of ångström from 0 on".into(),
        ));
    }
    let spacing = heights(&structure.lattice)
        .ok_or_else(|| Error::Edit("the lattice is singular, so layers cannot be found".into()))?[axis];
    let mut order: Vec<(f64, usize)> = Vec::with_capacity(structure.sites.len());
    for (index, site) in structure.sites.iter().enumerate() {
        finite(&site.fractional, "coordinates")?;
        order.push((wrap(site.fractional[axis]) * spacing, index));
    }
    order.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    // groups of neighbours in height; the heights of a group are kept for its mean
    let mut groups: Vec<Vec<(f64, usize)>> = Vec::new();
    for entry in order {
        match groups.last_mut() {
            Some(group) if entry.0 - group[group.len() - 1].0 <= tolerance => group.push(entry),
            _ => groups.push(vec![entry]),
        }
    }
    // the top of the cell is the bottom of the next one
    if groups.len() > 1 {
        let (first, last) = (&groups[0], &groups[groups.len() - 1]);
        if first[0].0 + spacing - last[last.len() - 1].0 <= tolerance {
            let top = groups.pop().unwrap_or_default();
            groups[0].extend(top.into_iter().map(|(h, i)| (h - spacing, i)));
        }
    }
    let mut out: Vec<Layer> = groups
        .into_iter()
        .map(|group| {
            let mean = group.iter().map(|g| g.0).sum::<f64>() / group.len() as f64;
            let mut sites: Vec<usize> = group.into_iter().map(|g| g.1).collect();
            sites.sort_unstable();
            Layer {
                height: if mean < 0.0 { mean + spacing } else { mean },
                sites,
            }
        })
        .collect();
    out.sort_by(|a, b| a.height.total_cmp(&b.height));
    Ok(Layers {
        axis,
        spacing,
        layers: out,
    })
}

/// The indices of an operation on several atoms: each must exist, none twice. Returned in rising order.
fn chosen(s: &Structure, indices: &[usize]) -> Result<Vec<usize>> {
    if indices.is_empty() {
        return Err(Error::Edit("no atoms are selected".into()));
    }
    let mut sorted = indices.to_vec();
    sorted.sort_unstable();
    if sorted.windows(2).any(|w| w[0] == w[1]) {
        return Err(Error::Edit("an atom is named twice in the selection".into()));
    }
    let n = s.sites.len();
    if let Some(index) = sorted.iter().find(|i| **i >= n) {
        return Err(Error::Edit(format!(
            "there is no site with index {index}; the structure has {n} sites"
        )));
    }
    Ok(sorted)
}

/// A label that no site has yet: `label` itself, or `label` with `_2`, `_3`, ...
fn free_label(s: &Structure, label: &str) -> String {
    if s.sites.iter().all(|x| x.label != label) {
        return label.to_string();
    }
    (2..)
        .map(|n| format!("{label}_{n}"))
        .find(|l| s.sites.iter().all(|x| &x.label != l))
        .unwrap_or_default()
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
        Operation::AddVacuum { thickness, centre } => {
            finite(thickness, "the thickness of the vacuum")?;
            if thickness.iter().any(|t| *t < 0.0) {
                return Err(Error::Edit("the thickness of the vacuum cannot be negative".into()));
            }
            if thickness.iter().all(|t| *t == 0.0) {
                return Err(Error::Edit(
                    "give a thickness of the vacuum for at least one direction".into(),
                ));
            }
            let singular = || Error::Edit("the lattice is singular, so vacuum cannot be added".into());
            let spacing = heights(&structure.lattice).ok_or_else(singular)?;
            let mut new = structure.lattice.clone();
            let mut shift = [0.0; 3];
            for i in 0..3 {
                // lengthening a vector in its own direction leaves the other two and the face they span
                // alone, so the distance between the faces grows in proportion
                let factor = thickness[i] / spacing[i];
                for d in 0..3 {
                    let added = structure.lattice.vectors[i][d] * factor;
                    new.vectors[i][d] += added;
                    if *centre {
                        shift[d] += 0.5 * added;
                    }
                }
            }
            for x in &mut s.sites {
                finite(&x.fractional, "coordinates")?;
                let c = structure.lattice.cartesian(x.fractional);
                let moved = [c[0] + shift[0], c[1] + shift[1], c[2] + shift[2]];
                x.fractional = new.fractional(moved).ok_or_else(singular)?;
            }
            s.lattice = new;
        }
        Operation::RemoveSites { indices } => {
            let gone = chosen(&s, indices)?;
            let mut index = 0;
            s.sites.retain(|_| {
                index += 1;
                gone.binary_search(&(index - 1)).is_err()
            });
        }
        Operation::DuplicateSites { indices, shift } => {
            finite(shift, "the shift")?;
            let sources = chosen(&s, indices)?;
            if s.sites.len() + sources.len() > SUPERCELL_LIMIT {
                return Err(Error::Edit(format!(
                    "the structure would have more than {SUPERCELL_LIMIT} sites"
                )));
            }
            for index in sources {
                let source = s.sites[index].clone();
                let label = free_label(&s, &source.label);
                s.sites.push(Site {
                    label,
                    element: source.element,
                    fractional: std::array::from_fn(|d| source.fractional[d] + shift[d]),
                });
            }
        }
        Operation::TranslateSites {
            indices,
            shift,
            cartesian,
        } => {
            finite(shift, "the shift")?;
            let by = if *cartesian {
                s.lattice.fractional(*shift).ok_or_else(|| {
                    Error::Edit("the lattice is singular, so Cartesian coordinates cannot be converted".into())
                })?
            } else {
                *shift
            };
            for index in chosen(&s, indices)? {
                for d in 0..3 {
                    s.sites[index].fractional[d] += by[d];
                }
            }
        }
        Operation::SetElements { indices, element } => {
            let element = symbol(element)?;
            for index in chosen(&s, indices)? {
                s.sites[index].element = element.to_string();
            }
        }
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

    /// A slab in an oblique cell: two atoms, c tilted against the plane of a and b.
    fn oblique() -> Structure {
        Structure {
            name: "slab".into(),
            lattice: Lattice {
                vectors: [[3.0, 0.0, 0.0], [-1.5, 2.598_076_211_353_316, 0.0], [1.0, 0.5, 6.0]],
            },
            sites: vec![
                Site {
                    label: "C1".into(),
                    element: "C".into(),
                    fractional: [0.1, 0.2, 0.25],
                },
                Site {
                    label: "C2".into(),
                    element: "C".into(),
                    fractional: [0.6, 0.7, 0.75],
                },
            ],
        }
    }

    fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
        (0..3).map(|d| (a[d] - b[d]).powi(2)).sum::<f64>().sqrt()
    }

    #[test]
    fn vacuum_widens_the_cell_and_leaves_the_atoms_in_place() {
        let s = oblique();
        let before = heights(&s.lattice).unwrap();
        let with = apply(
            &s,
            &Operation::AddVacuum {
                thickness: [0.0, 0.0, 15.0],
                centre: false,
            },
        )
        .unwrap();
        let after = heights(&with.lattice).unwrap();
        // the faces along c are 15 Å further apart, the other two distances and vectors are the same
        assert!((after[2] - before[2] - 15.0).abs() < 1e-12);
        assert_eq!(with.lattice.vectors[0], s.lattice.vectors[0]);
        assert_eq!(with.lattice.vectors[1], s.lattice.vectors[1]);
        assert!((after[0] - before[0]).abs() < 1e-12 && (after[1] - before[1]).abs() < 1e-12);
        // c keeps its direction
        let (old, new) = (s.lattice.vectors[2], with.lattice.vectors[2]);
        let factor = new[2] / old[2];
        assert!((new[0] - factor * old[0]).abs() < 1e-12 && (new[1] - factor * old[1]).abs() < 1e-12);
        for (x, y) in s.sites.iter().zip(&with.sites) {
            assert!(distance(s.lattice.cartesian(x.fractional), with.lattice.cartesian(y.fractional)) < 1e-12);
        }

        // centred: all atoms moved by half of the added vector, distances between them kept
        let centred = apply(
            &s,
            &Operation::AddVacuum {
                thickness: [4.0, 0.0, 15.0],
                centre: true,
            },
        )
        .unwrap();
        let h = heights(&centred.lattice).unwrap();
        assert!((h[0] - before[0] - 4.0).abs() < 1e-12 && (h[2] - before[2] - 15.0).abs() < 1e-12);
        let half: [f64; 3] = std::array::from_fn(|d| {
            0.5 * (centred.lattice.vectors[0][d] - s.lattice.vectors[0][d] + centred.lattice.vectors[2][d]
                - s.lattice.vectors[2][d])
        });
        for (x, y) in s.sites.iter().zip(&centred.sites) {
            let (p, q) = (
                s.lattice.cartesian(x.fractional),
                centred.lattice.cartesian(y.fractional),
            );
            assert!(distance([p[0] + half[0], p[1] + half[1], p[2] + half[2]], q) < 1e-12);
        }
        let inside = distance(
            centred.lattice.cartesian(centred.sites[0].fractional),
            centred.lattice.cartesian(centred.sites[1].fractional),
        );
        let was = distance(
            s.lattice.cartesian(s.sites[0].fractional),
            s.lattice.cartesian(s.sites[1].fractional),
        );
        assert!((inside - was).abs() < 1e-12);

        for thickness in [[0.0; 3], [-1.0, 0.0, 0.0], [f64::NAN, 0.0, 0.0]] {
            assert!(apply(
                &s,
                &Operation::AddVacuum {
                    thickness,
                    centre: false
                }
            )
            .is_err());
        }
    }

    #[test]
    fn several_atoms_are_removed_copied_moved_and_changed_at_once() {
        let big = apply(&start(), &Operation::Supercell { repeat: [2, 1, 1] }).unwrap();
        assert_eq!(big.sites.len(), 4);
        let fewer = apply(&big, &Operation::RemoveSites { indices: vec![3, 0] }).unwrap();
        assert_eq!(
            fewer.sites.iter().map(|x| x.label.as_str()).collect::<Vec<_>>(),
            [big.sites[1].label.as_str(), big.sites[2].label.as_str()]
        );
        for indices in [vec![], vec![1, 1], vec![4]] {
            assert!(apply(&big, &Operation::RemoveSites { indices }).is_err());
        }

        let more = apply(
            &big,
            &Operation::DuplicateSites {
                indices: vec![2, 0],
                shift: [0.0, 0.0, 0.25],
            },
        )
        .unwrap();
        assert_eq!(more.sites.len(), 6);
        assert_eq!(more.sites[..4], big.sites[..]);
        assert_eq!(more.sites[4].element, big.sites[0].element);
        assert_eq!(more.sites[4].fractional[2], big.sites[0].fractional[2] + 0.25);
        let labels: std::collections::BTreeSet<&str> = more.sites.iter().map(|x| x.label.as_str()).collect();
        assert_eq!(labels.len(), 6, "labels stay different");

        let moved = apply(
            &big,
            &Operation::TranslateSites {
                indices: vec![1, 2],
                shift: [0.824, 0.0, -0.412],
                cartesian: true,
            },
        )
        .unwrap();
        assert_eq!(moved.sites[0], big.sites[0]);
        for index in [1, 2] {
            let (p, q) = (
                big.lattice.cartesian(big.sites[index].fractional),
                moved.lattice.cartesian(moved.sites[index].fractional),
            );
            assert!(distance([p[0] + 0.824, p[1], p[2] - 0.412], q) < 1e-12);
        }
        let by_cell = apply(
            &big,
            &Operation::TranslateSites {
                indices: vec![1, 2],
                shift: [0.1, 0.0, -0.1],
                cartesian: false,
            },
        )
        .unwrap();
        for index in [1, 2] {
            for d in 0..3 {
                assert!((by_cell.sites[index].fractional[d] - moved.sites[index].fractional[d]).abs() < 1e-12);
            }
        }

        let changed = apply(
            &big,
            &Operation::SetElements {
                indices: vec![0, 3],
                element: "rb".into(),
            },
        )
        .unwrap();
        assert_eq!(
            changed.sites.iter().map(|x| x.element.as_str()).collect::<Vec<_>>(),
            ["Rb", big.sites[1].element.as_str(), big.sites[2].element.as_str(), "Rb"]
        );
        assert!(apply(
            &big,
            &Operation::SetElements {
                indices: vec![0],
                element: "Xx".into()
            }
        )
        .is_err());
    }

    #[test]
    fn layers_are_found_along_each_axis_and_across_the_face() {
        // four layers along c: 0 (two atoms, one of them just below the top face), 0.25, 0.5, 0.75
        let mut s = start();
        s.lattice.vectors[2] = [0.0, 0.0, 8.0];
        s.sites = [0.001, 0.25, 0.5, 0.75, 0.9995, 0.2501]
            .iter()
            .enumerate()
            .map(|(n, z)| Site {
                label: format!("X{n}"),
                element: "Si".into(),
                fractional: [0.1 * n as f64, 0.0, *z],
            })
            .collect();
        let found = layers(&s, 2, 0.05).unwrap();
        assert!((found.spacing - 8.0).abs() < 1e-12);
        let sites: Vec<Vec<usize>> = found.layers.iter().map(|l| l.sites.clone()).collect();
        assert_eq!(sites, [vec![0, 4], vec![1, 5], vec![2], vec![3]]);
        assert!(
            (found.layers[0].height - 0.002).abs() < 1e-9,
            "{}",
            found.layers[0].height
        );
        assert!((found.layers[1].height - 2.0004).abs() < 1e-9);
        // without tolerance every different height is a layer
        assert_eq!(layers(&s, 2, 0.0).unwrap().layers.len(), 6);
        // along a every atom has its own height
        assert_eq!(layers(&s, 0, 0.05).unwrap().layers.len(), 6);
        // in an oblique cell the height is measured along the normal of the face
        let tilted = layers(&oblique(), 2, 0.05).unwrap();
        assert!((tilted.spacing - 6.0).abs() < 1e-12);
        assert!((tilted.layers[0].height - 1.5).abs() < 1e-12 && (tilted.layers[1].height - 4.5).abs() < 1e-12);
        assert!(layers(&s, 3, 0.05).is_err());
        assert!(layers(&s, 2, -1.0).is_err());
        // every atom is in exactly one layer
        let mut all: Vec<usize> = found.layers.iter().flat_map(|l| l.sites.clone()).collect();
        all.sort_unstable();
        assert_eq!(all, (0..6).collect::<Vec<_>>());
    }

    #[test]
    fn operations_are_read_from_json() {
        let op: Operation =
            serde_json::from_str(r#"{"type":"add_vacuum","thickness":[0,0,12.5],"centre":true}"#).unwrap();
        assert_eq!(
            op,
            Operation::AddVacuum {
                thickness: [0.0, 0.0, 12.5],
                centre: true
            }
        );
        assert!(serde_json::from_str::<Operation>(r#"{"type":"remove_sites","indices":[0,2]}"#).is_ok());

        let op: Operation = serde_json::from_str(
            r#"{"type":"set_cell_parameters","cell":{"a":3,"b":3,"c":5,"alpha":90,"beta":90,"gamma":120}}"#,
        )
        .unwrap();
        let s = apply(&start(), &op).unwrap();
        assert_eq!(s.lattice.vectors[1][0], -1.5);
        assert!(serde_json::from_str::<Operation>(r#"{"type":"wrap"}"#).is_ok());
    }
}
