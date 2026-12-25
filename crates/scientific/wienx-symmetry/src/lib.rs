//! Space group of a crystal, site symmetries, local axes and lattice harmonics (program `symmetry`).

pub mod point_group;
pub mod report;
pub mod site_operations;
pub mod space_group;

use point_group::SiteSymmetry;
use space_group::SpaceGroup;
use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_geometry::Lattice;

/// Result of the symmetry analysis.
#[derive(Debug, Clone, PartialEq)]
pub struct Analysis {
    /// Operations of the whole crystal.
    pub space_group: SpaceGroup,
    /// Symmetry of the first atom of every site.
    pub sites: Vec<SiteSymmetry>,
    /// Structure with positions moved into the cell, and with ISPLIT, local rotation matrices, signs
    /// of the atom numbers and operations filled in. Operations already present are kept.
    pub structure: Structure,
    /// Recommended cut-off for the density in the interstitial region (`GMAX`).
    pub gmax: f64,
}

impl Analysis {
    /// Sites where multiplicity times order of the site symmetry differs from the order of the
    /// space group: (site, multiplicity, site order). Then atoms are grouped wrongly, or the
    /// symmetry axes do not lie along the axes WIEN2k expects.
    pub fn inconsistent_sites(&self) -> Vec<(usize, usize, usize)> {
        let order = self.space_group.operations.len();
        (self.structure.sites.iter().zip(&self.sites).enumerate())
            .map(|(i, (s, g))| (i, s.positions.len(), g.operations.len()))
            .filter(|(_, mult, site)| mult * site != order)
            .collect()
    }
}

/// Moves a coordinate into the unit cell, as `symmetry` does.
fn into_cell(x: f64, upper: f64) -> f64 {
    let x = if x >= upper { x - 1.0 } else { x };
    if x < 0.0 {
        x + 1.0
    } else {
        x
    }
}

/// Analyses the symmetry of a structure.
///
/// # Errors
/// If the structure is invalid or a site symmetry is not one of the crystallographic point groups.
pub fn analyse(s: &Structure) -> Result<Analysis> {
    // As latsym.f, rstruc.f and symmetry.f: an angle closer than 0.00001 degrees to a right angle is a right
    // angle, in the analysis and in the struct file written (sgroup writes cubic cells with 90.000003).
    let mut right = s.clone();
    for angle in &mut right.angles {
        if (*angle - 90.0).abs() < 0.00001 {
            *angle = 90.0;
        }
    }
    let s = &right;
    let lattice = Lattice::new(s)?;
    let space_group = SpaceGroup::find(s, &lattice);
    let mut structure = s.clone();
    let mut sites = Vec::with_capacity(s.sites.len());
    for (i, site) in structure.sites.iter_mut().enumerate() {
        for p in &mut site.positions {
            *p = [into_cell(p[0], 1.0), into_cell(p[1], 1.0), into_cell(p[2], 0.999999999)];
        }
        let operations = site_operations::find(s, &lattice, i);
        let symmetry = SiteSymmetry::classify(operations, &lattice)
            .map_err(|e| Error::Invalid(format!("atom {} ({}): {e}", i + 1, site.name)))?;
        let number = i as i32 + 1;
        site.index = if symmetry.group.is_cubic() { number } else { -number };
        site.isplit = symmetry.isplit;
        site.local_rotation = symmetry.local_rotation;
        sites.push(symmetry);
    }
    if structure.operations.is_empty() {
        structure.operations = space_group.operations.clone();
    }
    let gmax = s.sites.iter().fold(12.0, |g: f64, t| match t {
        t if t.name.trim_end() == "H" && t.rmt < 0.7 => g.max(20.0),
        t if t.rmt < 1.21 => g.max(16.0),
        _ => g,
    });
    Ok(Analysis {
        space_group,
        sites,
        structure,
        gmax,
    })
}
