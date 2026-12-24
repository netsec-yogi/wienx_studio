//! The crystal as `lapw0` holds it after `readstruct` and `latgen`.

use crate::lattice::Lattice;
use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_density::stars::Operation;

/// Largest number of radial mesh points (`NRAD`).
pub const NRAD: usize = 881;

/// One inequivalent atom.
#[derive(Debug, Clone, PartialEq)]
pub struct Atom {
    /// Name from the struct file.
    pub name: String,
    /// True if the site has cubic point symmetry (positive atom number in the struct file).
    pub cubic: bool,
    /// Index of its first equivalent atom in [`System::positions`].
    pub first: usize,
    /// Number of equivalent atoms.
    pub multiplicity: usize,
    /// Mesh points inside the sphere.
    pub points: usize,
    /// First mesh point, bohr.
    pub r0: f64,
    /// Logarithmic step.
    pub dx: f64,
    /// Sphere radius: the last mesh point, bohr.
    pub rmt: f64,
    /// Nuclear charge.
    pub z: f64,
    /// Local rotation matrix, `[i][j]` as `ROTLOC(i,j)`.
    pub rotation: [[f64; 3]; 3],
}

impl Atom {
    /// The radial mesh.
    pub fn mesh(&self) -> Vec<f64> {
        (0..self.points).map(|j| self.r0 * (self.dx * j as f64).exp()).collect()
    }
}

/// Lattice, atoms and symmetry.
#[derive(Debug, Clone, PartialEq)]
pub struct System {
    /// Lattice.
    pub lattice: Lattice,
    /// Inequivalent atoms.
    pub atoms: Vec<Atom>,
    /// Positions of all atoms in fractions of the conventional cell.
    pub positions: Vec<[f64; 3]>,
    /// Symmetry operations.
    pub operations: Vec<Operation>,
    /// True if the inversion at the origin is one of them (`haveinversion`).
    pub inversion: bool,
}

impl System {
    /// From a struct file.
    ///
    /// # Errors
    /// If the lattice type is unknown, a radial mesh cannot be used or there are no symmetry operations.
    pub fn new(structure: &Structure) -> Result<Self> {
        let lattice = Lattice::new(&structure.lattice, structure.lengths, structure.angles)?;
        let (mut atoms, mut positions) = (Vec::new(), Vec::new());
        for site in &structure.sites {
            let points = site.mesh_points;
            if !(8..=NRAD).contains(&points) || !(site.r0 > 0.0 && site.rmt > site.r0) || site.positions.is_empty() {
                return Err(Error::Invalid(format!(
                    "atom {}: radial mesh with {points} points from {} to {} cannot be used",
                    site.name, site.r0, site.rmt
                )));
            }
            let dx = (site.rmt / site.r0).ln() / (points - 1) as f64;
            let mut rotation = [[0.0; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    rotation[i][j] = site.local_rotation[j][i];
                }
            }
            wienx_density::files::snap(&mut rotation);
            atoms.push(Atom {
                name: site.name.clone(),
                cubic: site.index > 0,
                first: positions.len(),
                multiplicity: site.positions.len(),
                points,
                r0: site.r0,
                dx,
                rmt: site.r0 * (dx * (points - 1) as f64).exp(),
                z: site.z,
                rotation,
            });
            positions.extend(site.positions.iter().copied());
        }
        let operations: Vec<Operation> = structure
            .operations
            .iter()
            .map(|op| {
                let mut rotation = [[0; 3]; 3];
                for j in 0..3 {
                    for l in 0..3 {
                        rotation[j][l] = op.rotation[l][j];
                    }
                }
                Operation {
                    rotation,
                    translation: op.translation,
                }
            })
            .collect();
        if operations.is_empty() {
            return Err(Error::Invalid("the struct file lists no symmetry operations".into()));
        }
        let inversion = operations.iter().any(|op| {
            op.rotation == [[-1, 0, 0], [0, -1, 0], [0, 0, -1]] && op.translation.iter().all(|t| t.abs() < 1e-5)
        });
        Ok(Self {
            lattice,
            atoms,
            positions,
            operations,
            inversion,
        })
    }
}
