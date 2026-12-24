//! In-memory crystal structure.

use wien2k_core::{Error, Result};
use wien2k_math::mesh::RadialMesh;

/// One set of symmetry-equivalent atoms.
#[derive(Debug, Clone, PartialEq)]
pub struct Site {
    /// Atom number as written in the file. Negative means the site symmetry is not cubic.
    pub index: i32,
    /// Fractional positions of all equivalent atoms.
    pub positions: Vec<[f64; 3]>,
    /// WIEN2k `ISPLIT` flag controlling the partial-charge decomposition.
    pub isplit: i32,
    /// Atom name, 10 characters at most.
    pub name: String,
    /// Number of radial mesh points.
    pub mesh_points: usize,
    /// First radial mesh point, bohr.
    pub r0: f64,
    /// Muffin-tin radius, bohr.
    pub rmt: f64,
    /// Nuclear charge.
    pub z: f64,
    /// Local rotation matrix, one inner array per line of the file.
    pub local_rotation: [[f64; 3]; 3],
}

impl Site {
    /// Radial mesh of the sphere.
    pub fn mesh(&self) -> Option<RadialMesh> {
        RadialMesh::new(self.r0, self.rmt, self.mesh_points)
    }
}

/// Space-group operation in lattice coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct SymmetryOperation {
    /// Integer rotation, one inner array per line of the file.
    pub rotation: [[i32; 3]; 3],
    /// Fractional translation.
    pub translation: [f64; 3],
}

/// Contents of a `case.struct` file.
#[derive(Debug, Clone, PartialEq)]
pub struct Structure {
    /// Title line.
    pub title: String,
    /// Lattice symbol: `P` (or `S`), `F`, `B`, `H` (or `HEX`), `R`, `CXY`, `CXZ`, `CYZ`.
    pub lattice: String,
    /// Space-group text after the atom count, if any.
    pub space_group: String,
    /// Text after `MODE OF CALC=`; starts with `RELA` or `NREL`.
    pub mode: String,
    /// Lattice constants, bohr. WIEN2k ignores `unit=` in the mode line; so does this reader.
    pub lengths: [f64; 3],
    /// Lattice angles, degrees.
    pub angles: [f64; 3],
    /// Inequivalent atoms.
    pub sites: Vec<Site>,
    /// Symmetry operations. Empty before `symmetry` has run.
    pub operations: Vec<SymmetryOperation>,
}

impl Structure {
    /// Atoms in the unit cell as described by the file.
    pub fn atom_count(&self) -> usize {
        self.sites.iter().map(|s| s.positions.len()).sum()
    }

    /// True if the operations include the inversion, which lets WIEN2k use real matrices.
    ///
    /// The translation must vanish for that, so it must be zero here.
    pub fn has_inversion(&self) -> bool {
        self.operations
            .iter()
            .any(|o| o.rotation == [[-1, 0, 0], [0, -1, 0], [0, 0, -1]] && o.translation.iter().all(|t| t.abs() < 1e-5))
    }

    /// Checks values that would make later steps meaningless.
    ///
    /// # Errors
    /// Describes the first problem found.
    pub fn validate(&self) -> Result<()> {
        let fail = |m: String| Err(Error::Invalid(m));
        if !matches!(
            self.lattice.as_str(),
            "P" | "S" | "F" | "B" | "H" | "HEX" | "R" | "CXY" | "CXZ" | "CYZ"
        ) {
            return fail(format!("unknown lattice type '{}'", self.lattice));
        }
        if self.lengths.iter().any(|&a| a <= 0.0 || a.is_nan()) {
            return fail(format!("lattice constants must be positive, got {:?}", self.lengths));
        }
        let [ca, cb, cg] = self.angles.map(|a| a.to_radians().cos());
        if self.angles.iter().any(|&a| a <= 0.0 || a >= 180.0 || a.is_nan())
            || 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg <= 0.0
        {
            return fail(format!("angles {:?} do not form a cell", self.angles));
        }
        if self.sites.is_empty() {
            return fail("no atoms".into());
        }
        for (i, s) in self.sites.iter().enumerate() {
            let who = format!("atom {} ({})", i + 1, s.name);
            if s.positions.is_empty() {
                return fail(format!("{who}: multiplicity is zero"));
            }
            if s.mesh().is_none() {
                return fail(format!(
                    "{who}: need 0 < R0 < RMT and at least 2 mesh points, got R0={}, RMT={}, NPT={}",
                    s.r0, s.rmt, s.mesh_points
                ));
            }
            if s.z < 0.0 || s.z.is_nan() {
                return fail(format!("{who}: nuclear charge is {}", s.z));
            }
        }
        for (i, o) in self.operations.iter().enumerate() {
            let [a, b, c] = o.rotation;
            let det = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0]);
            if det.abs() != 1 {
                return fail(format!("symmetry operation {} has determinant {det}", i + 1));
            }
        }
        Ok(())
    }
}
