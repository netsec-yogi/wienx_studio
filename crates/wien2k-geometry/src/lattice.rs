//! Bravais lattices in the axis convention of WIEN2k (`dirlat.f`).

use wien2k_core::{Error, Result};
use wien2k_crystal::Structure;

/// 3×3 matrix, one inner array per row.
pub type Matrix3 = [[f64; 3]; 3];

/// Matrix product `a b`.
pub fn mul(a: &Matrix3, b: &Matrix3) -> Matrix3 {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j]))
}

/// Matrix times column vector.
pub fn apply(a: &Matrix3, v: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i][0] * v[0] + a[i][1] * v[1] + a[i][2] * v[2])
}

/// Transposed matrix.
pub fn transpose(a: &Matrix3) -> Matrix3 {
    std::array::from_fn(|i| std::array::from_fn(|j| a[j][i]))
}

/// Dual basis: row `i` of the result times row `j` of `a` is `δij`. No factor `2π`.
///
/// `a` must be regular, which holds for every [`Lattice`].
pub fn dual(a: &Matrix3) -> Matrix3 {
    let cross = |u: [f64; 3], v: [f64; 3]| {
        [
            u[1] * v[2] - v[1] * u[2],
            u[2] * v[0] - v[2] * u[0],
            u[0] * v[1] - v[0] * u[1],
        ]
    };
    let mut d = [cross(a[1], a[2]), cross(a[2], a[0]), cross(a[0], a[1])];
    for (row, r) in d.iter_mut().zip(a) {
        let scale = 1.0 / (r[0] * row[0] + r[1] * row[1] + r[2] * row[2]);
        row.iter_mut().for_each(|x| *x *= scale);
    }
    d
}

/// Bravais lattice type, named by the letter in `case.struct`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    /// `P` (also `S`): primitive, any angles.
    Primitive,
    /// `F`: face centred.
    FaceCentred,
    /// `B`: body centred.
    BodyCentred,
    /// `CXY`: base centred in the xy plane.
    BaseXy,
    /// `CXZ`: base centred in the xz plane; `γ` may differ from 90°.
    BaseXz,
    /// `CYZ`: base centred in the yz plane.
    BaseYz,
    /// `H`: hexagonal, `γ` = 120°.
    Hexagonal,
    /// `R`: rhombohedral, lattice constants of the hexagonal cell.
    Rhombohedral,
}

/// Lattice with its real-space metric.
///
/// Atomic positions refer to the conventional cell, except for `R`, where they refer to the
/// primitive rhombohedral vectors.
#[derive(Debug, Clone, PartialEq)]
pub struct Lattice {
    /// Lattice type.
    pub kind: Kind,
    /// Lattice constants, bohr.
    pub lengths: [f64; 3],
    /// Angles in degrees, exactly 90 where the cell is rectangular.
    pub angles: [f64; 3],
    /// Bravais matrix: row `i` is primitive vector `i`, column `j` in units of `lengths[j]` for
    /// rectangular cells. For other cells it is the matrix of `dirlat.f`.
    pub bravais: Matrix3,
    /// True if positions are plain Cartesian coordinates in units of the lattice constants.
    pub orthogonal: bool,
}

const HALF: f64 = 0.5;

impl Lattice {
    /// Lattice of a structure.
    ///
    /// # Errors
    /// If the angles contradict the lattice type. WIEN2k silently ignores such angles.
    pub fn new(s: &Structure) -> Result<Self> {
        s.validate()?;
        let kind = match s.lattice.as_str() {
            "F" => Kind::FaceCentred,
            "B" => Kind::BodyCentred,
            "CXY" => Kind::BaseXy,
            "CXZ" => Kind::BaseXz,
            "CYZ" => Kind::BaseYz,
            "H" | "HEX" => Kind::Hexagonal,
            "R" => Kind::Rhombohedral,
            _ => Kind::Primitive,
        };
        let angles = s.angles.map(|a| if (a - 90.0).abs() < 1e-5 { 90.0 } else { a });
        let allowed = match kind {
            Kind::Primitive => true,
            Kind::BaseXz => angles[0] == 90.0 && angles[1] == 90.0,
            Kind::Hexagonal | Kind::Rhombohedral => {
                angles[0] == 90.0 && angles[1] == 90.0 && (angles[2] == 90.0 || (angles[2] - 120.0).abs() < 1e-4)
            }
            _ => angles == [90.0; 3],
        };
        if !allowed {
            return Err(Error::Invalid(format!(
                "lattice type {} cannot have angles {:?}",
                s.lattice, s.angles
            )));
        }
        if matches!(kind, Kind::Hexagonal | Kind::Rhombohedral) && (s.lengths[0] - s.lengths[1]).abs() > 1e-5 {
            return Err(Error::Invalid(format!(
                "lattice type {} needs a = b, got {} and {}",
                s.lattice, s.lengths[0], s.lengths[1]
            )));
        }
        Ok(Self::build(kind, s.lengths, angles, std::f64::consts::PI))
    }

    /// Same lattice, with angles converted using a given value of π.
    ///
    /// Only for reproducing programs that use a rounded π; see `kgen`.
    pub fn with_pi(&self, pi: f64) -> Self {
        Self::build(self.kind, self.lengths, self.angles, pi)
    }

    fn build(kind: Kind, lengths: [f64; 3], angles: [f64; 3], pi: f64) -> Self {
        let [alpha, beta, gamma] = angles.map(|a| a * pi / 180.0);
        let mut orthogonal = true;
        let h = HALF;
        let bravais = match kind {
            Kind::Primitive => {
                // Rectangular cells keep off-diagonal terms of 1e-17, as in dirlat.f, so that
                // neighbours at equal distance are listed in the same order.
                orthogonal = angles == [90.0; 3];
                let g = ((gamma.cos() - alpha.cos() * beta.cos()) / alpha.sin() / beta.sin()).acos();
                [
                    [g.sin() * beta.sin(), g.cos() * beta.sin(), beta.cos()],
                    [0.0, alpha.sin(), alpha.cos()],
                    [0.0, 0.0, 1.0],
                ]
            }
            Kind::BodyCentred => [[-h, h, h], [h, -h, h], [h, h, -h]],
            Kind::FaceCentred => [[0.0, h, h], [h, 0.0, h], [h, h, 0.0]],
            Kind::BaseXy => [[h, -h, 0.0], [h, h, 0.0], [0.0, 0.0, 1.0]],
            Kind::BaseXz if angles[2] == 90.0 => [[h, 0.0, -h], [0.0, 1.0, 0.0], [h, 0.0, h]],
            Kind::BaseXz => {
                orthogonal = false;
                let (s, c) = (h * gamma.sin(), h * gamma.cos());
                [[s, c, -h], [0.0, 1.0, 0.0], [s, c, h]]
            }
            Kind::BaseYz => [[1.0, 0.0, 0.0], [0.0, h, h], [0.0, -h, h]],
            Kind::Hexagonal => {
                orthogonal = false;
                [[3f64.sqrt() / 2.0, -h, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
            }
            Kind::Rhombohedral => {
                orthogonal = false;
                let (s, t) = (h / 3f64.sqrt(), 1.0 / 3.0);
                [[s, -h, t], [s, h, t], [-1.0 / 3f64.sqrt(), 0.0, t]]
            }
        };
        Self {
            kind,
            lengths,
            angles,
            bravais,
            orthogonal,
        }
    }

    /// Position or difference vector in units of the lattice constants along x, y, z.
    ///
    /// The operation order follows `nn.f`, so distances agree to the last bit.
    pub fn scaled_cartesian(&self, p: [f64; 3]) -> [f64; 3] {
        let (a, b) = (&self.lengths, &self.bravais);
        if self.orthogonal {
            return p;
        }
        match self.kind {
            Kind::Rhombohedral => std::array::from_fn(|j| p[0] * b[0][j] + p[1] * b[1][j] + p[2] * b[2][j]),
            Kind::BaseXz => {
                let gamma = self.angles[2] / 180.0 * std::f64::consts::PI;
                [
                    p[0] * gamma.sin(),
                    (p[0] * gamma.cos() * a[0] + p[1] * a[1]) / a[1],
                    p[2],
                ]
            }
            _ => std::array::from_fn(|j| (p[0] * b[0][j] * a[0] + p[1] * b[1][j] * a[1] + p[2] * b[2][j] * a[2]) / a[j]),
        }
    }

    /// Position or difference vector in Cartesian coordinates, bohr.
    pub fn cartesian(&self, p: [f64; 3]) -> [f64; 3] {
        let d = self.scaled_cartesian(p);
        std::array::from_fn(|j| d[j] * self.lengths[j])
    }

    /// Unit vectors of the position coordinates in Cartesian coordinates, one per row, bohr.
    pub fn coordinate_vectors(&self) -> Matrix3 {
        [
            self.cartesian([1.0, 0.0, 0.0]),
            self.cartesian([0.0, 1.0, 0.0]),
            self.cartesian([0.0, 0.0, 1.0]),
        ]
    }

    /// Primitive translation `n` in position coordinates.
    pub fn translation(&self, n: [i32; 3]) -> [f64; 3] {
        let n = n.map(f64::from);
        if self.orthogonal {
            let b = &self.bravais;
            std::array::from_fn(|j| n[0] * b[0][j] + n[1] * b[1][j] + n[2] * b[2][j])
        } else if self.kind == Kind::BaseXz {
            [n[0] * HALF + n[2] * HALF, n[1], -n[0] * HALF + n[2] * HALF]
        } else {
            n
        }
    }

    /// Primitive vectors in Cartesian coordinates, one per row, bohr.
    pub fn primitive_vectors(&self) -> Matrix3 {
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]].map(|n| self.cartesian(self.translation(n)))
    }
}
