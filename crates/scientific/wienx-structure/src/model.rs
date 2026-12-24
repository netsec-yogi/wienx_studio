//! The structure data model.

use crate::Matrix3;
use serde::{Deserialize, Serialize};

/// Lattice vectors.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Lattice {
    /// Rows are the vectors a, b, c in Cartesian ångström.
    pub vectors: Matrix3,
}

/// One atom of the cell.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Site {
    /// Name of the site, free text.
    pub label: String,
    /// Element symbol, for example `Si`.
    pub element: String,
    /// Coordinates in units of the lattice vectors.
    pub fractional: [f64; 3],
}

/// A periodic cell with its atoms.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Structure {
    /// Name of the structure.
    pub name: String,
    /// Lattice.
    pub lattice: Lattice,
    /// Atoms.
    pub sites: Vec<Site>,
}

impl Lattice {
    /// Triple product a · (b × c), Å³. Negative for a left-handed set.
    pub fn signed_volume(&self) -> f64 {
        let [a, b, c] = self.vectors;
        a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])
    }

    /// Lengths of a, b, c.
    pub fn lengths(&self) -> [f64; 3] {
        self.vectors.map(|v| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt())
    }

    /// Metric tensor `G[i][j] = a_i · a_j`.
    pub fn metric(&self) -> Matrix3 {
        let v = &self.vectors;
        std::array::from_fn(|i| std::array::from_fn(|j| v[i][0] * v[j][0] + v[i][1] * v[j][1] + v[i][2] * v[j][2]))
    }

    /// Cartesian coordinates of a fractional point or difference.
    pub fn cartesian(&self, f: [f64; 3]) -> [f64; 3] {
        let v = &self.vectors;
        std::array::from_fn(|j| f[0] * v[0][j] + f[1] * v[1][j] + f[2] * v[2][j])
    }

    /// Fractional coordinates of a Cartesian point, or `None` for a singular lattice.
    pub fn fractional(&self, x: [f64; 3]) -> Option<[f64; 3]> {
        let det = self.signed_volume();
        if det == 0.0 || !det.is_finite() {
            return None;
        }
        let [a, b, c] = self.vectors;
        let cross = |u: [f64; 3], v: [f64; 3]| {
            [
                u[1] * v[2] - u[2] * v[1],
                u[2] * v[0] - u[0] * v[2],
                u[0] * v[1] - u[1] * v[0],
            ]
        };
        let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        Some([
            dot(x, cross(b, c)) / det,
            dot(x, cross(c, a)) / det,
            dot(x, cross(a, b)) / det,
        ])
    }

    /// Length of the shortest periodic image of the fractional difference `d`.
    ///
    /// Each component is first brought into [-½, ½) and the 27 neighbouring images are compared,
    /// which finds the shortest image unless the cell is extremely oblique.
    pub fn shortest_image(&self, d: [f64; 3]) -> f64 {
        let w = d.map(|x| x - x.round());
        let mut best = f64::INFINITY;
        for i in -1..=1 {
            for j in -1..=1 {
                for k in -1..=1 {
                    let x = self.cartesian([w[0] + f64::from(i), w[1] + f64::from(j), w[2] + f64::from(k)]);
                    best = best.min(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
                }
            }
        }
        best.sqrt()
    }
}
