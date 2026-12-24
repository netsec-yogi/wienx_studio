//! Cell parameters and their relation to lattice vectors.

use crate::{Error, Lattice, Matrix3, Result};
use serde::{Deserialize, Serialize};

/// Lengths (Å) and angles (degrees) of a cell. `alpha` is the angle between b and c, `beta`
/// between a and c, `gamma` between a and b.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[allow(missing_docs)]
pub struct CellParameters {
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub alpha: f64,
    pub beta: f64,
    pub gamma: f64,
}

impl CellParameters {
    /// Parameters of a lattice. Angles of zero-length vectors are reported as NaN.
    pub fn of(lattice: &Lattice) -> Self {
        let g = lattice.metric();
        let [a, b, c] = lattice.lengths();
        let angle = |dot: f64, p: f64, q: f64| (dot / (p * q)).clamp(-1.0, 1.0).acos().to_degrees();
        Self {
            a,
            b,
            c,
            alpha: angle(g[1][2], b, c),
            beta: angle(g[0][2], a, c),
            gamma: angle(g[0][1], a, b),
        }
    }

    /// Lattice vectors in the standard orientation: a along x, b in the xy plane, c with positive z.
    ///
    /// # Errors
    /// If a length is not positive or the angles cannot form a cell.
    pub fn vectors(&self) -> Result<Matrix3> {
        let p = [self.a, self.b, self.c, self.alpha, self.beta, self.gamma];
        if p.iter().any(|x| !x.is_finite()) || p[..3].iter().any(|&x| x <= 0.0) {
            return Err(Error::Edit("cell lengths must be positive, finite numbers".into()));
        }
        if p[3..].iter().any(|&x| x <= 0.0 || x >= 180.0) {
            return Err(Error::Edit("cell angles must lie between 0 and 180 degrees".into()));
        }
        // Exact values for the common right and hexagonal angles keep cells free of rounding noise.
        let cos = |deg: f64| {
            if deg == 90.0 {
                0.0
            } else if deg == 60.0 {
                0.5
            } else if deg == 120.0 {
                -0.5
            } else {
                deg.to_radians().cos()
            }
        };
        let (ca, cb, cg) = (cos(self.alpha), cos(self.beta), cos(self.gamma));
        let sg = (1.0 - cg * cg).sqrt();
        let cx = cb;
        let cy = (ca - cb * cg) / sg;
        let cz2 = 1.0 - cx * cx - cy * cy;
        if cz2 <= 1e-12 {
            return Err(Error::Edit(format!(
                "angles {}, {}, {} degrees do not form a three-dimensional cell",
                self.alpha, self.beta, self.gamma
            )));
        }
        Ok([
            [self.a, 0.0, 0.0],
            [self.b * cg, self.b * sg, 0.0],
            [self.c * cx, self.c * cy, self.c * cz2.sqrt()],
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parameters_survive_a_round_trip() {
        for p in [
            [5.43, 5.43, 5.43, 90.0, 90.0, 90.0],
            [3.2, 3.2, 5.2, 90.0, 90.0, 120.0],
            [4.1, 5.2, 6.3, 71.0, 83.0, 102.5],
        ] {
            let c = CellParameters {
                a: p[0],
                b: p[1],
                c: p[2],
                alpha: p[3],
                beta: p[4],
                gamma: p[5],
            };
            let back = CellParameters::of(&Lattice {
                vectors: c.vectors().unwrap(),
            });
            for (x, y) in [back.a, back.b, back.c, back.alpha, back.beta, back.gamma]
                .iter()
                .zip(p)
            {
                assert!((x - y).abs() < 1e-12, "{x} {y}");
            }
        }
    }

    #[test]
    fn impossible_angles_are_refused() {
        let c = CellParameters {
            a: 1.0,
            b: 1.0,
            c: 1.0,
            alpha: 30.0,
            beta: 30.0,
            gamma: 120.0,
        };
        assert!(c.vectors().is_err());
        assert!(CellParameters { a: 0.0, ..c }.vectors().is_err());
    }
}
