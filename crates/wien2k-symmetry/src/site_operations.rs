//! Point operations in the order WIEN2k numbers them (`symop.f`), and the search for those that
//! leave a site unchanged.

use wien2k_crystal::Structure;
use wien2k_geometry::lattice::{apply, dual, mul, transpose, Kind, Matrix3};
use wien2k_geometry::Lattice;

/// Largest Cartesian deviation of a mapped atom, bohr.
const TOLERANCE: f64 = 1e-4;

/// Name and image of the point `x,y,z`. Cartesian axes; for cubic and lower lattices.
const CUBIC: [(&str, &str); 48] = [
    ("1", "x,y,z"),
    ("-1", "-x,-y,-z"),
    ("2 || x", "x,-y,-z"),
    ("2 || y", "-x,y,-z"),
    ("2 || z", "-x,-y,z"),
    ("m n z", "x,y,-z"),
    ("m n y", "x,-y,z"),
    ("m n x", "-x,y,z"),
    ("4 || x", "x,z,-y"),
    ("4 || y", "-z,y,x"),
    ("4 || z", "y,-x,z"),
    ("m n 110", "-y,-x,z"),
    ("m n -110", "y,x,z"),
    ("m n 101", "-z,y,-x"),
    ("m n 011", "x,-z,-y"),
    ("m n -101", "z,y,x"),
    ("m n 0-11", "x,z,y"),
    ("2 || 110", "y,x,-z"),
    ("2 || -110", "-y,-x,-z"),
    ("2 || 101", "z,-y,x"),
    ("2 || 011", "-x,z,y"),
    ("2 || -101", "-z,-y,-x"),
    ("2 || 0-11", "-x,-z,-y"),
    ("3 || 111", "z,x,y"),
    ("3 || 11-1", "-z,x,-y"),
    ("3 || -111", "-z,-x,y"),
    ("3 || 1-11", "z,-x,-y"),
    ("S6 || 111", "-z,-x,-y"),
    ("S6 || -1-11", "z,-x,y"),
    ("S6 || 1-1-1", "z,x,-y"),
    ("S6 || 1-11", "-z,x,y"),
    ("S4 || x", "-x,z,-y"),
    ("S4 || y", "-z,-y,x"),
    ("S4 || z", "y,-x,-z"),
    ("4 || x", "x,-z,y"),
    ("4 || y", "z,y,-x"),
    ("4 || z", "-y,x,z"),
    ("3 || 111", "y,z,x"),
    ("3 || 11-1", "y,-z,-x"),
    ("3 || -111", "-y,z,-x"),
    ("3 || 1-11", "-y,-z,x"),
    ("S6 || 111", "-y,-z,-x"),
    ("S6 || -1-11", "-y,z,x"),
    ("S6 || 1-1-1", "y,-z,x"),
    ("S6 || 1-11", "y,z,-x"),
    ("S4 || x", "-x,-z,y"),
    ("S4 || y", "z,-y,-x"),
    ("S4 || z", "-y,x,-z"),
];

/// The same in hexagonal coordinates (γ = 120°); for hexagonal and rhombohedral lattices.
const HEXAGONAL: [(&str, &str); 24] = [
    ("1", "x,y,z"),
    ("-1", "-x,-y,-z"),
    ("2 || z", "-x,-y,z"),
    ("2 || 120", "-x+y,y,-z"),
    ("2 || 210", "x,x-y,-z"),
    ("2 || 1-10", "-y,-x,-z"),
    ("2 || 100", "x-y,-y,-z"),
    ("2 || 010", "-x,-x+y,-z"),
    ("2 || 110", "y,x,-z"),
    ("6 || z", "x-y,x,z"),
    ("6 || -z", "y,-x+y,z"),
    ("S6 (-3) || z", "x-y,x,-z"),
    ("S6 (-3) || -z", "y,-x+y,-z"),
    ("m (s-h) n z", "x,y,-z"),
    ("m (s-d) n 120", "x-y,-y,z"),
    ("m (s-d) n 210", "-x,-x+y,z"),
    ("m (s-d) n 1-10", "y,x,z"),
    ("m (s-v) n 100", "-x+y,y,z"),
    ("m (s-v) n 010", "x,x-y,z"),
    ("m (s-v) n 110", "-y,-x,z"),
    ("3 || z", "-y,x-y,z"),
    ("3 || -z", "-x+y,-x,z"),
    ("S3 (-6) || z", "-y,x-y,-z"),
    ("S3 (-6) || -z", "-x+y,-x,-z"),
];

/// Point operation from WIEN2k's list.
#[derive(Debug, Clone, PartialEq)]
pub struct SiteOperation {
    /// Number in the list, from 1. The hexagonal list is separate from the cubic one.
    pub number: usize,
    /// WIEN2k's name.
    pub name: &'static str,
    /// Orthogonal matrix acting on Cartesian column vectors.
    pub rotation: Matrix3,
}

/// Matrix of a coordinate triplet such as `-x+y,y,-z`.
fn matrix(triplet: &str) -> Matrix3 {
    let mut m = [[0.0; 3]; 3];
    for (row, expression) in m.iter_mut().zip(triplet.split(',')) {
        let mut sign = 1.0;
        for c in expression.bytes() {
            match c {
                b'+' => sign = 1.0,
                b'-' => sign = -1.0,
                c => row[usize::from(c - b'x')] = sign,
            }
        }
    }
    m
}

/// True if the lattice uses the hexagonal list.
pub fn is_hexagonal(lattice: &Lattice) -> bool {
    matches!(lattice.kind, Kind::Hexagonal | Kind::Rhombohedral)
}

/// All operations WIEN2k tries for this lattice.
pub fn candidates(lattice: &Lattice) -> Vec<SiteOperation> {
    let hexagonal = is_hexagonal(lattice);
    let table: &[(&str, &str)] = if hexagonal { &HEXAGONAL } else { &CUBIC };
    // Hexagonal unit vectors as columns.
    let axes = transpose(&[[3f64.sqrt() / 2.0, -0.5, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
    let inverse = dual(&transpose(&axes));
    table
        .iter()
        .enumerate()
        .map(|(i, (name, triplet))| {
            let m = matrix(triplet);
            SiteOperation {
                number: i + 1,
                name,
                rotation: if hexagonal { mul(&mul(&axes, &m), &inverse) } else { m },
            }
        })
        .collect()
}

/// Operations that leave the crystal unchanged when applied about the first atom of a site.
pub fn find(s: &Structure, lattice: &Lattice, site: usize) -> Vec<SiteOperation> {
    let primitive = lattice.primitive_vectors();
    let reciprocal = dual(&primitive);
    let to_cartesian = transpose(&primitive);
    let centre = lattice.cartesian(s.sites[site].positions[0]);
    let around: Vec<Vec<[f64; 3]>> = (s.sites.iter())
        .map(|t| {
            let from_centre = |p: &[f64; 3]| {
                let c = lattice.cartesian(*p);
                std::array::from_fn(|i| c[i] - centre[i])
            };
            t.positions.iter().map(from_centre).collect()
        })
        .collect();
    // True if `d` is a lattice vector within the tolerance.
    let is_translation = |d: [f64; 3]| {
        let f = apply(&reciprocal, d);
        apply(&to_cartesian, f.map(|x| x - x.round()))
            .iter()
            .all(|x| x.abs() <= TOLERANCE)
    };
    let mut found = candidates(lattice);
    found.retain(|o| {
        primitive.iter().all(|v| is_translation(apply(&o.rotation, *v)))
            && around.iter().all(|atoms| {
                atoms.iter().all(|a| {
                    let image = apply(&o.rotation, *a);
                    atoms
                        .iter()
                        .any(|b| is_translation(std::array::from_fn(|i| image[i] - b[i])))
                })
            })
    });
    found
}

#[cfg(test)]
mod tests {
    use super::*;

    fn det(m: &Matrix3) -> f64 {
        let [a, b, c] = m;
        a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])
    }

    /// Each list must contain different proper and improper rotations in equal number and be
    /// closed under multiplication.
    #[test]
    fn lists_are_groups() {
        for (table, half) in [(&CUBIC[..], 24.0), (&HEXAGONAL[..], 12.0)] {
            let m: Vec<Matrix3> = table.iter().map(|t| matrix(t.1)).collect();
            assert_eq!(m.iter().map(det).filter(|d| *d > 0.0).sum::<f64>(), half);
            for (i, a) in m.iter().enumerate() {
                assert!(!m[..i].contains(a), "{} listed twice", table[i].1);
                assert!(m.iter().all(|b| m.contains(&mul(a, b))));
            }
        }
    }
}
