//! Lattice point group and space group.
//!
//! The method is that of `pglsym.f` and `pgbsym.f` (K. Kunc, J. Soler): try every way to map the
//! primitive vectors onto lattice vectors of equal length, keep the isometries, then look for a
//! translation that maps the atoms onto equal atoms. The order of the result is the same.

use wienx_crystal::{Structure, SymmetryOperation};
use wienx_geometry::lattice::{apply, dual, mul, transpose, Kind, Matrix3};
use wienx_geometry::Lattice;

const TOLERANCE: f64 = 1e-4;

/// Operation in Cartesian coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct CartesianOperation {
    /// Orthogonal matrix acting on column vectors.
    pub rotation: Matrix3,
    /// Translation, bohr.
    pub translation: [f64; 3],
}

/// Space group, one operation per rotation.
#[derive(Debug, Clone, PartialEq)]
pub struct SpaceGroup {
    /// Order of the point group of the empty lattice.
    pub lattice_order: usize,
    /// Operations in Cartesian coordinates.
    pub cartesian: Vec<CartesianOperation>,
    /// The same operations in the coordinates of the atomic positions.
    pub operations: Vec<SymmetryOperation>,
    /// True if every translation vanishes.
    pub symmorphic: bool,
    /// Fractional shift of all atoms that moves the inversion centre to the origin. `None` without
    /// inversion.
    pub inversion_shift: Option<[f64; 3]>,
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Isometries that map the lattice with the given primitive vectors (rows) onto itself.
pub fn lattice_point_group(primitive: &Matrix3) -> Vec<Matrix3> {
    let b = transpose(primitive);
    let lengths = primitive.map(|v| dot(v, v));
    let mut vectors = Vec::new();
    for i in [-1.0, 0.0, 1.0] {
        for j in [-1.0, 0.0, 1.0] {
            for k in [-1.0, 0.0, 1.0] {
                vectors.push(apply(&b, [i, j, k]));
            }
        }
    }
    // Images allowed for primitive vector `i`: lattice vectors as long as it.
    let images = lengths.map(|l| {
        let same = |v: &&[f64; 3]| (dot(**v, **v) - l).abs() <= TOLERANCE;
        vectors.iter().filter(same).copied().collect::<Vec<_>>()
    });
    let inverse = dual(primitive);
    let mut found = Vec::new();
    for v1 in &images[0] {
        for v2 in &images[1] {
            for v3 in &images[2] {
                let u = mul(&transpose(&[*v1, *v2, *v3]), &inverse);
                let product = mul(&transpose(&u), &u);
                let orthogonal =
                    (0..3).all(|i| (0..3).all(|j| (product[i][j] - f64::from(u8::from(i == j))).abs() <= TOLERANCE));
                if orthogonal {
                    found.push(u);
                }
            }
        }
    }
    found
}

/// Translation in primitive coordinates that makes `rotation` a symmetry of the crystal.
fn translation(rotation: &Matrix3, atoms: &[(usize, [f64; 3])], reciprocal: &Matrix3) -> Option<[f64; 3]> {
    let wrap = |d: f64| d - d.round();
    let rotated: Vec<[f64; 3]> = atoms.iter().map(|a| apply(rotation, a.1)).collect();
    let difference = |j: usize, i: usize| -> [f64; 3] {
        let x = std::array::from_fn(|l| atoms[j].1[l] - rotated[i][l]);
        reciprocal.map(|b| dot(b, x))
    };
    (0..atoms.len()).filter(|&j| atoms[j].0 == atoms[0].0).find_map(|j| {
        let t = difference(j, 0).map(wrap);
        let maps = |i: usize| {
            (0..atoms.len()).any(|k| {
                atoms[k].0 == atoms[i].0 && {
                    let d = difference(k, i);
                    (0..3).all(|l| wrap(d[l] - t[l]).abs() <= TOLERANCE)
                }
            })
        };
        (1..atoms.len()).all(maps).then_some(t)
    })
}

impl SpaceGroup {
    /// Finds the space group from lattice and atoms. Atoms are equal if they belong to one site.
    pub fn find(s: &Structure, lattice: &Lattice) -> Self {
        let primitive = lattice.primitive_vectors();
        let reciprocal = dual(&primitive);
        let atoms: Vec<(usize, [f64; 3])> = (s.sites.iter().enumerate())
            .flat_map(|(i, t)| t.positions.iter().map(move |p| (i, *p)))
            .map(|(i, p)| (i, lattice.cartesian(p)))
            .collect();
        let to_cartesian = transpose(&lattice.coordinate_vectors());
        let to_fraction = dual(&lattice.coordinate_vectors());
        let in_fractions = |u: &Matrix3| mul(&mul(&to_fraction, u), &to_cartesian);
        let lattice_group = lattice_point_group(&primitive);
        // Operations without translation come first; each one found swaps places with the first
        // operation that has one. This reproduces the order of pgbsym.f.
        let mut found: Vec<(Matrix3, [f64; 3])> = Vec::new();
        let mut pure = 0;
        // A centred cell can have accidental symmetry (such as b = √3 a) that case.struct cannot
        // express as integers. Those operations are left out; the others still form a group.
        let expressible = |u: &&Matrix3| in_fractions(u).iter().flatten().all(|x| (x - x.round()).abs() < 1e-3);
        for u in lattice_group.iter().filter(expressible) {
            if let Some(t) = translation(u, &atoms, &reciprocal) {
                found.push((*u, t));
                let last = found.len() - 1;
                found.swap(pure, last);
                if t.iter().map(|x| x.abs()).sum::<f64>() <= TOLERANCE {
                    pure += 1;
                }
            }
        }

        let cartesian: Vec<CartesianOperation> = (found.iter())
            .map(|(u, t)| CartesianOperation {
                rotation: *u,
                translation: apply(&transpose(&primitive), *t),
            })
            .collect();
        let operations = cartesian
            .iter()
            .map(|c| {
                let w = in_fractions(&c.rotation);
                SymmetryOperation {
                    rotation: w.map(|r| r.map(|x| x.round() as i32)),
                    // As latsym.f: with right angles the Cartesian translation is divided by the lattice
                    // constants. The original does the same for the lattice CXZ with an angle γ other than
                    // 90°, where it is not the translation in the coordinates of the positions (defect
                    // D-26); reproduced, because this is what goes into case.struct.
                    translation: if lattice.orthogonal || lattice.kind == Kind::BaseXz {
                        std::array::from_fn(|i| c.translation[i] / lattice.lengths[i])
                    } else {
                        apply(&to_fraction, c.translation)
                    }
                    .map(|x| if x < -1e-4 { x + 1.0 } else { x }),
                }
            })
            .collect();
        let inversion = [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]];
        let inversion_shift = cartesian
            .iter()
            .find(|c| (0..3).all(|i| (0..3).all(|j| (c.rotation[i][j] - inversion[i][j]).abs() < TOLERANCE)))
            .map(|c| apply(&to_fraction, c.translation).map(|x| -0.5 * x));
        Self {
            lattice_order: lattice_group.len(),
            symmorphic: pure == cartesian.len(),
            cartesian,
            operations,
            inversion_shift,
        }
    }

    /// Name of the crystal system of the empty lattice.
    pub fn lattice_system(&self) -> Option<&'static str> {
        Some(match self.lattice_order {
            2 => "TRICLINIC",
            4 => "MONOCLINIC",
            8 => "ORTHORHOMBIC",
            16 => "TETRAGONAL",
            48 => "CUBIC",
            12 => "TRIGONAL",
            24 => "HEXAGONAL",
            _ => return None,
        })
    }

    /// True if the inversion is present but not at the origin, so that the atoms should be shifted.
    pub fn needs_shift(&self) -> bool {
        self.inversion_shift
            .is_some_and(|t| 2.0 * t.iter().map(|x| x.abs()).sum::<f64>() > TOLERANCE)
    }
}
