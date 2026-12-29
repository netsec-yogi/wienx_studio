//! k-point mesh, reduction by symmetry, and tetrahedra (program `kgen`).
//!
//! The method is that of P. Blöchl, O. Jepsen and O. K. Andersen, Phys. Rev. B 49, 16223 (1994):
//! a regular mesh in the unit cell of the reciprocal lattice, optionally shifted by half a step,
//! and six tetrahedra per mesh cell that share its shortest diagonal.

use wienx_core::{Error, Result};
use wienx_crystal::{Structure, SymmetryOperation};
use wienx_geometry::lattice::{dual, Kind, Matrix3};
use wienx_geometry::Lattice;

/// Rounding guard when real numbers are cut to integers.
const GUARD: f64 = 1e-6;

/// π in single precision, as in `kgen`.
const PI_SINGLE: f64 = std::f32::consts::PI as f64;

/// How fine the mesh is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Density {
    /// About this many points in the whole Brillouin zone.
    Total(u32),
    /// Divisions of the three reciprocal lattice vectors.
    Divisions([u32; 3]),
    /// Largest distance of neighbouring points, bohr⁻¹.
    Spacing(f64),
}

/// Which symmetry reduces the mesh.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Reduction {
    /// Operations of the structure, and time reversal: `k` and `-k` are equal.
    WithTimeReversal,
    /// Only the operations of the structure, as for spin-orbit coupling with `case.ksym`.
    OperationsOnly,
    /// None: the full Brillouin zone.
    None,
}

/// An irreducible k-point.
#[derive(Debug, Clone, PartialEq)]
pub struct KPoint {
    /// Coordinates along the primitive reciprocal vectors.
    pub internal: [f64; 3],
    /// Cartesian coordinates, bohr⁻¹.
    pub cartesian: [f64; 3],
    /// Integer coordinates in `case.klist`, to be divided by [`KMesh::divisor`].
    pub listed: [i64; 3],
    /// Number of mesh points it stands for.
    pub weight: f64,
}

/// Tetrahedron of irreducible k-points.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Tetrahedron {
    /// Corner k-points, counted from 0, ascending.
    pub corners: [u32; 4],
    /// Number of equivalent tetrahedra.
    pub multiplicity: u32,
}

/// Mesh with its irreducible points.
#[derive(Debug, Clone, PartialEq)]
pub struct KMesh {
    /// Divisions of the primitive reciprocal vectors.
    pub divisions: [u32; 3],
    /// True if the mesh is shifted by half a step in each direction.
    pub shifted: bool,
    /// True if the symmetry allows the shift.
    pub shift_allowed: bool,
    /// Primitive reciprocal vectors, one per row, including `2π`, bohr⁻¹.
    pub reciprocal: Matrix3,
    /// Rotations acting on internal coordinates (matrix times column vector).
    pub rotations: Vec<[[i64; 3]; 3]>,
    /// Irreducible points.
    pub points: Vec<KPoint>,
    /// Irreducible point of every mesh point, counting faces twice; the last index runs fastest.
    pub map: Vec<u32>,
    /// Common denominator of [`KPoint::listed`].
    pub divisor: i64,
    /// From internal coordinates to those of `case.klist`: `listed / divisor = Σ_i listing[l][i] internal[i]`.
    pub listing: Matrix3,
    /// Irreducible tetrahedra, sorted.
    pub tetrahedra: Vec<Tetrahedron>,
}

impl KMesh {
    /// Volume of one tetrahedron relative to the Brillouin zone.
    pub fn tetrahedron_volume(&self) -> f64 {
        1.0 / (6.0 * self.divisions.iter().map(|n| f64::from(*n)).product::<f64>())
    }

    /// Distance of neighbouring mesh points along each reciprocal vector, bohr⁻¹.
    pub fn spacing(&self) -> [f64; 3] {
        std::array::from_fn(|i| length(&self.reciprocal[i]) / f64::from(self.divisions[i]))
    }
}

fn length(v: &[f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// Primitive vectors as `kgen` chooses them (`bravai.f`).
///
/// They are those of `nn` except for `CYZ`. The original computes angles with a single-precision
/// π and √(3/4). That decides which of several equally short diagonals the tetrahedra share, so it
/// is reproduced; the resulting error of 1e-8 in k is far below the output precision.
fn primitive_vectors(lattice: &Lattice) -> Matrix3 {
    let [a, b, c] = lattice.lengths;
    match lattice.kind {
        Kind::BaseYz => [[a, 0.0, 0.0], [0.0, b * 0.5, -c * 0.5], [0.0, b * 0.5, c * 0.5]],
        Kind::Hexagonal => [
            [a * f64::from(0.75f32.sqrt()), -a / 2.0, 0.0],
            [0.0, a, 0.0],
            [0.0, 0.0, c],
        ],
        Kind::Primitive if lattice.orthogonal => [[a, 0.0, 0.0], [0.0, b, 0.0], [0.0, 0.0, c]],
        Kind::Primitive => {
            let [alpha, beta, gamma] = lattice.angles.map(|x| x * PI_SINGLE / 180.0);
            let g = ((gamma.cos() - alpha.cos() * beta.cos()) / alpha.sin() / beta.sin()).acos();
            [
                [a * g.sin() * beta.sin(), a * g.cos() * beta.sin(), a * beta.cos()],
                [0.0, b * alpha.sin(), b * alpha.cos()],
                [0.0, 0.0, c],
            ]
        }
        Kind::Rhombohedral => {
            let (x, t) = (a / 2.0 / 3f64.sqrt(), c / 3.0);
            [[x, -a / 2.0, t], [x, a * 0.5, t], [-a / 3f64.sqrt(), 0.0, t]]
        }
        Kind::BaseXz if !lattice.orthogonal => {
            let gamma = lattice.angles[2] * PI_SINGLE / 180.0;
            let (x, y) = (a * gamma.sin() / 2.0, a * gamma.cos() / 2.0);
            [[x, y, -c / 2.0], [0.0, b, 0.0], [x, y, c / 2.0]]
        }
        _ => lattice.primitive_vectors(),
    }
}

/// Reciprocal vectors that symmetry forces to have equal divisions: (1,2), (1,3), (2,3).
fn equal_divisions(lattice: &Lattice) -> [bool; 3] {
    match lattice.kind {
        Kind::Primitive => [false; 3],
        Kind::BaseXy | Kind::Hexagonal => [true, false, false],
        Kind::BaseXz => [false, true, false],
        Kind::BaseYz => [false, false, true],
        Kind::FaceCentred | Kind::BodyCentred | Kind::Rhombohedral => [true; 3],
    }
}

fn divisions(density: Density, reciprocal: &Matrix3, equal: [bool; 3]) -> Result<[u32; 3]> {
    let b = reciprocal.map(|v| length(&v));
    // `as` saturates, and the size check below catches huge values.
    let cut = |x: f64| x as u32;
    let n = match density {
        Density::Total(0) => return Err(Error::Invalid("the number of k-points is zero".into())),
        Density::Total(1) => [1; 3],
        Density::Total(total) => {
            let scale = (f64::from(total) / (b[0] * b[1] * b[2])).powf(1.0 / 3.0);
            let r = b.map(|x| x * scale);
            match equal {
                [true, true, _] => [cut((r[0] * r[1] * r[2]).powf(1.0 / 3.0) + GUARD); 3],
                [true, ..] => {
                    let n = cut((r[0] * r[1]).sqrt() + GUARD);
                    [n, n, cut(r[2])]
                }
                [_, true, _] => {
                    let n = cut((r[0] * r[2]).sqrt() + GUARD);
                    [n, cut(r[1]), n]
                }
                [.., true] => {
                    let n = cut((r[1] * r[2]).sqrt() + GUARD);
                    [cut(r[0]), n, n]
                }
                _ => r.map(|x| cut(x + GUARD)),
            }
            .map(|n| n.max(1))
        }
        Density::Divisions(n) => {
            for (tied, i, j) in [(equal[0], 0, 1), (equal[1], 0, 2), (equal[2], 1, 2)] {
                if tied && n[i] != n[j] {
                    return Err(Error::Invalid(format!(
                        "the lattice needs equal divisions along reciprocal vectors {} and {}, got {} and {}",
                        i + 1,
                        j + 1,
                        n[i],
                        n[j]
                    )));
                }
            }
            if n.contains(&0) {
                return Err(Error::Invalid(format!("mesh divisions must be positive, got {n:?}")));
            }
            n
        }
        Density::Spacing(d) if d > 0.0 => {
            if equal == [true; 3] {
                [cut((b[0] + b[1] + b[2]) / 3.0 / d + 1.0); 3]
            } else {
                let mut n = b.map(|x| cut(x / d + 1.0));
                // Rounding must not separate divisions that symmetry ties together.
                for (tied, i, j) in [(equal[0], 0, 1), (equal[1], 0, 2), (equal[2], 1, 2)] {
                    if tied {
                        n[i] = n[i].max(n[j]);
                        n[j] = n[i];
                    }
                }
                n
            }
        }
        Density::Spacing(d) => return Err(Error::Invalid(format!("k-point spacing must be positive, got {d}"))),
    };
    let size: f64 = n.iter().map(|n| f64::from(*n) + 1.0).product();
    if size > f64::from(u32::MAX) / 24.0 {
        return Err(Error::Invalid(format!("mesh {n:?} is too large")));
    }
    Ok(n)
}

/// Rotations in internal reciprocal coordinates.
fn rotations(
    operations: &[SymmetryOperation],
    reduction: Reduction,
    lattice: &Lattice,
    primitive: &Matrix3,
) -> Vec<[[i64; 3]; 3]> {
    let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    if reduction == Reduction::None {
        return vec![identity];
    }
    let dual = dual(primitive);
    let mut found: Vec<[[i64; 3]; 3]> = operations
        .iter()
        .map(|o| {
            let t: [[i64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| i64::from(o.rotation[j][i])));
            if !lattice.orthogonal && lattice.kind != Kind::BaseXz {
                return t;
            }
            // From the conventional to the primitive cell.
            let t = t.map(|r| r.map(|x| x as f64));
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    let sum: f64 = (0..3)
                        .flat_map(|k| (0..3).map(move |l| (k, l)))
                        .map(|(k, l)| primitive[i][k] * t[k][l] * dual[j][l])
                        .sum();
                    sum.round() as i64
                })
            })
        })
        .collect();
    let negative = |m: &[[i64; 3]; 3]| m.map(|r| r.map(|x| -x));
    if reduction == Reduction::WithTimeReversal && !found.contains(&negative(&identity)) {
        found.extend(found.clone().iter().map(negative));
    }
    found
}

fn rotate(m: &[[i64; 3]; 3], v: [i64; 3]) -> [i64; 3] {
    m.map(|r| r[0] * v[0] + r[1] * v[1] + r[2] * v[2])
}

/// The six tetrahedra of a mesh cell as corner offsets along the three mesh directions.
fn cell_tetrahedra(reciprocal: &Matrix3, n: [u32; 3]) -> [[[u32; 3]; 4]; 6] {
    let bits = |i: u32| [i >> 2 & 1, i >> 1 & 1, i & 1];
    let corner = |i: u32| -> [f64; 3] {
        let w: [f64; 3] = std::array::from_fn(|k| f64::from(bits(i)[k]));
        std::array::from_fn(|l| {
            reciprocal[0][l] * w[0] / f64::from(n[0])
                + reciprocal[1][l] * w[1] / f64::from(n[1])
                + reciprocal[2][l] * w[2] / f64::from(n[2])
        })
    };
    // Diagonal `i` joins corners `i` and `7 - i`.
    let diagonal = |i: u32| -> f64 {
        let (p, q) = (corner(i), corner(7 - i));
        (0..3).map(|l| (p[l] - q[l]).powi(2)).sum()
    };
    let mut shortest = 0;
    for i in 1..4 {
        if diagonal(i) < diagonal(shortest) {
            shortest = i;
        }
    }
    // Reflecting the cell, which flips bits of the corner number, moves that diagonal to 0-7.
    // Around it lie the other six corners in the order 1, 3, 2, 6, 4, 5.
    let ring = [1, 3, 2, 6, 4, 5];
    std::array::from_fn(|t| [0, ring[t], ring[(t + 1) % 6], 7].map(|c| bits(c ^ shortest)))
}

/// Builds the mesh for a structure, using its symmetry operations.
///
/// `shift` asks for a mesh shifted by half a step. If the symmetry forbids it, the mesh is not
/// shifted; see [`KMesh::shift_allowed`].
///
/// # Errors
/// If the structure or the density is invalid, or if there are no operations to reduce with.
pub fn generate(s: &Structure, density: Density, shift: bool, reduction: Reduction) -> Result<KMesh> {
    let lattice = Lattice::new(s)?;
    if s.operations.is_empty() && reduction != Reduction::None {
        return Err(Error::Invalid(
            "the structure has no symmetry operations; run symmetry first".into(),
        ));
    }
    let primitive = primitive_vectors(&lattice);
    let reciprocal = two_pi_dual(&primitive);
    let n = divisions(density, &reciprocal, equal_divisions(&lattice))?;
    let rotations = rotations(&s.operations, reduction, &lattice, &primitive);
    // A rotation maps the mesh onto itself only if the divisions fit. The original does not check
    // this and then returns wrong weights.
    let fits = |m: &[[i64; 3]; 3]| (0..3).all(|i| (0..3).all(|j| m[i][j] * i64::from(n[i]) % i64::from(n[j]) == 0));
    if !rotations.iter().all(fits) {
        return Err(Error::Invalid(format!(
            "the crystal symmetry does not fit mesh divisions {n:?}; use equal divisions along equivalent axes"
        )));
    }
    // Mesh points are kept as twice their index, so that shifted ones are odd integers.
    let shift_allowed = rotations.iter().all(|m| {
        (0..8).all(|c| {
            let v = [c >> 2 & 1, c >> 1 & 1, c & 1].map(|b| 2 * b + 1);
            rotate(m, v).iter().all(|x| x % 2 != 0)
        })
    });
    let shifted = shift && shift_allowed;
    let offset = i64::from(shifted);

    let size = n.map(|x| x as usize + 1);
    let position = |i: [usize; 3]| (i[0] * size[1] + i[1]) * size[2] + i[2];
    let total: usize = size.iter().product();
    let index = |p: usize| [p / (size[1] * size[2]), p / size[2] % size[1], p % size[2]];
    let mut map = vec![0u32; total];
    let mut points: Vec<KPoint> = Vec::new();
    for p in 0..total {
        let i = index(p);
        let doubled = i.map(|x| 2 * x as i64 + offset);
        let first = rotations
            .iter()
            .map(|m| {
                let v = rotate(m, doubled);
                position(std::array::from_fn(|k| {
                    ((v[k].rem_euclid(2 * i64::from(n[k])) - offset) / 2) as usize
                }))
            })
            .min()
            .map_or(p, |q| q.min(p));
        // Points on a face of the cell are shared with the opposite face.
        let weight: f64 = (0..3)
            .map(|k| if i[k] % n[k] as usize == 0 { 0.5 } else { 1.0 })
            .product();
        if first == p {
            map[p] = points.len() as u32;
            let internal: [f64; 3] = std::array::from_fn(|k| (i[k] as f64 + offset as f64 / 2.0) / f64::from(n[k]));
            points.push(KPoint {
                internal,
                cartesian: std::array::from_fn(|l| {
                    reciprocal[0][l] * internal[0] + reciprocal[1][l] * internal[1] + reciprocal[2][l] * internal[2]
                }),
                listed: [0; 3],
                weight,
            });
        } else {
            map[p] = map[first];
            points[map[first] as usize].weight += weight;
        }
    }

    let divisor = list_coordinates(&mut points, n, &lattice, &primitive);
    let listing: Matrix3 = if lattice.orthogonal {
        let dual = dual(&primitive);
        std::array::from_fn(|l| std::array::from_fn(|i| dual[i][l] * lattice.lengths[l]))
    } else {
        std::array::from_fn(|l| std::array::from_fn(|i| if l == i { 1.0 } else { 0.0 }))
    };
    let tetrahedra = reduce_tetrahedra(&cell_tetrahedra(&reciprocal, n), n, &map, position);
    Ok(KMesh {
        divisions: n,
        shifted,
        shift_allowed,
        reciprocal,
        rotations,
        points,
        map,
        divisor,
        listing,
        tetrahedra,
    })
}

/// Reciprocal vectors including `2π`, one per row, rounded as in `gbass.f`.
fn two_pi_dual(r: &Matrix3) -> Matrix3 {
    let cofactor = |i: usize, j: usize| {
        let (k, l, m, n) = ((i + 1) % 3, (i + 2) % 3, (j + 1) % 3, (j + 2) % 3);
        r[k][m] * r[l][n] - r[l][m] * r[k][n]
    };
    let g: Matrix3 = std::array::from_fn(|i| std::array::from_fn(|j| cofactor(i, j)));
    let det = g[0][0] * r[0][0] + g[1][0] * r[1][0] + g[2][0] * r[2][0];
    g.map(|row| row.map(|x| x * 2.0 * std::f64::consts::PI / det))
}

/// Sets the integer coordinates of `case.klist` and returns their denominator.
///
/// Rectangular cells use Cartesian coordinates in units of `2π/a`, `2π/b`, `2π/c`; others use the
/// primitive reciprocal vectors.
fn list_coordinates(points: &mut [KPoint], n: [u32; 3], lattice: &Lattice, primitive: &Matrix3) -> i64 {
    let [n1, n2, n3] = n.map(i64::from);
    let mut divisor = 2 * match equal_divisions(lattice) {
        [true, true, true] => n1,
        [true, ..] => n1 * n3,
        [_, true, _] | [.., true] => n1 * n2,
        _ => n1 * n2 * n3,
    };
    let dual = dual(primitive);
    for p in points.iter_mut() {
        let k: [f64; 3] = if lattice.orthogonal {
            let sum = |l: usize| (0..3).map(|i| dual[i][l] * p.internal[i]).sum::<f64>();
            std::array::from_fn(|l| sum(l) * lattice.lengths[l])
        } else {
            p.internal
        };
        p.listed = k.map(|x| (x * divisor as f64).round() as i64);
    }
    if points.iter().all(|p| p.listed == [0; 3]) {
        return 1;
    }
    for prime in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53] {
        while divisor % prime == 0 && points.iter().all(|p| p.listed.iter().all(|x| x % prime == 0)) {
            divisor /= prime;
            points.iter_mut().for_each(|p| p.listed = p.listed.map(|x| x / prime));
        }
    }
    divisor
}

fn reduce_tetrahedra(
    cell: &[[[u32; 3]; 4]; 6],
    n: [u32; 3],
    map: &[u32],
    position: impl Fn([usize; 3]) -> usize,
) -> Vec<Tetrahedron> {
    let mut all = Vec::with_capacity(6 * n.iter().map(|x| *x as usize).product::<usize>());
    for i in 0..n[0] {
        for j in 0..n[1] {
            for k in 0..n[2] {
                for t in cell {
                    let mut corners = t.map(|c| map[position([i + c[0], j + c[1], k + c[2]].map(|x| x as usize))]);
                    corners.sort_unstable();
                    all.push(corners);
                }
            }
        }
    }
    all.sort_unstable();
    let mut reduced: Vec<Tetrahedron> = Vec::new();
    for corners in all {
        match reduced.last_mut() {
            Some(t) if t.corners == corners => t.multiplicity += 1,
            _ => reduced.push(Tetrahedron {
                corners,
                multiplicity: 1,
            }),
        }
    }
    reduced
}
