//! Identification of the space group: the operations found are compared with the
//! tabulated translations of every space group of the point group, for every
//! admissible orientation of the axes and every admissible shift of the origin.

use crate::lattice::Lattice::{self, *};
use crate::math::{add, det, dist, dist_m, inv, minus_one, mul_mm, mul_mv, norm, reduce, M3, ONE, V3};
use crate::point_group::Operation;
use crate::tables::{pg, POINT_GROUPS};
use crate::Error;

/// Which components of the origin the space group leaves free.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Origin {
    /// The origin is fixed (up to the listed shifts).
    Fixed,
    /// Any shift along z is allowed.
    FreeZ,
    /// Any shift in the xy plane is allowed.
    FreeXY,
    /// Any shift is allowed.
    Free,
}

/// The space group found.
pub struct Found {
    /// Index of the space group within its point group.
    pub index: usize,
    /// Number and name as printed.
    pub name: &'static str,
    /// The new conventional vectors (columns) over the old ones.
    pub axes: M3,
    /// The shift of the origin that brings the cell to the tabulated setting.
    pub shift: V3,
    /// The shifts of the origin that leave the tabulated operations unchanged.
    pub shifts: Vec<V3>,
    /// Which components of the origin are free.
    pub origin: Origin,
}

/// The two operations whose translations fix the origin, and what stays free, for each point group.
fn generators(point_group: usize) -> (usize, usize, Origin) {
    use Origin::{Fixed, Free, FreeXY, FreeZ};
    match point_group {
        pg::C1 => (0, 0, Free),
        pg::CI => (1, 1, Fixed),
        pg::C2 => (1, 0, FreeZ),
        pg::CS => (0, 1, FreeXY),
        pg::C2H => (2, 2, Fixed),
        pg::D2 => (1, 2, Fixed),
        pg::C2V => (1, 0, FreeZ),
        pg::D2H => (4, 4, Fixed),
        pg::C4 => (1, 0, FreeZ),
        pg::S4 => (2, 2, Fixed),
        pg::C4H => (4, 4, Fixed),
        pg::D4 => (1, 4, Fixed),
        pg::C4V => (1, 0, FreeZ),
        pg::D2D => (1, 4, Fixed),
        pg::D2D2 => (2, 2, Fixed),
        pg::D4H => (8, 8, Fixed),
        pg::C3 => (1, 0, FreeZ),
        pg::C3I => (3, 3, Fixed),
        pg::D3 | pg::D32 => (1, 3, Fixed),
        pg::C3V | pg::C3V2 => (1, 0, FreeZ),
        pg::D3D | pg::D3D2 => (6, 6, Fixed),
        pg::C6 => (4, 0, FreeZ),
        pg::C3H => (4, 4, Fixed),
        pg::C6H => (10, 10, Fixed),
        pg::D6 => (3, 6, Fixed),
        pg::C6V => (4, 0, FreeZ),
        pg::D3H | pg::D3H2 => (4, 4, Fixed),
        pg::D6H => (16, 16, Fixed),
        _ => (1, 2, Fixed), // T, Th, O, Td, Oh
    }
}

/// The orientations of the conventional axes that are tried for a lattice.
fn orientations(lattice: Lattice) -> Vec<M3> {
    let quarter_turn = [[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]];
    let cyclic = [[0., 1., 0.], [0., 0., 1.], [1., 0., 0.]];
    let cyclic_back = [[0., 0., 1.], [1., 0., 0.], [0., 1., 0.]];
    match lattice {
        CubicP | OrthorhombicC => vec![ONE, quarter_turn],
        OrthorhombicP => vec![
            ONE,
            cyclic,
            cyclic_back,
            quarter_turn,
            [[1., 0., 0.], [0., 0., 1.], [0., -1., 0.]],
            [[0., 0., 1.], [0., 1., 0.], [-1., 0., 0.]],
        ],
        OrthorhombicI => vec![ONE, cyclic, cyclic_back, quarter_turn],
        MonoclinicP => vec![ONE, quarter_turn, [[-1., 1., 0.], [-1., 0., 0.], [0., 0., 1.]]],
        _ => vec![ONE],
    }
}

/// Finds the space group of `ops` (given in the conventional basis of `lattice`,
/// in the order of the point-group table) and replaces their translations by the
/// tabulated ones. With `primitive` the operations and shifts are left in the
/// primitive basis.
pub fn find(
    lattice: Lattice,
    point_group: usize,
    ops: &mut [Operation],
    primitive: bool,
    tol: f64,
) -> Result<Found, Error> {
    let (i1, i2, origin) = generators(point_group);
    let telpr = lattice.primitive_basis();
    let tprel = inv(&telpr);
    // everything in the primitive basis
    for o in ops.iter_mut() {
        o.m = mul_mm(&tprel, &mul_mm(&o.m, &telpr));
        o.t = reduce(&mul_mv(&tprel, &o.t), tol);
    }
    let axes: Vec<M3> = orientations(lattice)
        .iter()
        .map(|a| mul_mm(&tprel, &mul_mm(a, &telpr)))
        .collect();

    // (g - 1)^-1 for the generators, as far as the origin is fixed
    let g1 = minus_one(&ops[i1].m);
    let g2 = minus_one(&ops[i2].m);
    let mut ge1 = [[0.0; 3]; 3];
    let (mut k1, mut k2, mut k3) = (0, 1, 2);
    match origin {
        Origin::Free => {}
        Origin::FreeXY => ge1[2][2] = if lattice == MonoclinicP { -0.5 } else { -1.0 },
        Origin::FreeZ => {
            let mut found = false;
            'pairs: for a in 0..3 {
                for b in a + 1..3 {
                    let d = g1[a][a] * g1[b][b] - g1[a][b] * g1[b][a];
                    if d.abs() > tol {
                        ge1[a][a] = g1[b][b] / d;
                        ge1[b][b] = g1[a][a] / d;
                        ge1[a][b] = -g1[a][b] / d;
                        ge1[b][a] = -g1[b][a] / d;
                        (k1, k2, k3) = (a, b, third(a, b));
                        found = true;
                        break 'pairs;
                    }
                }
            }
            if !found {
                return Err(Error::Refused("Error 101 in find_space_group().".into()));
            }
        }
        Origin::Fixed => {
            let mut found = false;
            'rows: for a in 0..3 {
                for b in a + 1..3 {
                    let c = third(a, b);
                    ge1[a] = g1[a];
                    ge1[b] = g1[b];
                    ge1[c] = g2[c];
                    if det(&ge1).abs() > tol {
                        ge1 = inv(&ge1);
                        (k1, k2, k3) = (a, b, c);
                        found = true;
                        break 'rows;
                    }
                }
            }
            if !found {
                return Err(Error::Refused("Error 102 in find_space_group().".into()));
            }
        }
    }

    // the shifts r of the origin with (g - 1) r a lattice vector
    let fractions = if lattice == Rhombohedral || lattice == Hexagonal {
        [0., 1. / 2., 1. / 3., 2. / 3.]
    } else {
        [0., 1. / 4., 1. / 2., 3. / 4.]
    };
    let mut gk = [[0.0; 3]; 3];
    gk[k1] = g1[k1];
    gk[k2] = g1[k2];
    gk[k3] = g2[k3];
    let mut shifts: Vec<V3> = Vec::new();
    for f1 in fractions {
        for f2 in fractions {
            for f3 in fractions {
                let mut r = mul_mv(&telpr, &[f1, f2, f3]);
                match origin {
                    Origin::Free => r = [0., 0., 0.],
                    Origin::FreeXY => {
                        r[0] = 0.;
                        r[1] = 0.;
                    }
                    Origin::FreeZ => r[2] = 0.,
                    Origin::Fixed => {}
                }
                let r = reduce(&mul_mv(&tprel, &r), tol);
                if norm(&reduce(&mul_mv(&gk, &r), tol)) > tol || shifts.iter().any(|s| dist(&r, s) < tol) {
                    continue;
                }
                shifts.push(r);
                if shifts.len() > 8 {
                    return Err(Error::Refused("Error103 in find_space_group()!".into()));
                }
            }
        }
    }

    for (index, group) in POINT_GROUPS[point_group].space_groups.iter().enumerate() {
        if group.lattice != lattice {
            continue;
        }
        let table: Vec<V3> = group
            .translations
            .iter()
            .map(|t| reduce(&mul_mv(&tprel, t), tol))
            .collect();
        'axes: for a in &axes {
            let a_inv = inv(a);
            let mut turned: Vec<Operation> = ops
                .iter()
                .map(|o| Operation {
                    m: mul_mm(&mul_mm(&a_inv, &o.m), a),
                    t: mul_mv(&a_inv, &o.t),
                })
                .collect();
            // the same order as the table
            for (i, o) in ops.iter().enumerate() {
                match (i..turned.len()).find(|&j| dist_m(&o.m, &turned[j].m) < tol) {
                    Some(j) => turned.swap(i, j),
                    None => continue 'axes,
                }
            }
            let mut base = [0.0; 3];
            base[k1] = table[i1][k1] - turned[i1].t[k1];
            base[k2] = table[i1][k2] - turned[i1].t[k2];
            base[k3] = table[i2][k3] - turned[i2].t[k3];
            let base = mul_mv(&ge1, &base);
            for shift in &shifts {
                let fits = turned.iter().zip(&table).all(|(o, t)| {
                    let moved = mul_mv(&minus_one(&o.m), &add(&base, shift));
                    dist(&reduce(&add(&o.t, &moved), tol), t) <= tol
                });
                if !fits {
                    continue;
                }
                let mut origin_shift = add(&base, shift);
                if !primitive {
                    origin_shift = mul_mv(&telpr, &origin_shift);
                }
                // the shifts that leave every operation unchanged
                let kept: Vec<V3> = shifts
                    .iter()
                    .filter(|s| {
                        ops.iter()
                            .all(|o| norm(&reduce(&mul_mv(&minus_one(&o.m), s), tol)) <= tol)
                    })
                    .map(|s| if primitive { *s } else { mul_mv(&telpr, s) })
                    .collect();
                for (o, t) in ops.iter_mut().zip(group.translations) {
                    if primitive {
                        o.t = reduce(&mul_mv(&tprel, t), tol);
                    } else {
                        o.t = *t;
                        o.m = mul_mm(&telpr, &mul_mm(&o.m, &tprel));
                    }
                }
                return Ok(Found {
                    index,
                    name: group.name,
                    axes: mul_mm(&telpr, &mul_mm(a, &tprel)),
                    shift: origin_shift,
                    shifts: kept,
                    origin,
                });
            }
        }
    }
    Err(Error::Refused(
        "Error in find_space_group(), space group not found.".into(),
    ))
}

/// The index that is neither `a` nor `b` (`a < b`).
fn third(a: usize, b: usize) -> usize {
    if (a + 1) % 3 == b {
        (a + 2) % 3
    } else {
        (a + 1) % 3
    }
}
