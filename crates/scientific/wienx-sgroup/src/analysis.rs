//! The course of the program: from the cell given to the conventional cell in the
//! standard setting of its space group, with the atoms divided into equivalent sets.

use crate::lattice::{self, cartesian_basis, Lattice};
use crate::math::{
    add, column, deg, dist, dot, eq, inv, le, minus_one, mul_mm, mul_mv, norm, rad, reduce, round_m, round_v, sub,
    transp, M3, ONE, V3,
};
use crate::point_group::{conventional_axes, identify, Operation};
use crate::space_group::{self, Origin};
use crate::tables::{pg, MONOCLINIC_B_NAMES, POINT_GROUPS};
use crate::Error;

/// Atoms of a cell: positions, and the sort each atom belongs to.
#[derive(Clone, Debug, Default)]
pub struct Cell {
    /// Positions.
    pub r: Vec<V3>,
    /// The sort of each atom.
    pub sort: Vec<usize>,
    /// Number of sorts.
    pub sorts: usize,
    /// Number of atoms of each sort (filled when the cell is divided).
    pub per_sort: Vec<usize>,
}

impl Cell {
    fn transform(&mut self, t: &M3) {
        for r in &mut self.r {
            *r = mul_mv(t, r);
        }
    }

    fn count(&mut self) {
        self.per_sort = vec![0; self.r.len()];
        for &s in &self.sort {
            self.per_sort[s] += 1;
        }
    }
}

/// What the analysis starts from.
pub struct Given {
    /// The atoms, in the basis of the conventional cell given.
    pub cell: Cell,
    /// The name of each sort.
    pub names: Vec<String>,
    /// Edges and angles (degrees) of the primitive cell given.
    pub a: [[f64; 3]; 2],
    /// The centring given, as the orthorhombic lattice with that centring.
    pub centring: Lattice,
}

/// What the analysis finds.
pub struct Analysis {
    /// The tolerance used (it may have been tightened).
    pub tol: f64,
    /// The Bravais lattice.
    pub lattice: Lattice,
    /// Edges and angles (degrees) of the cell written.
    pub a: [[f64; 3]; 2],
    /// Index of the point group of the space group.
    pub point_group: usize,
    /// Index of the space group within the point group.
    pub space_group: usize,
    /// Number and name of the space group.
    pub name: &'static str,
    /// The operations of the space group.
    pub ops: Vec<Operation>,
    /// Which components of the origin are free.
    pub origin: Origin,
    /// The shifts of the origin that leave the operations unchanged.
    pub shifts: Vec<V3>,
    /// The atoms with the sorts given, ordered like `divided`.
    pub cell: Cell,
    /// The names of the sorts given.
    pub names: Vec<String>,
    /// The atoms divided into sets of equivalent atoms.
    pub divided: Cell,
    /// The names of the sets.
    pub divided_names: Vec<String>,
    /// The new vectors (columns) over the vectors given.
    pub axes: M3,
    /// Positions and operations are in the primitive basis (rhombohedral lattice).
    pub primitive: bool,
    /// Only the atoms of one primitive cell are listed.
    pub one_primitive_cell: bool,
}

/// The original tightens its tolerance when two edges of the cell differ by an
/// amount comparable to it.
fn checked_tolerance(t: &M3, tol: f64) -> f64 {
    let (t1, t2, t3) = (column(t, 0), column(t, 1), column(t, 2));
    let d1 = (dot(&t1, &t1).sqrt() - dot(&t2, &t2).sqrt()).abs();
    let d2 = (dot(&t1, &t1).sqrt() - dot(&t3, &t3).sqrt()).abs();
    let d3 = (dot(&t2, &t2).sqrt() - dot(&t3, &t3).sqrt()).abs();
    let good = |tol: f64| {
        [d1, d2, d3]
            .iter()
            .all(|&d| (d < tol && d < 0.125 * tol) || (d > tol && d > 8.0 * tol))
    };
    if good(tol) {
        return tol;
    }
    [1.0e-4, 1.0e-5, 1.0e-6].into_iter().find(|&t| good(t)).unwrap_or(tol)
}

/// `m -> a^-1 m a` for every operation.
fn conjugate(ops: &mut [Operation], a: &M3) {
    let a_inv = inv(a);
    for o in ops {
        o.m = mul_mm(&mul_mm(&a_inv, &o.m), a);
    }
}

/// `t -> a^-1 t`, brought back into the cell.
fn rotate_translations(ops: &mut [Operation], a: &M3, tol: f64) {
    let a_inv = inv(a);
    for o in ops {
        o.t = reduce(&mul_mv(&a_inv, &o.t), tol);
    }
}

/// The largest point group a lattice can have.
fn holohedry(lattice: Lattice) -> usize {
    use Lattice::*;
    match lattice {
        CubicP | CubicI | CubicF => pg::OH,
        Hexagonal => pg::D6H,
        Rhombohedral => pg::D3D2,
        TetragonalP | TetragonalI => pg::D4H,
        OrthorhombicP | OrthorhombicI | OrthorhombicC | OrthorhombicA | OrthorhombicF | OrthorhombicB => pg::D2H,
        MonoclinicP | MonoclinicA | MonoclinicB => pg::C2H,
        Triclinic => pg::CI,
    }
}

/// The operations of the holohedry (in the primitive basis) that map the cell
/// onto itself with some translation. `single` holds the positions of one sort.
fn operations(group: usize, matrices: &[M3], single: &[V3], full: &Cell, tol: f64) -> (Vec<Operation>, Vec<u8>) {
    let mut ops = Vec::new();
    let mut numbers = Vec::new();
    for (m, &number) in matrices.iter().zip(POINT_GROUPS[group].ops) {
        let image = mul_mv(m, &single[0]);
        for candidate in single {
            let t = reduce(&sub(candidate, &image), tol);
            let maps = full.r.iter().zip(&full.sort).all(|(r, sort)| {
                let moved = reduce(&add(&mul_mv(m, r), &t), tol);
                full.r
                    .iter()
                    .zip(&full.sort)
                    .any(|(other, s)| s == sort && dist(&moved, other) < tol)
            });
            if maps {
                ops.push(Operation { m: *m, t });
                numbers.push(number);
                break;
            }
        }
    }
    (ops, numbers)
}

/// Divides the atoms of each sort into sets of equivalent atoms; `cell` is put
/// into the same order.
fn divide(
    cell: &mut Cell,
    names: &[String],
    lattice: Lattice,
    primitive: bool,
    ops: &[Operation],
    tol: f64,
) -> (Cell, Vec<String>) {
    let (tprel, centring) = if primitive {
        (ONE, vec![[0., 0., 0.]])
    } else {
        (inv(&lattice.primitive_basis()), lattice.centring())
    };
    let n = cell.r.len();
    for j in 0..n {
        for l in j + 1..n {
            if cell.sort[l] < cell.sort[j] {
                cell.r.swap(j, l);
                cell.sort.swap(j, l);
            }
        }
    }
    cell.count();
    let mut new = Cell::default();
    let mut new_names = Vec::new();
    let mut left = 0;
    for sort in 0..cell.sorts {
        let right = left + cell.per_sort[sort]; // one past the last atom of the sort
        let mut i = left;
        let mut part = 0;
        while i < right {
            // of the positions related by centring, the one with the smallest components
            for tr in &centring[1..] {
                let r = reduce(&add(tr, &cell.r[i]), tol);
                if (0..3).all(|k| le(r[k], cell.r[i][k], tol)) {
                    cell.r[i] = r;
                }
            }
            new.r.push(cell.r[i]);
            new.sort.push(new.sorts);
            let mut next = i + 1;
            for o in ops {
                let r = reduce(&add(&mul_mv(&o.m, &cell.r[i]), &o.t), tol);
                let r1 = reduce(&mul_mv(&tprel, &r), tol);
                let hit = (next..right).find(|&j| eq(dist(&r1, &reduce(&mul_mv(&tprel, &cell.r[j]), tol)), 0., tol));
                if let Some(j) = hit {
                    cell.r[j] = cell.r[next];
                    cell.r[next] = r;
                    next += 1;
                    new.r.push(r);
                    new.sort.push(new.sorts);
                }
            }
            let name = &names[cell.sort[left]];
            new_names.push(if i == left && next == right {
                name.clone()
            } else {
                format!("{name} ({})", part + 1)
            });
            new.sorts += 1;
            i = next;
            part += 1;
        }
        left = right;
    }
    new.count();
    (new, new_names)
}

/// Finds lattice, space group and equivalent atoms of the cell given, for the
/// struct file of WIEN2k (conventional cell; rhombohedral lattices in the
/// primitive basis; centred monoclinic lattices B-centred).
pub fn analyse(given: Given, tol: f64) -> Result<Analysis, Error> {
    let Given {
        cell: mut cl_in,
        names,
        mut a,
        centring,
    } = given;
    let a_scale = (a[0][0] + a[0][1] + a[0][2]) / 3.;
    for x in &mut a[0] {
        *x /= a_scale;
    }
    let mut tin = cartesian_basis(&a, tol)?;
    let tol = checked_tolerance(&tin, tol);

    // from the conventional basis given to the primitive one
    let tprel = inv(&centring.primitive_basis());
    let mut tin_old = mul_mm(&tin, &tprel);
    cl_in.transform(&tprel);
    for r in &mut cl_in.r {
        *r = reduce(r, tol);
    }
    for i in 0..cl_in.r.len() {
        for j in i + 1..cl_in.r.len() {
            if dist(&cl_in.r[i], &cl_in.r[j]) < tol {
                return Err(Error::Refused(format!(
                    "Error: duplicated atoms found! Atoms #{} and #{} coincide.",
                    i + 1,
                    j + 1
                )));
            }
        }
    }

    // an atom of the rarest sort at the origin; Cartesian coordinates
    let mut min_sort = 0;
    let mut fewest: Option<usize> = None;
    let mut at_origin = [0.0; 3];
    for sort in 0..cl_in.sorts {
        let atoms: Vec<usize> = (0..cl_in.r.len()).filter(|&i| cl_in.sort[i] == sort).collect();
        if let Some(&last) = atoms.last() {
            if fewest.is_none_or(|n| n > atoms.len()) {
                fewest = Some(atoms.len());
                min_sort = sort;
                at_origin = cl_in.r[last];
            }
        }
    }
    for r in &mut cl_in.r {
        *r = reduce(&sub(r, &at_origin), tol);
    }
    cl_in.transform(&tin);
    let of_sort = |cell: &Cell| -> Vec<V3> {
        cell.r
            .iter()
            .zip(&cell.sort)
            .filter(|(_, &s)| s == min_sort)
            .map(|(r, _)| *r)
            .collect()
    };

    // true translations, lattice, primitive cell
    let basis = lattice::basis(&cl_in, &of_sort(&cl_in), &tin, tol)?;
    let lat = basis.lattice;
    let tp = basis.primitive;
    tin = basis.conventional;
    let tp_inv = inv(&tp);
    let mut full = Cell {
        sorts: cl_in.sorts,
        ..Cell::default()
    };
    for (r, &sort) in cl_in.r.iter().zip(&cl_in.sort) {
        let r = reduce(&mul_mv(&tp_inv, r), tol);
        if !full
            .r
            .iter()
            .zip(&full.sort)
            .any(|(other, &s)| s == sort && dist(&r, other) < tol)
        {
            full.r.push(r);
            full.sort.push(sort);
        }
    }
    let single = of_sort(&full);
    let tel_inv = inv(&basis.conventional);
    let reduced = mul_mm(&tel_inv, &basis.reduced);
    let telpr = mul_mm(&tel_inv, &tp);
    let mut tprel = inv(&telpr);

    // operations of the holohedry that the atoms allow
    let group = holohedry(lat);
    let mut all: Vec<Operation> = POINT_GROUPS[group]
        .matrices
        .iter()
        .map(|m| Operation { m: *m, t: [0.; 3] })
        .collect();
    conjugate(&mut all, &telpr);
    let matrices: Vec<M3> = all.iter().map(|o| o.m).collect();
    let (mut ops, mut numbers) = operations(group, &matrices, &single, &full, tol);
    conjugate(&mut ops, &tprel);

    // axes of the point group found
    let (lat_new, tel) = conventional_axes(lat, &mut numbers, &reduced).map_err(|m| Error::Refused(m.into()))?;
    tprel = mul_mm(&tprel, &tel);
    tin = mul_mm(&tin, &tel);
    let primitive = lat_new == Lattice::Rhombohedral;
    let one_primitive_cell = !lat_new.is_primitive() && !primitive;
    conjugate(&mut ops, &tel);
    rotate_translations(&mut ops, &tprel, tol);
    let point_group = identify(&mut ops, tol);
    if POINT_GROUPS[point_group].matrices.len() != ops.len() {
        // The operations found are not a group: with a tolerance too large for the structure one rotation
        // is accepted and its square is not. The original goes on with the first point group and the wrong
        // number of operations, reads past the table of that group and ends, in every case seen, with this
        // message of find_space_group(); here it is the answer by rule.
        return Err(Error::Refused(format!(
            "Error in find_space_group(), space group not found. The {} operations found are not a point group: \
             the tolerance is too large for this structure or too small for the accuracy of its positions.",
            ops.len()
        )));
    }

    // space group, its axes and origin
    let found = space_group::find(lat_new, point_group, &mut ops, primitive, tol)?;
    tin = mul_mm(&tin, &found.axes);
    tprel = mul_mm(&tprel, &found.axes);
    let to_new = if primitive {
        let telpr = lat_new.primitive_basis();
        let t = inv(&mul_mm(&tprel, &telpr));
        tin = mul_mm(&tin, &telpr);
        t
    } else {
        inv(&tprel)
    };
    full.transform(&to_new);
    let mut cell = Cell {
        r: full.r.clone(),
        sort: full.sort.clone(),
        sorts: full.sorts,
        per_sort: Vec::new(),
    };
    for r in &mut cell.r {
        *r = reduce(&sub(r, &found.shift), tol);
    }
    let (mut divided, divided_names) = divide(&mut cell, &names, lat_new, primitive, &ops, tol);

    // edges and angles of the new cell
    let rows = transp(&tin);
    for i in 0..3 {
        a[0][i] = norm(&rows[i]);
    }
    a[1][0] = deg((dot(&rows[1], &rows[2]) / (a[0][1] * a[0][2])).acos());
    a[1][1] = deg((dot(&rows[0], &rows[2]) / (a[0][0] * a[0][2])).acos());
    a[1][2] = deg((dot(&rows[0], &rows[1]) / (a[0][0] * a[0][1])).acos());
    for x in &mut a[0] {
        *x *= a_scale;
    }
    tin_old = mul_mm(&inv(&tin_old), &tin);

    // the settings WIEN2k uses
    let mut lattice = lat_new;
    let mut name = found.name;
    if lat_new == Lattice::MonoclinicA {
        let family = match point_group {
            pg::C2 => Some(0),
            pg::CS => Some(1),
            pg::C2H => Some(2),
            _ => None,
        };
        if let Some(family) = family {
            name = MONOCLINIC_B_NAMES[family][found.index];
        }
        // groups 5, 8 and 12 keep their glide planes; 9 and 15 change from n to b
        let simple = family.is_some() && found.index == 2;
        let tab: M3 = if simple {
            [[0.0, -1.0, 0.0], [1.0, -1.0, 0.0], [0.0, 0.0, 1.0]]
        } else {
            [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]
        };
        let tba = inv(&tab);
        rotate_translations(&mut ops, &tab, tol);
        for c in [&mut cell, &mut divided] {
            c.transform(&tba);
            for r in &mut c.r {
                *r = reduce(r, tol);
            }
        }
        let s11 = a[0][0] * a[0][0];
        let s22 = a[0][1] * a[0][1];
        let s12 = a[0][0] * a[0][1] * rad(a[1][2]).cos();
        if simple {
            a[0][0] = s22.sqrt();
            a[0][1] = (s11 + s22 + 2. * s12).sqrt();
            a[1][2] = deg(((-s12 - s22) / (a[0][0] * a[0][1])).acos());
        } else {
            a[0][0] = s22.sqrt();
            a[0][1] = s11.sqrt();
            a[1][2] = deg((-s12 / (a[0][0] * a[0][1])).acos());
        }
        tin_old = mul_mm(&tin_old, &tab);
        lattice = Lattice::MonoclinicB;
    } else if lat_new == Lattice::Rhombohedral {
        // edges of the hexagonal cell of three rhombohedral ones (International Tables, table 2.1.1)
        let hex_a = 2. * a[0][0] * (rad(a[1][0]) / 2.).sin();
        let hex_c = a[0][0] * 3f64.sqrt() * (1. + 2. * rad(a[1][0]).cos()).sqrt();
        a = [[hex_a, hex_a, hex_c], [90., 90., 120.]];
    }

    for o in &mut ops {
        round_m(&mut o.m, tol);
        round_v(&mut o.t, tol);
    }
    let mut shifts = found.shifts;
    for r in shifts.iter_mut().chain(&mut cell.r).chain(&mut divided.r) {
        round_v(r, tol);
    }
    round_m(&mut tin_old, tol);

    Ok(Analysis {
        tol,
        lattice,
        a,
        point_group,
        space_group: found.index,
        name,
        ops,
        origin: found.origin,
        shifts,
        cell,
        names,
        divided,
        divided_names,
        axes: tin_old,
        primitive,
        one_primitive_cell,
    })
}

/// The point group of the site `r`: the operations of the space group that leave
/// it in place, the conventional axes that go with them (columns), and the group.
pub fn site_group(lattice: Lattice, point_group: usize, ops: &[Operation], r: &V3, tol: f64) -> (usize, M3) {
    let mut t = inv(&lattice.primitive_basis());
    let mut kept = Vec::new();
    let mut numbers = Vec::new();
    for (o, &number) in ops.iter().zip(POINT_GROUPS[point_group].ops) {
        let moved = add(&mul_mv(&minus_one(&o.m), r), &o.t);
        if norm(&reduce(&mul_mv(&t, &moved), tol)) < tol {
            kept.push(*o);
            numbers.push(number);
        }
    }
    // when no family fits the original goes on with the matrix it had
    if let Ok((_, axes)) = conventional_axes(lattice, &mut numbers, &ONE) {
        t = axes;
    }
    conjugate(&mut kept, &t);
    (identify(&mut kept, tol), t)
}
