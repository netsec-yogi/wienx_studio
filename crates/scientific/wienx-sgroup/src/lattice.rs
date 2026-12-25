//! Bravais lattices: centring, and the determination of the lattice of a cell
//! from its shortest translations (Niggli reduction after Santoro and Mighell,
//! Acta Cryst. A26, 124 (1970), and the 44 cases of International Tables, table 9.3.1).

use crate::math::{
    add, column, det, dist, dot, eq, gt, inv, le, lt, mul_mv, ne, norm, reduce, scale, transp, volume, M3, V3,
};
use crate::{Cell, Error};

/// The Bravais lattices the program distinguishes, with the settings it uses.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Lattice {
    /// Triclinic.
    Triclinic,
    /// Monoclinic primitive (unique axis c).
    MonoclinicP,
    /// Monoclinic, A-centred (unique axis c).
    MonoclinicA,
    /// Orthorhombic primitive.
    OrthorhombicP,
    /// Orthorhombic body-centred.
    OrthorhombicI,
    /// Orthorhombic, C-centred.
    OrthorhombicC,
    /// Orthorhombic, A-centred.
    OrthorhombicA,
    /// Orthorhombic, all faces centred.
    OrthorhombicF,
    /// Tetragonal primitive.
    TetragonalP,
    /// Tetragonal body-centred.
    TetragonalI,
    /// Rhombohedral.
    Rhombohedral,
    /// Hexagonal.
    Hexagonal,
    /// Cubic primitive.
    CubicP,
    /// Cubic body-centred.
    CubicI,
    /// Cubic, all faces centred.
    CubicF,
    /// Monoclinic, B-centred: the setting written for WIEN2k.
    MonoclinicB,
    /// Orthorhombic, B-centred: read from a struct file only.
    OrthorhombicB,
}

use Lattice::*;

impl Lattice {
    /// The name printed in the report.
    pub fn name(self) -> &'static str {
        match self {
            Triclinic => "Triclinic",
            MonoclinicP => "Monoclinic primitive",
            MonoclinicA => "Monoclinic A-base centred",
            OrthorhombicP => "Orthorhombic primitive",
            OrthorhombicI => "Orthorhombic body centred",
            OrthorhombicC => "Orthorhombic C-base centred",
            OrthorhombicA => "Orthorhombic A-base centred",
            OrthorhombicF => "Orthorhombic all faces centred",
            TetragonalP => "Tetragonal primitive",
            TetragonalI => "Tetragonal body centred",
            Rhombohedral => "Rhombohedral",
            Hexagonal => "Hexagonal",
            CubicP => "Cubic primitive",
            CubicI => "Cubic body centred",
            CubicF => "Cubic all faces centred",
            MonoclinicB => "Monoclinic B-base centred",
            // never printed: the original has no name for it
            OrthorhombicB => "Orthorhombic B-base centred",
        }
    }

    /// True for the lattices whose conventional cell is primitive.
    pub fn is_primitive(self) -> bool {
        matches!(
            self,
            Triclinic | MonoclinicP | OrthorhombicP | TetragonalP | Hexagonal | CubicP
        )
    }

    /// The primitive vectors as columns, in terms of the conventional ones.
    pub fn primitive_basis(self) -> M3 {
        match self {
            CubicP | Hexagonal | TetragonalP | OrthorhombicP | MonoclinicP | Triclinic => {
                [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]
            }
            CubicI | TetragonalI | OrthorhombicI => [[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]],
            CubicF | OrthorhombicF => [[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]],
            OrthorhombicC => [[0.5, 0.5, 0.0], [-0.5, 0.5, 0.0], [0.0, 0.0, 1.0]],
            OrthorhombicA | MonoclinicA => [[1.0, 0.0, 0.0], [0.0, 0.5, -0.5], [0.0, 0.5, 0.5]],
            Rhombohedral => [
                [-1. / 3., 2. / 3., -1. / 3.],
                [-2. / 3., 1. / 3., 1. / 3.],
                [1. / 3., 1. / 3., 1. / 3.],
            ],
            OrthorhombicB | MonoclinicB => [[0.5, 0.0, 0.5], [0.0, 1.0, 0.0], [-0.5, 0.0, 0.5]],
        }
    }

    /// The centring translations, the zero vector first.
    ///
    /// The original has none for the B-centred orthorhombic lattice, which it only reads.
    pub fn centring(self) -> Vec<V3> {
        let zero = [0., 0., 0.];
        match self {
            CubicP | Hexagonal | TetragonalP | OrthorhombicP | MonoclinicP | Triclinic => vec![zero],
            CubicI | TetragonalI | OrthorhombicI => vec![zero, [0.5, 0.5, 0.5]],
            CubicF | OrthorhombicF => vec![zero, [0., 0.5, 0.5], [0.5, 0., 0.5], [0.5, 0.5, 0.]],
            OrthorhombicC => vec![zero, [0.5, 0.5, 0.]],
            OrthorhombicA | MonoclinicA => vec![zero, [0., 0.5, 0.5]],
            MonoclinicB | OrthorhombicB => vec![zero, [0.5, 0., 0.5]],
            Rhombohedral => vec![zero, [2. / 3., 1. / 3., 1. / 3.], [1. / 3., 2. / 3., 2. / 3.]],
        }
    }
}

/// Lattices that occur only while the reduced cell is classified.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Reduced {
    Final(Lattice),
    MonoclinicC,
    MonoclinicI,
}

/// Cartesian vectors of the cell with edges `a[0]` and angles `a[1]` (degrees), as columns:
/// the first along x, the second in the xy plane.
pub fn cartesian_basis(a: &[[f64; 3]; 2], tol: f64) -> Result<M3, Error> {
    use crate::math::rad;
    for j in 0..3 {
        if a[0][j].abs() < tol || rad(a[1][j]).sin().abs() < tol {
            return Err(Error::Refused("error: degenerated basis".into()));
        }
    }
    let mut t = [[0.0; 3]; 3];
    t[0][0] = a[0][0];
    t[1][0] = a[0][1] * rad(a[1][2]).cos();
    t[1][1] = a[0][1] * rad(a[1][2]).sin();
    t[2][0] = a[0][2] * rad(a[1][1]).cos();
    t[2][1] = a[0][2] * (rad(a[1][0]).cos() - rad(a[1][1]).cos() * rad(a[1][2]).cos()) / rad(a[1][2]).sin();
    t[2][2] = (a[0][2] * a[0][2] - t[2][0] * t[2][0] - t[2][1] * t[2][1]).sqrt();
    crate::math::round_m(&mut t, tol);
    Ok(transp(&t))
}

/// True if `tr` (Cartesian) carries every atom of the cell onto an atom of the same sort.
fn is_translation(cell: &Cell, tr: &V3, t: &M3, t_inv: &M3, tol: f64) -> bool {
    cell.r.iter().zip(&cell.sort).all(|(r, sort)| {
        let moved = mul_mv(t, &reduce(&mul_mv(t_inv, &add(r, tr)), tol));
        cell.r
            .iter()
            .zip(&cell.sort)
            .any(|(other, s)| s == sort && dist(&moved, other) < tol)
    })
}

/// The result of [`basis`].
pub struct Basis {
    /// The lattice found.
    pub lattice: Lattice,
    /// The primitive vectors, as columns.
    pub primitive: M3,
    /// The conventional vectors, as columns.
    pub conventional: M3,
    /// The reduced (triclinic) vectors, as columns.
    pub reduced: M3,
}

/// Finds the true translations of a cell and from them its lattice.
///
/// `cell` holds all atoms in Cartesian coordinates, `single` the positions of the
/// rarest sort (one of them at the origin), `t_in` the vectors of the cell given.
pub fn basis(cell: &Cell, single: &[V3], t_in: &M3, tol: f64) -> Result<Basis, Error> {
    let t_inv = inv(t_in);
    // shortest translation along the first vector
    let mut t1 = column(t_in, 0);
    let mut p = [-t1[1], t1[0], t1[2]];
    let length = norm(&p);
    if length >= tol {
        p = [p[0] / length, p[1] / length, p[2] / length];
    }
    for r in single {
        let d = norm(r);
        if d < tol || r[2].abs() > tol || dot(&p, r).abs() > tol || norm(&t1) <= d {
            continue;
        }
        if is_translation(cell, r, t_in, &t_inv, tol) {
            t1 = *r;
        }
    }
    // the translation of the xy plane nearest to the first vector
    let mut t2 = column(t_in, 1);
    let mut dmin = norm(&t2);
    for r in single {
        let d = dot(&p, r).abs();
        if d < tol || dmin <= d || r[2].abs() > tol {
            continue;
        }
        if is_translation(cell, r, t_in, &t_inv, tol) {
            t2 = *r;
            dmin = d;
        }
    }
    // the translation nearest to the plane
    let mut t3 = column(t_in, 2);
    let mut dmin = norm(&t3);
    for r in single {
        let d = r[2].abs();
        if d < tol || dmin <= d {
            continue;
        }
        if is_translation(cell, r, t_in, &t_inv, tol) {
            t3 = *r;
            dmin = d;
        }
    }
    // shortest vectors spanning the same volume
    let (mut d1, mut d2, mut d3) = (norm(&t1), norm(&t2), norm(&t3));
    let v = volume(&t1, &t2, &t3);
    loop {
        let mut changed = false;
        for i1 in -1..=1 {
            for i2 in -1..=1 {
                for i3 in -1..=1 {
                    let (f1, f2, f3) = (f64::from(i1), f64::from(i2), f64::from(i3));
                    let r = [
                        f1 * t1[0] + f2 * t2[0] + f3 * t3[0],
                        f1 * t1[1] + f2 * t2[1] + f3 * t3[1],
                        f1 * t1[2] + f2 * t2[2] + f3 * t3[2],
                    ];
                    let d = norm(&r);
                    if d < d1 && (d - d1).abs() > tol && (volume(&r, &t2, &t3) - v).abs() < tol {
                        t1 = r;
                        d1 = d;
                        changed = true;
                    } else if d < d2 && (d - d2).abs() > tol && (volume(&t1, &r, &t3) - v).abs() < tol {
                        t2 = r;
                        d2 = d;
                        changed = true;
                    } else if d < d3 && (d - d3).abs() > tol && (volume(&t1, &t2, &r) - v).abs() < tol {
                        t3 = r;
                        d3 = d;
                        changed = true;
                    }
                }
            }
        }
        if !changed {
            break;
        }
    }
    let found = classify([t1, t2, t3], tol)?;
    Ok(Basis {
        lattice: found.lattice,
        primitive: transp(&found.primitive),
        conventional: transp(&found.conventional),
        reduced: transp(&found.reduced),
    })
}

/// Replaces three vectors by the combinations with the coefficients `c` (row `i` gives the new vector `i`).
fn combine(c: [[f64; 3]; 3], t: &mut [V3; 3]) {
    let mut new = [[0.0; 3]; 3];
    for i in 0..3 {
        for k in 0..3 {
            for j in 0..3 {
                new[i][k] += t[j][k] * c[i][j];
            }
        }
    }
    *t = new;
}

struct Classified {
    lattice: Lattice,
    conventional: [V3; 3],
    primitive: [V3; 3],
    reduced: [V3; 3],
}

const MAIN_CONDITIONS: &str = "Error in det_lat_NSM(): the main conditions not satisfied.\n\
Try to change TOL parameter defined in type_sg.h,\n or it may be a bug in the program :-(";
const SPECIAL_CONDITIONS: &str = "Error in det_lat_NSM(): the special conditions not satisfied.\n\
Try to change TOL parameter defined in type_sg.h,or it may be a bug in the program :-(";

/// Reduces three shortest translations to the Niggli cell and reads the lattice from it.
fn classify(mut t: [V3; 3], tol: f64) -> Result<Classified, Error> {
    if gt(norm(&t[0]), norm(&t[1]), tol) {
        t.swap(0, 1);
    }
    if gt(norm(&t[1]), norm(&t[2]), tol) {
        t.swap(1, 2);
    }
    if gt(norm(&t[0]), norm(&t[1]), tol) {
        t.swap(0, 1);
    }
    if lt(det(&t), 0., tol) {
        t[0] = scale(-1., &t[0]);
    }
    let mut iterations = 0;
    loop {
        if iterations == 100 {
            return Err(Error::Refused(
                "Error: basis can not satisfy the specialconditions within 100 iterations.".into(),
            ));
        }
        let mut itype = 0;
        'signs: for i1 in [1., -1.] {
            for i2 in [1., -1.] {
                for i3 in [1., -1.] {
                    if i1 * i2 * i3 < 0. {
                        continue;
                    }
                    let n = [scale(i1, &t[0]), scale(i2, &t[1]), scale(i3, &t[2])];
                    let (s12, s13, s23) = (dot(&n[0], &n[1]), dot(&n[0], &n[2]), dot(&n[1], &n[2]));
                    if gt(s12, 0., tol) && gt(s13, 0., tol) && gt(s23, 0., tol) {
                        itype = 1;
                        t = n;
                        break 'signs;
                    }
                    if le(s12, 0., tol) && le(s13, 0., tol) && le(s23, 0., tol) {
                        itype = 2;
                        t = n;
                        break 'signs;
                    }
                }
            }
        }
        if itype == 0 {
            return Err(Error::Refused(
                "Error: basis can not satisfy the main conditions.".into(),
            ));
        }
        let (s11, s22, s33) = (dot(&t[0], &t[0]), dot(&t[1], &t[1]), dot(&t[2], &t[2]));
        let (s12, s13, s23) = (dot(&t[0], &t[1]), dot(&t[0], &t[2]), dot(&t[1], &t[2]));
        let step: Option<[[f64; 3]; 3]> = if eq(s11, s22, tol) && lt(s13.abs(), s23.abs(), tol) {
            Some([[0., -1., 0.], [-1., 0., 0.], [0., 0., -1.]])
        } else if eq(s22, s33, tol) && lt(s12.abs(), s13.abs(), tol) {
            Some([[-1., 0., 0.], [0., 0., -1.], [0., -1., 0.]])
        } else if itype == 1 && eq(s23, s22 / 2., tol) && lt(2. * s13, s12, tol) {
            Some([[-1., 0., 0.], [0., -1., 0.], [0., -1., 1.]])
        } else if itype == 1 && eq(s13, s11 / 2., tol) && lt(2. * s23, s12, tol) {
            Some([[-1., 0., 0.], [0., -1., 0.], [-1., 0., 1.]])
        } else if itype == 1 && eq(s12, s11 / 2., tol) && lt(2. * s23, s13, tol) {
            Some([[-1., 0., 0.], [-1., 1., 0.], [0., 0., -1.]])
        } else if itype == 2 && eq(s23, -s22 / 2., tol) && ne(s12, 0., tol) {
            Some([[1., 0., 0.], [0., -1., 0.], [0., -1., -1.]])
        } else if itype == 2 && eq(s13, -s11 / 2., tol) && ne(s12, 0., tol) {
            Some([[-1., 0., 0.], [0., 1., 0.], [-1., 0., -1.]])
        } else if itype == 2 && eq(s12, -s11 / 2., tol) && ne(s13, 0., tol) {
            Some([[-1., 0., 0.], [-1., -1., 0.], [0., 0., 1.]])
        } else if itype == 2
            && eq(s23, (s11 + s22 - 2. * s13.abs() - 2. * s12.abs()) / 2., tol)
            && lt(2. * s13.abs() + s12.abs(), s11, tol)
        {
            Some([[-1., 0., 0.], [0., -1., 0.], [1., 1., 1.]])
        } else {
            None
        };
        match step {
            Some(c) => combine(c, &mut t),
            None => break,
        }
        iterations += 1;
    }
    // the main and the special conditions once more
    let (s11, s22, s33) = (dot(&t[0], &t[0]), dot(&t[1], &t[1]), dot(&t[2], &t[2]));
    let (s12, s13, s23) = (dot(&t[0], &t[1]), dot(&t[0], &t[2]), dot(&t[1], &t[2]));
    let itype = if gt(s12, 0., tol) && gt(s13, 0., tol) && gt(s23, 0., tol) {
        1
    } else {
        2
    };
    let main = || Error::Refused(MAIN_CONDITIONS.into());
    let special = || Error::Refused(SPECIAL_CONDITIONS.into());
    if itype == 1 {
        if !(le(s11, s22, tol)
            && le(s22, s33, tol)
            && le(s23, s22 / 2., tol)
            && le(s13, s11 / 2., tol)
            && le(s12, s11 / 2., tol))
        {
            return Err(main());
        }
        if (eq(s11, s22, tol) && !le(s23, s13, tol))
            || (eq(s22, s33, tol) && !le(s13, s12, tol))
            || (eq(s23, s22 / 2., tol) && !le(s12, 2. * s13, tol))
            || (eq(s13, s11 / 2., tol) && !le(s12, 2. * s23, tol))
            || (eq(s12, s11 / 2., tol) && !le(s13, 2. * s23, tol))
        {
            return Err(special());
        }
    } else {
        if !(le(s11, s22, tol)
            && le(s22, s33, tol)
            && le(s23.abs(), s22 / 2., tol)
            && le(s13.abs(), s11 / 2., tol)
            && le(s12.abs(), s11 / 2., tol)
            && le(s23.abs() + s13.abs() + s12.abs(), (s11 + s22) / 2., tol))
        {
            return Err(main());
        }
        if (eq(s11, s22, tol) && !le(s23.abs(), s13.abs(), tol))
            || (eq(s22, s33, tol) && !le(s13.abs(), s12.abs(), tol))
            || (eq(s23.abs(), s22 / 2., tol) && !le(s12, 0., tol))
            || (eq(s13.abs(), s11 / 2., tol) && !le(s12, 0., tol))
            || (eq(s12.abs(), s11 / 2., tol) && !le(s13, 0., tol))
            || (eq(s23.abs() + s13.abs() + s12.abs(), (s11 + s22) / 2., tol)
                && !le(s11, 2. * s13.abs() + s12.abs(), tol))
        {
            return Err(special());
        }
    }
    let reduced = t;
    let (c, kind) = niggli_case(itype, [s11, s22, s33, s23, s13, s12], tol);
    combine(c, &mut t);
    // monoclinic: from the unique axis b to the unique axis c, centred cells to A
    let lattice = match kind {
        Reduced::Final(MonoclinicP) => {
            combine([[0., 0., 1.], [1., 0., 0.], [0., 1., 0.]], &mut t);
            MonoclinicP
        }
        Reduced::MonoclinicC => {
            combine([[0., 0., 1.], [1., 0., 0.], [0., 1., 0.]], &mut t);
            MonoclinicA
        }
        Reduced::MonoclinicI => {
            combine([[0., 0., 1.], [1., 0., 0.], [0., 1., 0.]], &mut t);
            combine([[0., -1., 0.], [1., 1., 0.], [0., 0., 1.]], &mut t);
            MonoclinicA
        }
        Reduced::Final(lattice) => lattice,
    };
    let mut primitive = t;
    combine(transp(&lattice.primitive_basis()), &mut primitive);
    Ok(Classified {
        lattice,
        conventional: t,
        primitive,
        reduced,
    })
}

/// The 44 cases of table 9.3.1 of International Tables (1992), in the order the original tests them:
/// the coefficients of the conventional vectors over the reduced ones, and the lattice.
/// `s` holds A, B, C, D, E, F of the table.
fn niggli_case(itype: i32, s: [f64; 6], tol: f64) -> ([[f64; 3]; 3], Reduced) {
    use Reduced::{Final, MonoclinicC, MonoclinicI};
    let [a, b, c, d, e, f] = s;
    let q = |x: f64, y: f64| eq(x, y, tol);
    let i = |m: [i8; 9]| {
        [
            [f64::from(m[0]), f64::from(m[1]), f64::from(m[2])],
            [f64::from(m[3]), f64::from(m[4]), f64::from(m[5])],
            [f64::from(m[6]), f64::from(m[7]), f64::from(m[8])],
        ]
    };
    let one = [1, 0, 0, 0, 1, 0, 0, 0, 1];
    let sum = 2. * (d + e + f).abs();
    if q(a, b) && q(a, c) {
        if itype == 1 && q(d, a / 2.) && q(e, a / 2.) && q(f, a / 2.) {
            return (i([1, -1, 1, 1, 1, -1, -1, 1, 1]), Final(CubicF)); // 1
        } else if itype == 1 && q(e, d) && q(f, d) {
            return (i([1, -1, 0, -1, 0, 1, -1, -1, -1]), Final(Rhombohedral)); // 2
        } else if itype == 2 && q(d, 0.) && q(e, 0.) && q(f, 0.) {
            return (i(one), Final(CubicP)); // 3
        } else if itype == 2 && q(d, -a / 3.) && q(e, -a / 3.) && q(f, -a / 3.) {
            return (i([1, 0, 1, 1, 1, 0, 0, 1, 1]), Final(CubicI)); // 5
        } else if itype == 2 && q(e, d) && q(f, d) {
            return (i([1, -1, 0, -1, 0, 1, -1, -1, -1]), Final(Rhombohedral)); // 4
        } else if itype == 2 && q(sum, a + b) && q(e, d) {
            return (i([0, 1, 1, 1, 0, 1, 1, 1, 0]), Final(TetragonalI)); // 6
        } else if itype == 2 && q(sum, a + b) && q(f, e) {
            return (i([1, 0, 1, 1, 1, 0, 0, 1, 1]), Final(TetragonalI)); // 7
        } else if itype == 2 && q(sum, a + b) {
            return (i([-1, -1, 0, -1, 0, -1, 0, -1, -1]), Final(OrthorhombicI));
            // 8
        }
    }
    if q(a, b) {
        if itype == 1 && q(d, a / 2.) && q(e, a / 2.) && q(f, a / 2.) {
            return (i([1, 0, 0, -1, 1, 0, -1, -1, 3]), Final(Rhombohedral)); // 9
        } else if itype == 1 && q(e, d) {
            return (i([1, 1, 0, 1, -1, 0, 0, 0, -1]), MonoclinicC); // 10
        } else if itype == 2 && q(d, 0.) && q(e, 0.) && q(f, 0.) {
            return (i(one), Final(TetragonalP)); // 11
        } else if itype == 2 && q(d, 0.) && q(e, 0.) && q(f, -a / 2.) {
            return (i(one), Final(Hexagonal)); // 12
        } else if itype == 2 && q(d, 0.) && q(e, 0.) {
            return (i([1, 1, 0, -1, 1, 0, 0, 0, 1]), Final(OrthorhombicC)); // 13
        } else if itype == 2 && q(d, -a / 2.) && q(e, -a / 2.) && q(f, 0.) {
            return (i([1, 0, 0, 0, 1, 0, 1, 1, 2]), Final(TetragonalI)); // 15
        } else if itype == 2 && q(sum, a + b) && q(e, d) {
            return (i([-1, -1, 0, 1, -1, 0, 1, 1, 2]), Final(OrthorhombicF)); // 16
        } else if itype == 2 && q(e, d) {
            return (i([1, 1, 0, -1, 1, 0, 0, 0, 1]), MonoclinicC); // 14
        } else if itype == 2 && q(sum, a + b) {
            return (i([1, -1, 0, -1, -1, 0, -1, 0, -1]), MonoclinicC); // 17
        }
    }
    if q(b, c) {
        if itype == 1 && q(d, a / 4.) && q(e, a / 2.) && q(f, a / 2.) {
            return (i([0, -1, 1, 1, -1, -1, 1, 0, 0]), Final(TetragonalI)); // 18
        } else if itype == 1 && q(e, a / 2.) && q(f, a / 2.) {
            return (i([-1, 0, 0, 0, -1, 1, -1, 1, 1]), Final(OrthorhombicI)); // 19
        } else if itype == 1 && q(f, e) {
            return (i([0, 1, 1, 0, 1, -1, -1, 0, 0]), MonoclinicC); // 20
        } else if itype == 2 && q(d, 0.) && q(e, 0.) && q(f, 0.) {
            return (i([0, 1, 0, 0, 0, 1, 1, 0, 0]), Final(TetragonalP)); // 21
        } else if itype == 2 && q(d, -b / 2.) && q(e, 0.) && q(f, 0.) {
            return (i([0, 1, 0, 0, 0, 1, 1, 0, 0]), Final(Hexagonal)); // 22
        } else if itype == 2 && q(e, 0.) && q(f, 0.) {
            return (i([0, 1, 1, 0, -1, 1, 1, 0, 0]), Final(OrthorhombicC)); // 23
        } else if itype == 2 && q(sum, a + b) && q(e, -a / 3.) && q(f, -a / 3.) {
            return (i([1, 2, 1, 0, -1, 1, 1, 0, 0]), Final(Rhombohedral)); // 24
        } else if itype == 2 && q(f, e) {
            return (i([0, 1, 1, 0, -1, 1, 1, 0, 0]), MonoclinicC); // 25
        }
    }
    if itype == 1 && q(d, a / 4.) && q(e, a / 2.) && q(f, a / 2.) {
        (i([1, 0, 0, -1, 2, 0, -1, 0, 2]), Final(OrthorhombicF)) // 26
    } else if itype == 1 && q(e, a / 2.) && q(f, a / 2.) {
        (i([-1, 2, 0, -1, 0, 0, 0, -1, 1]), MonoclinicC) // 27
    } else if itype == 1 && q(e, a / 2.) && q(f, 2. * d) {
        (i([-1, 0, 0, -1, 0, 2, 0, 1, 0]), MonoclinicC) // 28
    } else if itype == 1 && q(e, 2. * d) && q(f, a / 2.) {
        (i([1, 0, 0, 1, -2, 0, 0, 0, -1]), MonoclinicC) // 29
    } else if itype == 1 && q(d, b / 2.) && q(f, 2. * e) {
        (i([0, 1, 0, 0, 1, -2, -1, 0, 0]), MonoclinicC) // 30
    } else if itype == 1 {
        (i(one), Final(Triclinic)) // 31
    } else if q(d, 0.) && q(e, 0.) && q(f, 0.) {
        (i(one), Final(OrthorhombicP)) // 32
    } else if q(d, -b / 2.) && q(e, 0.) && q(f, 0.) {
        (i([0, -1, 0, 0, 1, 2, -1, 0, 0]), Final(OrthorhombicC)) // 40
    } else if q(e, 0.) && q(f, 0.) {
        (i([0, -1, 0, -1, 0, 0, 0, 0, -1]), Final(MonoclinicP)) // 35
    } else if q(d, 0.) && q(e, -a / 2.) && q(f, 0.) {
        (i([1, 0, 0, -1, 0, -2, 0, 1, 0]), Final(OrthorhombicC)) // 36
    } else if q(d, 0.) && q(f, 0.) {
        (i(one), Final(MonoclinicP)) // 33
    } else if q(d, 0.) && q(e, 0.) && q(f, -a / 2.) {
        (i([-1, 0, 0, 1, 2, 0, 0, 0, -1]), Final(OrthorhombicC)) // 38
    } else if q(d, 0.) && q(e, 0.) {
        (i([-1, 0, 0, 0, 0, -1, 0, -1, 0]), Final(MonoclinicP)) // 34
    } else if q(d, -b / 2.) && q(e, -a / 2.) && q(f, 0.) {
        (i([-1, 0, 0, 0, -1, 0, 1, 1, 2]), Final(OrthorhombicI)) // 42
    } else if q(d, -b / 2.) && q(f, 0.) {
        (i([0, -1, -2, 0, -1, 0, -1, 0, 0]), MonoclinicC) // 41
    } else if q(e, -a / 2.) && q(f, 0.) {
        (i([1, 0, 2, 1, 0, 0, 0, 1, 0]), MonoclinicC) // 37
    } else if q(e, 0.) && q(f, -a / 2.) {
        (i([-1, -2, 0, -1, 0, 0, 0, 0, -1]), MonoclinicC) // 39
    } else if q(sum, a + b) && q((2. * d + f).abs(), b) {
        (i([-1, 0, 0, -1, -1, -2, 0, -1, 0]), MonoclinicI) // 43
    } else {
        (i(one), Final(Triclinic)) // 44
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lattice_of(vectors: [V3; 3]) -> Lattice {
        classify(vectors, 1e-4).map(|c| c.lattice).unwrap_or(Triclinic)
    }

    #[test]
    fn primitive_vectors_of_the_cubic_lattices_are_recognised() {
        assert_eq!(lattice_of([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]), CubicP);
        assert_eq!(lattice_of([[0., 0.5, 0.5], [0.5, 0., 0.5], [0.5, 0.5, 0.]]), CubicF);
        assert_eq!(
            lattice_of([[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]]),
            CubicI
        );
    }

    #[test]
    fn hexagonal_and_tetragonal_cells_are_recognised() {
        let h = 3f64.sqrt() / 2.;
        assert_eq!(lattice_of([[1., 0., 0.], [-0.5, h, 0.], [0., 0., 1.6]]), Hexagonal);
        assert_eq!(lattice_of([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.3]]), TetragonalP);
        assert_eq!(lattice_of([[1., 0., 0.], [0., 1.2, 0.], [0., 0., 1.5]]), OrthorhombicP);
    }

    #[test]
    fn centring_and_primitive_basis_agree() {
        for lattice in [CubicI, CubicF, OrthorhombicC, OrthorhombicA, Rhombohedral, MonoclinicB] {
            let d = det(&lattice.primitive_basis());
            assert!(
                (d.abs() * lattice.centring().len() as f64 - 1.).abs() < 1e-12,
                "{lattice:?}"
            );
        }
    }
}
