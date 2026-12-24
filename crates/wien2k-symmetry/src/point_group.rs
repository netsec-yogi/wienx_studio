//! Crystallographic point group of a site, its local axes and the allowed lattice harmonics
//! (`class.f`, `dirdef.f`, `dirdeh.f`, `matrot.f`, `kurki.f`).

use crate::site_operations::{is_hexagonal, SiteOperation};
use wien2k_core::{Error, Result};
use wien2k_geometry::lattice::{transpose, Matrix3};
use wien2k_geometry::Lattice;

/// Largest `l` in the list of lattice harmonics.
const MAX_L: i32 = 6;

/// Kind of point operation: order of the rotation, negative with inversion. `-2` is a mirror.
type Type = i32;

/// The 32 crystallographic point groups.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[allow(missing_docs)] // The names in `symbol` say it all.
pub enum PointGroup {
    C1,
    Ci,
    C2,
    Cs,
    C2h,
    D2,
    C2v,
    D2h,
    C4,
    S4,
    C4h,
    D4,
    C4v,
    D2d,
    D4h,
    C3,
    C3i,
    D3,
    C3v,
    D3d,
    C6,
    C3h,
    C6h,
    D6,
    C6v,
    D3h,
    D6h,
    T,
    Th,
    O,
    Td,
    Oh,
}

/// Trace and determinant identify the kind of operation.
fn operation_type(m: &Matrix3) -> Type {
    let [a, b, c] = m;
    let det =
        a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
    let sign = det.signum() as i32;
    let n = match ((a[0] + b[1] + c[2]) * det).round() as i32 {
        3 => 1,
        2 => 6,
        1 => 4,
        0 => 3,
        _ => 2,
    };
    sign * n
}

impl PointGroup {
    fn identify(operations: &[SiteOperation]) -> Option<Self> {
        use PointGroup::*;
        let types: Vec<Type> = operations.iter().map(|o| operation_type(&o.rotation)).collect();
        let n = |t: Type| types.iter().filter(|x| **x == t).count();
        Some(match (types.len(), n(-1)) {
            (1, _) => C1,
            (2, 1) => Ci,
            (2, _) if n(2) == 1 => C2,
            (2, _) => Cs,
            (4, 1) => C2h,
            (4, _) if n(4) == 2 => C4,
            (4, _) if n(-4) == 2 => S4,
            (4, _) if n(2) == 3 => D2,
            (4, _) => C2v,
            (8, 1) if n(4) == 2 => C4h,
            (8, 1) => D2h,
            (8, _) if n(-4) == 2 => D2d,
            (8, _) if n(-2) == 4 => C4v,
            (8, _) => D4,
            (16, _) => D4h,
            (3, _) => C3,
            (6, 1) => C3i,
            (6, _) if n(6) == 2 => C6,
            (6, _) if n(-6) == 2 => C3h,
            (6, _) if n(-2) == 3 => C3v,
            (6, _) => D3,
            (12, 1) if n(6) == 2 => C6h,
            (12, 1) => D3d,
            (12, _) if n(3) == 8 => T,
            (12, _) if n(-6) == 2 => D3h,
            (12, _) if n(-2) == 6 => C6v,
            (12, _) => D6,
            (24, 1) if n(6) == 2 => D6h,
            (24, 1) => Th,
            (24, _) if n(4) == 6 => O,
            (24, _) => Td,
            (48, _) => Oh,
            _ => return None,
        })
    }

    /// International symbol as printed by WIEN2k.
    pub fn symbol(self) -> &'static str {
        use PointGroup::*;
        match self {
            C1 => "1",
            Ci => "-1",
            C2 => "2",
            Cs => "m",
            C2h => "2/m",
            D2 => "222",
            C2v => "mm2",
            D2h => "mmm",
            C4 => "4",
            S4 => "-4",
            C4h => "4/m",
            D4 => "422",
            C4v => "4mm",
            D2d => "-42m",
            D4h => "4/mmm",
            C3 => "3",
            C3i => "-3",
            D3 => "32",
            C3v => "3m",
            D3d => "-3m",
            C6 => "6",
            C3h => "-6",
            C6h => "6/m",
            D6 => "622",
            C6v => "6mm",
            D3h => "-6m2",
            D6h => "6/mmm",
            T => "23",
            Th => "m3",
            O => "432",
            Td => "-43m",
            Oh => "m3m",
        }
    }

    /// True for the five cubic groups, which use cubic harmonics and a positive atom number.
    pub fn is_cubic(self) -> bool {
        use PointGroup::*;
        matches!(self, T | Th | O | Td | Oh)
    }

    /// Operation whose axis becomes the local z axis.
    fn z_axis(self) -> Option<Type> {
        use PointGroup::*;
        match self {
            C1 | Ci | T | Th | O | Td | Oh => None,
            C2 | C2h | D2 | C2v => Some(2),
            Cs | D2h => Some(-2),
            C4 | C4h | D4 | C4v | D4h => Some(4),
            S4 | D2d => Some(-4),
            C3 | D3 | C3v => Some(3),
            C3i | D3d => Some(-3),
            C6 | C3h | C6h | D6 | C6v | D3h | D6h => Some(6),
        }
    }

    /// Operation whose axis or normal becomes a second local axis.
    fn second_axis(self) -> Option<(Second, Type)> {
        use PointGroup::*;
        match self {
            D2 | D4 | D3 | D6 => Some((Second::Y, 2)),
            C2v | D2h | C4v | D4h | C3v | D3d | C6v | D3h | D6h => Some((Second::Y, -2)),
            D2d => Some((Second::X, 2)),
            _ => None,
        }
    }

    /// Allowed `(l, m)` of the lattice harmonics up to `l = 6`, in the notation of `case.in2`:
    /// negative `l` stands for the sine combination.
    pub fn harmonics(self) -> Vec<(i32, i32)> {
        use PointGroup::*;
        if self.is_cubic() {
            let mut lm = vec![(0, 0), (4, 0), (4, 4), (6, 0), (6, 4)];
            if matches!(self, Th | T) {
                lm.extend([(6, 2), (6, 6)]);
            }
            if matches!(self, Td | T) {
                lm.push((-3, 2));
            }
            return lm;
        }
        // m is a multiple of the order of the main axis, or offset from it for odd l.
        let allowed = |l: i32, m: i32, sine: bool| {
            let even = l % 2 == 0;
            match self {
                C1 => true,
                Ci => even,
                C2 => m % 2 == 0,
                Cs => (l + m) % 2 == 0,
                C2h => even && m % 2 == 0,
                D2 => m % 2 == 0 && sine != even,
                C2v => m % 2 == 0 && !sine,
                D2h => even && m % 2 == 0 && !sine,
                C4 => m % 4 == 0,
                S4 => m % 4 == if even { 0 } else { 2 },
                C4h => even && m % 4 == 0,
                D4 => m % 4 == 0 && sine != even,
                C4v => m % 4 == 0 && !sine,
                D2d => m % 4 == if even { 0 } else { 2 } && sine != even,
                D4h => even && m % 4 == 0 && !sine,
                C3 => m % 3 == 0,
                C3i => even && m % 3 == 0,
                D3 => m % 3 == 0 && sine != even,
                C3v => m % 3 == 0 && !sine,
                D3d => even && m % 3 == 0 && !sine,
                C6 => m % 6 == 0,
                C3h => m % 6 == if even { 0 } else { 3 },
                C6h => even && m % 6 == 0,
                D6 => m % 6 == 0 && sine != even,
                C6v => m % 6 == 0 && !sine,
                D3h => m % 6 == if even { 0 } else { 3 } && !sine,
                D6h => even && m % 6 == 0 && !sine,
                T | Th | O | Td | Oh => false, // handled above
            }
        };
        let mut lm = Vec::new();
        for l in 0..=MAX_L {
            for m in 0..=l {
                if allowed(l, m, false) {
                    lm.push((l, m));
                }
                if m > 0 && allowed(l, m, true) {
                    lm.push((-l, m));
                }
            }
        }
        lm
    }

    fn isplit(self, hexagonal_lattice: bool) -> i32 {
        use PointGroup::*;
        match self {
            _ if self.is_cubic() => 2,
            C1 | Ci | C2 | Cs | C2h | D2 | C2v | D2h => 8,
            C4 | S4 | C4h | D4 | C4v | D2d | D4h if !hexagonal_lattice => -2,
            _ => 4,
        }
    }
}

/// Which local axis the second direction defines.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Second {
    X,
    Y,
}

/// Symmetry of one site.
#[derive(Debug, Clone, PartialEq)]
pub struct SiteSymmetry {
    /// Operations found, in WIEN2k's order.
    pub operations: Vec<SiteOperation>,
    /// Their point group.
    pub group: PointGroup,
    /// `ISPLIT` flag for the partial charges.
    pub isplit: i32,
    /// Local rotation matrix as in `case.struct`: the columns are the local axes.
    pub local_rotation: Matrix3,
    /// Lattice harmonics allowed in the local axes.
    pub harmonics: Vec<(i32, i32)>,
}

/// Axis candidates in WIEN2k's order of preference: (operation number, direction).
type Directions = &'static [(usize, [f64; 3])];

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];
const XY: [f64; 3] = [1.0, 1.0, 0.0];
const MXY: [f64; 3] = [-1.0, 1.0, 0.0];
const XZ: [f64; 3] = [1.0, 0.0, 1.0];
const YZ: [f64; 3] = [0.0, 1.0, 1.0];
const MXZ: [f64; 3] = [-1.0, 0.0, 1.0];
const MYZ: [f64; 3] = [0.0, -1.0, 1.0];
const SQRT3: f64 = 1.732_050_807_568_877_2;
/// In-plane directions of the hexagonal lattice, named by their hexagonal indices.
const H120: [f64; 3] = [1.0, SQRT3, 0.0];
const H1M0: [f64; 3] = [1.0, -SQRT3, 0.0];
const H100: [f64; 3] = [SQRT3, -1.0, 0.0];
const H110: [f64; 3] = [SQRT3, 1.0, 0.0];

/// Directions for the local z axis (`first`) or the second axis.
fn directions(hexagonal: bool, first: bool, x_axis: bool, kind: Type) -> Directions {
    match (hexagonal, kind, first) {
        (true, -2, true) => &[
            (14, Z),
            (16, X),
            (15, H120),
            (17, H1M0),
            (18, H100),
            (19, Y),
            (20, H110),
        ],
        (true, -2, false) => &[(19, Y), (16, X), (15, H120), (17, H1M0), (18, H100), (20, H110)],
        (true, 2, true) => &[(3, Z), (5, X), (4, H120), (6, H1M0), (7, H100), (8, Y), (9, H110)],
        (true, 2, false) => &[(8, Y), (5, X), (4, H120), (6, H1M0), (7, H100), (9, H110)],
        (true, ..) => &[(1, Z)], // three- and sixfold axes are always along z
        (false, -2, true) => &[
            (6, Z),
            (14, XZ),
            (15, YZ),
            (16, MXZ),
            (17, MYZ),
            (8, X),
            (12, XY),
            (13, MXY),
            (7, Y),
        ],
        (false, -2, false) => &[
            (7, Y),
            (8, X),
            (12, XY),
            (13, MXY),
            (14, XZ),
            (15, YZ),
            (16, MXZ),
            (17, MYZ),
            (6, Z),
        ],
        (false, 2, true) => &[
            (5, Z),
            (3, X),
            (4, Y),
            (18, XY),
            (19, MXY),
            (20, XZ),
            (21, YZ),
            (22, MXZ),
            (23, MYZ),
        ],
        (false, 2, false) if x_axis => &[
            (3, X),
            (4, Y),
            (18, XY),
            (19, MXY),
            (20, XZ),
            (21, YZ),
            (22, MXZ),
            (23, MYZ),
            (5, Z),
        ],
        (false, 2, false) => &[
            (4, Y),
            (3, X),
            (18, XY),
            (19, MXY),
            (20, XZ),
            (21, YZ),
            (22, MXZ),
            (23, MYZ),
            (5, Z),
        ],
        (false, 3, _) => &[
            (24, [1.0, 1.0, 1.0]),
            (25, [1.0, 1.0, -1.0]),
            (26, [1.0, -1.0, -1.0]),
            (27, [1.0, -1.0, 1.0]),
        ],
        // dirdef.f gives the direction of operation 31 to operation 30 as well. The axis of
        // operation 30 is used here, otherwise the local axes contradict the lattice harmonics.
        (false, -3, _) => &[
            (28, [1.0, 1.0, 1.0]),
            (29, [-1.0, -1.0, 1.0]),
            (30, [1.0, -1.0, -1.0]),
            (31, [1.0, -1.0, 1.0]),
        ],
        (false, 4, _) => &[(11, Z), (9, X), (10, Y)],
        (false, -4, _) => &[(34, Z), (32, X), (33, Y)],
        _ => &[(1, Z)],
    }
}

fn normalised(v: [f64; 3]) -> [f64; 3] {
    let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    v.map(|x| x / n)
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Some direction perpendicular to the unit vector `z`; `x` for `z` along the z axis.
fn perpendicular(z: [f64; 3]) -> [f64; 3] {
    let nonzero = z.iter().filter(|c| c.abs() > 1e-6).count();
    let last = z.iter().rposition(|c| c.abs() > 1e-6).unwrap_or(2);
    let (next, other) = ((last + 1) % 3, (last + 2) % 3);
    let mut x = [0.0; 3];
    if nonzero == 1 {
        x[next] = 1.0;
    } else {
        x[next] = z[other];
        x[other] = -z[next];
    }
    normalised(x)
}

impl SiteSymmetry {
    /// Identifies the point group formed by `operations` and chooses the local axes.
    ///
    /// # Errors
    /// If the operations do not form a crystallographic point group, which means that the
    /// positions are too inaccurate.
    pub fn classify(operations: Vec<SiteOperation>, lattice: &Lattice) -> Result<Self> {
        let hexagonal = is_hexagonal(lattice);
        let undefined = |what: &str| Error::Invalid(format!("{what} among the {} operations found", operations.len()));
        let group = PointGroup::identify(&operations).ok_or_else(|| undefined("no point group"))?;
        let available = |d: &&(usize, [f64; 3])| operations.iter().any(|o| o.number == d.0);
        let z = match group.z_axis() {
            None => Z,
            Some(kind) => {
                let d = directions(hexagonal, true, false, kind).iter().find(available);
                normalised(d.ok_or_else(|| undefined("no main axis"))?.1)
            }
        };
        let [x, y] = match group.second_axis() {
            None => {
                let x = perpendicular(z);
                [x, cross(z, x)]
            }
            Some((axis, kind)) => {
                let d = directions(hexagonal, false, axis == Second::X, kind)
                    .iter()
                    .filter(available)
                    .map(|d| normalised(d.1))
                    .find(|v| (z[0] * v[0] + z[1] * v[1] + z[2] * v[2]).abs() < 1e-6)
                    .ok_or_else(|| undefined("no second axis"))?;
                match axis {
                    Second::X => [d, cross(z, d)],
                    Second::Y => [cross(d, z), d],
                }
            }
        };
        Ok(Self {
            group,
            isplit: group.isplit(hexagonal),
            local_rotation: transpose(&[x, y, z]),
            harmonics: group.harmonics(),
            operations,
        })
    }
}
