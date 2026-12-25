//! Point groups: which crystal family a set of operations belongs to, the
//! conventional axes that go with it, and the identification of the group.

use crate::lattice::Lattice::{self, *};
use crate::math::{dist_m, M3, ONE, V3};
use crate::tables::op::*;
use crate::tables::POINT_GROUPS;

/// A symmetry operation: a matrix and a translation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Operation {
    /// The rotation part.
    pub m: M3,
    /// The translation part.
    pub t: V3,
}

/// One line of the decision tables of the orthorhombic and monoclinic families:
/// if the operations after the identity are one of `patterns` and the lattice is
/// one of `from`, the lattice becomes `to` (`None`: unchanged) with the new
/// vectors `basis` (columns, in terms of the old conventional ones).
pub(crate) struct Rule {
    patterns: &'static [&'static [u8]],
    from: &'static [Lattice],
    to: Option<Lattice>,
    basis: M3,
}

fn by_rules(rules: &[Rule], lattice: Lattice, ops: &[u8]) -> Option<(Lattice, M3)> {
    rules
        .iter()
        .find(|rule| {
            rule.from.contains(&lattice)
                && rule
                    .patterns
                    .iter()
                    .any(|p| ops.len() > p.len() && ops[1..=p.len()] == **p)
        })
        .map(|rule| (rule.to.unwrap_or(lattice), rule.basis))
}

fn cubic(lattice: Lattice, ops: &[u8]) -> Option<(Lattice, M3)> {
    if ![12, 24, 48].contains(&ops.len()) {
        return None;
    }
    let axes = ops
        .iter()
        .filter(|o| [C3P111, C3P_11_1, C3P_1_11, S3P111, S3P_11_1, S3P_1_11].contains(o))
        .count();
    (axes == 3 || axes == 6).then_some((lattice, ONE))
}

fn hexagonal(lattice: Lattice, ops: &[u8]) -> Option<(Lattice, M3)> {
    if ![6, 12, 24].contains(&ops.len()) || lattice != Hexagonal {
        return None;
    }
    ops.iter()
        .any(|&o| o == C6P001H || o == S6P001H)
        .then_some((lattice, ONE))
}

fn trigonal(lattice: Lattice, ops: &[u8]) -> Option<(Lattice, M3)> {
    if ![3, 6, 12].contains(&ops.len()) {
        return None;
    }
    // hexagonal axes for a threefold axis along one of the body diagonals of a cube
    let diagonals: Option<[M3; 4]> = match lattice {
        CubicP => Some([
            [[1., 0., 1.], [-1., 1., 1.], [0., -1., 1.]],
            [[1., 0., 1.], [1., -1., -1.], [0., 1., -1.]],
            [[-1., 0., -1.], [-1., 1., 1.], [0., 1., -1.]],
            [[-1., 0., -1.], [1., -1., -1.], [0., -1., 1.]],
        ]),
        CubicI => Some([
            [[-1., 0., 0.5], [1., -1., 0.5], [0., 1., 0.5]],
            [[-1., 0., 0.5], [-1., 1., -0.5], [0., -1., -0.5]],
            [[1., 0., -0.5], [1., -1., 0.5], [0., -1., -0.5]],
            [[1., 0., -0.5], [-1., 1., -0.5], [0., 1., 0.5]],
        ]),
        CubicF => Some([
            [[-0.5, 0., 1.], [0.5, -0.5, 1.], [0., 0.5, 1.]],
            [[-0.5, 0., 1.], [-0.5, 0.5, -1.], [0., -0.5, -1.]],
            [[0.5, 0., -1.], [0.5, -0.5, 1.], [0., -0.5, -1.]],
            [[0.5, 0., -1.], [-0.5, 0.5, -1.], [0., 0.5, 1.]],
        ]),
        _ => None,
    };
    if let Some(bases) = diagonals {
        for &o in ops {
            for (axis, basis) in [C3P111, C3P1_1_1, C3P_11_1, C3P_1_11].into_iter().zip(bases) {
                if o == axis {
                    return Some((Rhombohedral, basis));
                }
            }
        }
    }
    if (lattice == Hexagonal || lattice == Rhombohedral) && ops.contains(&C3P001H) {
        return Some((lattice, ONE));
    }
    None
}

fn tetragonal(lattice: Lattice, ops: &[u8]) -> Option<(Lattice, M3)> {
    if ![4, 8, 16].contains(&ops.len()) {
        return None;
    }
    let new = match lattice {
        CubicP => TetragonalP,
        CubicI | CubicF => TetragonalI,
        TetragonalP | TetragonalI | Hexagonal => lattice,
        _ => return None,
    };
    let cubic_pi = lattice == CubicP || lattice == CubicI;
    for &o in ops {
        if o == C4P001 || o == S4P001 {
            if cubic_pi || lattice == TetragonalP || lattice == TetragonalI {
                return Some((new, ONE));
            } else if lattice == CubicF {
                return Some((new, [[0.5, 0.5, 0.], [-0.5, 0.5, 0.], [0., 0., 1.]]));
            }
        }
        if o == C4P010 || o == S4P010 {
            if cubic_pi {
                return Some((new, [[0., 1., 0.], [0., 0., 1.], [1., 0., 0.]]));
            } else if lattice == CubicF {
                return Some((new, [[-0.5, 0.5, 0.], [0., 0., 1.], [0.5, 0.5, 0.]]));
            }
        }
        if o == C4P100 || o == S4P100 {
            if cubic_pi {
                return Some((new, [[0., 0., 1.], [1., 0., 0.], [0., 1., 0.]]));
            } else if lattice == CubicF {
                return Some((new, [[0., 0., 1.], [0.5, 0.5, 0.], [-0.5, 0.5, 0.]]));
            }
        }
    }
    None
}

pub(crate) fn orthorhombic(lattice: Lattice, ops: &[u8]) -> Option<(Lattice, M3)> {
    if ![4, 8].contains(&ops.len()) {
        return None;
    }
    by_rules(&ORTHORHOMBIC_RULES, lattice, ops)
}

pub(crate) fn monoclinic(lattice: Lattice, ops: &[u8]) -> Option<(Lattice, M3)> {
    if ![2, 4].contains(&ops.len()) {
        return None;
    }
    by_rules(&MONOCLINIC_RULES, lattice, ops)
}

fn triclinic(ops: &[u8], reduced: &M3) -> Option<(Lattice, M3)> {
    (ops.len() == 1 || ops.len() == 2).then_some((Triclinic, *reduced))
}

/// The lattice and the conventional vectors (columns, over the old ones) that go
/// with the operations found. `ops` holds the numbers of the operations and is
/// sorted here; `reduced` is the basis used when only the triclinic family is left.
/// The error is the message of the original.
pub fn conventional_axes(lattice: Lattice, ops: &mut [u8], reduced: &M3) -> Result<(Lattice, M3), &'static str> {
    ops.sort_unstable();
    let ops = &*ops;
    let (found, family) = match lattice {
        CubicP | CubicI | CubicF => (
            cubic(lattice, ops)
                .or_else(|| trigonal(lattice, ops))
                .or_else(|| tetragonal(lattice, ops))
                .or_else(|| orthorhombic(lattice, ops))
                .or_else(|| monoclinic(lattice, ops))
                .or_else(|| triclinic(ops, reduced)),
            "CUBIC",
        ),
        Hexagonal => (
            hexagonal(lattice, ops)
                .or_else(|| trigonal(lattice, ops))
                .or_else(|| orthorhombic(lattice, ops))
                .or_else(|| monoclinic(lattice, ops))
                .or_else(|| triclinic(ops, reduced)),
            "HEXAGONAL",
        ),
        Rhombohedral => (
            trigonal(lattice, ops)
                .or_else(|| monoclinic(lattice, ops))
                .or_else(|| triclinic(ops, reduced)),
            "RHOMBOHEDRAL",
        ),
        TetragonalP | TetragonalI => (
            tetragonal(lattice, ops)
                .or_else(|| orthorhombic(lattice, ops))
                .or_else(|| monoclinic(lattice, ops))
                .or_else(|| triclinic(ops, reduced)),
            "TETRAGONAL",
        ),
        OrthorhombicP | OrthorhombicI | OrthorhombicA | OrthorhombicC | OrthorhombicF => (
            orthorhombic(lattice, ops)
                .or_else(|| monoclinic(lattice, ops))
                .or_else(|| triclinic(ops, reduced)),
            "ORTHOROMBIC",
        ),
        // the original names the monoclinic family in the triclinic message too
        MonoclinicP | MonoclinicA => (
            monoclinic(lattice, ops).or_else(|| triclinic(ops, reduced)),
            "MONOCLINIC",
        ),
        Triclinic => (triclinic(ops, reduced), "MONOCLINIC"),
        MonoclinicB | OrthorhombicB => (None, "?"),
    };
    found.ok_or(match family {
        "CUBIC" => "Error lat==CUBIC in det_pgrp()",
        "HEXAGONAL" => "Error lat==HEXAGONAL in det_pgrp()",
        "RHOMBOHEDRAL" => "Error lat==RHOMBOHEDRAL in det_pgrp()",
        "TETRAGONAL" => "Error lat==TETRAGONAL in det_pgrp()",
        "ORTHOROMBIC" => "Error lat==ORTHOROMBIC in det_pgrp()",
        "MONOCLINIC" => "Error lat==MONOCLINIC in det_pgrp()",
        _ => "Error in det_pgrp(): lattice not supported",
    })
}

/// Finds the point group whose matrices are those of `ops` and puts the
/// operations into the order of its table. Returns the index of the group;
/// as in the original, the first group if none fits.
pub fn identify(ops: &mut [Operation], tol: f64) -> usize {
    for (index, group) in POINT_GROUPS.iter().enumerate() {
        if group.matrices.len() != ops.len() {
            continue;
        }
        let mut translations = vec![[0.0; 3]; ops.len()];
        let all = ops
            .iter()
            .all(|o| match group.matrices.iter().position(|m| dist_m(&o.m, m) < tol) {
                Some(j) => {
                    translations[j] = o.t;
                    true
                }
                None => false,
            });
        if all {
            for (o, (m, t)) in ops.iter_mut().zip(group.matrices.iter().zip(translations)) {
                *o = Operation { m: *m, t };
            }
            return index;
        }
    }
    0
}

pub(crate) const ORTHORHOMBIC_RULES: [Rule; 50] = [
    Rule {
        patterns: &[&[C2001H, C2110H, C21_10H], &[C2001H, MX_XZH, MXXZH]],
        from: &[Hexagonal],
        to: Some(OrthorhombicC),
        basis: [[1.0, 1.0, 0.0], [-1.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2001H, C2100H, C2120H], &[C2001H, MX2XZH, MX0ZH]],
        from: &[Hexagonal],
        to: Some(OrthorhombicC),
        basis: [[1.0, 1.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2001H, C2010H, C2210H], &[C2001H, M2XXZH, M0YZH]],
        from: &[Hexagonal],
        to: Some(OrthorhombicC),
        basis: [[2.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C21_10H, MXY0H, MX_XZH]],
        from: &[Hexagonal],
        to: Some(OrthorhombicA),
        basis: [[0.0, -1.0, 1.0], [0.0, -1.0, -1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2100H, MXY0H, MX0ZH]],
        from: &[Hexagonal],
        to: Some(OrthorhombicA),
        basis: [[0.0, -1.0, 1.0], [0.0, -2.0, 0.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2210H, MXY0H, M2XXZH]],
        from: &[Hexagonal],
        to: Some(OrthorhombicA),
        basis: [[0.0, 0.0, 2.0], [0.0, -1.0, 1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2110H, MXY0H, MXXZH]],
        from: &[Hexagonal],
        to: Some(OrthorhombicA),
        basis: [[0.0, 1.0, 1.0], [0.0, -1.0, 1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2120H, MXY0H, MX2XZH]],
        from: &[Hexagonal],
        to: Some(OrthorhombicA),
        basis: [[0.0, 1.0, 1.0], [0.0, 0.0, 2.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2010H, MXY0H, M0YZH]],
        from: &[Hexagonal],
        to: Some(OrthorhombicA),
        basis: [[0.0, 2.0, 0.0], [0.0, 1.0, 1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2001, C2010, C2100], &[C2001, MX0Z, M0YZ]],
        from: &[CubicP, TetragonalP],
        to: Some(OrthorhombicP),
        basis: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2001, C2010, C2100], &[C2001, MX0Z, M0YZ]],
        from: &[CubicI, TetragonalI],
        to: Some(OrthorhombicI),
        basis: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2001, C2010, C2100], &[C2001, MX0Z, M0YZ]],
        from: &[CubicF],
        to: Some(OrthorhombicF),
        basis: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2001, C2010, C2100], &[C2001, MX0Z, M0YZ]],
        from: &[
            OrthorhombicP,
            OrthorhombicC,
            OrthorhombicA,
            OrthorhombicI,
            OrthorhombicF,
        ],
        to: None,
        basis: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2001, C2110, C21_10], &[C2001, MX_XZ, MXXZ]],
        from: &[CubicF],
        to: Some(OrthorhombicI),
        basis: [[0.5, 0.5, 0.0], [-0.5, 0.5, 0.0], [0.0, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2001, C2110, C21_10], &[C2001, MX_XZ, MXXZ]],
        from: &[CubicP, TetragonalP],
        to: Some(OrthorhombicC),
        basis: [[1.0, 1.0, 0.0], [-1.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2001, C2110, C21_10], &[C2001, MX_XZ, MXXZ]],
        from: &[CubicI, TetragonalI],
        to: Some(OrthorhombicF),
        basis: [[1.0, 1.0, 0.0], [-1.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2010, MXY0, M0YZ]],
        from: &[CubicP, TetragonalP],
        to: Some(OrthorhombicP),
        basis: [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2010, MXY0, M0YZ]],
        from: &[CubicI, TetragonalI],
        to: Some(OrthorhombicI),
        basis: [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2010, MXY0, M0YZ]],
        from: &[CubicF],
        to: Some(OrthorhombicF),
        basis: [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2010, MXY0, M0YZ]],
        from: &[OrthorhombicC],
        to: Some(OrthorhombicA),
        basis: [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2010, MXY0, M0YZ]],
        from: &[OrthorhombicP, OrthorhombicI, OrthorhombicF],
        to: None,
        basis: [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2010, C2101, C2_101], &[C2010, M_XYX, MXYX]],
        from: &[CubicF],
        to: Some(OrthorhombicI),
        basis: [[-0.5, 0.5, 0.0], [0.0, 0.0, 1.0], [0.5, 0.5, 0.0]],
    },
    Rule {
        patterns: &[&[C2010, C2101, C2_101], &[C2010, M_XYX, MXYX]],
        from: &[CubicP, TetragonalP],
        to: Some(OrthorhombicC),
        basis: [[-1.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 1.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2010, C2101, C2_101], &[C2010, M_XYX, MXYX]],
        from: &[CubicI, TetragonalI],
        to: Some(OrthorhombicF),
        basis: [[-1.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 1.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2100, MXY0, MX0Z]],
        from: &[CubicP, TetragonalP],
        to: Some(OrthorhombicP),
        basis: [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2100, MXY0, MX0Z]],
        from: &[CubicI, TetragonalI],
        to: Some(OrthorhombicI),
        basis: [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2100, MXY0, MX0Z]],
        from: &[CubicF],
        to: Some(OrthorhombicF),
        basis: [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2100, MXY0, MX0Z]],
        from: &[OrthorhombicC],
        to: Some(OrthorhombicA),
        basis: [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2100, MXY0, MX0Z]],
        from: &[OrthorhombicP, OrthorhombicI, OrthorhombicF],
        to: None,
        basis: [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2100, C2011, C201_1], &[C2100, MXY_Y, MXYY]],
        from: &[CubicF],
        to: Some(OrthorhombicI),
        basis: [[0.0, 0.0, 1.0], [0.5, 0.5, 0.0], [-0.5, 0.5, 0.0]],
    },
    Rule {
        patterns: &[&[C2100, C2011, C201_1], &[C2100, MXY_Y, MXYY]],
        from: &[CubicP, TetragonalP],
        to: Some(OrthorhombicC),
        basis: [[0.0, 0.0, 1.0], [1.0, 1.0, 0.0], [-1.0, 1.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2100, C2011, C201_1], &[C2100, MXY_Y, MXYY]],
        from: &[CubicI, TetragonalI],
        to: Some(OrthorhombicF),
        basis: [[0.0, 0.0, 1.0], [1.0, 1.0, 0.0], [-1.0, 1.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2110, MXY0, MXXZ]],
        from: &[CubicF],
        to: Some(OrthorhombicI),
        basis: [[0.0, 0.5, 0.5], [0.0, -0.5, 0.5], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2110, MXY0, MXXZ]],
        from: &[CubicP, TetragonalP],
        to: Some(OrthorhombicA),
        basis: [[0.0, 1.0, 1.0], [0.0, -1.0, 1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2110, MXY0, MXXZ]],
        from: &[CubicI, TetragonalI],
        to: Some(OrthorhombicF),
        basis: [[0.0, 1.0, 1.0], [0.0, -1.0, 1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C21_10, MXY0, MX_XZ]],
        from: &[CubicF],
        to: Some(OrthorhombicI),
        basis: [[0.0, -0.5, 0.5], [0.0, -0.5, -0.5], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C21_10, MXY0, MX_XZ]],
        from: &[CubicP, TetragonalP],
        to: Some(OrthorhombicA),
        basis: [[0.0, -1.0, 1.0], [0.0, -1.0, -1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C21_10, MXY0, MX_XZ]],
        from: &[CubicI, TetragonalI],
        to: Some(OrthorhombicF),
        basis: [[0.0, -1.0, 1.0], [0.0, -1.0, -1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2101, MX0Z, MXYX]],
        from: &[CubicF],
        to: Some(OrthorhombicI),
        basis: [[0.0, -0.5, 0.5], [1.0, 0.0, 0.0], [0.0, 0.5, 0.5]],
    },
    Rule {
        patterns: &[&[C2101, MX0Z, MXYX]],
        from: &[CubicP, TetragonalP],
        to: Some(OrthorhombicA),
        basis: [[0.0, -1.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2101, MX0Z, MXYX]],
        from: &[CubicI, TetragonalI],
        to: Some(OrthorhombicF),
        basis: [[0.0, -1.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2_101, MX0Z, M_XYX]],
        from: &[CubicF],
        to: Some(OrthorhombicI),
        basis: [[0.0, -0.5, -0.5], [1.0, 0.0, 0.0], [0.0, -0.5, 0.5]],
    },
    Rule {
        patterns: &[&[C2_101, MX0Z, M_XYX]],
        from: &[CubicP, TetragonalP],
        to: Some(OrthorhombicA),
        basis: [[0.0, -1.0, -1.0], [1.0, 0.0, 0.0], [0.0, -1.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2_101, MX0Z, M_XYX]],
        from: &[CubicI, TetragonalI],
        to: Some(OrthorhombicF),
        basis: [[0.0, -1.0, -1.0], [1.0, 0.0, 0.0], [0.0, -1.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2011, M0YZ, MXYY]],
        from: &[CubicF],
        to: Some(OrthorhombicI),
        basis: [[1.0, 0.0, 0.0], [0.0, 0.5, 0.5], [0.0, -0.5, 0.5]],
    },
    Rule {
        patterns: &[&[C2011, M0YZ, MXYY]],
        from: &[CubicP, TetragonalP],
        to: Some(OrthorhombicA),
        basis: [[1.0, 0.0, 0.0], [0.0, 1.0, 1.0], [0.0, -1.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2011, M0YZ, MXYY]],
        from: &[CubicI, TetragonalI],
        to: Some(OrthorhombicF),
        basis: [[1.0, 0.0, 0.0], [0.0, 1.0, 1.0], [0.0, -1.0, 1.0]],
    },
    Rule {
        patterns: &[&[C201_1, M0YZ, MXY_Y]],
        from: &[CubicF],
        to: Some(OrthorhombicI),
        basis: [[1.0, 0.0, 0.0], [0.0, -0.5, 0.5], [0.0, -0.5, -0.5]],
    },
    Rule {
        patterns: &[&[C201_1, M0YZ, MXY_Y]],
        from: &[CubicP, TetragonalP],
        to: Some(OrthorhombicA),
        basis: [[1.0, 0.0, 0.0], [0.0, -1.0, 1.0], [0.0, -1.0, -1.0]],
    },
    Rule {
        patterns: &[&[C201_1, M0YZ, MXY_Y]],
        from: &[CubicI, TetragonalI],
        to: Some(OrthorhombicF),
        basis: [[1.0, 0.0, 0.0], [0.0, -1.0, 1.0], [0.0, -1.0, -1.0]],
    },
];

pub(crate) const MONOCLINIC_RULES: [Rule; 43] = [
    Rule {
        patterns: &[&[C2001H], &[MXY0H]],
        from: &[Hexagonal],
        to: Some(MonoclinicP),
        basis: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C21_10H], &[MXXZH]],
        from: &[Hexagonal],
        to: Some(MonoclinicA),
        basis: [[0.0, -1.0, 1.0], [0.0, -1.0, -1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2100H], &[MX2XZH]],
        from: &[Hexagonal],
        to: Some(MonoclinicA),
        basis: [[0.0, -1.0, 1.0], [0.0, -2.0, 0.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2210H], &[M0YZH]],
        from: &[Hexagonal],
        to: Some(MonoclinicA),
        basis: [[0.0, 0.0, 2.0], [0.0, -1.0, 1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2110H], &[MX_XZH]],
        from: &[Hexagonal],
        to: Some(MonoclinicA),
        basis: [[0.0, 1.0, 1.0], [0.0, -1.0, 1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2120H], &[MX0ZH]],
        from: &[Hexagonal],
        to: Some(MonoclinicA),
        basis: [[0.0, 1.0, 1.0], [0.0, 0.0, 2.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2010H], &[M2XXZH]],
        from: &[Hexagonal],
        to: Some(MonoclinicA),
        basis: [[0.0, 2.0, 0.0], [0.0, 1.0, 1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2100H], &[MX2XZH]],
        from: &[Rhombohedral],
        to: Some(MonoclinicA),
        basis: [[0.0, 1.0 / 3.0, 1.0], [0.0, 2.0 / 3.0, 0.0], [-1.0, 2.0 / 3.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2110H], &[MX_XZH]],
        from: &[Rhombohedral],
        to: Some(MonoclinicA),
        basis: [[0.0, 1.0 / 3.0, 1.0], [0.0, -1.0 / 3.0, 1.0], [1.0, 2.0 / 3.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2010H], &[M2XXZH]],
        from: &[Rhombohedral],
        to: Some(MonoclinicA),
        basis: [[0.0, -2.0 / 3.0, 0.0], [0.0, -1.0 / 3.0, 1.0], [-1.0, 2.0 / 3.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2001], &[MXY0]],
        from: &[CubicP, TetragonalP, OrthorhombicP, MonoclinicP],
        to: Some(MonoclinicP),
        basis: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2001], &[MXY0]],
        from: &[CubicI, TetragonalI, OrthorhombicI],
        to: Some(MonoclinicA),
        basis: [[1.0, -1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2001], &[MXY0]],
        from: &[CubicF, OrthorhombicF],
        to: Some(MonoclinicA),
        basis: [[0.5, -1.0, 0.0], [0.5, 0.0, 0.0], [0.0, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2001], &[MXY0]],
        from: &[OrthorhombicC],
        to: Some(MonoclinicP),
        basis: [[0.5, -1.0, 0.0], [0.5, 0.0, 0.0], [0.0, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2001], &[MXY0]],
        from: &[OrthorhombicA, MonoclinicA],
        to: Some(MonoclinicA),
        basis: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2010], &[MX0Z]],
        from: &[CubicP, TetragonalP, OrthorhombicP],
        to: Some(MonoclinicP),
        basis: [[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2010], &[MX0Z]],
        from: &[CubicI, TetragonalI, OrthorhombicI],
        to: Some(MonoclinicA),
        basis: [[1.0, -1.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2010], &[MX0Z]],
        from: &[CubicF, OrthorhombicF],
        to: Some(MonoclinicA),
        basis: [[0.5, -1.0, 0.0], [0.0, 0.0, 1.0], [-0.5, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2010], &[MX0Z]],
        from: &[OrthorhombicC],
        to: Some(MonoclinicA),
        basis: [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2010], &[MX0Z]],
        from: &[OrthorhombicA],
        to: Some(MonoclinicA),
        basis: [[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2100], &[M0YZ]],
        from: &[CubicP, TetragonalP, OrthorhombicP],
        to: Some(MonoclinicP),
        basis: [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2100], &[M0YZ]],
        from: &[CubicI, TetragonalI, OrthorhombicI],
        to: Some(MonoclinicA),
        basis: [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 1.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2100], &[M0YZ]],
        from: &[CubicF, OrthorhombicF],
        to: Some(MonoclinicA),
        basis: [[0.0, 0.0, 1.0], [0.5, 0.0, 0.0], [-0.5, 1.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2100], &[M0YZ]],
        from: &[OrthorhombicC],
        to: Some(MonoclinicA),
        basis: [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2100], &[M0YZ]],
        from: &[OrthorhombicA],
        to: Some(MonoclinicP),
        basis: [[0.0, 0.0, 1.0], [0.5, 0.0, 0.0], [-0.5, 1.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2110], &[MX_XZ]],
        from: &[CubicP, TetragonalP],
        to: Some(MonoclinicA),
        basis: [[0.0, 1.0, 1.0], [0.0, -1.0, 1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2110], &[MX_XZ]],
        from: &[CubicI, TetragonalI],
        to: Some(MonoclinicA),
        basis: [[-0.5, 0.0, 1.0], [0.5, 0.0, 1.0], [-0.5, 1.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2110], &[MX_XZ]],
        from: &[CubicF],
        to: Some(MonoclinicA),
        basis: [[0.0, 0.5, 0.5], [0.0, -0.5, 0.5], [1.0, -1.0, 0.0]],
    },
    Rule {
        patterns: &[&[C21_10], &[MXXZ]],
        from: &[CubicP, TetragonalP],
        to: Some(MonoclinicA),
        basis: [[0.0, -1.0, 1.0], [0.0, -1.0, -1.0], [1.0, 0.0, 0.0]],
    },
    Rule {
        patterns: &[&[C21_10], &[MXXZ]],
        from: &[CubicI, TetragonalI],
        to: Some(MonoclinicA),
        basis: [[0.5, 0.0, 1.0], [0.5, 0.0, -1.0], [-0.5, 1.0, 0.0]],
    },
    Rule {
        patterns: &[&[C21_10], &[MXXZ]],
        from: &[CubicF],
        to: Some(MonoclinicA),
        basis: [[0.0, -0.5, 0.5], [0.0, -0.5, -0.5], [1.0, -1.0, 0.0]],
    },
    Rule {
        patterns: &[&[C2101], &[M_XYX]],
        from: &[CubicP],
        to: Some(MonoclinicA),
        basis: [[0.0, -1.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2101], &[M_XYX]],
        from: &[CubicI],
        to: Some(MonoclinicA),
        basis: [[0.5, 0.0, 1.0], [-0.5, 1.0, 0.0], [-0.5, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2101], &[M_XYX]],
        from: &[CubicF],
        to: Some(MonoclinicA),
        basis: [[0.0, -0.5, 0.5], [1.0, -1.0, 0.0], [0.0, 0.5, 0.5]],
    },
    Rule {
        patterns: &[&[C2_101], &[MXYX]],
        from: &[CubicP],
        to: Some(MonoclinicA),
        basis: [[0.0, -1.0, -1.0], [1.0, 0.0, 0.0], [0.0, -1.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2_101], &[MXYX]],
        from: &[CubicI],
        to: Some(MonoclinicA),
        basis: [[0.5, 0.0, -1.0], [-0.5, 1.0, 0.0], [0.5, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2_101], &[MXYX]],
        from: &[CubicF],
        to: Some(MonoclinicA),
        basis: [[0.0, -0.5, -0.5], [1.0, -1.0, 0.0], [0.0, -0.5, 0.5]],
    },
    Rule {
        patterns: &[&[C2011], &[MXY_Y]],
        from: &[CubicP],
        to: Some(MonoclinicA),
        basis: [[1.0, 0.0, 0.0], [0.0, 1.0, 1.0], [0.0, -1.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2011], &[MXY_Y]],
        from: &[CubicI],
        to: Some(MonoclinicA),
        basis: [[-0.5, 1.0, 0.0], [-0.5, 0.0, 1.0], [0.5, 0.0, 1.0]],
    },
    Rule {
        patterns: &[&[C2011], &[MXY_Y]],
        from: &[CubicF],
        to: Some(MonoclinicA),
        basis: [[1.0, -1.0, 0.0], [0.0, 0.5, 0.5], [0.0, -0.5, 0.5]],
    },
    Rule {
        patterns: &[&[C201_1], &[MXYY]],
        from: &[CubicP],
        to: Some(MonoclinicA),
        basis: [[1.0, 0.0, 0.0], [0.0, -1.0, 1.0], [0.0, -1.0, -1.0]],
    },
    Rule {
        patterns: &[&[C201_1], &[MXYY]],
        from: &[CubicI],
        to: Some(MonoclinicA),
        basis: [[-0.5, 1.0, 0.0], [0.5, 0.0, 1.0], [0.5, 0.0, -1.0]],
    },
    Rule {
        patterns: &[&[C201_1], &[MXYY]],
        from: &[CubicF],
        to: Some(MonoclinicA),
        basis: [[1.0, -1.0, 0.0], [0.0, -0.5, 0.5], [0.0, -0.5, -0.5]],
    },
];

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tables::pg;

    #[test]
    fn every_point_group_is_identified_from_its_own_matrices_in_any_order() {
        for (index, group) in POINT_GROUPS.iter().enumerate() {
            let mut ops: Vec<Operation> = group
                .matrices
                .iter()
                .rev()
                .map(|m| Operation { m: *m, t: [0.; 3] })
                .collect();
            assert_eq!(identify(&mut ops, 1e-4), index, "{}", group.name);
            assert_eq!(ops[0].m, ONE);
        }
    }

    #[test]
    fn full_cubic_group_keeps_the_cubic_lattice() {
        let mut ops = POINT_GROUPS[pg::OH].ops.to_vec();
        assert_eq!(conventional_axes(CubicF, &mut ops, &ONE), Ok((CubicF, ONE)));
    }

    #[test]
    fn fourfold_axis_along_x_in_a_cube_gives_a_tetragonal_cell() {
        let mut ops = vec![ONE_OP, C2100, C4P100, C4M100];
        let (lattice, basis) = conventional_axes(CubicP, &mut ops, &ONE).unwrap();
        assert_eq!(lattice, TetragonalP);
        assert_eq!(basis, [[0., 0., 1.], [1., 0., 0.], [0., 1., 0.]]);
    }

    const ONE_OP: u8 = crate::tables::op::ONE;

    /// The lattices in the numbering of the original program.
    const NUMBERED: [Lattice; 15] = [
        Triclinic,
        MonoclinicP,
        MonoclinicA,
        OrthorhombicP,
        OrthorhombicI,
        OrthorhombicC,
        OrthorhombicA,
        OrthorhombicF,
        TetragonalP,
        TetragonalI,
        Rhombohedral,
        Hexagonal,
        CubicP,
        CubicI,
        CubicF,
    ];

    fn answer(found: Option<(Lattice, M3)>) -> String {
        match found {
            None => " -> none".into(),
            Some((lattice, t)) => {
                let number = NUMBERED.iter().position(|l| *l == lattice).unwrap();
                let elements: Vec<String> = t
                    .iter()
                    .flatten()
                    .map(|x| format!("{}", (6. * x).round() as i64))
                    .collect();
                format!(" -> {number} {}", elements.join(" "))
            }
        }
    }

    /// `validation/golden/sgroup/decisions.txt` holds what the functions of the original answer
    /// (written by `tools/sgroup_tables/harness.c`): the orthorhombic and the monoclinic decision
    /// for every lattice and every combination of operations, and the whole choice of axes for
    /// every point group of the tables and for random sets of operations.
    #[test]
    fn decisions_are_those_of_the_original() {
        let golden = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../validation/golden/sgroup/decisions.txt"
        );
        let golden = std::fs::read_to_string(golden).unwrap();
        let mut ours = String::new();
        for (n, lattice) in NUMBERED.iter().enumerate() {
            for nop in [4, 8] {
                for a in 0..72u8 {
                    for b in 0..72u8 {
                        for c in 0..72u8 {
                            let ops = [0, a, b, c, 0, 0, 0, 0];
                            let found = orthorhombic(*lattice, &ops[..nop]);
                            if found.is_some() {
                                ours.push_str(&format!("o {n} {nop} {a} {b} {c}{}\n", answer(found)));
                            }
                        }
                    }
                }
            }
        }
        for (n, lattice) in NUMBERED.iter().enumerate() {
            for nop in [2, 4] {
                for a in 0..72u8 {
                    let mut ops = vec![0u8; nop];
                    ops[1] = a;
                    let found = monoclinic(*lattice, &ops);
                    if found.is_some() {
                        ours.push_str(&format!("m {n} {nop} {a}{}\n", answer(found)));
                    }
                }
            }
        }
        let reduced = [[1., 2., 3.], [4., 5., 6.], [7., 8., 10.]];
        let mut whole = 0;
        for line in golden.lines().filter(|l| l.starts_with('n')) {
            let (question, _) = line.split_once(" ->").unwrap();
            let numbers: Vec<usize> = question[2..].split(' ').map(|x| x.parse().unwrap()).collect();
            let mut ops: Vec<u8> = numbers[2..].iter().map(|&x| x as u8).collect();
            assert_eq!(ops.len(), numbers[1]);
            let found = conventional_axes(NUMBERED[numbers[0]], &mut ops, &reduced).ok();
            ours.push_str(&format!("{question}{}\n", answer(found)));
            whole += 1;
        }
        assert!(whole > 6000);
        assert!(ours == golden, "the decisions differ from the recorded ones");
    }
}
