//! The point group of a k-point and the names of its classes (`pntgrp.f`, `classe.f` of `irrep`).
//!
//! A class is named after the rotation of its members and how many they are (`2C4`, `3IC2`); classes of
//! two-fold rotations about different kinds of axes are told apart by a mark (`` ` `` and `"`), rotations in the
//! two senses by `-`. The marks are set by the rules of the original, which follow the axes of the tables of
//! Koster et al. Names are six characters; columns are counted from 1 in the comments as in the original.

use super::operations::Operations;
use super::tables::Table;
use wienx_core::{Error, Result};

fn stop(message: &str) -> Error {
    Error::Invalid(format!("irrep: {message}"))
}

/// The table of the group that the operations `group` make, and the number of its classes.
pub(super) fn point_group(ops: &Operations, group: &[usize]) -> Result<(Table, usize)> {
    let mut classes = 0;
    for i in group {
        // a class is counted at its member with the lowest number
        let mut lower = false;
        for j in group {
            let turned = ops.conjugate[*i][*j];
            if !group.contains(&turned) {
                return Err(stop("the operations of a k-point are no group"));
            }
            if turned < *i {
                lower = true;
                break;
            }
        }
        if !lower {
            classes += 1;
        }
    }
    let mut counts = [0usize; 10];
    for i in group {
        let kind = ops.kind[*i];
        let at = match kind.abs() {
            1 => 0,
            2 => 1,
            3 => 2,
            4 => 3,
            _ => 4,
        };
        counts[if kind > 0 { at } else { at + 5 }] += 1;
    }
    if counts[0] != 1 {
        return Err(stop("the operations of a k-point do not hold the identity once"));
    }
    if counts[5] > 1 {
        return Err(stop("the operations of a k-point hold the inversion more than once"));
    }
    if counts[5] == 1 && (1..5).any(|i| counts[i] != counts[i + 5]) {
        return Err(stop(
            "a group with the inversion has other rotations with it than without",
        ));
    }
    let digit = |n: usize| if n < 10 { char::from(b'0' + n as u8) } else { '*' };
    let text: String = counts[..5]
        .iter()
        .map(|n| digit(*n))
        .chain(std::iter::once(' '))
        .chain(counts[5..].iter().map(|n| digit(*n)))
        .collect();
    Ok((Table::of(group.len(), classes, &text)?, classes))
}

/// The classes of the operations of a k-point.
pub(super) struct Classes {
    /// Per operation of the crystal the name of its class (blank for operations outside the group).
    pub name: Vec<[u8; 6]>,
    /// The operations that give the main axis and the two kinds of secondary axes, where the group has them.
    pub axes: [Option<usize>; 3],
}

/// `classe.f`.
pub(super) fn classes(ops: &Operations, group: &[usize], table: &Table) -> Result<Classes> {
    let n = ops.rotation.len();
    let grp = table.name;
    let mut name = vec![[b' '; 6]; n];
    for g in group {
        name[*g] = ops.name[*g];
    }
    let mut axes: [Option<usize>; 3] = [None; 3];
    let inversion = group.iter().any(|g| ops.kind[*g] == -1);
    // how many members the class of every operation has
    for g in group {
        let mut members: Vec<usize> = Vec::new();
        for j in group {
            let turned = ops.conjugate[*g][*j];
            if !members.contains(&turned) {
                members.push(turned);
            }
        }
        if members.len() >= 2 {
            let digit = b'0' + members.len() as u8;
            if ops.kind[*g] > 0 {
                name[*g][1] = digit;
            } else {
                name[*g][0] = digit;
            }
        }
    }
    let angle_to = |g: usize, axis: usize| {
        let r = &ops.axis[g];
        let length = (r[0].powi(2) + r[1].powi(2) + r[2].powi(2)).sqrt();
        (r[axis] / length, length)
    };
    // the main two-fold axis: the one nearest to z
    let mut best = f64::from(909.0f32);
    for g in group {
        let c = &name[*g];
        if &c[1..4] == b" C2" || (&c[0..4] == b" IC2" && (grp == "C3h" || grp == "D3h" || grp == "Cs ")) {
            let (cosine, _) = angle_to(*g, 2);
            let t = cosine.acos();
            if t <= best {
                axes[0] = Some(*g);
                best = t;
            }
        }
    }
    if grp == "D2d" || grp == "D3h" {
        for g in group {
            let c = &name[*g];
            if &c[0..4] == b" 2C2" || &c[0..4] == b" 3C2" {
                axes[1] = Some(*g);
            }
            if &c[0..4] == b"2IC2" || &c[0..4] == b"3IC2" {
                axes[2] = Some(*g);
            }
        }
    }
    let two = ["D2 ", "C2v", "D2h"].contains(&grp);
    let four = ["D4 ", "C4v", "D4h"].contains(&grp);
    let six = ["D6 ", "C6v", "D6h"].contains(&grp);
    if two || four || six {
        let main = axes[0].ok_or_else(|| stop(&format!("the group {grp} of a k-point has no main two-fold axis")))?;
        let mut best = f64::from(909.0f32);
        let candidate =
            |g: usize, name: &[[u8; 6]]| (!inversion || name[g][1] != b'I') && g != main && &name[g][2..4] == b"C2";
        for i in group {
            if !candidate(*i, &name) {
                continue;
            }
            for j in group {
                if !candidate(*j, &name) {
                    continue;
                }
                // j is of another class than the main axis and than i
                if group
                    .iter()
                    .any(|x| ops.conjugate[*j][*x] == main || ops.conjugate[*j][*x] == *i)
                {
                    continue;
                }
                let (ri, rj, rm) = (&ops.axis[*i], &ops.axis[*j], &ops.axis[main]);
                let length = (ri[0].powi(2) + ri[1].powi(2) + ri[2].powi(2)).sqrt();
                let axxd = [0, 1, 2].map(|c| (ri[c].abs() / length).acos());
                let t = if two {
                    rm[0] * (ri[1] * rj[2] - ri[2] * rj[1])
                        + rm[1] * (ri[2] * rj[0] - ri[0] * rj[2])
                        + rm[2] * (ri[0] * rj[1] - ri[1] * rj[0])
                } else if four {
                    let mut t = axxd[0];
                    if axxd[1] < t {
                        t = axxd[1];
                    }
                    if axxd[2] < t {
                        t = axxd[2];
                    }
                    t
                } else {
                    axxd[1]
                };
                if t <= best {
                    axes[1] = Some(*i);
                    axes[2] = Some(*j);
                    best = t;
                }
            }
        }
    }
    // the marks of the two-fold axes
    if axes[1].is_some() {
        for (which, mark) in [(1, b'`'), (2, b'"')] {
            let axis = axes[which].ok_or_else(|| {
                stop(&format!(
                    "the group {grp} of a k-point has only one kind of secondary axes"
                ))
            })?;
            for j in group {
                name[ops.conjugate[axis][*j]][4] = mark;
            }
        }
    }
    if ["O  ", "Td ", "Oh "].contains(&grp) {
        for g in group {
            if &name[*g][1..4] == b"6C2" || &name[*g][0..4] == b"6IC2" {
                name[*g][4] = b'`';
            }
        }
    }
    // the sense of the rotations that are a class of their own
    for g in group {
        let c = name[*g];
        if [b" C3", b" C4", b" C6"].iter().any(|x| &c[1..4] == *x)
            || [b" IC3", b" IC4", b" IC6"].iter().any(|x| &c[0..4] == *x)
        {
            name[*g][4] = if ops.axis[*g][3] <= -0.5 { b'-' } else { b' ' };
        }
    }
    let opposite =
        |a: usize, b: usize| (0..3).all(|r| (0..3).all(|c| ops.rotation[a][r][c] + ops.rotation[b][r][c] == 0));
    if grp == "T  " || grp == "Th " {
        for g in group {
            name[*g][4] = b' ';
        }
        if let Some(first) = group.iter().find(|g| &name[**g][1..4] == b"4C3") {
            for j in group {
                name[ops.conjugate[*first][*j]][4] = b'-';
            }
        }
        for i in group {
            if &name[*i][0..4] == b"4IC3" {
                name[*i][4] = b'x';
                for j in group {
                    if opposite(*i, *j) && &name[*j][1..4] == b"4C3" {
                        name[*i][4] = name[*j][4];
                    }
                }
            }
        }
    }
    // a rotation times the inversion has the mark of the rotation
    if inversion {
        for i in group {
            if name[*i][1] == b'I' {
                for j in group {
                    if name[*j][1] != b'I' && opposite(*i, *j) {
                        name[*i][4] = name[*j][4];
                    }
                }
            }
        }
    }
    // all rotations of order four, and of three and six, are about the main axis
    let same_axis = |g: usize, main: usize| {
        (0..3)
            .map(|c| (ops.axis[main][c] - ops.axis[g][c]).abs())
            .fold(0.0, |a, b| a + b)
            < f64::from(0.001f32)
    };
    if ["C4 ", "S4 ", "C4h", "D4 ", "C4v", "D2d", "D4h"].contains(&grp) {
        for g in group {
            if &name[*g][2..4] == b"C4" && !axes[0].is_some_and(|m| same_axis(*g, m)) {
                return Err(stop("C2 and C4 have not same axis"));
            }
        }
    }
    if ["C6 ", "C3h", "C6h", "D6 ", "C6v", "D3h", "D6h"].contains(&grp) {
        for g in group {
            if (&name[*g][2..4] == b"C3" || &name[*g][2..4] == b"C6") && !axes[0].is_some_and(|m| same_axis(*g, m)) {
                return Err(stop("C2, C3, and C6 have not same axis"));
            }
        }
    }
    for i in group {
        for j in group {
            if name[ops.conjugate[*i][*j]] != name[*i] {
                return Err(stop(
                    "two operations of one class have different names (incorrect classes)",
                ));
            }
        }
    }
    Ok(Classes { name, axes })
}
