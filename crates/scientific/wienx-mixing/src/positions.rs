//! Positions of the atoms as `mixer` uses them: read with all digits if `case.struct` has them, and made to
//! obey the symmetry operations to all digits.
//!
//! Derived from `SymmCor.f` and `fixprecise.f` of `SRC_mixer` (copyright L. D. Marks, GNU General Public License
//! version 3 or later), see the note in the crate documentation.

use std::fmt::Write as _;
use wienx_core::{Error, Result};
use wienx_crystal::Structure;

/// First words of the block of positions with fifteen decimals.
pub const PRECISE: &str = "Precise positions";

/// Positions of all atoms of the cell, in the order of `case.struct`.
#[derive(Debug, Clone, PartialEq)]
pub struct Positions {
    /// The positions.
    pub list: Vec<[f64; 3]>,
    /// True if the file had a block of precise positions that fits the rounded ones.
    pub precise: bool,
    /// True if the file had such a block and it did not fit (`:INFO   : Resetting atomic positions`).
    pub reset: bool,
}

/// The positions with eight decimals as written in the lines of the atoms.
fn rounded(text: &str, count: usize) -> Result<Vec<[f64; 3]>> {
    let mut list = Vec::new();
    for line in text.lines() {
        if line.starts_with(PRECISE) {
            break;
        }
        if line.get(10..12) == Some("X=") && line.get(23..25) == Some("Y=") && line.get(36..38) == Some("Z=") {
            let field = |from: usize| -> Result<f64> {
                line.get(from..from + 10)
                    .and_then(|t| t.trim().parse().ok())
                    .ok_or_else(|| Error::Invalid(format!("case.struct: cannot read the position in '{line}'")))
            };
            list.push([field(12)?, field(25)?, field(38)?]);
        }
    }
    if list.len() != count {
        return Err(Error::Invalid(format!(
            "case.struct: {} lines with positions, {count} atoms",
            list.len()
        )));
    }
    Ok(list)
}

/// Reads the positions; those of the block of precise positions replace the rounded ones as long as they agree
/// with them within 1.5e-8 (whole lattice translations apart).
///
/// # Errors
/// If the lines of the atoms cannot be read.
pub fn read(text: &str, structure: &Structure) -> Result<Positions> {
    let mut list = rounded(text, structure.atom_count())?;
    let mut lines = text.lines().skip_while(|l| !l.starts_with(PRECISE));
    if lines.next().is_none() {
        return Ok(Positions {
            list,
            precise: false,
            reset: false,
        });
    }
    for p in &mut list {
        let values: Vec<f64> = lines
            .next()
            .unwrap_or("")
            .split_whitespace()
            .filter_map(|t| t.replace(['d', 'D'], "e").parse().ok())
            .collect();
        let [x, y, z] = values[..] else {
            return Err(Error::Invalid(
                "case.struct: the block of precise positions is cut off".into(),
            ));
        };
        let new = [x, y, z];
        for i in 0..3 {
            let difference = (new[i] - p[i]).abs();
            if (difference - difference.round()).abs() > 1.5e-8 {
                return Ok(Positions {
                    list,
                    precise: false,
                    reset: true,
                });
            }
        }
        *p = new;
    }
    Ok(Positions {
        list,
        precise: true,
        reset: false,
    })
}

/// Translations of a centred lattice.
fn shifts(lattice: &str) -> Vec<[f64; 3]> {
    let mut list = vec![[0.0; 3]];
    match lattice.trim() {
        l if l.starts_with("CXY") => list.push([0.5, 0.5, 0.0]),
        l if l.starts_with("CYZ") => list.push([0.0, 0.5, 0.5]),
        l if l.starts_with("CXZ") => list.push([0.5, 0.0, 0.5]),
        l if l.starts_with('B') => list.push([0.5, 0.5, 0.5]),
        l if l.starts_with('F') => list.extend([[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]]),
        _ => {}
    }
    list
}

/// `fixprecise`: every position becomes the mean of the images of the atoms of its kind that fall within half
/// a bohr of it.
pub fn fix_precise(structure: &Structure, positions: &mut [[f64; 3]]) {
    let before = positions.to_vec();
    let shifts = shifts(&structure.lattice);
    let alat = structure.lengths;
    let mut first = 0;
    for site in &structure.sites {
        let last = first + site.positions.len();
        for m1 in first..last {
            let origin = positions[m1];
            let (mut count, mut sum) = (0_u32, [0.0; 3]);
            for p in &before[first..last] {
                for op in &structure.operations {
                    let r = &op.rotation;
                    let image: [f64; 3] = std::array::from_fn(|i| {
                        f64::from(r[i][0]) * p[0]
                            + f64::from(r[i][1]) * p[1]
                            + f64::from(r[i][2]) * p[2]
                            + op.translation[i]
                    });
                    for i1 in -2..=2 {
                        for i2 in -2..=2 {
                            for i3 in -2..=2 {
                                for shift in &shifts {
                                    let x = [
                                        image[0] + f64::from(i1) + shift[0],
                                        image[1] + f64::from(i2) + shift[1],
                                        image[2] + f64::from(i3) + shift[2],
                                    ];
                                    if (0..3).all(|i| (x[i] - origin[i]).abs() * alat[i] < 0.5) {
                                        count += 1;
                                        for i in 0..3 {
                                            sum[i] += x[i];
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if count > 0 {
                let t = 1.0 / f64::from(count);
                positions[m1] = [sum[0] * t, sum[1] * t, sum[2] * t];
            }
        }
        first = last;
    }
}

/// `SymmCor`, second pass: twice over, every position becomes the mean of its own images that fall within 0.01
/// bohr of it, moved back to the cell it was in.
///
/// The original measures the 0.01 bohr along the lattice vectors as its `ToCart` gives them; here the lattice
/// parameters are used, which is the same for lattices with right angles and differs by a factor near one
/// otherwise. That matters only for an image that lies 0.01 bohr away from the atom, which a structure with
/// that symmetry does not have.
pub fn symmetrize(structure: &Structure, positions: &mut [[f64; 3]]) {
    let shifts = shifts(&structure.lattice);
    let alat = structure.lengths;
    for _ in 0..2 {
        for p in positions.iter_mut() {
            let origin = *p;
            let (mut count, mut sum) = (0_u32, [0.0; 3]);
            for op in &structure.operations {
                let mut image = op.translation;
                for j in 0..3 {
                    for (i, v) in image.iter_mut().enumerate() {
                        *v += f64::from(op.rotation[i][j]) * origin[j];
                    }
                }
                for i1 in -2..=2 {
                    for i2 in -2..=2 {
                        for i3 in -2..=2 {
                            for shift in &shifts {
                                let x = [
                                    image[0] + shift[0] + f64::from(i1),
                                    image[1] + shift[1] + f64::from(i2),
                                    image[2] + shift[2] + f64::from(i3),
                                ];
                                if (0..3).all(|i| (x[i] - origin[i]).abs() * alat[i] < 1e-2) {
                                    count += 1;
                                    for i in 0..3 {
                                        sum[i] += x[i];
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if count > 1 {
                let t = 1.0 / f64::from(count);
                for i in 0..3 {
                    let mean = sum[i] * t;
                    p[i] = mean + (origin[i] - mean).round();
                }
            }
        }
    }
}

/// `SymmCor`, first pass: elements of the local rotation matrices that are within 1e-6 of 1/√2 … 1/√6, √(3/4)
/// or √(2/3) get that value.
pub fn snap(matrix: &mut [[f64; 3]; 3]) {
    let targets = (2..=6)
        .map(|n| 1.0 / f64::from(n).sqrt())
        .chain([0.75_f64.sqrt(), (2.0_f64 / 3.0).sqrt()]);
    for target in targets {
        for v in matrix.iter_mut().flatten() {
            if (v.abs() - target).abs() < 1e-6 {
                *v = target.copysign(*v);
            }
        }
    }
}

/// The text of `case.struct` with the block of precise positions written anew after the symmetry operations.
pub fn write(text: &str, positions: &[[f64; 3]]) -> String {
    let mut lines: Vec<&str> = text.lines().take_while(|l| !l.starts_with("Precise")).collect();
    if lines.last().is_some_and(|l| l.trim_end().is_empty()) && !text.lines().any(|l| l.starts_with("Precise")) {
        lines.pop();
    }
    let mut w = String::with_capacity(text.len() + 64 * positions.len());
    for line in lines {
        w.push_str(line);
        w.push('\n');
    }
    w.push_str(PRECISE);
    w.push('\n');
    for p in positions {
        let _ = writeln!(w, "{:20.15}{:20.15}{:20.15}", p[0], p[1], p[2]);
    }
    w
}
