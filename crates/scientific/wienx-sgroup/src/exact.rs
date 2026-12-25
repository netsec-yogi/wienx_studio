//! Positions and cell made exact for the space group found. **Not a step of the original program.**
//!
//! `sgroup` with a tolerance larger than the one of WIEN2k names the group of a structure whose
//! positions are rounded (1/3 given as 0.3333), but it writes the positions as they are: an atom on
//! an axis stays beside the axis, and the next program (`symmetry`, tolerance of its own) does not
//! find the operations the file lists. Here the result of the analysis is completed:
//!
//! - the first atom of every set of equivalent atoms is moved to the mean of its images under the
//!   operations that keep it in place within the tolerance (the projection on its site), and its
//!   coordinates that are within the tolerance of WIEN2k (0.00001) of a multiple of 1/24 are set to
//!   that fraction if the atom stays on its site;
//! - the other atoms of the set are, as the original already writes them, images of the first;
//! - edges and angles of the cell get the values the lattice type requires (equal edges set to
//!   their mean, right angles to 90 degrees, the hexagonal angle to 120 degrees).
//!
//! The translations of the operations are those of the tables of the space group, so they are
//! exact already. The caller checks the result by analysing it again with the tolerance of WIEN2k
//! ([`crate::run_exact`]).

use crate::analysis::Analysis;
use crate::lattice::Lattice::{self, *};
use crate::math::{add, mul_mv, V3};
use crate::Error;

/// How far the structure was changed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Change {
    /// Largest change of a coordinate of an atom, as a fraction of the cell edge.
    pub position: f64,
    /// Largest change of an edge of the cell, in the unit of the file.
    pub edge: f64,
    /// Largest change of an angle of the cell, in degrees.
    pub angle: f64,
}

/// The difference `a - b` with every component brought to the nearest lattice translation.
fn nearest(a: &V3, b: &V3) -> V3 {
    let mut d = [0.0; 3];
    for k in 0..3 {
        d[k] = a[k] - b[k];
        d[k] -= d[k].round();
    }
    d
}

fn largest(d: &V3) -> f64 {
    d.iter().fold(0.0, |m: f64, x| m.max(x.abs()))
}

/// Edges and angles as the lattice type requires them.
fn constrained(lattice: Lattice, a: [[f64; 3]; 2]) -> [[f64; 3]; 2] {
    let [[x, y, z], [_, _, gamma]] = a;
    match lattice {
        CubicP | CubicI | CubicF => {
            let m = (x + y + z) / 3.0;
            [[m, m, m], [90.0; 3]]
        }
        TetragonalP | TetragonalI => {
            let m = (x + y) / 2.0;
            [[m, m, z], [90.0; 3]]
        }
        OrthorhombicP | OrthorhombicI | OrthorhombicC | OrthorhombicA | OrthorhombicB | OrthorhombicF => {
            [[x, y, z], [90.0; 3]]
        }
        Hexagonal | Rhombohedral => {
            let m = (x + y) / 2.0;
            [[m, m, z], [90.0, 90.0, 120.0]]
        }
        // WIEN2k: the monoclinic angle is gamma
        MonoclinicP | MonoclinicA | MonoclinicB => [[x, y, z], [90.0, 90.0, gamma]],
        Triclinic => a,
    }
}

/// Makes positions and cell of `found` exact for its space group.
///
/// # Errors
/// If an atom of a set is not an image of the first atom of the set, which the analysis guarantees.
pub fn make_exact(found: &mut Analysis) -> Result<Change, Error> {
    let tol = found.tol;
    let centring = if found.primitive {
        vec![[0.0; 3]]
    } else {
        found.lattice.centring()
    };
    let images = |r: &V3| -> Vec<V3> {
        let mut all = Vec::with_capacity(found.ops.len() * centring.len());
        for o in &found.ops {
            let moved = add(&mul_mv(&o.m, r), &o.t);
            all.extend(centring.iter().map(|c| add(&moved, c)));
        }
        all
    };
    let mut change = Change {
        position: 0.0,
        edge: 0.0,
        angle: 0.0,
    };
    let mut new = found.divided.r.clone();
    let mut start = 0;
    for set in 0..found.divided.sorts {
        let count = found.divided.per_sort[set];
        let first = found.divided.r[start];
        // the site: mean of the images that are the atom itself
        let (mut sum, mut kept) = ([0.0; 3], Vec::new());
        for (number, image) in images(&first).iter().enumerate() {
            let d = nearest(image, &first);
            if largest(&d) < tol {
                for k in 0..3 {
                    sum[k] += d[k];
                }
                kept.push(number);
            }
        }
        // the identity is always among them
        let mut site = first;
        for k in 0..3 {
            site[k] += sum[k] / kept.len().max(1) as f64;
        }
        // A coordinate closer than the tolerance of WIEN2k to a multiple of 1/24 is that fraction, if the atom
        // then still lies on its site. Without this an atom at 0.5000007 has an image at 0.0000007, which the
        // original writes as 0 (what is closer than its tolerance to a whole number is that number), and the
        // two no longer belong together for the programs that follow. The window is the tolerance of WIEN2k
        // and not the one given: a larger one would move free coordinates that only happen to be near a
        // fraction.
        let mut simple = site;
        for x in &mut simple {
            let fraction = (*x * 24.0).round() / 24.0;
            if (*x - fraction).abs() < crate::WIEN2K_TOLERANCE.min(tol) {
                *x = fraction;
            }
        }
        if simple != site {
            let moved = images(&simple);
            if kept
                .iter()
                .all(|&number| largest(&nearest(&moved[number], &simple)) < 1e-10)
            {
                site = simple;
            }
        }
        let exact_images = images(&site);
        for j in 0..count {
            let old = found.divided.r[start + j];
            let hit = images(&first)
                .iter()
                .position(|image| largest(&nearest(image, &old)) < tol);
            let Some(hit) = hit else {
                return Err(Error::Refused(format!(
                    "atom {} of set {} is not an image of the first atom of its set",
                    j + 1,
                    set + 1
                )));
            };
            // the image of the site that lies where the atom was
            let d = nearest(&exact_images[hit], &old);
            let mut r = old;
            for k in 0..3 {
                r[k] += d[k];
                // keep the coordinate in [0, 1) as written before
                if r[k] < -5e-9 {
                    r[k] += 1.0;
                } else if r[k] >= 1.0 - 5e-9 {
                    r[k] -= 1.0;
                }
                if r[k].abs() < 5e-9 {
                    r[k] = 0.0;
                }
            }
            change.position = change.position.max(largest(&d));
            new[start + j] = r;
        }
        start += count;
    }
    found.divided.r.clone_from(&new);
    if found.cell.r.len() == new.len() {
        found.cell.r = new;
    }
    let a = constrained(found.lattice, found.a);
    for k in 0..3 {
        change.edge = change.edge.max((a[0][k] - found.a[0][k]).abs());
        change.angle = change.angle.max((a[1][k] - found.a[1][k]).abs());
    }
    found.a = a;
    Ok(change)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cells_get_the_shape_of_their_lattice() {
        let noisy = [[7.0001, 6.9999, 7.0003], [90.00002, 89.99997, 90.00001]];
        let cubic = constrained(CubicF, noisy);
        assert!((cubic[0][0] - 7.0001).abs() < 1e-12 && cubic[0][0] == cubic[0][2]);
        assert_eq!(cubic[1], [90.0; 3]);
        let hexagonal = constrained(Hexagonal, [[5.0, 5.0002, 9.0], [90.0, 90.0, 120.00004]]);
        assert_eq!(hexagonal[1], [90.0, 90.0, 120.0]);
        assert!((hexagonal[0][0] - 5.0001).abs() < 1e-12 && hexagonal[0][2] == 9.0);
        let monoclinic = constrained(MonoclinicB, [[5.0, 6.0, 7.0], [90.00003, 89.99998, 101.5]]);
        assert_eq!(monoclinic, [[5.0, 6.0, 7.0], [90.0, 90.0, 101.5]]);
        assert_eq!(constrained(Triclinic, noisy), noisy);
    }

    #[test]
    fn differences_are_taken_to_the_nearest_translation() {
        let d = nearest(&[0.99999, 0.5, 0.00002], &[0.00001, 0.5, 0.99999]);
        assert!((d[0] + 0.00002).abs() < 1e-12 && d[1] == 0.0 && (d[2] - 0.00003).abs() < 1e-12);
    }
}
