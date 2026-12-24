//! Reciprocal lattice vectors up to a cutoff, one representative per star (`recpr.f`, `stern.f`).

use crate::lattice::Cell;
use crate::sort::sortag;
use wienx_core::{Error, Result};

/// A symmetry operation as `stern` uses it: `rotation[j][l]` is `IZ(j,l)`.
#[derive(Debug, Clone, PartialEq)]
pub struct Operation {
    /// Integer matrix.
    pub rotation: [[i32; 3]; 3],
    /// Translation in fractions of the conventional cell.
    pub translation: [f64; 3],
}

/// `STERN`: the distinct vectors that the operations make of `g`, in order of first appearance.
pub fn star(g: [i32; 3], operations: &[Operation]) -> Vec<[i32; 3]> {
    let mut members: Vec<[i32; 3]> = Vec::new();
    for op in operations {
        let mut k = [0; 3];
        for j in 0..3 {
            for l in 0..3 {
                k[j] += op.rotation[j][l] * g[l];
            }
        }
        if !members.contains(&k) {
            members.push(k);
        }
    }
    members
}

/// The list of plane waves of a density.
#[derive(Debug, Clone, PartialEq)]
pub struct Waves {
    /// Representative of each star (`KZZ`), ordered by length.
    pub vectors: Vec<[i32; 3]>,
    /// Lengths, bohr⁻¹.
    pub lengths: Vec<f64>,
    /// Number of members of each star.
    pub members: Vec<usize>,
    /// Number of stars that get a coefficient (`NWAVE0`): up to and including the first one
    /// beyond the cutoff of the wave functions, or all of them.
    pub used: usize,
    /// Largest component of any star member, per direction.
    pub largest: [i32; 3],
    /// Number of star members in total.
    pub total_members: usize,
}

/// `RECPR`: stars of reciprocal lattice vectors not longer than `gmax`.
///
/// `gmin`, if given, is the cutoff above which coefficients are not calculated.
///
/// # Errors
/// If there are fewer than three vectors within `gmax`.
pub fn generate(cell: &Cell, operations: &[Operation], gmax: f64, gmin: Option<f64>) -> Result<Waves> {
    const TEST: f64 = 1e-12;
    const DELTA: f64 = 0.01;
    let br2 = &cell.br2_rec;
    let limits = cell.index_limits(gmax);
    let length = |m: [i32; 3]| -> ([f64; 3], f64) {
        let mut am = [0.0; 3];
        let mut absm = 0.0;
        for i in 0..3 {
            let mut a = 0.0;
            for j in 0..3 {
                a += f64::from(m[j]) * br2[i][j];
            }
            am[i] = a;
            absm += a * a;
        }
        (am, absm)
    };

    // All vectors within the cutoff, with single-precision lengths as sort keys.
    let (mut radii, mut hkl): (Vec<f32>, Vec<[i32; 3]>) = (Vec::new(), Vec::new());
    for m1 in -limits[0]..=limits[0] {
        for m2 in -limits[1]..=limits[1] {
            for m3 in -limits[2]..=limits[2] {
                let m = [m1, m2, m3];
                let (_, mut absm) = length(m);
                if absm > 1e-8 {
                    absm = absm.sqrt();
                }
                if absm <= gmax {
                    radii.push(absm as f32);
                    hkl.push(m);
                }
            }
        }
    }
    let irad = radii.len();
    if irad < 3 {
        return Err(Error::Invalid(format!(
            "only {irad} reciprocal lattice vectors within GMAX = {gmax}"
        )));
    }
    let mut icnt: Vec<i32> = (1..=irad as i32).collect();
    sortag(&mut radii, &mut icnt);
    // Within shells of equal length, order by the position in the loop above. As in the
    // original the first vector is left out, and so is the last one of the last shell.
    let mut iradii: Vec<f32> = icnt.iter().map(|&i| i as f32).collect();
    let (mut ilow, mut iup, mut imcheck) = (2usize, 2usize, -999i64);
    loop {
        let rtest = radii[ilow - 1];
        iup += 1;
        if iup == irad {
            break;
        }
        if f64::from(radii[iup - 1] - rtest) > TEST {
            let iuse = iup - ilow;
            if iuse > 1 {
                sortag(
                    &mut iradii[ilow - 1..ilow - 1 + iuse],
                    &mut icnt[ilow - 1..ilow - 1 + iuse],
                );
                imcheck = imcheck.max(iuse as i64);
            }
            ilow = iup;
        }
    }
    let iuse = irad - ilow;
    if iuse > 1 {
        sortag(
            &mut iradii[ilow - 1..ilow - 1 + iuse],
            &mut icnt[ilow - 1..ilow - 1 + iuse],
        );
    }
    imcheck = imcheck.max(iuse as i64);

    let cxz = cell.lattice == "CXZ";
    let (mut vectors, mut lengths): (Vec<[i32; 3]>, Vec<f64>) = (Vec::new(), Vec::new());
    let mut abmax = -999.0f64;
    for &tag in &icnt {
        let m = hkl[tag as usize - 1];
        let (am, absm) = length(m);
        let absm = absm.sqrt();
        let g = if cell.ortho {
            // Indices of the conventional cell; the small shift guards the truncation.
            [0, 1, 2].map(|i| {
                let ahelp = am[i] / cell.pia[i];
                (ahelp + DELTA.copysign(ahelp)) as i32
            })
        } else if cxz {
            [m[0] + m[2], m[1], -m[0] + m[2]]
        } else {
            m
        };
        let nk = vectors.len();
        let mut known = false;
        if nk > 0 && absm <= abmax {
            let from = (nk as i64 - imcheck - 1).max(1) as usize;
            if let Some(j) = (from..=nk).find(|&j| (absm - lengths[j - 1]).abs() < TEST) {
                let members = star(g, operations);
                known = vectors[j - 1..].iter().any(|k| members.contains(k));
            }
        }
        if !known {
            vectors.push(g);
            lengths.push(absm);
            abmax = absm.max(abmax) + 2.0 * TEST;
        }
    }

    let mut waves = Waves {
        used: vectors.len(),
        members: Vec::with_capacity(vectors.len()),
        largest: [0; 3],
        total_members: 0,
        vectors,
        lengths,
    };
    let mut gmin = gmin;
    for i in 0..waves.vectors.len() {
        let members = star(waves.vectors[i], operations);
        if gmin.is_some_and(|g| waves.lengths[i] > g) {
            waves.used = i + 1;
            gmin = None;
        }
        for k in &members {
            for j in 0..3 {
                waves.largest[j] = waves.largest[j].max(k[j].abs());
            }
        }
        waves.total_members += members.len();
        waves.members.push(members.len());
    }
    Ok(waves)
}

/// `IFFLIM`: the smallest number not below `n` whose only prime factors are 2, 3 and 5.
pub fn fft_size(n: i32) -> i32 {
    let mut iff = n.max(1);
    loop {
        let mut rest = iff;
        for p in [2, 3, 5] {
            while rest % p == 0 && rest > 1 {
                rest /= p;
            }
        }
        if rest <= 1 {
            return iff;
        }
        iff += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fft_sizes() {
        assert_eq!([1, 7, 11, 54, 55, 97].map(fft_size), [1, 8, 12, 54, 60, 100]);
    }

    #[test]
    fn simple_cubic_stars() {
        let cell = Cell::new("P", [5.0; 3], [90.0; 3]).unwrap();
        // The 48 operations of the cube: signed permutation matrices.
        let mut operations = Vec::new();
        for perm in [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] {
            for signs in 0..8 {
                let mut rotation = [[0; 3]; 3];
                for (row, &col) in perm.iter().enumerate() {
                    rotation[row][col] = if signs >> row & 1 == 1 { -1 } else { 1 };
                }
                operations.push(Operation {
                    rotation,
                    translation: [0.0; 3],
                });
            }
        }
        let unit = 2.0 * std::f64::consts::PI / 5.0;
        let waves = generate(&cell, &operations, 3.01 * unit, Some(1.5 * unit)).unwrap();
        // Stars by h²+k²+l² = 0,1,2,3,4,5,6,8,9 (two stars: 300 and 221).
        assert_eq!(waves.members[..8], [1, 6, 12, 8, 6, 24, 24, 12]);
        let mut last = waves.members[8..].to_vec();
        last.sort_unstable();
        assert_eq!(last, [6, 24]);
        assert_eq!(waves.total_members, 123);
        assert_eq!(waves.used, 4);
        assert_eq!(waves.largest, [3, 3, 3]);
        assert!(waves.lengths.windows(2).all(|w| w[0] <= w[1] + 1e-12));
    }
}
