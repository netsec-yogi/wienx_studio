//! Berry phases of the occupied states and the polarization of an insulator (King-Smith and Vanderbilt, Phys.
//! Rev. B 47, 1651 (1993)), as BerryPI makes them from the overlaps of `w2w` (S. J. Ahmed, J. Kivinen,
//! B. Zaporzan, L. Curiel, S. Pichardo, O. Rubel, Comp. Phys. Commun. 184, 647 (2013); `SRC_BerryPI`, GPL v3: this
//! file follows its procedure and conventions and is written anew, see DECISIONS D-066).
//!
//! On a regular mesh of `n1 × n2 × n3` k-points in the reciprocal vectors `b_i` of the primitive cell, every
//! k-point starts a string along each `b_i`. The phase of a string is `arg Π_k det M(k, k + b_i/n_i)` over its
//! `n_i` steps, the last of which closes the loop with a reciprocal lattice vector; `M` are the overlaps of
//! [`crate::overlap`] between the occupied bands. The phase of a direction is the mean over its strings, each
//! taken on the branch nearest to the first one. With the phase of the ions, `2π Σ_atoms Z_ion x_i` (`Z_ion` the
//! nuclear charge without the core electrons, `x_i` the position in the primitive lattice vectors),
//! `P = (e/Ω) Σ_i (f φ_i + φ_ion,i)/2π a_i`, `f` the electrons per state. `P` is defined up to `e a_i/Ω`: only
//! its change between two structures means something.

use crate::overlap::Pair;
use crate::valence::lattice::{Geometry, M3};
use num_complex::Complex64;
use std::f64::consts::PI;
use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_potential::System;

/// `e/bohr²` in C/m².
pub const C_PER_M2: f64 = 1.602_176_634e-19 / (0.529_177_210_903e-10 * 0.529_177_210_903e-10);

fn invert(m: &M3) -> Option<M3> {
    let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    if det.abs() < 1e-14 {
        return None;
    }
    let c = |a: usize, b: usize, c: usize, d: usize| m[a][b] * m[c][d] - m[a][d] * m[c][b];
    Some([
        [c(1, 1, 2, 2) / det, c(0, 2, 2, 1) / det, c(0, 1, 1, 2) / det],
        [c(1, 2, 2, 0) / det, c(0, 0, 2, 2) / det, c(0, 2, 1, 0) / det],
        [c(1, 0, 2, 1) / det, c(0, 1, 2, 0) / det, c(0, 0, 1, 1) / det],
    ])
}

/// The primitive cell in the terms this module needs.
#[derive(Debug, Clone, PartialEq)]
pub struct Cell {
    /// Turns a vector in the units of the lists of plane waves (those of `case.klist`) into multiples of the
    /// reciprocal vectors of the primitive cell.
    pub to_primitive: M3,
    /// Its inverse: column `i` is `b_i` in the units of the lists.
    pub to_list: M3,
    /// The lattice vectors of the primitive cell, `[i]` is `a_i` in Cartesian coordinates, bohr.
    pub vectors: M3,
    /// Volume of the primitive cell, bohr³.
    pub volume: f64,
    /// Every atom of the primitive cell: its inequivalent atom and its position in the primitive lattice vectors.
    pub atoms: Vec<(usize, [f64; 3])>,
}

impl Cell {
    /// From a struct file.
    ///
    /// # Errors
    /// If the lattice type is unknown.
    pub fn new(structure: &Structure) -> Result<Self> {
        let system = System::new(structure)?;
        let geometry = Geometry::new(structure, &system)?;
        let bad = || Error::Invalid("the lattice cannot be inverted".into());
        let inverse1 = invert(&geometry.br1).ok_or_else(bad)?;
        let inverse2 = invert(&geometry.br2).ok_or_else(bad)?;
        // list units = BR1⁻¹ BR2 (primitive units)
        let to_list: M3 =
            std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| inverse1[i][k] * geometry.br2[k][j]).sum()));
        let to_primitive = invert(&to_list).ok_or_else(bad)?;
        // a_i · b_j = 2π δ_ij, the b_j being the columns of BR2
        let vectors: M3 = std::array::from_fn(|i| std::array::from_fn(|k| 2.0 * PI * inverse2[i][k]));
        let mut atoms = Vec::new();
        for (jatom, atom) in system.atoms.iter().enumerate() {
            for position in &system.positions[atom.first..atom.first + atom.multiplicity] {
                // a vector of the lists times a position of the struct file is their phase over 2π
                let x: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| to_list[j][i] * position[j]).sum());
                atoms.push((jatom, x));
            }
        }
        Ok(Self {
            to_primitive,
            to_list,
            vectors,
            volume: geometry.volume,
            atoms,
        })
    }
}

/// A regular mesh of k-points over the whole zone.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Mesh {
    /// Points along the three reciprocal vectors of the primitive cell.
    pub divisions: [usize; 3],
    /// The k-point (counted from zero, in the order of the list) at `(i1, i2, i3)`: index `(i1 n2 + i2) n3 + i3`.
    pub at: Vec<usize>,
}

impl Mesh {
    /// Finds the mesh in a list of k-points given in the units of `case.klist`.
    ///
    /// # Errors
    /// If the list is not the whole mesh of these divisions without a shift.
    pub fn new(cell: &Cell, points: &[[f64; 3]], divisions: [usize; 3]) -> Result<Self> {
        let total: usize = divisions.iter().product();
        let bad =
            |what: String| Error::Invalid(format!("the k-points are not the whole mesh without symmetry: {what}"));
        if total == 0 || points.len() != total {
            return Err(bad(format!(
                "{} points for {} x {} x {}",
                points.len(),
                divisions[0],
                divisions[1],
                divisions[2]
            )));
        }
        let mut at = vec![usize::MAX; total];
        for (number, k) in points.iter().enumerate() {
            let mut index = [0usize; 3];
            for i in 0..3 {
                let x: f64 = (0..3).map(|j| cell.to_primitive[i][j] * k[j]).sum();
                let steps = x * divisions[i] as f64;
                if (steps - steps.round()).abs() > 1e-6 {
                    return Err(bad(format!("k-point {} is not on the mesh", number + 1)));
                }
                index[i] = (steps.round() as i64).rem_euclid(divisions[i] as i64) as usize;
            }
            let place = (index[0] * divisions[1] + index[1]) * divisions[2] + index[2];
            if at[place] != usize::MAX {
                return Err(bad(format!(
                    "k-points {} and {} are the same",
                    at[place] + 1,
                    number + 1
                )));
            }
            at[place] = number;
        }
        Ok(Self { divisions, at })
    }

    /// For every k-point of the list, in its order, the neighbour along each of the three reciprocal vectors;
    /// with the points, in the primitive reciprocal vectors, of every k-point.
    pub fn pairs(&self) -> Vec<Pair> {
        let [n1, n2, n3] = self.divisions;
        let mut out = vec![
            Pair {
                from: 0,
                to: 0,
                shift: [0; 3]
            };
            3 * self.at.len()
        ];
        for i1 in 0..n1 {
            for i2 in 0..n2 {
                for i3 in 0..n3 {
                    let index = [i1, i2, i3];
                    let from = self.at[(i1 * n2 + i2) * n3 + i3];
                    for direction in 0..3 {
                        let mut next = index;
                        let mut shift = [0; 3];
                        next[direction] += 1;
                        if next[direction] == self.divisions[direction] {
                            next[direction] = 0;
                            shift[direction] = 1;
                        }
                        out[3 * from + direction] = Pair {
                            from,
                            to: self.at[(next[0] * n2 + next[1]) * n3 + next[2]],
                            shift,
                        };
                    }
                }
            }
        }
        out
    }
}

/// `case.nnkp` with what `w2w` reads from it: the k-points in the primitive reciprocal vectors and the pairs.
pub fn nnkp(cell: &Cell, points: &[[f64; 3]], pairs: &[Pair]) -> String {
    use std::fmt::Write as _;
    let mut out = String::from("File written by wienx berry\n\nbegin kpoints\n");
    let _ = writeln!(out, "{:6}", points.len());
    for k in points {
        let x: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| cell.to_primitive[i][j] * k[j]).sum());
        let _ = writeln!(out, "{:14.8}{:14.8}{:14.8}", x[0], x[1], x[2]);
    }
    out.push_str("end kpoints\n\nbegin nnkpts\n");
    let _ = writeln!(out, "{:4}", 3);
    for p in pairs {
        let _ = writeln!(
            out,
            "{:6}{:6}   {:4}{:4}{:4}",
            p.from + 1,
            p.to + 1,
            p.shift[0],
            p.shift[1],
            p.shift[2]
        );
    }
    out.push_str("end nnkpts\n");
    out
}

/// Determinant by elimination with partial pivoting.
pub fn determinant(matrix: &[Vec<Complex64>]) -> Complex64 {
    let n = matrix.len();
    let mut a: Vec<Vec<Complex64>> = matrix.to_vec();
    let mut det = Complex64::new(1.0, 0.0);
    for column in 0..n {
        let pivot = (column..n)
            .max_by(|x, y| a[*x][column].norm().total_cmp(&a[*y][column].norm()))
            .unwrap_or(column);
        if a[pivot][column].norm() == 0.0 {
            return Complex64::default();
        }
        if pivot != column {
            a.swap(pivot, column);
            det = -det;
        }
        det *= a[column][column];
        for row in column + 1..n {
            let factor = a[row][column] / a[column][column];
            if factor != Complex64::default() {
                for k in column..n {
                    let value = a[column][k];
                    a[row][k] -= factor * value;
                }
            }
        }
    }
    det
}

/// To the interval `(-π, π]`.
pub fn wrapped(phase: f64) -> f64 {
    let mut x = phase.rem_euclid(2.0 * PI);
    if x > PI {
        x -= 2.0 * PI;
    }
    x
}

/// The phases of the strings of one spin.
#[derive(Debug, Clone, PartialEq)]
pub struct Phases {
    /// Per direction, for every string the k-point it starts at (counted from zero) and its phase in `(-π, π]`;
    /// in the order of the mesh, which is the same for two structures with the same mesh.
    pub strings: [Vec<(usize, f64)>; 3],
    /// Per direction the mean over the strings, each on the branch nearest to the first; in `(-π, π]`.
    pub mean: [f64; 3],
    /// Per direction the largest distance of a string from that mean: near π the mean is not reliable.
    pub spread: [f64; 3],
}

/// The phases from the overlaps of the pairs of [`Mesh::pairs`], `[pair][m][n]`.
///
/// # Errors
/// If the overlaps do not belong to the pairs of the mesh, or a determinant vanishes (the bands are not the
/// same manifold at neighbouring k-points).
pub fn phases(mesh: &Mesh, overlaps: &[Vec<Vec<Complex64>>]) -> Result<Phases> {
    let pairs = mesh.pairs();
    if overlaps.len() != pairs.len() {
        return Err(Error::Invalid("the overlaps are not those of the mesh".into()));
    }
    let [_, n2, n3] = mesh.divisions;
    let place = |i: [usize; 3]| (i[0] * n2 + i[1]) * n3 + i[2];
    let mut strings: [Vec<(usize, f64)>; 3] = Default::default();
    for direction in 0..3 {
        let (u, v) = ((direction + 1) % 3, (direction + 2) % 3);
        for iu in 0..mesh.divisions[u] {
            for iv in 0..mesh.divisions[v] {
                let mut index = [0usize; 3];
                index[u] = iu;
                index[v] = iv;
                let start = mesh.at[place(index)];
                // the arguments are added: the product itself may leave the range of the numbers
                let mut phase = 0.0;
                for step in 0..mesh.divisions[direction] {
                    index[direction] = step;
                    let from = mesh.at[place(index)];
                    let det = determinant(&overlaps[3 * from + direction]);
                    if det.norm() < 1e-12 {
                        return Err(Error::Invalid(format!(
                            "the overlap of the occupied bands between k-point {} and its neighbour is singular",
                            from + 1
                        )));
                    }
                    phase += det.arg();
                }
                strings[direction].push((start, wrapped(phase)));
            }
        }
    }
    let mut mean = [0.0; 3];
    let mut spread = [0.0f64; 3];
    for direction in 0..3 {
        let first = strings[direction][0].1;
        let near: Vec<f64> = strings[direction]
            .iter()
            .map(|(_, p)| first + wrapped(p - first))
            .collect();
        let average = near.iter().sum::<f64>() / near.len() as f64;
        spread[direction] = near.iter().map(|p| (p - average).abs()).fold(0.0, f64::max);
        mean[direction] = wrapped(average);
    }
    Ok(Phases { strings, mean, spread })
}

/// The electrons of the core states of every inequivalent atom, from `case.inc`.
///
/// # Errors
/// If the file does not hold `atoms` blocks.
pub fn core_electrons(inc: &str, atoms: usize) -> Result<Vec<f64>> {
    let bad = |what: &str| Error::Invalid(format!("case.inc: {what}"));
    let mut lines = inc.lines();
    let mut out = Vec::with_capacity(atoms);
    for atom in 0..atoms {
        let head = lines
            .next()
            .ok_or_else(|| bad(&format!("the block of atom {} is missing", atom + 1)))?;
        let orbitals: usize = head
            .split_whitespace()
            .next()
            .and_then(|w| w.parse().ok())
            .ok_or_else(|| bad("the number of orbitals cannot be read"))?;
        let mut electrons = 0.0;
        for _ in 0..orbitals {
            let line = lines.next().ok_or_else(|| bad("an orbital is missing"))?;
            let occupation: f64 = line
                .split('(')
                .next()
                .unwrap_or("")
                .split(',')
                .nth(2)
                .and_then(|w| w.trim().parse().ok())
                .ok_or_else(|| bad(&format!("the occupation in '{line}' cannot be read")))?;
            electrons += occupation;
        }
        out.push(electrons);
    }
    Ok(out)
}

/// The phase of the ions along the three reciprocal vectors of the primitive cell, not wrapped: `2π Σ Z_ion x_i`.
pub fn ionic(cell: &Cell, charges: &[f64]) -> [f64; 3] {
    std::array::from_fn(|i| 2.0 * PI * cell.atoms.iter().map(|(jatom, x)| charges[*jatom] * x[i]).sum::<f64>())
}

/// The polarization that belongs to phases along the three reciprocal vectors, in Cartesian coordinates, e/bohr².
pub fn polarization(cell: &Cell, phases: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|k| (0..3).map(|i| phases[i] / (2.0 * PI) * cell.vectors[i][k]).sum::<f64>() / cell.volume)
}

/// The occupied bands of an insulator, counted from the lowest, for each spin: `energies[spin][k]` are the
/// eigenvalues of a k-point in rising order, `electrons` the valence electrons of `case.in2`. Without spin
/// polarization (one list) a band holds two electrons.
///
/// # Errors
/// If no numbers of bands hold the electrons with a gap above them: the crystal is a metal on this mesh, and its
/// polarization is not defined.
pub fn occupied(energies: &[Vec<Vec<f64>>], electrons: f64) -> Result<Vec<usize>> {
    let metal = || {
        Error::Invalid(
            "the occupied bands are not separated from the empty ones at every k-point of the mesh: the polarization \
             of a metal is not defined"
                .into(),
        )
    };
    let whole = electrons.round();
    if (electrons - whole).abs() > 1e-6 || energies.is_empty() {
        return Err(Error::Invalid(format!(
            "{electrons} valence electrons: the polarization needs a whole number"
        )));
    }
    let whole = whole as usize;
    let top = |spin: usize, n: usize| -> f64 {
        if n == 0 {
            return f64::NEG_INFINITY;
        }
        energies[spin]
            .iter()
            .map(|e| e[n - 1])
            .fold(f64::NEG_INFINITY, f64::max)
    };
    let bottom = |spin: usize, n: usize| -> Option<f64> {
        energies[spin]
            .iter()
            .map(|e| e.get(n).copied())
            .try_fold(f64::INFINITY, |least, e| e.map(|e| least.min(e)))
    };
    if energies.len() == 1 {
        if !whole.is_multiple_of(2) {
            return Err(metal());
        }
        let n = whole / 2;
        return match bottom(0, n) {
            Some(above) if top(0, n) < above => Ok(vec![n]),
            _ => Err(metal()),
        };
    }
    let fewest = energies
        .iter()
        .map(|spin| spin.iter().map(Vec::len).min().unwrap_or(0))
        .collect::<Vec<_>>();
    for up in 0..=whole.min(fewest[0]) {
        let down = whole - up;
        if down > fewest[1] {
            continue;
        }
        if let (Some(a), Some(b)) = (bottom(0, up), bottom(1, down)) {
            if top(0, up).max(top(1, down)) < a.min(b) {
                return Ok(vec![up, down]);
            }
        }
    }
    Err(metal())
}

/// The Born effective charge tensor of an atom, `Z[i][j] = (Ω/e) dP_i/du_j`, from changes of the polarization:
/// `measured` holds displacements `u` of the atom with the change `w = Ω ΔP / e` they made (both Cartesian, the
/// same unit of length), `rotations` the rotations (Cartesian) of the operations that leave the site of the
/// atom in place. With `Z u = w`, `Z (R u) = R w` holds for each of them; `Z` is the least-squares solution of
/// all these equations.
///
/// # Errors
/// If the displacements and their images do not span the three directions.
pub fn effective_charge(measured: &[([f64; 3], [f64; 3])], rotations: &[M3]) -> Result<M3> {
    let identity = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let rotations = if rotations.is_empty() {
        &[identity][..]
    } else {
        rotations
    };
    let apply = |r: &M3, v: &[f64; 3]| -> [f64; 3] { std::array::from_fn(|i| (0..3).map(|j| r[i][j] * v[j]).sum()) };
    let (mut uu, mut wu) = ([[0.0; 3]; 3], [[0.0; 3]; 3]);
    for (u, w) in measured {
        for r in rotations {
            let (ru, rw) = (apply(r, u), apply(r, w));
            for i in 0..3 {
                for j in 0..3 {
                    uu[i][j] += ru[i] * ru[j];
                    wu[i][j] += rw[i] * ru[j];
                }
            }
        }
    }
    // the size of the matrix of the displacements is that of their squares
    let scale = (uu[0][0] + uu[1][1] + uu[2][2]) / 3.0;
    let scaled: M3 = std::array::from_fn(|i| std::array::from_fn(|j| if scale > 0.0 { uu[i][j] / scale } else { 0.0 }));
    let det = scaled[0][0] * (scaled[1][1] * scaled[2][2] - scaled[1][2] * scaled[2][1])
        - scaled[0][1] * (scaled[1][0] * scaled[2][2] - scaled[1][2] * scaled[2][0])
        + scaled[0][2] * (scaled[1][0] * scaled[2][1] - scaled[1][1] * scaled[2][0]);
    let inverse = invert(&uu).filter(|_| det.abs() > 1e-8).ok_or_else(|| {
        Error::Invalid("the displacements of an atom and their images do not span the three directions".into())
    })?;
    Ok(std::array::from_fn(|i| {
        std::array::from_fn(|j| (0..3).map(|k| wu[i][k] * inverse[k][j]).sum())
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn c(re: f64, im: f64) -> Complex64 {
        Complex64::new(re, im)
    }

    #[test]
    fn determinants_and_wrapping() {
        let m = vec![
            vec![c(0.0, 1.0), c(2.0, 0.0), c(0.0, 0.0)],
            vec![c(1.0, 0.0), c(0.0, 0.0), c(0.0, -1.0)],
            vec![c(0.0, 0.0), c(3.0, 1.0), c(1.0, 1.0)],
        ];
        // expansion along the first row: i (0 - (-i)(3+i)) - 2 (1+i)
        let expected = c(0.0, 1.0) * (c(0.0, 1.0) * c(3.0, 1.0)) - c(2.0, 0.0) * c(1.0, 1.0);
        assert!((determinant(&m) - expected).norm() < 1e-14);
        assert!((wrapped(3.0 * PI + 0.1) - (-PI + 0.1)).abs() < 1e-12);
        assert!((wrapped(-0.2) + 0.2).abs() < 1e-15);
        assert!((wrapped(PI) - PI).abs() < 1e-15);
    }

    #[test]
    fn the_occupied_bands_need_a_gap() {
        let k = vec![vec![-1.0, 0.0, 0.5, 2.0], vec![-0.9, 0.1, 0.4, 2.1]];
        assert_eq!(occupied(std::slice::from_ref(&k), 6.0).unwrap(), [3]);
        // the second band of one k-point is above the third of the other: no gap after two bands
        let crossing = vec![vec![-1.0, 0.45, 0.5, 2.0], vec![-0.9, 0.1, 0.4, 2.1]];
        assert!(occupied(&[crossing], 4.0).is_err());
        assert!(occupied(std::slice::from_ref(&k), 5.0).is_err());
        // two spins: three states of one and one of the other
        let other = vec![vec![0.3, 0.9, 1.5, 2.5], vec![0.35, 0.95, 1.4, 2.6]];
        assert_eq!(occupied(&[k, other], 4.0).unwrap(), [3, 1]);
    }

    #[test]
    fn an_effective_charge_from_one_displacement_and_symmetry() {
        // a site with the threefold axis along (1,1,1): one displacement along x gives the whole tensor
        let threefold = [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let twice = [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]];
        let identity = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        // Z = 2 + 0.5 (the matrix of ones): invariant under the axis
        let z = |i: usize, j: usize| if i == j { 2.5 } else { 0.5 };
        let u = [0.02, 0.0, 0.0];
        let w: [f64; 3] = std::array::from_fn(|i| z(i, 0) * u[0]);
        let found = effective_charge(&[(u, w)], &[identity, threefold, twice]).unwrap();
        for (i, row) in found.iter().enumerate() {
            for (j, value) in row.iter().enumerate() {
                assert!((value - z(i, j)).abs() < 1e-12);
            }
        }
        // without the symmetry one direction is not enough
        assert!(effective_charge(&[(u, w)], &[]).is_err());
        // forth and back: what is even in the displacement drops out
        let even = [0.003, -0.001, 0.002];
        let forth: [f64; 3] = std::array::from_fn(|i| w[i] + even[i]);
        let back: [f64; 3] = std::array::from_fn(|i| -w[i] + even[i]);
        let both = [(u, forth), ([-0.02, 0.0, 0.0], back)];
        let y = [
            (([0.0, 0.02, 0.0]), [0.01, 0.05, 0.01]),
            ([0.0, 0.0, 0.02], [0.01, 0.01, 0.05]),
        ];
        let all: Vec<_> = both.iter().chain(&y).copied().collect();
        let found = effective_charge(&all, &[]).unwrap();
        assert!((found[0][0] - 2.5).abs() < 1e-12 && (found[1][0] - 0.5).abs() < 1e-12);
    }

    #[test]
    fn core_electrons_are_counted() {
        let inc = " 2 0.00  0  NUMBER OF ORBITALS (EXCLUDING SPIN), SHIFT, IPRINT\n1,-1,2               ( N,KAPPA,OCCUP)\n2,-2,4               ( N,KAPPA,OCCUP)\n 0 0.00  0  NUMBER OF ORBITALS\n 0\n";
        assert_eq!(core_electrons(inc, 2).unwrap(), [6.0, 0.0]);
        assert!(core_electrons(inc, 4).is_err());
    }
}
