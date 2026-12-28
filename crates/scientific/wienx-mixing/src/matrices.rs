//! The density matrices of the orbital potential in `mixer` (`read_denmat.f`, `write_denmat.f`, and the parts
//! of `mixer.F`, `PackValues9.f` and `UnPackValues9.f` that handle them): `case.dmatup` and `case.dmatdn` of
//! `lapw2 -orb` are mixed with those of the iteration before, together with the density.
//!
//! Kept as the original has it: in the vector of the multisecant scheme a matrix is weighted by the square
//! root of the multiplicity of the atom whose number is the place of the matrix's atom among the atoms that
//! have matrices, not that atom's own number.

use crate::multisecant::dense::{eigenvalues, Matrix};
use crate::multisecant::pack::sqrt_four_pi;
use std::fmt::Write as _;
use wienx_core::fortran::{fixed_or_stars, scientific};
use wienx_core::{Error, Result};
use wienx_math::Complex64;

/// The matrix of one shell.
#[derive(Clone, Debug, PartialEq)]
pub struct Shell {
    /// Number of the inequivalent atom in the struct file, from one.
    pub atom: usize,
    /// Its place among the atoms of this spin that have matrices, from zero (`jatom` of the original).
    pub place: usize,
    /// Angular momentum.
    pub l: usize,
    /// The three numbers after it in the file (an orbital moment that `lapw2` leaves zero).
    pub moment: [f64; 3],
    /// `n(m, m')`.
    pub values: Vec<Vec<Complex64>>,
}

/// The matrices of the spins that were found: up, then down.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Set {
    /// Per spin the shells in the order of the file.
    pub spins: Vec<Vec<Shell>>,
}

fn numbers(line: &str) -> Vec<f64> {
    line.split(|c: char| c.is_whitespace() || c == ',')
        .filter(|t| !t.is_empty())
        .map_while(|t| t.replace(['d', 'D'], "e").parse::<f64>().ok())
        .collect()
}

impl Set {
    /// Reads the files of spin up and spin down. As in the original, a file that is missing or empty ends the
    /// list: without the file of spin up there are no matrices at all. `scf` gets a line `:DMATR` with the
    /// diagonal of every matrix.
    ///
    /// # Errors
    /// If a file is cut off or is not a file of density matrices.
    pub fn read(texts: [Option<&str>; 2], scf: &mut String) -> Result<Self> {
        let bad = |what: String| Error::Invalid(format!("the file of the density matrices: {what}"));
        let mut spins = Vec::new();
        for (isp, text) in texts.into_iter().enumerate() {
            let Some(text) = text.filter(|t| t.lines().next().is_some()) else {
                break;
            };
            let first = text.lines().next().unwrap_or("");
            if !first.contains("matrix") {
                if first.contains("orb") {
                    return Err(bad(
                        "it holds an orbital potential, which is mixed in calculations with exact exchange only; \
                         these are not available"
                            .into(),
                    ));
                }
                break;
            }
            let mut shells: Vec<Shell> = Vec::new();
            let mut lines = text.lines();
            let (mut last_atom, mut place, mut of_atom) = (0usize, 0usize, 0usize);
            while let Some(line) = lines.next() {
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let atom = match numbers(line).first() {
                    Some(v) if *v >= 1.0 => *v as usize,
                    _ => break,
                };
                if atom == last_atom {
                    of_atom += 1;
                } else {
                    if last_atom != 0 {
                        place += 1;
                    }
                    of_atom = 1;
                    last_atom = atom;
                }
                if of_atom > 4 {
                    return Err(bad(format!("atom {atom} has more than 4 matrices")));
                }
                let head = numbers(lines.next().unwrap_or(""));
                let [l, x, y, z, ..] = head[..] else {
                    return Err(bad(format!("atom {atom}: the line with L is missing")));
                };
                if !(0.0..=3.0).contains(&l) {
                    return Err(bad(format!("atom {atom}: L = {l}")));
                }
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let l = l as usize;
                let n = 2 * l + 1;
                let mut values = Vec::with_capacity(n);
                for _ in 0..n {
                    // one row: 2 (2 l + 1) numbers, over as many lines as they take
                    let mut row = Vec::with_capacity(2 * n);
                    while row.len() < 2 * n {
                        let more = numbers(lines.next().ok_or_else(|| bad(format!("it ends within atom {atom}")))?);
                        if more.is_empty() {
                            return Err(bad(format!("atom {atom}: a line without numbers within the matrix")));
                        }
                        row.extend(more);
                    }
                    values.push(
                        row.chunks(2)
                            .take(n)
                            .map(|c| Complex64::new(c[0], c[1]))
                            .collect::<Vec<_>>(),
                    );
                }
                let _ = write!(scf, ":DMATR{:3}_{:1}:", place + 1, isp + 1);
                for (m, row) in values.iter().enumerate() {
                    scf.push_str(&fixed_or_stars(row[m].re, 10, 4));
                }
                scf.push('\n');
                shells.push(Shell {
                    atom,
                    place,
                    l,
                    moment: [x, y, z],
                    values,
                });
            }
            spins.push(shells);
        }
        Ok(Self { spins })
    }

    /// True if there is no matrix.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.spins.is_empty()
    }

    /// Number of rows read (`ngot` of the original, by which it tells a change of the set).
    #[must_use]
    pub fn rows(&self) -> usize {
        self.spins.iter().flatten().map(|s| 2 * s.l + 1).sum()
    }

    /// True if `other` holds matrices of the same atoms and shells.
    #[must_use]
    pub fn same_shape(&self, other: &Set) -> bool {
        self.spins.len() == other.spins.len()
            && self.spins.iter().zip(&other.spins).all(|(a, b)| {
                a.len() == b.len()
                    && a.iter()
                        .zip(b)
                        .all(|(x, y)| (x.atom, x.place, x.l) == (y.atom, y.place, y.l))
            })
    }

    /// Straight mixing: `factor` of these matrices and the rest of `old`.
    pub fn mix(&mut self, old: &Set, factor: f64) {
        let rest = 1.0 - factor;
        for (shell, before) in self.spins.iter_mut().flatten().zip(old.spins.iter().flatten()) {
            for (row, old_row) in shell.values.iter_mut().zip(&before.values) {
                for (v, o) in row.iter_mut().zip(old_row) {
                    *v = *v * factor + *o * rest;
                }
            }
        }
    }

    /// The weight of a shell in the vector of the multisecant scheme (`WtMult(jatom) * sqfp`).
    fn weight(shell: &Shell, multiplicity: &[usize]) -> f64 {
        (multiplicity.get(shell.place).copied().unwrap_or(1) as f64).sqrt() * sqrt_four_pi()
    }

    /// The matrices as a part of that vector: real and imaginary part of every element, weighted.
    #[must_use]
    pub fn packed(&self, multiplicity: &[usize]) -> Vec<f64> {
        let mut out = Vec::new();
        for shell in self.spins.iter().flatten() {
            let wm = Self::weight(shell, multiplicity);
            for v in shell.values.iter().flatten() {
                out.push(v.re * wm);
                out.push(v.im * wm);
            }
        }
        out
    }

    /// The inverse of [`Set::packed`].
    pub fn unpack(&mut self, part: &[f64], multiplicity: &[usize]) {
        let mut at = 0;
        for shell in self.spins.iter_mut().flatten() {
            let wm = 1.0 / (sqrt_four_pi() * (multiplicity.get(shell.place).copied().unwrap_or(1) as f64).sqrt());
            for v in shell.values.iter_mut().flatten() {
                *v = Complex64::new(part[at], part[at + 1]) * wm;
                at += 2;
            }
        }
    }

    /// The files of spin up and spin down with the mixed matrices. `scf` gets a line `:DMATW` for every
    /// matrix and a warning for one with an eigenvalue below -1e-5; `distance` is the charge distance of the
    /// iteration. Returns true if such a warning marks the iteration.
    pub fn write(&mut self, scf: &mut String, distance: f64) -> (Vec<String>, bool) {
        let mut marked = false;
        let mut files = Vec::new();
        for (idm, shells) in self.spins.iter_mut().enumerate() {
            let mut text = String::new();
            for shell in shells {
                let _ = writeln!(text, "{:5} atom density matrix", shell.atom);
                let _ = writeln!(
                    text,
                    "{:5}{}{}{} L, Lx,Ly,Lz in global orthogonal system",
                    shell.l,
                    fixed_or_stars(shell.moment[0], 10, 6),
                    fixed_or_stars(shell.moment[1], 10, 6),
                    fixed_or_stars(shell.moment[2], 10, 6)
                );
                for v in shell.values.iter_mut().flatten() {
                    if v.re.abs() < 1e-15 {
                        v.re = 0.0;
                    }
                    if v.im.abs() < 1e-15 {
                        v.im = 0.0;
                    }
                }
                let _ = write!(scf, ":DMATW{:3}_{:1}:", shell.place + 1, idm + 1);
                for (m, row) in shell.values.iter().enumerate() {
                    scf.push_str(&fixed_or_stars(row[m].re, 10, 4));
                }
                scf.push('\n');
                if let Some(found) = negative(&shell.values) {
                    scf.push_str(":WARNING: Density Matrix is not positive semi-definite\nEigenvalues are\n");
                    for (k, e) in found.iter().enumerate() {
                        let _ = writeln!(scf, "Number {:2}{}", k + 1, scientific(*e, 12, 3));
                    }
                    if distance < 1e-2 {
                        marked = true;
                        scf.push_str(":WARNING: Density Matrix has -ve terms\n");
                    }
                }
                for row in &shell.values {
                    for (k, v) in row.iter().enumerate() {
                        let _ = write!(text, "{}{}  ", scientific(v.re, 24, 13), scientific(v.im, 24, 13));
                        if k % 2 == 1 || k + 1 == row.len() {
                            text.truncate(text.trim_end_matches(' ').len());
                            text.push('\n');
                        }
                    }
                }
            }
            files.push(text);
        }
        (files, marked)
    }
}

/// `CheckDMat`: the eigenvalues of the matrix, in rising order, if one of them is below -1e-5. The matrix is
/// taken as Hermitian from its upper triangle, as `zheev` does.
fn negative(values: &[Vec<Complex64>]) -> Option<Vec<f64>> {
    let n = values.len();
    if n <= 1 {
        return None;
    }
    let h = |i: usize, j: usize| if i <= j { values[i][j] } else { values[j][i].conj() };
    // H = A + iB as the real symmetric matrix [[A, -B], [B, A]], which has every eigenvalue twice
    let both = Matrix::from_fn(2 * n, |i, j| {
        let v = h(i % n, j % n);
        match (i < n, j < n) {
            (true, true) | (false, false) => v.re,
            (true, false) => -v.im,
            (false, true) => v.im,
        }
    });
    let mut found: Vec<f64> = eigenvalues(&both).ok()?.into_iter().map(|e| e.0).collect();
    found.sort_by(f64::total_cmp);
    let found: Vec<f64> = found.into_iter().step_by(2).collect();
    found.iter().any(|e| *e < -1e-5).then_some(found)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn file(atoms: &[(usize, usize)], value: f64) -> String {
        let mut text = String::new();
        for &(atom, l) in atoms {
            let _ = writeln!(text, "{atom:5} atom density matrix");
            let _ = writeln!(
                text,
                "{l:5}  0.000000  0.000000  0.000000 L, Lx,Ly,Lz in global orthogonal system"
            );
            for m in 0..=2 * l {
                for mp in 0..=2 * l {
                    let v = if m == mp { value + 0.01 * m as f64 } else { 0.0 };
                    let _ = write!(text, "{}{}  ", scientific(v, 20, 12), scientific(0.0, 20, 12));
                    if mp % 2 == 1 || mp == 2 * l {
                        text.push('\n');
                    }
                }
            }
        }
        text
    }

    #[test]
    fn the_files_are_read_mixed_and_written() {
        let (up, dn) = (
            file(&[(2, 2), (2, 1), (3, 2)], 0.9),
            file(&[(2, 2), (2, 1), (3, 2)], 0.3),
        );
        let mut scf = String::new();
        let mut new = Set::read([Some(&up), Some(&dn)], &mut scf).expect("new");
        assert_eq!(new.spins.len(), 2);
        assert_eq!(scf.lines().count(), 6);
        assert_eq!(
            scf.lines().next(),
            Some(":DMATR  1_1:    0.9000    0.9100    0.9200    0.9300    0.9400")
        );
        assert_eq!(
            scf.lines().nth(5),
            Some(":DMATR  2_2:    0.3000    0.3100    0.3200    0.3300    0.3400")
        );
        assert_eq!((new.spins[0][1].place, new.spins[0][2].place, new.rows()), (0, 1, 26));
        // without the file of spin up there is nothing; an empty file of spin down leaves one spin
        assert!(Set::read([None, Some(&dn)], &mut scf).expect("none").is_empty());
        assert_eq!(Set::read([Some(&up), Some("")], &mut scf).expect("one").spins.len(), 1);
        assert!(Set::read([Some(&up[..up.len() - 60]), None], &mut scf).is_err());
        let old_up = file(&[(2, 2), (2, 1), (3, 2)], 0.5);
        let old = Set::read([Some(&old_up), Some(&dn)], &mut scf).expect("old");
        assert!(new.same_shape(&old));
        assert!(!new.same_shape(&Set::read([Some(&up), None], &mut scf).expect("one")));
        // the vector and back
        let multiplicity = [4, 1, 2];
        let packed = new.packed(&multiplicity);
        assert_eq!(packed.len(), 2 * 2 * (25 + 9 + 25));
        assert!((packed[0] - 0.9 * 2.0 * sqrt_four_pi()).abs() < 1e-15);
        // the atom in the second place is weighted with the multiplicity of the second atom of the structure
        assert!((packed[2 * (25 + 9)] - 0.9 * sqrt_four_pi()).abs() < 1e-15);
        let mut back = new.clone();
        back.unpack(&packed, &multiplicity);
        for (a, b) in back.spins.iter().flatten().zip(new.spins.iter().flatten()) {
            for (x, y) in a.values.iter().flatten().zip(b.values.iter().flatten()) {
                assert!((x - y).norm() < 1e-15);
            }
        }
        new.mix(&old, 0.25);
        assert!((new.spins[0][0].values[0][0].re - 0.6).abs() < 1e-15);
        assert!((new.spins[1][0].values[0][0].re - 0.3).abs() < 1e-15);
        let mut scf = String::new();
        let (files, marked) = new.write(&mut scf, 0.5);
        assert!(!marked && files.len() == 2 && scf.lines().count() == 6);
        assert!(files[0].starts_with("    2 atom density matrix\n    2  0.000000  0.000000  0.000000 L, Lx,Ly,Lz"));
        assert_eq!(
            files[0].lines().nth(2),
            Some("     6.0000000000000E-01     0.0000000000000E+00       0.0000000000000E+00     0.0000000000000E+00")
        );
        let again = Set::read([Some(&files[0]), Some(&files[1])], &mut String::new()).expect("written");
        assert!(again.same_shape(&new));
    }

    #[test]
    fn a_matrix_with_a_negative_eigenvalue_is_reported() {
        let text = file(&[(1, 1)], 0.5);
        let mut set = Set::read([Some(&text), None], &mut String::new()).expect("file");
        set.spins[0][0].values[0][2] = Complex64::new(0.0, 0.7);
        set.spins[0][0].values[2][0] = Complex64::new(0.0, -0.7);
        let mut scf = String::new();
        let (_, marked) = set.write(&mut scf, 0.001);
        assert!(marked);
        assert!(scf.contains(
            ":WARNING: Density Matrix is not positive semi-definite\nEigenvalues are\nNumber  1  -1.901E-01\n"
        ));
        assert!(scf.contains(":WARNING: Density Matrix has -ve terms"));
        let (_, marked) = set.write(&mut String::new(), 0.5);
        assert!(!marked);
    }
}
