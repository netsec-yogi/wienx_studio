//! The files of `orb`: `case.inorb` and the density matrices `case.dmatup`, `case.dmatdn`.

use crate::potential::DoubleCounting;
use crate::{Matrix, Result};
use num_complex::Complex64;

/// A shell with an orbital potential.
#[derive(Clone, Debug, PartialEq)]
pub struct Shell {
    /// Angular momentum.
    pub l: usize,
    /// U and J, Ry.
    pub u: f64,
    /// See `u`.
    pub j: f64,
}

/// `case.inorb` for LDA+U (`nmod = 1`).
#[derive(Clone, Debug, PartialEq)]
pub struct Input {
    /// Print level.
    pub print: i64,
    /// The inequivalent atoms, counted from one as in the struct file, each with its shells, in the order
    /// of the file.
    pub atoms: Vec<(usize, Vec<Shell>)>,
    /// The double counting.
    pub scheme: DoubleCounting,
}

/// The numbers a list-directed `read` takes from a line: words up to the first that is no number.
fn numbers(line: &str) -> Vec<f64> {
    line.split(|c: char| c.is_whitespace() || c == ',')
        .filter(|w| !w.is_empty())
        .map_while(|w| w.replace(['d', 'D'], "e").parse::<f64>().ok())
        .collect()
}

fn whole(value: f64, what: &str) -> Result<i64> {
    if value.fract() == 0.0 && value.abs() < 1e9 {
        #[allow(clippy::cast_possible_truncation)]
        Ok(value as i64)
    } else {
        Err(format!("{what} must be a whole number, got {value}"))
    }
}

impl std::str::FromStr for Input {
    type Err = String;

    fn from_str(text: &str) -> Result<Self> {
        let mut lines = text.lines().enumerate();
        let mut next = |what: &str, count: usize| -> Result<(usize, Vec<f64>)> {
            let (number, line) = lines.next().ok_or_else(|| format!("the file ends before {what}"))?;
            let found = numbers(line);
            if found.len() < count {
                return Err(format!(
                    "line {}: {what} expected, got '{}'",
                    number + 1,
                    line.trim_end()
                ));
            }
            Ok((number + 1, found))
        };
        let (_, head) = next("nmod, natorb, ipr", 3)?;
        let (mode, count, print) = (
            whole(head[0], "nmod")?,
            whole(head[1], "natorb")?,
            whole(head[2], "ipr")?,
        );
        if mode != 1 {
            return Err(format!(
                "nmod = {mode}: only LDA+U (1) is available, not orbital polarization (2) or an external field (3)"
            ));
        }
        if !(1..=1000).contains(&count) {
            return Err(format!("natorb = {count}: at least one atom is needed"));
        }
        // the line of the mixing: the potential is never mixed in the cycle (no file of the potential before)
        next("the line of the mixing", 0)?;
        let mut atoms: Vec<(usize, Vec<usize>)> = Vec::new();
        for _ in 0..count {
            let (line, found) = next("iatom, nlorb, lorb", 2)?;
            let (atom, shells) = (whole(found[0], "iatom")?, whole(found[1], "nlorb")?);
            if atom < 1 || !(1..=4).contains(&shells) || found.len() < 2 + shells.unsigned_abs() as usize {
                return Err(format!(
                    "line {line}: an atom (from 1), the number of its shells (1 to 4) and their l expected"
                ));
            }
            let mut ls = Vec::new();
            for value in &found[2..2 + shells.unsigned_abs() as usize] {
                let l = whole(*value, "l")?;
                if !(0..=3).contains(&l) {
                    return Err(format!("line {line}: l = {l} is not between 0 and 3"));
                }
                ls.push(l.unsigned_abs() as usize);
            }
            atoms.push((atom.unsigned_abs() as usize, ls));
        }
        let (_, found) = next("nsic", 1)?;
        let scheme = DoubleCounting::from_number(whole(found[0], "nsic")?)?;
        let mut out = Vec::new();
        for (atom, ls) in atoms {
            let mut shells = Vec::new();
            for l in ls {
                let (_, found) = next("U and J", 2)?;
                shells.push(Shell {
                    l,
                    u: found[0],
                    j: found[1],
                });
            }
            out.push((atom, shells));
        }
        Ok(Self {
            print,
            atoms: out,
            scheme,
        })
    }
}

/// The density matrices of a file for the shells of `input`, which have to follow each other in the file
/// as in `input` (as `orb` reads them): per atom, per shell, `n(m, m')`.
///
/// # Errors
/// If the file ends early, or names another atom or shell than expected.
pub fn density_matrices(text: &str, input: &Input) -> Result<Vec<Vec<Matrix>>> {
    let mut lines = text.lines();
    let mut out = Vec::new();
    for (atom, shells) in &input.atoms {
        let mut of_atom = Vec::new();
        for shell in shells {
            let ended = || {
                format!(
                    "the file ends before the density matrix of atom {atom}, l = {}",
                    shell.l
                )
            };
            let head = numbers(lines.next().ok_or_else(ended)?);
            if head.first().copied() != Some(*atom as f64) {
                return Err(format!(
                    "the density matrix of atom {atom} is expected, the file has the one of atom {}: the atoms \
                     must follow each other as in the input of the orbital potential",
                    head.first().map_or("?".to_string(), ToString::to_string)
                ));
            }
            let head = numbers(lines.next().ok_or_else(ended)?);
            if head.first().copied() != Some(shell.l as f64) {
                return Err(format!(
                    "atom {atom}: the density matrix of l = {} is expected, the file has l = {}",
                    shell.l,
                    head.first().map_or("?".to_string(), ToString::to_string)
                ));
            }
            let n = 2 * shell.l + 1;
            let mut matrix = Vec::with_capacity(n);
            for _ in 0..n {
                // one record for every m, over as many lines as it takes
                let mut row: Vec<f64> = Vec::with_capacity(2 * n);
                while row.len() < 2 * n {
                    row.extend(numbers(lines.next().ok_or_else(ended)?));
                }
                matrix.push((0..n).map(|k| Complex64::new(row[2 * k], row[2 * k + 1])).collect());
            }
            of_atom.push(matrix);
        }
        out.push(of_atom);
    }
    Ok(out)
}

/// `case.inorb` for an LDA+U potential on the shells of `atoms` (inequivalent atoms by their numbers from one,
/// in rising order), as `init_orb_lapw` of the original writes it: U and J in Ry.
pub fn inorb(atoms: &[(usize, Vec<Shell>)], scheme: DoubleCounting) -> String {
    let mut text = format!("  1 {:2}  0                     nmod, natorb, ipr\n", atoms.len());
    text.push_str("PRATT  1.0                    BROYD/PRATT, mixing\n");
    for (atom, shells) in atoms {
        let ls: Vec<String> = shells.iter().map(|s| s.l.to_string()).collect();
        text.push_str(&format!(
            "{atom:3} {} {}                          iatom nlorb, lorb\n",
            shells.len(),
            ls.join(" ")
        ));
    }
    text.push_str(&format!(
        "  {}                              nsic 0..AMF, 1..SIC, 2..HFM\n",
        scheme.number()
    ));
    for shell in atoms.iter().flat_map(|a| &a.1) {
        text.push_str(&format!("   {:.6} {:.6}        U J (Ry)\n", shell.u, shell.j));
    }
    text
}

/// `case.indm` (and `case.indmc`) for the same shells: `lapw2 -orb` writes their density matrices.
pub fn indm(atoms: &[(usize, Vec<Shell>)]) -> String {
    let mut text = String::from("-12.                      Emin cutoff energy\n");
    text.push_str(&format!(
        "{:2}                       number of atoms for which density matrix is calculated\n",
        atoms.len()
    ));
    for (atom, shells) in atoms {
        let ls: Vec<String> = shells.iter().map(|s| s.l.to_string()).collect();
        text.push_str(&format!(
            "{atom:3}  {}  {}      index of atom, number of L's, L1\n",
            shells.len(),
            ls.join(" ")
        ));
    }
    text.push_str(" 0 0           r-index, (l,s)index\n");
    text
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_inputs_written_are_read_back() {
        let atoms = vec![
            (1, vec![Shell { l: 2, u: 0.52, j: 0.07 }]),
            (
                3,
                vec![Shell { l: 3, u: 0.44, j: 0.0 }, Shell { l: 2, u: 0.1, j: 0.01 }],
            ),
        ];
        let text = inorb(&atoms, DoubleCounting::AroundMeanField);
        let input: Input = text.parse().expect("inorb");
        assert_eq!(input.scheme, DoubleCounting::AroundMeanField);
        assert_eq!(input.atoms.len(), 2);
        assert_eq!((input.atoms[1].0, input.atoms[1].1.len()), (3, 2));
        assert_eq!(
            (input.atoms[1].1[0].l, input.atoms[1].1[0].u, input.atoms[1].1[1].j),
            (3, 0.44, 0.01)
        );
        let lines: Vec<String> = indm(&atoms).lines().map(String::from).collect();
        assert_eq!(lines.len(), 5);
        assert!(lines[1].trim_start().starts_with("2 ") && lines[3].starts_with("  3  2  3 2"));
    }

    const INORB: &str = "  1  2  0                     nmod, natorb, ipr
PRATT  1.0                    BROYD/PRATT, mixing
  1 1 2                          iatom nlorb, lorb
  3 2 2 3                        iatom nlorb, lorb
  0                              nsic 0..AMF, 1..SIC, 2..HFM
   0.52 0.00        U J (Ry)   Note: you can also use U_eff = U-J and J=0
   0.40 0.05        U J
   0.60,0.07d0
";

    #[test]
    fn the_input_is_read_as_the_original_reads_it() {
        let input: Input = INORB.parse().expect("input");
        assert_eq!(input.scheme, DoubleCounting::AroundMeanField);
        assert_eq!(input.atoms.len(), 2);
        assert_eq!(input.atoms[0], (1, vec![Shell { l: 2, u: 0.52, j: 0.0 }]));
        assert_eq!(
            input.atoms[1],
            (
                3,
                vec![Shell { l: 2, u: 0.4, j: 0.05 }, Shell { l: 3, u: 0.6, j: 0.07 }]
            )
        );
        for (from, to, word) in [
            ("  1  2  0", "  2  2  0", "nmod = 2"),
            (
                "  0                              nsic",
                "  4                              nsic",
                "nsic = 4",
            ),
            ("  3 2 2 3", "  3 2 2  ", "their l"),
            ("   0.60,0.07d0\n", "", "U and J"),
        ] {
            let message = INORB.replacen(from, to, 1).parse::<Input>().expect_err(word);
            assert!(message.contains(word), "{message}");
        }
    }

    #[test]
    fn density_matrices_are_read_row_by_row_over_several_lines() {
        let input: Input = "1 1 0\nPRATT 1.0\n2 1 1\n1\n0.3 0.0\n".parse().expect("input");
        let file = "    2 atom density matrix
    1  0.000000  0.000000  0.000000 L, Lx,Ly,Lz in global orthogonal system
     1.0E-01     0.0E+00       2.0E-01     5.0E-02
     3.0E-01    -1.0E-02
     2.0E-01    -5.0E-02       4.0E-01     0.0E+00
     0.0E+00     0.0E+00
     3.0E-01     1.0E-02       0.0E+00     0.0E+00
     5.0E-01     0.0E+00
";
        let all = density_matrices(file, &input).expect("matrices");
        let n = &all[0][0];
        assert_eq!(n.len(), 3);
        assert_eq!(n[0][1], Complex64::new(0.2, 0.05));
        assert_eq!(n[1][0], Complex64::new(0.2, -0.05));
        assert_eq!(n[2][2], Complex64::new(0.5, 0.0));
        assert!(density_matrices(&file.replacen("    2 atom", "    1 atom", 1), &input)
            .expect_err("atom")
            .contains("atom 2 is expected"));
        assert!(density_matrices(&file.replacen("    1  0.0", "    2  0.0", 1), &input)
            .expect_err("l")
            .contains("l = 1 is expected"));
        assert!(density_matrices(&file[..file.len() - 30], &input)
            .expect_err("end")
            .contains("ends before"));
    }
}
