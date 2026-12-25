//! What the mixer keeps of the potentials printed in `case.scf` (`StorePot`), and its test for a jump of
//! the potential between the last two iterations (`PotControl`).

use std::fmt::Write as _;
use wienx_core::fortran::{exponential, fixed_or_stars};

/// The values of the last two iterations.
#[derive(Clone, Debug, PartialEq)]
pub struct Potentials {
    /// Number of `:VZER` lines seen, at most 12.
    pub lines: usize,
    /// Per atom: the Coulomb potential at the nucleus before the last line and in it.
    pub coulomb: Vec<[f64; 2]>,
    /// For `:VZERO`, `:VZERX`, `:VZERY` the two values taken from a line, each before the last line and in it.
    pub zero: [[[f64; 2]; 2]; 3],
}

/// Columns `from..=to`, counted from one, of a line that Fortran holds padded with blanks.
fn columns(line: &[char], from: usize, to: usize) -> String {
    (from..=to).map(|c| line.get(c - 1).copied().unwrap_or(' ')).collect()
}

/// `SCAN`: the place of the first `letter`, counted from one; zero without one.
fn scan(text: &str, letter: char) -> usize {
    text.chars().position(|c| c == letter).map_or(0, |p| p + 1)
}

fn tokens(text: &str) -> impl Iterator<Item = &str> {
    text.split([' ', ',']).filter(|t| !t.is_empty())
}

fn number(text: &str) -> Option<f64> {
    tokens(text).next()?.replace(['d', 'D'], "e").parse().ok()
}

impl Potentials {
    /// Reads all lines of `case.scf`, in their order.
    #[must_use]
    pub fn read(scf: &str, atoms: usize) -> Self {
        let mut p = Potentials {
            lines: 0,
            coulomb: vec![[0.0; 2]; atoms],
            zero: [[[0.0; 2]; 2]; 3],
        };
        for text in scf.lines() {
            let line: Vec<char> = text.chars().collect();
            match columns(&line, 2, 5).as_str() {
                "VCOU" => {
                    let i1 = scan(&columns(&line, 8, 160), '=') + 9;
                    let i2 = scan(&columns(&line, i1, 160), '=') + i1 + 1;
                    let head = columns(&line, i1, i1 + 5);
                    let mut words = tokens(&head);
                    let (Some(atom), Some(_name)) = (words.next().and_then(|t| t.parse::<usize>().ok()), words.next())
                    else {
                        continue;
                    };
                    let Some(v) = number(&columns(&line, i2, 160)) else {
                        continue;
                    };
                    // The original stores without a test of the number; a number outside the list is left out here.
                    if let Some(slot) = atom.checked_sub(1).and_then(|a| p.coulomb.get_mut(a)) {
                        *slot = [slot[1], v];
                    }
                }
                "VZER" => {
                    let i1 = scan(&columns(&line, 8, 160), 'x') + 9;
                    let i2 = scan(&columns(&line, i1, 160), 'x') + i1 + 1;
                    let (Some(v1), Some(v2)) = (number(&columns(&line, i1, 160)), number(&columns(&line, i2, 160)))
                    else {
                        continue;
                    };
                    let j = match line.get(5) {
                        Some('O') => 0,
                        Some('X') => 1,
                        Some('Y') => 2,
                        _ => continue,
                    };
                    p.zero[j][0] = [p.zero[j][0][1], v1];
                    p.zero[j][1] = [p.zero[j][1][1], v2];
                    p.lines = (p.lines + 1).min(12);
                }
                _ => {}
            }
        }
        p
    }

    /// `PotControl`: writes the line `:INFOC` and returns the factor by which the trust region shrinks
    /// (one half) if the potential jumped by more than `tolerance`.
    pub fn control(&self, tolerance: f64, w: &mut String) -> Option<f64> {
        if self.lines < 6 {
            return None;
        }
        let atoms = self.coulomb.len();
        let (mut largest, mut at, mut mean) = (-99.0_f64, 0, 0.0_f64);
        for (j, v) in self.coulomb.iter().enumerate() {
            let change = (v[1] - v[0]).abs();
            if change > largest {
                largest = change;
                at = j + 1;
            }
            mean += change / atoms as f64;
        }
        let _ = writeln!(
            w,
            ":INFOC: Max vcoul{} for atom{at:4} average:{}",
            fixed_or_stars(largest, 10, 5),
            fixed_or_stars(mean, 10, 5)
        );
        let mut jump = -99.0_f64;
        for kind in &self.zero {
            for v in kind {
                jump = jump.max((v[1] - v[0]).abs());
            }
        }
        if jump < tolerance {
            return None;
        }
        if jump > 0.5 {
            let _ = writeln!(
                w,
                ":INFOP: Potential instability detected ({}),  Reducing Trust Region",
                exponential(jump, 10, 2, 'E')
            );
        }
        Some(0.5)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const ITERATION: &str = "\
:VCOUL001 ATOMNUMBER=  1 Si      VCOUL-ZERO =  0.61034E-01
:VZERO:v0,v0c,v0x  -0.22920   0.46214  -0.69134 v5,v5c,v5x  -0.22920   0.46214  -0.69134
:VZERY:v0,v0c,v0x  -0.70212   0.00000  -0.70212 v5,v5c,v5x  -0.70212   0.00000  -0.70212
:VZERX:v0,v0c,v0x  -0.70212   0.00000  -0.70212 v5,v5c,v5x  -0.70212   0.00000  -0.70212
";

    #[test]
    fn lines_are_read_as_the_original_reads_them() {
        let second = ITERATION.replace("0.61034E-01", "0.60751E-01").replace(
            ":VZERO:v0,v0c,v0x  -0.22920   0.46214  -0.69134 v5,v5c,v5x  -0.22920",
            ":VZERO:v0,v0c,v0x  -0.12920   0.46214  -0.69134 v5,v5c,v5x  -0.62920",
        );
        let one = Potentials::read(ITERATION, 1);
        assert_eq!(one.lines, 3);
        assert_eq!(one.coulomb, vec![[0.0, 0.061034]]);
        assert_eq!(one.zero[0], [[0.0, -0.2292], [0.0, -0.2292]]);
        assert_eq!(one.zero[2][0], [0.0, -0.70212]);
        let mut w = String::new();
        assert_eq!(one.control(0.35, &mut w), None);
        assert!(w.is_empty());
        let two = Potentials::read(&format!("{ITERATION}{second}"), 1);
        assert_eq!(two.lines, 6);
        assert_eq!(two.coulomb, vec![[0.061034, 0.060751]]);
        assert_eq!(two.zero[0], [[-0.2292, -0.1292], [-0.2292, -0.6292]]);
        // The largest jump is 0.4: above the tolerance, not above one half.
        assert_eq!(two.control(0.35, &mut w), Some(0.5));
        assert_eq!(w, ":INFOC: Max vcoul   0.00028 for atom   1 average:   0.00028\n");
        w.clear();
        assert_eq!(two.control(0.45, &mut w), None);
        let large = second.replace("-0.62920", "-0.92920");
        let three = Potentials::read(&format!("{ITERATION}{large}"), 1);
        w.clear();
        assert_eq!(three.control(0.35, &mut w), Some(0.5));
        assert!(
            w.ends_with(":INFOP: Potential instability detected (  0.70E+00),  Reducing Trust Region\n"),
            "{w}"
        );
    }
}
