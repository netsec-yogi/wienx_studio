//! Density files as `mixer` reads and writes them (`case.clmval`, `case.clmcor`, `case.clmsum`).

use std::fmt::Write as _;
use wienx_core::fortran::{read_real, scientific};
use wienx_core::radial_file::format_values;
use wienx_core::{Error, Result};
use wienx_math::Complex64;

/// Largest number of lattice harmonics per atom (`NCOM`).
pub const NCOM: usize = 261;

/// A density file.
#[derive(Debug, Clone, PartialEq)]
pub struct Density {
    /// `(L, M)` of the lattice harmonics of each atom.
    pub lm: Vec<Vec<(i32, i32)>>,
    /// Radial functions, `[atom][lm][point]`.
    pub values: Vec<Vec<Vec<f64>>>,
    /// Representative of each star and its coefficient; `None` for a file that ends after the spheres.
    pub waves: Option<(Vec<[i32; 3]>, Vec<Complex64>)>,
}

struct Lines<'a> {
    lines: Vec<&'a str>,
    next: usize,
    name: &'a str,
}

impl<'a> Lines<'a> {
    fn error(&self, message: &str) -> Error {
        Error::Parse {
            line: self.next,
            message: format!("{}: {message}", self.name),
        }
    }

    fn take(&mut self) -> Result<&'a str> {
        let line = self.lines.get(self.next).copied();
        self.next += 1;
        line.ok_or_else(|| self.error("the file ends too early"))
    }

    fn skip(&mut self, count: usize) -> Result<()> {
        (0..count).try_for_each(|_| self.take().map(|_| ()))
    }

    fn integer(&self, line: &str, from: usize, to: usize) -> Result<i32> {
        let field = line.get(from.min(line.len())..to.min(line.len())).unwrap_or("").trim();
        if field.is_empty() {
            return Ok(0);
        }
        field
            .parse()
            .map_err(|_| self.error(&format!("'{field}' is not a whole number")))
    }

    fn real(&self, line: &str, from: usize) -> Result<f64> {
        let field = line
            .get(from.min(line.len())..(from + 19).min(line.len()))
            .unwrap_or("");
        if field.trim().is_empty() {
            return Ok(0.0);
        }
        read_real(field).ok_or_else(|| self.error(&format!("'{field}' is not a number")))
    }
}

/// True if the file has the three lines every density file begins with (the test of the original for "this
/// file exists").
pub fn present(text: &str) -> bool {
    text.lines().take(3).count() == 3
}

/// Reads a density file for atoms with the given numbers of mesh points. `name` is used in messages.
///
/// # Errors
/// If the file does not have the layout of a density file.
pub fn read(text: &str, points: &[usize], name: &str) -> Result<Density> {
    let mut f = Lines {
        lines: text.lines().collect(),
        next: 0,
        name,
    };
    f.skip(3)?;
    let (mut lm, mut values) = (Vec::new(), Vec::new());
    for &count in points {
        f.skip(1)?;
        let line = f.take()?;
        let harmonics = f.integer(line, 15, 18)?;
        if harmonics < 1 || harmonics as usize > NCOM {
            return Err(f.error(&format!("{harmonics} lattice harmonics for one atom cannot be used")));
        }
        f.skip(2)?;
        let (mut list, mut functions) = (Vec::new(), Vec::new());
        for _ in 0..harmonics {
            let line = f.take()?;
            list.push((f.integer(line, 15, 18)?, f.integer(line, 23, 25)?));
            f.skip(1)?;
            let mut function = Vec::with_capacity(count);
            while function.len() < count {
                let line = f.take()?;
                for column in 0..4.min(count - function.len()) {
                    function.push(f.real(line, 3 + 19 * column)?);
                }
            }
            f.skip(2)?;
            functions.push(function);
        }
        // The last of these four lines is missing at the end of a file without plane waves.
        f.next += 4;
        lm.push(list);
        values.push(functions);
    }
    if f.next + 2 >= f.lines.len() {
        return Ok(Density {
            lm,
            values,
            waves: None,
        });
    }
    f.skip(2)?;
    let line = f.take()?;
    let field: String = line.chars().take(19).collect();
    let waves = f.integer(&field, 9, 19).or_else(|_| f.integer(&field, 13, 19))?;
    if waves < 1 {
        return Err(f.error("no plane waves are listed"));
    }
    let (mut vectors, mut coefficients) = (Vec::new(), Vec::new());
    for _ in 0..waves {
        let line = f.take()?;
        vectors.push([
            f.integer(line, 3, 8)?,
            f.integer(line, 8, 13)?,
            f.integer(line, 13, 18)?,
        ]);
        coefficients.push(Complex64::new(f.real(line, 18)?, f.real(line, 37)?));
    }
    Ok(Density {
        lm,
        values,
        waves: Some((vectors, coefficients)),
    })
}

/// What the mixed density is written with.
#[derive(Debug, Clone, Copy)]
pub struct Sum<'a> {
    /// Iteration number.
    pub iteration: i32,
    /// First twenty characters of the title of `case.struct`.
    pub title: &'a str,
    /// Lattice type.
    pub lattice: &'a str,
    /// Lattice parameters, bohr.
    pub lengths: [f64; 3],
    /// Number of mesh points of the first atom.
    pub points: usize,
    /// Lattice harmonics of each atom.
    pub lm: &'a [Vec<(i32, i32)>],
    /// Mixed radial functions.
    pub values: &'a [Vec<Vec<f64>>],
    /// Stars.
    pub vectors: &'a [[i32; 3]],
    /// Mixed coefficients, those of the density before, and those of the new density; only the first
    /// `used` of each count.
    pub mixed: &'a [Complex64],
    /// Coefficients of the density of the iteration before.
    pub old: &'a [Complex64],
    /// Coefficients of the new density.
    pub new: &'a [Complex64],
    /// Number of stars with a coefficient; the rest is written as zero.
    pub used: usize,
    /// True if the structure has inversion symmetry: the coefficients are real.
    pub inversion: bool,
    /// True for the sum of both spin densities (`case.clmsum` of a spin-polarized calculation), which is
    /// written without the columns of the changes.
    pub bare: bool,
}

/// The text of `case.clmsum`.
pub fn sum(s: &Sum<'_>) -> String {
    let mut w = String::new();
    let _ = writeln!(
        w,
        "                TOTAL CHARGE DENSITY GENERATED BY{:3}. ITERATION ",
        s.iteration
    );
    let _ = writeln!(
        w,
        " {:<20.20}{:<4.4}{:10.6}{:10.6}{:10.6}{:5}",
        s.title, s.lattice, s.lengths[0], s.lengths[1], s.lengths[2], s.points
    );
    let _ = writeln!(w, " LM-max:{:4}", s.lm.iter().map(Vec::len).max().unwrap_or(0));
    for (jatom, (list, functions)) in s.lm.iter().zip(s.values).enumerate() {
        let _ = writeln!(w, "   ATOMNUMBER ={:3}", jatom + 1);
        let _ = writeln!(w, "   NUMBER OF LM{:3}\n\n", list.len());
        for ((l, m), function) in list.iter().zip(functions) {
            let _ = writeln!(w, "   CLM(R) FOR L{l:3}   M={m:2}\n");
            w.push_str(&format_values(function));
            w.push_str("\n\n");
        }
        w.push_str("\n\n\n\n");
    }
    w.push_str("   MIXED TOTAL CHARGE DENSITY IN INTERSTITIAL   NEW TOTAL CHARGE DENSITY\n\n");
    let _ = writeln!(
        w,
        "         {:10} NUMBER OF PW                                 Change         Residue",
        s.vectors.len()
    );
    let small = |v: f64| scientific(v, 11, 3);
    for (j, k) in s.vectors.iter().enumerate() {
        let _ = write!(w, "   {:5}{:5}{:5}", k[0], k[1], k[2]);
        if j >= s.used {
            let _ = writeln!(w, "{}{}", scientific(0.0, 19, 12), scientific(0.0, 19, 12));
            continue;
        }
        if s.bare {
            let imaginary = if s.inversion { 0.0 } else { s.mixed[j].im };
            let _ = writeln!(
                w,
                "{}{}",
                scientific(s.mixed[j].re, 19, 12),
                scientific(imaginary, 19, 12)
            );
            continue;
        }
        let (mixed, change, residue) = (s.mixed[j], s.mixed[j] - s.old[j], s.new[j] - s.old[j]);
        if s.inversion {
            let _ = writeln!(
                w,
                "{}{}{}{}{}",
                scientific(mixed.re, 19, 12),
                scientific(0.0, 19, 12),
                small(change.re),
                small(0.0),
                small(residue.re)
            );
        } else {
            let _ = writeln!(
                w,
                "{}{}{}{}{}{}",
                scientific(mixed.re, 19, 12),
                scientific(mixed.im, 19, 12),
                small(change.re),
                small(change.im),
                small(residue.re),
                small(residue.im)
            );
        }
    }
    w
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn written_density_is_read_back() {
        let lm = vec![vec![(0, 0), (4, 0)]];
        let values = vec![vec![
            vec![1.0, 2.5, -3.0e-7, 4.0, 5.0],
            vec![0.0, -1.0, 2.0, 3.0, 9.0e12],
        ]];
        let vectors = [[0, 0, 0], [-1, -1, -1], [2, 0, 0]];
        let mixed = [
            Complex64::new(0.25, 0.0),
            Complex64::new(-0.5, 0.125),
            Complex64::new(9.0, 9.0),
        ];
        let text = sum(&Sum {
            iteration: 7,
            title: "test",
            lattice: "F",
            lengths: [10.0, 10.0, 10.0],
            points: 5,
            lm: &lm,
            values: &values,
            vectors: &vectors,
            mixed: &mixed,
            old: &mixed,
            new: &mixed,
            used: 2,
            inversion: false,
            bare: false,
        });
        assert!(present(&text));
        let back = read(&text, &[5], "test").expect("read");
        assert_eq!(back.lm, lm);
        assert_eq!(back.values, values);
        let (k, c) = back.waves.expect("waves");
        assert_eq!(k, vectors);
        assert_eq!(c, vec![mixed[0], mixed[1], Complex64::new(0.0, 0.0)]);
    }

    #[test]
    fn files_that_end_early_are_refused() {
        assert!(!present("one line\n"));
        assert!(read("a\nb\nc\n", &[5], "test").is_err());
    }
}
