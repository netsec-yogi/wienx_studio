//! The input file `case.inso`.

use wienx_core::fortran::read_real;
use wienx_core::{Error, Result};

/// A relativistic local orbital (p½) asked for one atom.
#[derive(Debug, Clone, PartialEq)]
pub struct RelativisticOrbital {
    /// Number of the inequivalent atom, counted from one.
    pub atom: usize,
    /// Its energy, Ry.
    pub energy: f64,
    /// Step of the energy search, Ry.
    pub step: f64,
}

/// Contents of `case.inso`.
#[derive(Debug, Clone, PartialEq)]
pub struct Input {
    /// True if the eigenvectors are wanted (`WFFIL`), false for the eigenvalues alone.
    pub vectors: bool,
    /// Largest angular momentum for which the coupling is set up (`llmax`).
    pub lmax: usize,
    /// How much is printed (`ipr`).
    pub print: i32,
    /// 1 if the potentials of the two spins are averaged before the derivative is taken (`kpot`).
    pub kpot: i32,
    /// Lower limit of the eigenvalues that are kept, Ry.
    pub emin: f64,
    /// Upper limit, Ry. Above 9.99 all eigenvalues are kept, also those below the lower limit.
    pub emax: f64,
    /// Direction of the magnetization in units of the lattice vectors.
    pub direction: [f64; 3],
    /// Relativistic local orbitals.
    pub relativistic: Vec<RelativisticOrbital>,
    /// Atoms (counted from one) for which the coupling is switched off.
    pub off: Vec<usize>,
    /// Largest number of scalar-relativistic states per spin that are used (`nume_max`); 0 for all.
    pub max_states: usize,
}

/// The records of a file as list-directed reads see them: every read starts with a new line and goes on to
/// further lines until it has its values.
struct Records<'a> {
    lines: std::str::Lines<'a>,
    number: usize,
}

impl<'a> Records<'a> {
    /// The first `count` values of the next read; `None` at the end of the file.
    fn take(&mut self, count: usize) -> Option<Vec<&'a str>> {
        let mut found = Vec::new();
        while found.len() < count {
            let line = self.lines.next()?;
            self.number += 1;
            let line = line.split('/').next().unwrap_or("");
            found.extend(line.split([' ', ',', '\t']).filter(|t| !t.is_empty()));
        }
        found.truncate(count);
        Some(found)
    }
}

/// Reads `case.inso` for a structure with `atoms` inequivalent atoms.
///
/// # Errors
/// If a line cannot be read as the original reads it, or a value is outside of what the program can use.
pub fn read(text: &str, atoms: usize) -> Result<Input> {
    let mut records = Records {
        lines: text.lines(),
        number: 0,
    };
    let bad = |line: usize, what: &str| Error::Invalid(format!("case.inso, line {line}: {what}"));
    let first = records.lines.next().ok_or_else(|| bad(1, "the file is empty"))?;
    records.number = 1;
    let vectors = first.get(..5) == Some("WFFIL");
    let integer = |t: &str| t.parse::<i64>().ok();
    let line = records
        .take(3)
        .ok_or_else(|| bad(2, "llmax, ipr and kpot are missing"))?;
    let (Some(lmax), Some(print), Some(kpot)) = (integer(line[0]), integer(line[1]), integer(line[2])) else {
        return Err(bad(records.number, "llmax, ipr and kpot must be whole numbers"));
    };
    if !(super::LOMAX as i64..=super::LMAX as i64).contains(&lmax) {
        return Err(bad(
            records.number,
            &format!("llmax must be between {} and {}", super::LOMAX, super::LMAX),
        ));
    }
    let line = records.take(2).ok_or_else(|| bad(3, "emin and emax are missing"))?;
    let (Some(emin), Some(emax)) = (read_real(line[0]), read_real(line[1])) else {
        return Err(bad(records.number, "emin and emax must be numbers"));
    };
    if emax < emin {
        return Err(bad(records.number, "emax is below emin"));
    }
    let line = records
        .take(3)
        .ok_or_else(|| bad(4, "the direction of the magnetization is missing"))?;
    let (Some(x), Some(y), Some(z)) = (read_real(line[0]), read_real(line[1]), read_real(line[2])) else {
        return Err(bad(
            records.number,
            "the direction of the magnetization must be three numbers",
        ));
    };
    if x == 0.0 && y == 0.0 && z == 0.0 {
        return Err(bad(records.number, "the direction of the magnetization is zero"));
    }
    let mut input = Input {
        vectors,
        lmax: lmax as usize,
        print: print as i32,
        kpot: kpot as i32,
        emin,
        emax,
        direction: [x, y, z],
        relativistic: Vec::new(),
        off: Vec::new(),
        max_states: 0,
    };
    let atom = |t: &str, line: usize| match integer(t) {
        Some(i) if i >= 1 && i as usize <= atoms => Ok(i as usize),
        _ => Err(bad(
            line,
            &format!("'{t}' is not the number of one of the {atoms} atoms"),
        )),
    };
    // the number of atoms with a relativistic local orbital, and one line for each
    let Some(line) = records.take(1) else { return Ok(input) };
    let count = integer(line[0]).filter(|n| *n >= 0).ok_or_else(|| {
        bad(
            records.number,
            &format!(
                "'{}' is not a number of atoms with a relativistic local orbital (NX of the template must be \
                 replaced)",
                line[0]
            ),
        )
    })?;
    for _ in 0..count {
        let line = records
            .take(3)
            .ok_or_else(|| bad(records.number + 1, "a line with atom, energy and step is missing"))?;
        let (Some(energy), Some(step)) = (read_real(line[1]), read_real(line[2])) else {
            return Err(bad(records.number, "energy and step must be numbers"));
        };
        input.relativistic.push(RelativisticOrbital {
            atom: atom(line[0], records.number)?,
            energy,
            step,
        });
    }
    // the atoms without coupling
    let Some(line) = records.take(1) else { return Ok(input) };
    let count = integer(line[0]).filter(|n| *n >= 0).ok_or_else(|| {
        bad(
            records.number,
            "the number of atoms without spin-orbit coupling is missing",
        )
    })?;
    if count > 0 {
        // the read starts again at the line that holds the count
        let mut again = Records {
            lines: text.lines(),
            number: 0,
        };
        for _ in 0..records.number - 1 {
            again.lines.next();
        }
        again.number = records.number - 1;
        let line = again
            .take(count as usize + 1)
            .ok_or_else(|| bad(records.number, "fewer atoms without spin-orbit coupling than announced"))?;
        for t in &line[1..] {
            input.off.push(atom(t, again.number)?);
        }
        records = again;
    }
    // the largest number of states, if it is there
    if let Some(line) = records.take(1) {
        input.max_states = integer(line[0]).filter(|n| *n > 0).unwrap_or(0) as usize;
    }
    Ok(input)
}

#[cfg(test)]
mod tests {
    use super::*;

    const USUAL: &str = "WFFIL\n 4  1  0                      llmax,ipr,kpot \n -10.0000   1.50000           \
                         emin,emax (output energy window)\n   0.  0.  1.                 direction of magnetization \
                         (lattice vectors)\n 0                           number of atoms for which RLO is added\n 0 \
                         0 0 0 0                    number of atoms for which SO is switch off; atoms\n";

    #[test]
    fn the_usual_file() {
        let input = read(USUAL, 2).expect("input");
        assert!(input.vectors);
        assert_eq!((input.lmax, input.print, input.kpot), (4, 1, 0));
        assert_eq!((input.emin, input.emax), (-10.0, 1.5));
        assert_eq!(input.direction, [0.0, 0.0, 1.0]);
        assert!(input.relativistic.is_empty() && input.off.is_empty());
        assert_eq!(input.max_states, 0);
    }

    #[test]
    fn orbitals_switched_off_atoms_and_the_number_of_states() {
        let text = "ENFIL\n4 0 1\n-10 1.5\n1 1 0\n1\n2 -4.97 0.0005\n2 1 2\n30\n";
        let input = read(text, 2).expect("input");
        assert!(!input.vectors);
        assert_eq!(input.kpot, 1);
        assert_eq!(
            input.relativistic,
            vec![RelativisticOrbital {
                atom: 2,
                energy: -4.97,
                step: 0.0005
            }]
        );
        assert_eq!(input.off, vec![1, 2]);
        assert_eq!(input.max_states, 30);
    }

    #[test]
    fn a_file_may_end_early() {
        let input = read("WFFIL\n4 1 0\n-10 1.5\n0 0 1\n", 1).expect("input");
        assert!(input.relativistic.is_empty() && input.off.is_empty());
        let input = read("WFFIL\n4 1 0\n-10 1.5\n0 0 1\n0\n", 1).expect("input");
        assert!(input.off.is_empty());
    }

    #[test]
    fn what_cannot_be_used_is_refused() {
        // the template as it is copied, with its placeholders
        let template = USUAL.replace(
            " 0                           number of atoms for which RLO",
            " NX      RLO",
        );
        assert!(read(&template, 2).unwrap_err().to_string().contains("NX"));
        assert!(read("WFFIL\n2 1 0\n-10 1.5\n0 0 1\n", 1).is_err());
        assert!(read("WFFIL\n4 1 0\n1.5 -10\n0 0 1\n", 1).is_err());
        assert!(read("WFFIL\n4 1 0\n-10 1.5\n0 0 0\n", 1).is_err());
        assert!(read("WFFIL\n4 1 0\n-10 1.5\n0 0 1\n0\n1 3\n", 2).is_err());
    }
}
