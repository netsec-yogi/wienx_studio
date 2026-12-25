//! `case.inst` from `case.struct`: `instgen_lapw` with its modes `-up` (the default), `-dn`, `-nm` and `-ask`.

use crate::table::{TABLE, TABLE_NM};
use wienx_core::{Error, Result};

/// The moment that the configuration of a free atom starts with: the three tables of the script.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Moment {
    /// The spins up as far as Hund's rule goes (`-up`, answer `u`).
    Up,
    /// The same with the two spins exchanged (`-dn`, answer `d`).
    Down,
    /// No moment (`-nm`, answer `n`).
    None,
}

impl Moment {
    /// The answer to the question of `instgen_lapw -ask`: `u`, `d` or `n`.
    #[must_use]
    pub fn from_letter(letter: char) -> Option<Moment> {
        match letter {
            'u' => Some(Moment::Up),
            'd' => Some(Moment::Down),
            'n' => Some(Moment::None),
            _ => None,
        }
    }
}

/// The lines of `case.inst` for one element after its symbol; `None` if the script has no entry for it.
#[must_use]
pub fn lines(symbol: &str) -> Option<&'static [&'static str]> {
    TABLE.iter().find(|(s, _)| *s == symbol).map(|(_, l)| *l)
}

/// As [`lines`] for one of the three modes. The table of the script for spin down is that for spin up with the
/// two lines of every orbital exchanged (checked for all its 119 entries); the one without moment is its own.
#[must_use]
pub fn lines_of(symbol: &str, moment: Moment) -> Option<Vec<&'static str>> {
    match moment {
        Moment::Up => lines(symbol).map(<[&str]>::to_vec),
        Moment::None => TABLE_NM.iter().find(|(s, _)| *s == symbol).map(|(_, l)| l.to_vec()),
        Moment::Down => lines(symbol).map(|up| {
            let mut down = vec![up[0]];
            for orbital in up[1..].chunks(2) {
                down.extend(orbital.iter().rev());
            }
            down
        }),
    }
}

/// The symbols that the script takes from a struct file: the first two characters of every line that holds
/// `rmt=` in any case, without blanks.
#[must_use]
pub fn symbols(structure: &str) -> Vec<String> {
    structure
        .lines()
        .filter(|l| l.to_ascii_lowercase().contains("rmt="))
        .filter_map(|l| {
            let two: String = l.chars().take(2).collect();
            two.split_whitespace().next().map(str::to_string)
        })
        .collect()
}

/// `case.inst`: for every atom of `case.struct` the configuration of its element with all spins up as far as
/// Hund's rule goes, as the script writes it without options.
///
/// # Errors
/// If the file names no atoms, or an atom whose first two characters are not a symbol of the table (the
/// script then writes a warning into the file, which `lstart` cannot read).
pub fn inst(structure: &str) -> Result<String> {
    inst_of(structure, &[Moment::Up])
}

/// `case.inst` with a moment for every atom: one entry of `moments` for all atoms (`-up`, `-dn`, `-nm`), or one
/// for each atom of the struct file in its order (the answers to `-ask`).
///
/// # Errors
/// Those of [`inst`], or if the number of moments is neither one nor the number of atoms.
pub fn inst_of(structure: &str, moments: &[Moment]) -> Result<String> {
    let atoms = symbols(structure);
    if atoms.is_empty() {
        return Err(Error::Invalid(
            "no atoms found: the struct file has no lines with RMT=".into(),
        ));
    }
    if moments.len() != 1 && moments.len() != atoms.len() {
        return Err(Error::Invalid(format!(
            "{} moments were given for the {} atoms of the struct file ({}); give one for each, or one for all",
            moments.len(),
            atoms.len(),
            atoms.join(" ")
        )));
    }
    let mut w = String::new();
    for (i, symbol) in atoms.iter().enumerate() {
        let moment = if moments.len() == 1 { moments[0] } else { moments[i] };
        let lines = lines_of(symbol, moment).ok_or_else(|| {
            Error::Invalid(format!(
                "no configuration for an atom named '{symbol}': the name of an atom must begin with the symbol of \
                 its element, alone in the first two columns"
            ))
        })?;
        w.push_str(symbol);
        w.push('\n');
        for line in lines {
            w.push_str(line);
            w.push('\n');
        }
    }
    w.push_str("****\n****         END of input (instgen_lapw)\n");
    Ok(w)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn silicon_and_an_unknown_name() {
        let s = "Si\nF\nATOM  -1: X=0\nSi1        NPT=  781  R0=0.00010000 RMT=    2.2100   Z: 14.0\n\
                 O          NPT=  781  R0=0.00010000 RMT=    1.6000   Z:  8.0\n";
        let text = inst(s).unwrap();
        assert!(text.starts_with(
            "Si\nNe 3  \n3,-1,1.0  N\n3,-1,1.0  N\n3, 1,1.0  N\n3, 1,0.0  N\n3,-2,1.0  N\n3,-2,0.0  N\nO\nHe 3  \n"
        ));
        assert!(text.ends_with("****\n****         END of input (instgen_lapw)\n"));
        assert!(inst(&s.replace("O   ", "O1  ")).is_err());
        assert!(inst("Si\n").is_err());
    }

    #[test]
    fn every_entry_is_complete() {
        for table in [TABLE, TABLE_NM] {
            for (symbol, lines) in table {
                let orbitals: usize = lines[0].split_whitespace().last().unwrap().parse().unwrap();
                assert_eq!(lines.len(), 1 + 2 * orbitals, "{symbol}");
            }
        }
    }

    /// Occupations of the two spins, summed over the orbitals.
    fn electrons(lines: &[&str]) -> (f64, f64) {
        let occupation = |l: &&str| -> f64 {
            l.split(',')
                .nth(2)
                .unwrap()
                .split_whitespace()
                .next()
                .unwrap()
                .parse()
                .unwrap()
        };
        let (mut up, mut down) = (0.0, 0.0);
        for orbital in lines[1..].chunks(2) {
            up += occupation(&orbital[0]);
            down += occupation(&orbital[1]);
        }
        (up, down)
    }

    #[test]
    fn the_three_modes_hold_the_same_electrons() {
        for (symbol, _) in TABLE {
            let up = electrons(&lines_of(symbol, Moment::Up).unwrap());
            let down = electrons(&lines_of(symbol, Moment::Down).unwrap());
            let none = electrons(&lines_of(symbol, Moment::None).unwrap());
            assert_eq!((up.0, up.1), (down.1, down.0), "{symbol}");
            assert!((none.0 - none.1).abs() < 1e-12, "{symbol}: {none:?}");
            assert!(
                (none.0 + none.1 - up.0 - up.1).abs() < 1e-12,
                "{symbol}: {none:?} {up:?}"
            );
        }
    }

    #[test]
    fn iron_up_and_down_and_a_wrong_count() {
        let s = "ATOM\nFe1        NPT=  781  R0=0.00005000 RMT=    2.0000   Z: 26.0\n\
                 Fe2        NPT=  781  R0=0.00005000 RMT=    2.0000   Z: 26.0\n";
        let text = inst_of(s, &[Moment::Up, Moment::Down]).unwrap();
        assert!(text.starts_with(
            "Fe\nAr 3  \n3, 2,2.0  N\n3, 2,2.0  N\n3,-3,2.5  N\n3,-3,0.0  N\n4,-1,1.0  N\n4,-1,0.5  N\n\
             Fe\nAr 3  \n3, 2,2.0  N\n3, 2,2.0  N\n3,-3,0.0  N\n3,-3,2.5  N\n4,-1,0.5  N\n4,-1,1.0  N\n****"
        ));
        assert!(inst_of(s, &[Moment::None])
            .unwrap()
            .contains("3,-3,1.5  N\n3,-3,1.5  N\n4,-1,0.5  N\n4,-1,0.5  N"));
        assert!(inst_of(s, &[Moment::Up, Moment::Down, Moment::Up]).is_err());
    }
}
