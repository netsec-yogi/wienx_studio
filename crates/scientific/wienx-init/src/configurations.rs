//! `case.inst` from `case.struct`: `instgen_lapw` in its default mode.

use crate::table::TABLE;
use wienx_core::{Error, Result};

/// The lines of `case.inst` for one element after its symbol; `None` if the script has no entry for it.
#[must_use]
pub fn lines(symbol: &str) -> Option<&'static [&'static str]> {
    TABLE.iter().find(|(s, _)| *s == symbol).map(|(_, l)| *l)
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
    let atoms = symbols(structure);
    if atoms.is_empty() {
        return Err(Error::Invalid(
            "no atoms found: the struct file has no lines with RMT=".into(),
        ));
    }
    let mut w = String::new();
    for symbol in &atoms {
        let lines = lines(symbol).ok_or_else(|| {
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
        for (symbol, lines) in TABLE {
            let orbitals: usize = lines[0].split_whitespace().last().unwrap().parse().unwrap();
            assert_eq!(lines.len(), 1 + 2 * orbitals, "{symbol}");
        }
    }
}
