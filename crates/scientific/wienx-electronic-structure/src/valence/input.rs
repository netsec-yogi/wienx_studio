//! `case.in2`: the input of `lapw2`.

use wienx_core::fortran::read_real;
use wienx_core::{Error, Result};

/// The contents of `case.in2`.
#[derive(Debug, Clone, PartialEq)]
pub struct Input {
    /// What to calculate (`TOT`, `FOR`, `QTL`, `FERMI`, ...).
    pub mode: String,
    /// The selection of electrons (`EECE`, `SO`, `AF` or blank).
    pub selection: String,
    /// The coordinate system of the partial charges.
    pub coordinates: String,
    /// States below this energy are left out of the density (Ry).
    pub emin: f64,
    /// The number of valence electrons.
    pub electrons: f64,
    /// A gap that separates semicore from valence states must lie this far below the Fermi energy (Ry).
    pub separation_below: f64,
    /// The smallest gap that separates semicore from valence states (Ry).
    pub separation_gap: f64,
    /// 1 stops the program for semicore bands that are too wide, and for large charges of the energy derivative.
    pub qtl_check: i32,
    /// The method of the Brillouin-zone integration (`TETRA`, `GAUSS`, `TEMP`, `TEMPS`, `ROOT`, `ALL`).
    pub method: String,
    /// The parameter of the method: a broadening, or switches of the tetrahedron method.
    pub value: f64,
    /// The lines with the LM combinations of the density, one per inequivalent atom.
    pub lm: Vec<String>,
    /// Largest reciprocal lattice vector of the interstitial density.
    pub gmax: Option<f64>,
    /// `FILE`: the list of reciprocal lattice vectors is kept in `case.recprlist`.
    pub keep_list: bool,
}

fn columns(line: &str, from: usize, to: usize) -> &str {
    let end = line.len().min(to);
    line.get(from.min(end)..end).unwrap_or("")
}

/// Reads `case.in2` for a structure with `atoms` inequivalent atoms.
///
/// # Errors
/// If a line is missing or cannot be read.
pub fn read(text: &str, atoms: usize) -> Result<Input> {
    let bad = |what: &str| Error::Invalid(format!("case.in2: {what}"));
    let mut lines = text.lines();
    let first = lines.next().ok_or_else(|| bad("the file is empty"))?;
    let second = lines
        .next()
        .ok_or_else(|| bad("the line with EMIN and the number of electrons is missing"))?;
    // The original reads five numbers and keeps its defaults for those that are missing, provided that something
    // which is not a number follows the ones present.
    let mut numbers = Vec::new();
    let mut stopped = false;
    for token in second.split([' ', ',', '\t']).filter(|t| !t.is_empty()) {
        match read_real(token) {
            Some(v) if numbers.len() < 5 => numbers.push(v),
            _ => {
                stopped = true;
                break;
            }
        }
    }
    if numbers.len() < 2 || (numbers.len() < 5 && !stopped) {
        return Err(bad(
            "the second line needs EMIN and the number of electrons, and text after the numbers",
        ));
    }
    let mut separation_below = numbers.get(2).copied().unwrap_or(0.5);
    if separation_below < 1e-3 {
        separation_below = 0.5;
    }
    let third = lines
        .next()
        .ok_or_else(|| bad("the line with the integration method is missing"))?;
    let field = columns(third, 5, 15);
    let value = if field.trim().is_empty() {
        0.0
    } else {
        let v = read_real(field).ok_or_else(|| bad("the parameter of the integration method is not a number"))?;
        // F10.5 without a decimal point: the last five digits are decimals.
        if field.contains('.') {
            v
        } else {
            v / 1e5
        }
    };
    let mut lm = Vec::with_capacity(atoms);
    for atom in 0..atoms {
        let line = lines
            .next()
            .ok_or_else(|| bad(&format!("the LM list of atom {} is missing", atom + 1)))?;
        lm.push(line.to_string());
    }
    let gmax = lines
        .next()
        .and_then(|l| l.split([' ', ',', '\t']).find(|t| !t.is_empty()).and_then(read_real));
    let keep_list = lines.next().is_some_and(|l| columns(l, 0, 4) == "FILE");
    Ok(Input {
        mode: columns(first, 0, 5).trim_end().to_string(),
        selection: columns(first, 5, 10).trim_end().to_string(),
        coordinates: columns(first, 10, 15).trim_end().to_string(),
        emin: numbers[0],
        electrons: numbers[1],
        separation_below,
        separation_gap: numbers.get(3).copied().unwrap_or(0.05),
        // list-directed input of an integer; the original stops on anything else and keeps the default
        qtl_check: numbers.get(4).map_or(1, |v| *v as i32),
        method: format!("{:<5}", columns(third, 0, 5)),
        value,
        lm,
        gmax,
        keep_list,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const SILICON: &str = "TOT             (TOT,FOR,STR,STRF,QTL,EFG,FERMI)\n   -12.0     8.0   0.50 0.05  1   EMIN, NE, ESEPERMIN, ESEPER0, iqtlsave\nTETRA    0.000      (GAUSS,ROOT,TEMP,TETRA,ALL      eval)\n  0 0  4 0  4 4  6 0  6 4 -3 2\n 16.0          GMAX\nNOFILE        FILE/NOFILE  write recprlist\n";

    #[test]
    fn reads_the_input_of_silicon() {
        let input = read(SILICON, 1).expect("input");
        assert_eq!(input.mode, "TOT");
        assert_eq!(input.selection, "");
        assert_eq!((input.emin, input.electrons), (-12.0, 8.0));
        assert_eq!(
            (input.separation_below, input.separation_gap, input.qtl_check),
            (0.5, 0.05, 1)
        );
        assert_eq!((input.method.as_str(), input.value), ("TETRA", 0.0));
        assert_eq!(input.lm, ["  0 0  4 0  4 4  6 0  6 4 -3 2"]);
        assert_eq!(input.gmax, Some(16.0));
        assert!(!input.keep_list);
    }

    #[test]
    fn keeps_the_defaults_of_an_old_file() {
        let old = SILICON
            .replace("   0.50 0.05  1   EMIN", "   EMIN")
            .replace("TETRA    0.000", "TETRA      101");
        let input = read(&old, 1).expect("input");
        assert_eq!(
            (input.separation_below, input.separation_gap, input.qtl_check),
            (0.5, 0.05, 1)
        );
        assert_eq!(input.value, 0.00101);
    }

    #[test]
    fn refuses_a_file_that_is_cut_off() {
        assert!(read("TOT\n", 1).is_err());
        assert!(read(&SILICON[..SILICON.find("  0 0").expect("list")], 1).is_err());
    }
}
