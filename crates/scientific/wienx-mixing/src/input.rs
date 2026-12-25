//! `case.inm`.

use wienx_core::{Error, Result};

/// How the new density is combined with the one before.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Scheme {
    /// Straight mixing: this share of the new density, the rest of the old one.
    Pratt(f64),
    /// `MSR1`, the multisecant method that WIEN2k uses by default: the mixing factor of the input and the
    /// largest number of memories.
    Multisecant {
        /// The mixing factor (greed) of the input.
        factor: f64,
        /// The largest number of earlier iterations used.
        memories: usize,
    },
}

/// Contents of `case.inm`.
#[derive(Debug, Clone, PartialEq)]
pub struct Input {
    /// The word the file begins with.
    pub word: String,
    /// The mixing scheme.
    pub scheme: Scheme,
    /// Background charge added to the charge of the nuclei.
    pub background: f64,
    /// False if the density is not to be renormalized (`NO` in the first line).
    pub renormalize: bool,
}

/// Words at the start of a line that switch options of the original, none of which is available.
const OPTIONS: [&str; 52] = [
    "Test", "LAMBDA", "L_", "G_", "NOBETA", "FIXG", "NOBT", "NOTR", "SEQ", "DIIS", "ANDE", "PULA", "DHBR", "MSGB",
    "DIGB", "ELIN", "FIX", "DBASE", "CHANGE", "DRIFT", "NODRI", "POSDM", "RESTART", "VERB", "LESS", "DEBUG", "DIFF",
    "TOLE", "SPIN", "DMSYMM", "PSEUDO", "PC", "NOPC", "TOLR", "TOLP", "WTG", "WTA", "WTB", "GWT", "AWT", "NOPOT",
    "TRED", "PBNORM", "FNORM", "TIP", "FADD", "BLIM", "TRUST", "DMAX", "TEST", "FAST", "STIFF",
];

/// Reads `case.inm`.
///
/// # Errors
/// If the file cannot be read or switches on an option that is not available.
pub fn read(text: &str) -> Result<Input> {
    let bad = |message: String| Error::Invalid(format!("case.inm: {message}"));
    let mut lines = text.lines();
    let first = lines.next().ok_or_else(|| bad("the file is empty".into()))?;
    let word: String = first.chars().take(5).collect();
    let rest: String = first.chars().skip(5).collect();
    let (mut background, mut renormalize) = (0.0, true);
    // The background charge is read first; if the line has none, the rest of it is not looked at.
    if let Some(value) = rest
        .split([' ', ','])
        .find(|t| !t.is_empty())
        .and_then(|t| t.replace(['d', 'D'], "e").parse::<f64>().ok())
    {
        background = value;
        let bytes: Vec<char> = rest.chars().take(71).collect();
        for i in 0..bytes.len().min(70) {
            if matches!(bytes[i], '(' | '!' | '#') {
                break;
            }
            if bytes[i..].starts_with(&['N', 'O']) {
                renormalize = false;
                break;
            }
            if bytes[i..].starts_with(&['Y', 'E', 'S']) {
                break;
            }
        }
    }
    for line in lines.clone().take(39) {
        if let Some(option) = OPTIONS.iter().find(|o| line.starts_with(**o)) {
            return Err(bad(format!("the option {option} is not available")));
        }
    }
    let scheme = if word.trim_end() == "PRATT" {
        let line = lines
            .next()
            .ok_or_else(|| bad("the line with the mixing factor is missing".into()))?;
        let factor = line
            .split([' ', ','])
            .find(|t| !t.is_empty())
            .and_then(|t| t.replace(['d', 'D'], "e").parse::<f64>().ok())
            .ok_or_else(|| bad(format!("cannot read the mixing factor from '{line}'")))?;
        Scheme::Pratt(factor)
    } else if word.starts_with("PRAT") {
        return Err(bad(format!("the scheme {} is not available", word.trim_end())));
    } else if word.trim_end() == "MSR1" {
        let number = |line: Option<&str>, at: usize| {
            line.and_then(|l| l.split([' ', ',']).filter(|t| !t.is_empty()).nth(at))
                .and_then(|t| t.replace(['d', 'D'], "e").parse::<f64>().ok())
        };
        let factor =
            number(lines.next(), 0).ok_or_else(|| bad("cannot read the mixing factor from the second line".into()))?;
        let _scales = lines.next();
        // Without the line that gives it, the history holds 8 iterations.
        let memories = number(lines.next(), 1).map_or(8, |v| v as usize);
        Scheme::Multisecant { factor, memories }
    } else {
        return Err(bad(format!("the scheme {} is not available", word.trim_end())));
    };
    Ok(Input {
        word: word.trim_end().to_string(),
        scheme,
        background,
        renormalize,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_usual_file() {
        let text =
            "MSR1   0.0   YES  (BROYD/PRATT, BG charge (-1 for core hole), norm)\n0.20            mixing FACTOR\n\
                    1.00  1.00      PW and CLM-scaling factors\n9999  8        idum, HISTORY\n#STIFFER  # comment\n";
        let input = read(text).expect("inm");
        assert_eq!(
            input.scheme,
            Scheme::Multisecant {
                factor: 0.2,
                memories: 8
            }
        );
        assert!(read("MSEC3  0.0   YES\n0.20\n").is_err());
        assert!(input.renormalize);
        assert_eq!(input.background, 0.0);
    }

    #[test]
    fn straight_mixing_and_switches() {
        let input = read("PRATT  -1.0   NO   (text)\n0.35   factor\n").expect("inm");
        assert_eq!(input.scheme, Scheme::Pratt(0.35));
        assert!(!input.renormalize);
        assert_eq!(input.background, -1.0);
        assert!(read("PRATT 0.0 YES\n0.2\nVERBOSE\n").is_err());
        assert!(read("PRATT 0.0 YES\n").is_err());
    }
}
