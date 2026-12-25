//! The Fermi energy in the first line of `case.in1`, as `PackValues9` reads it.
//!
//! The line has the form `WFFIL  EF=x Old y z ...` once the script `x` has rewritten it (x the value for
//! `lapw1`, y the value before, z the Fermi energy of `lapw2`), and `WFFIL  EF= 0.50000   (WFFIL, ...)` before.
//! The original reads it with list-directed reads from fixed places and reports what it cannot read.

/// What the first line gives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Line {
    /// The value after `EF=` (`elin_ltest`).
    pub current: f64,
    /// The value after `Old` (`elin_old`); without that word, what stands three columns further on.
    pub old: f64,
    /// The Fermi energy of `lapw2` (`efermi`, also `elin_new`), reconstructed if the line does not give it.
    pub fermi: f64,
}

/// The first number of a list-directed read.
fn number(text: &str) -> Option<f64> {
    let token = text.split([' ', ',']).find(|t| !t.is_empty())?;
    token.replace(['d', 'D'], "e").parse().ok()
}

/// The first two numbers of a list-directed read.
fn two(text: &str) -> Option<(f64, f64)> {
    let mut tokens = text.split([' ', ',']).filter(|t| !t.is_empty());
    let mut next = || tokens.next()?.replace(['d', 'D'], "e").parse::<f64>().ok();
    Some((next()?, next()?))
}

/// Columns `from..=to` (counted from one) of a line that Fortran holds padded with blanks.
fn columns(line: &[char], from: usize, to: usize) -> String {
    (from..=to).map(|c| line.get(c - 1).copied().unwrap_or(' ')).collect()
}

/// Reads the line. The second value is the message for `case.scfm` if a part could not be read.
#[must_use]
pub fn read(first_line: &str) -> (Line, Option<&'static str>) {
    let line: Vec<char> = first_line.chars().collect();
    let mut result = Line {
        current: 0.5,
        old: 0.5,
        fermi: 0.5,
    };
    let mut fermi = -99.0_f64;
    let mut new = 0.5_f64;
    let message = 'read: {
        let at = columns(&line, 6, 20)
            .chars()
            .position(|c| c == '=')
            .map_or(0, |p| p + 1)
            + 6;
        let Some(value) = number(&columns(&line, at, 80)) else {
            break 'read Some(":INFO: Global read error");
        };
        new = value;
        result.current = value;
        let at = columns(&line, at, 80)
            .chars()
            .position(|c| c == 'O')
            .map_or(0, |p| p + 1)
            + at
            + 3;
        let Some(old) = number(&columns(&line, at, 81)) else {
            break 'read Some(":INFO: Global read elin_old error");
        };
        result.old = old;
        let Some((_, second)) = two(&columns(&line, at, 120)) else {
            break 'read Some(":INFO: Global read efermi error");
        };
        fermi = second;
        None
    };
    if fermi < -90.0 {
        if ((result.old - new).abs() - 0.2).abs() > 1e-6 {
            let fraction = 0.5;
            fermi = (new - result.old * (1.0 - fraction)) / fraction;
            new = fermi;
        }
    } else {
        new = fermi;
    }
    result.fermi = new;
    (result, message)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lines_of_the_script_and_of_the_template() {
        let (l, m) = read("WFFIL  EF=.40983714513332882519 Old 0.50000 0.3647557177  (WFFIL, WFPRI, ENFIL, SUPWF) ");
        assert_eq!(m, None);
        assert_eq!(
            (l.current, l.old, l.fermi),
            (0.409_837_145_133_328_8, 0.5, 0.364_755_717_7)
        );
        // The template: no "Old", so the read starts three columns on, inside the number, and fails at the bracket.
        let (l, m) = read("WFFIL  EF= 0.50000       (WFFIL, WFPRI, ENFIL, SUPWF)");
        assert_eq!(m, Some(":INFO: Global read efermi error"));
        assert_eq!((l.current, l.old), (0.5, 50000.0));
        assert_eq!(l.fermi, (0.5 - 50000.0 * 0.5) / 0.5);
        // The line the mixer itself writes: two numbers only.
        let (l, m) = read("WFFIL  EF=  0.379110743844441 Old      0.409837145133329");
        assert_eq!(m, Some(":INFO: Global read efermi error"));
        assert_eq!((l.current, l.old), (0.379_110_743_844_441, 0.409_837_145_133_329));
        assert_eq!(read("WFFIL  EF=(x)").1, Some(":INFO: Global read error"));
        assert_eq!(read("WFFIL  EF=0.3 Old").1, Some(":INFO: Global read elin_old error"));
    }
}
