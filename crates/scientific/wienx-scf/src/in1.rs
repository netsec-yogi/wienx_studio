//! The Fermi energy in the first line of `case.in1`.
//!
//! `lapw1` places its linearization energies relative to the value `EF=` in the first line of its input. The
//! script `x` of WIEN2k renews that value after every run of `lapw2`: two thirds of the Fermi energy just found
//! plus one third of the value in the file, and no more than 0.6 Ry away from the value in the file. It does the
//! arithmetic with `bc -l`, in decimal numbers with 20 digits after the point, cut off and not rounded, and
//! writes the result with all its digits; the same is done here with integers, so the file gets the same text.
//!
//! The script reads the old value from columns 11 to 27 of the line, so of the 20 digits it wrote the time
//! before it takes 16 back. That is reproduced. (The script also means to use one half in place of two thirds
//! for the mixing schemes that move atoms, but its test of `case.inm` is inverted and never true.)

use wienx_core::{Error, Result};

/// A decimal number of `bc`: an integer and the number of its digits that stand after the point.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Number {
    value: i128,
    scale: u32,
}

/// The digits after the point that `bc -l` keeps in products.
const SCALE: u32 = 20;

impl Number {
    fn parse(text: &str) -> Option<Self> {
        let (negative, t) = match text.strip_prefix('-') {
            Some(rest) => (true, rest),
            None => (false, text),
        };
        let (whole, fraction) = t.split_once('.').unwrap_or((t, ""));
        let digits = || whole.bytes().chain(fraction.bytes());
        if digits().count() == 0 || digits().count() > 30 || !digits().all(|b| b.is_ascii_digit()) {
            return None;
        }
        let value = digits().fold(0i128, |v, b| v * 10 + i128::from(b - b'0'));
        Some(Number {
            value: if negative { -value } else { value },
            scale: fraction.len() as u32,
        })
    }

    fn at(self, scale: u32) -> i128 {
        self.value * 10i128.pow(scale - self.scale)
    }

    fn add(self, other: Self) -> Self {
        let scale = self.scale.max(other.scale);
        Number {
            value: self.at(scale) + other.at(scale),
            scale,
        }
    }

    fn negate(self) -> Self {
        Number {
            value: -self.value,
            scale: self.scale,
        }
    }

    /// The product as `bc` forms it: exact, then cut to the larger of [`SCALE`] and the scales of the factors
    /// if it has more digits than that.
    fn multiply(self, other: Self) -> Self {
        let full = self.scale + other.scale;
        let scale = full.min(SCALE.max(self.scale).max(other.scale));
        Number {
            value: self.value * other.value / 10i128.pow(full - scale),
            scale,
        }
    }

    fn greater(self, other: Self) -> bool {
        let scale = self.scale.max(other.scale);
        self.at(scale) > other.at(scale)
    }

    /// As `bc` prints: no zero before the point, all digits of the scale after it.
    fn print(self) -> String {
        if self.value == 0 {
            return "0".into();
        }
        let unit = 10i128.pow(self.scale);
        let (whole, fraction) = ((self.value / unit).abs(), (self.value % unit).abs());
        let mut out = String::from(if self.value < 0 { "-" } else { "" });
        if whole != 0 || self.scale == 0 {
            out.push_str(&whole.to_string());
        }
        if self.scale > 0 {
            out.push_str(&format!(".{fraction:0width$}", width = self.scale as usize));
        }
        out
    }
}

/// The input of `lapw1` with the Fermi energy of `scf2` (the lines that `lapw2` printed) worked into its first
/// line, as the script `x` does after `lapw2`. `None` if `scf2` is empty, when the script leaves the file alone.
///
/// # Errors
/// If the value in the first line of the input, or the Fermi energy printed, is not a decimal number.
pub fn update(in1: &str, scf2: &str) -> Result<Option<String>> {
    if scf2.is_empty() {
        return Ok(None);
    }
    let (first, rest) = in1.split_once('\n').unwrap_or((in1, ""));
    // grep ':FER  :' | cut -f 2 -d=, then the first word; 1.5 when the format overflowed or nothing is there.
    let printed = scf2.lines().filter(|l| l.contains(":FER  :"));
    let after: String = printed
        .filter_map(|l| l.split('=').nth(1))
        .collect::<Vec<_>>()
        .join(" ");
    let found = after.split_whitespace().next().unwrap_or("");
    let found = if found.is_empty() || found == "**************" {
        "1.5"
    } else {
        found
    };
    // Columns 11 to 27 without letters, brackets, commas and equal signs, then the first word; 0.5 without one.
    let window: String = first.chars().skip(10).take(17).collect();
    let cleaned: String = window
        .chars()
        .filter(|c| !(c.is_ascii_alphabetic() || "(,=".contains(*c)))
        .collect();
    let old = cleaned.split_whitespace().next().unwrap_or("0.5");

    let bad = |what: &str, text: &str| Error::Invalid(format!("{what} '{text}' is not a decimal number"));
    let e = Number::parse(found).ok_or_else(|| bad("the Fermi energy of case.scf2", found))?;
    let o = Number::parse(old).ok_or_else(|| bad("the Fermi energy in the first line of case.in1", old))?;
    let share = Number::parse("0.6666666666667").expect("number");
    let (one, step) = (
        Number::parse("1").expect("number"),
        Number::parse("0.6").expect("number"),
    );
    let mixed = e.multiply(share).add(o.multiply(one.add(share.negate())));
    let (upper, lower) = (o.add(step), o.add(step.negate()));
    let new = if mixed.greater(upper) {
        upper
    } else if lower.greater(mixed) {
        lower
    } else {
        mixed
    };
    let mode: String = first.chars().take(5).collect();
    let line = format!(
        "{mode}  EF={} Old {old} {found}  (WFFIL, WFPRI, ENFIL, SUPWF) ",
        new.print()
    );
    Ok(Some(format!("{line}\n{rest}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    const REST: &str = " 7.00     10   6   ELPA pxq BL 64 (R-MT*K-MAX,MAX L IN WF,V-NMT,LIB)\n  0.30    2  0\n";
    const FERMI: &str = ":FER  : F E R M I - ENERGY(TETRAH.M.)=   0.3908397805\n";

    #[test]
    fn numbers_print_as_bc_prints_them() {
        for (text, printed) in [
            ("0.50000", ".50000"),
            ("-0.25", "-.25"),
            ("12.5", "12.5"),
            ("3", "3"),
            ("0.0", "0"),
        ] {
            assert_eq!(Number::parse(text).unwrap().print(), printed);
        }
        assert!(Number::parse("1e3").is_none() && Number::parse("").is_none() && Number::parse("NaN").is_none());
        // Products are cut, not rounded: 0.3333333333 * 0.6666666666667 = 0.22222222220001111111 11 (23 digits).
        let p = Number::parse("0.3333333333")
            .unwrap()
            .multiply(Number::parse("0.6666666666667").unwrap());
        assert_eq!(p.print(), ".22222222220001111111");
        let n = Number::parse("-0.3333333333")
            .unwrap()
            .multiply(Number::parse("0.6666666666667").unwrap());
        assert_eq!(n.print(), "-.22222222220001111111");
    }

    #[test]
    fn first_iteration_starts_from_the_value_of_the_template() {
        let in1 = format!("WFFIL  EF= 0.50000       (WFFIL, WFPRI, ENFIL, SUPWF)\n{REST}");
        let new = update(&in1, FERMI).unwrap().unwrap();
        // 0.3908397805 * 0.6666666666667 + 0.50000 * (1 - 0.6666666666667), the digits that bc -l gives
        let line = "WFFIL  EF=.42722652033332969465 Old 0.50000 0.3908397805  (WFFIL, WFPRI, ENFIL, SUPWF) \n";
        assert_eq!(new, format!("{line}{REST}"));
    }

    #[test]
    fn later_iterations_read_sixteen_digits_back() {
        let first = "WFFIL  EF=.39083988496318273332 Old .3908398614895482 0.3908398967  (WFFIL, WFPRI, ENFIL, SUPWF) ";
        let new = update(&format!("{first}\n{REST}"), FERMI).unwrap().unwrap();
        assert!(new.contains(" Old .3908398849631827 0.3908397805  (WFFIL"), "{new}");
        assert!(new.ends_with(REST));
    }

    #[test]
    fn the_change_is_limited() {
        let in1 = format!("WFFIL  EF= 0.50000       (WFFIL, WFPRI, ENFIL, SUPWF)\n{REST}");
        let high = update(&in1, ":FER  : F E R M I - ENERGY(TETRAH.M.)=   3.0000000000\n")
            .unwrap()
            .unwrap();
        assert!(
            high.starts_with("WFFIL  EF=1.10000 Old 0.50000 3.0000000000  ("),
            "{high}"
        );
        let low = update(&in1, ":FER  : F E R M I - ENERGY(TETRAH.M.)=  -3.0000000000\n")
            .unwrap()
            .unwrap();
        assert!(
            low.starts_with("WFFIL  EF=-.10000 Old 0.50000 -3.0000000000  ("),
            "{low}"
        );
        // An overflowing format counts as 1.5.
        let stars = update(&in1, ":FER  : F E R M I - ENERGY(TETRAH.M.)=**************\n")
            .unwrap()
            .unwrap();
        assert!(stars.starts_with("WFFIL  EF=1.10000 Old 0.50000 1.5  ("), "{stars}");
    }

    #[test]
    fn nothing_printed_leaves_the_file_alone() {
        assert!(update("WFFIL  EF= 0.5\n", "").unwrap().is_none());
        assert!(update("WFFIL  EF= x.5y\n", FERMI).is_ok());
        assert!(update("WFFIL  EF= 0.5.1\n", FERMI).is_err());
    }
}
