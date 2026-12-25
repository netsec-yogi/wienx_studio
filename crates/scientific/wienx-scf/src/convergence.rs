//! The convergence tests of `testconv`.
//!
//! The original takes numbers from the lines of `case.scf` and compares them with `bc`, in decimal arithmetic
//! with 16 digits after the point. The same is done here with integers, so a value that equals the limit as
//! printed is treated as the original treats it.

use wienx_core::{Error, Result};

/// Digits after the decimal point that a [`Decimal`] holds.
const DIGITS: u32 = 20;

/// A decimal number as printed, held exactly.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Decimal(i128);

impl Decimal {
    /// Zero.
    pub const ZERO: Decimal = Decimal(0);

    /// Reads a number written with digits and at most one point, as `bc` accepts it.
    ///
    /// # Errors
    /// If the text is anything else (an exponent, `NaN`, stars of an overflowing format).
    pub fn parse(text: &str) -> Result<Self> {
        let bad = || Error::Invalid(format!("'{text}' is not a decimal number"));
        let t = text.trim();
        let (negative, t) = match t.strip_prefix('-') {
            Some(rest) => (true, rest),
            None => (false, t.strip_prefix('+').unwrap_or(t)),
        };
        let (whole, fraction) = t.split_once('.').unwrap_or((t, ""));
        if whole.is_empty() && fraction.is_empty() {
            return Err(bad());
        }
        if !whole.bytes().chain(fraction.bytes()).all(|b| b.is_ascii_digit()) {
            return Err(bad());
        }
        if whole.len() > 15 || fraction.len() > DIGITS as usize {
            return Err(bad());
        }
        let mut value: i128 = 0;
        for b in whole.bytes().chain(fraction.bytes()) {
            value = value * 10 + i128::from(b - b'0');
        }
        value *= 10i128.pow(DIGITS - fraction.len() as u32);
        Ok(Decimal(if negative { -value } else { value }))
    }

    fn abs(self) -> Self {
        Decimal(self.0.abs())
    }

    /// The number as `bc` prints it: no zero before the point, `digits` digits after it (none: an integer).
    #[must_use]
    pub fn bc(self, digits: u32) -> String {
        let cut = self.0 / 10i128.pow(DIGITS - digits);
        if cut == 0 {
            return "0".into();
        }
        let scale = 10i128.pow(digits);
        let (whole, fraction) = ((cut / scale).abs(), (cut % scale).abs());
        let mut out = String::new();
        if cut < 0 {
            out.push('-');
        }
        if whole != 0 || digits == 0 {
            out.push_str(&whole.to_string());
        }
        if digits > 0 {
            out.push_str(&format!(".{fraction:0width$}", width = digits as usize));
        }
        out
    }

    /// The number of digits after the point that the text of a number has (the scale `bc` gives it).
    fn scale(text: &str) -> u32 {
        text.trim().split_once('.').map_or(0, |(_, f)| f.len() as u32)
    }
}

/// The result of one test, the three words that `testconv` prints.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Test {
    /// Whether the limit is met.
    pub converged: bool,
    /// The limit, as given.
    pub limit: String,
    /// What was compared with the limit, as `bc` prints it; `0` if there were too few values.
    pub difference: String,
    /// The last value in the file, as it stands there; `None` if there is none.
    pub last: Option<String>,
}

impl Test {
    fn undecided(limit: &str, last: Option<&&str>) -> Self {
        Test {
            converged: false,
            limit: limit.to_string(),
            difference: "0".into(),
            last: last.map(|v| (*v).to_string()),
        }
    }

    /// The words as they stand in the day file.
    #[must_use]
    pub fn words(&self) -> String {
        format!("{} {} {}", u8::from(self.converged), self.limit, self.difference)
    }
}

/// The last word of every line of `scf` that contains `label` (`grep label | awk '{print $NF}'`).
fn last_words<'a>(scf: &'a str, label: &str) -> Vec<&'a str> {
    let lines = scf.lines().filter(|l| l.contains(label));
    lines.filter_map(|l| l.split_whitespace().last()).collect()
}

/// The test of the total energy: half the sum of the distances of the last value from the two before it must be
/// below the limit. Fewer than three values, or one that is not a number, give no convergence.
///
/// # Errors
/// If the limit is not a decimal number.
pub fn energy(scf: &str, limit: &str) -> Result<Test> {
    let cut = Decimal::parse(limit)?;
    let values = last_words(scf, ":ENE");
    let [.., v3, v2, v1] = values[..] else {
        return Ok(Test::undecided(limit, values.last()));
    };
    let (Ok(v1), Ok(v2), Ok(v3)) = (Decimal::parse(v1), Decimal::parse(v2), Decimal::parse(v3)) else {
        return Ok(Test::undecided(limit, values.last()));
    };
    let (d1, d2) = (Decimal(v3.0 - v1.0).abs(), Decimal(v2.0 - v1.0).abs());
    // bc with scale = 16: the division cuts after 16 digits.
    let unit = 10i128.pow(DIGITS - 16);
    let difference = Decimal((d1.0 + d2.0) / 2 / unit * unit);
    Ok(Test {
        converged: difference < cut,
        limit: limit.to_string(),
        difference: difference.bc(16),
        last: values.last().map(|v| (*v).to_string()),
    })
}

/// The test of the charge distance: the last value of the `:DIS` lines (columns 33 to 43) must be below the limit.
/// The original wants three values in the file for this test too.
///
/// # Errors
/// If the limit is not a decimal number.
pub fn charge(scf: &str, limit: &str) -> Result<Test> {
    let cut = Decimal::parse(limit)?;
    let lines = scf.lines().filter(|l| l.contains(":DIS"));
    let values: Vec<&str> = lines.map(|l| l.get(32..43.min(l.len())).unwrap_or("").trim()).collect();
    let [.., v3, v2, last] = values[..] else {
        return Ok(Test::undecided(limit, values.last()));
    };
    let (Ok(v1), Ok(_), Ok(_)) = (Decimal::parse(last), Decimal::parse(v2), Decimal::parse(v3)) else {
        return Ok(Test::undecided(limit, values.last()));
    };
    // A difference keeps the larger number of digits of its two terms.
    let digits = Decimal::scale(last).max(Decimal::scale(limit));
    Ok(Test {
        converged: v1 < cut,
        limit: limit.to_string(),
        difference: Decimal(v1.0 - cut.0).bc(digits),
        last: Some(last.to_string()),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn energies(values: &[&str]) -> String {
        let line = |v: &&str| format!(":ENE  : ********** TOTAL ENERGY IN Ry =        {v}\n");
        values.iter().map(line).collect()
    }

    #[test]
    fn decimals_are_exact() {
        assert_eq!(Decimal::parse("0.1").unwrap().0 * 3, Decimal::parse("0.3").unwrap().0);
        assert_eq!(Decimal::parse("-1160.14339284").unwrap().bc(8), "-1160.14339284");
        assert_eq!(Decimal::parse(".00001").unwrap().bc(16), ".0000100000000000");
        assert_eq!(Decimal::parse("-0.0000077").unwrap().bc(7), "-.0000077");
        assert_eq!(Decimal::parse("12").unwrap().bc(0), "12");
        assert_eq!(Decimal::ZERO.bc(0), "0");
        assert_eq!(Decimal::ZERO.bc(16), "0");
        for bad in ["1e-5", "NaN", "**********", "", ".", "1.2.3"] {
            assert!(Decimal::parse(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn energy_needs_three_values_and_compares_with_the_limit() {
        let two = energies(&["-1160.14339288", "-1160.14339288"]);
        assert_eq!(energy(&two, "0.0001").unwrap().words(), "0 0.0001 0");
        // |v3 - v1| = 3e-6, |v2 - v1| = 1e-6: the mean is 2e-6.
        let three = energies(&["-1.00000300", "-1.00000100", "-1.00000000"]);
        let t = energy(&three, "0.000003").unwrap();
        assert_eq!(t.words(), "1 0.000003 .0000020000000000");
        // Equal to the limit is not below it.
        assert!(!energy(&three, "0.000002").unwrap().converged);
        assert!(energy(&three, "0.00000200000001").unwrap().converged);
        // An odd last digit: the half is kept, not rounded away.
        let odd = energies(&["-1.00000001", "-1.00000000", "-1.00000000"]);
        assert_eq!(
            energy(&odd, "0.00000001").unwrap().words(),
            "1 0.00000001 .0000000050000000"
        );
    }

    #[test]
    fn energy_that_is_not_a_number_does_not_converge() {
        let s = energies(&["-1.0", "-1.0", "NaN"]);
        assert!(!energy(&s, "0.1").unwrap().converged);
        let s = energies(&["-1.0", "**********", "-1.0"]);
        assert!(!energy(&s, "0.1").unwrap().converged);
    }

    #[test]
    fn charge_uses_the_last_distance() {
        let line = |v: &str| format!(":DIS  :  CHARGE DISTANCE      (  {v} for atom    1 spin 1)      {v}\n");
        let s: String = ["0.0100000", "0.0010000", "0.0000223"]
            .iter()
            .map(|v| line(v))
            .collect();
        assert_eq!(charge(&s, "0.00001").unwrap().words(), "0 0.00001 .0000123");
        assert_eq!(charge(&s, "0.0001").unwrap().words(), "1 0.0001 -.0000777");
        assert!(!charge(&s, "0.0000223").unwrap().converged);
        let two: String = ["0.0000001", "0.0000001"].iter().map(|v| line(v)).collect();
        assert_eq!(charge(&two, "0.0001").unwrap().words(), "0 0.0001 0");
    }
}
