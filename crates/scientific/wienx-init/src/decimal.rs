//! Decimal numbers as the script's tools see them: `bc` computes with them exactly, `printf` rounds them
//! through the extended precision of the processor.

use wienx_core::{Error, Result};

/// A non-negative decimal number: `digits / 10^scale`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Decimal {
    /// All digits as one number.
    pub digits: u128,
    /// How many of them stand after the point.
    pub scale: u32,
}

/// `echo X - 0.1 | bc -l` for a number as a program printed it, with or without sign: exact, with the digits
/// after the point that X has (one at least), and without a zero before the point, as `bc` prints.
///
/// # Errors
/// If the text is not a decimal number.
pub fn minus_tenth(text: &str) -> Result<String> {
    let text = text.trim();
    let (negative, magnitude) = match text.strip_prefix('-') {
        Some(rest) => (true, rest),
        None => (false, text.strip_prefix('+').unwrap_or(text)),
    };
    let x = Decimal::parse(magnitude)?.with_scale(1);
    let tenth = 10i128.pow(x.scale - 1);
    let signed = if negative {
        -(x.digits as i128)
    } else {
        x.digits as i128
    } - tenth;
    let ten = 10u128.pow(x.scale);
    let (whole, fraction) = (signed.unsigned_abs() / ten, signed.unsigned_abs() % ten);
    let whole = if whole == 0 { String::new() } else { whole.to_string() };
    let sign = if signed < 0 { "-" } else { "" };
    Ok(if signed == 0 {
        "0".to_string()
    } else {
        format!("{sign}{whole}.{fraction:0width$}", width = x.scale as usize)
    })
}

impl Decimal {
    /// Reads digits with at most one point, as `bc` reads a number; no sign, no exponent.
    ///
    /// # Errors
    /// If the text is anything else, or has more than 18 digits.
    pub fn parse(text: &str) -> Result<Self> {
        let bad = || Error::Invalid(format!("'{text}' is not a decimal number"));
        let (whole, fraction) = text.split_once('.').unwrap_or((text, ""));
        let all = format!("{whole}{fraction}");
        if all.is_empty() || all.len() > 18 || !all.bytes().all(|b| b.is_ascii_digit()) {
            return Err(bad());
        }
        Ok(Decimal {
            digits: all.parse().map_err(|_| bad())?,
            scale: fraction.len() as u32,
        })
    }

    /// The same number with `scale` digits after the point (not fewer than it has).
    #[must_use]
    pub fn with_scale(self, scale: u32) -> Self {
        let scale = scale.max(self.scale);
        Decimal {
            digits: self.digits * 10u128.pow(scale - self.scale),
            scale,
        }
    }

    /// Order of two numbers.
    #[must_use]
    pub fn order(self, other: Self) -> std::cmp::Ordering {
        let scale = self.scale.max(other.scale);
        self.with_scale(scale).digits.cmp(&other.with_scale(scale).digits)
    }

    /// True if this number is smaller than `other`.
    #[must_use]
    pub fn below(self, other: &str) -> bool {
        Decimal::parse(other).is_ok_and(|o| self.order(o) == std::cmp::Ordering::Less)
    }

    /// True if this number is larger than `other`.
    #[must_use]
    pub fn above(self, other: &str) -> bool {
        Decimal::parse(other).is_ok_and(|o| self.order(o) == std::cmp::Ordering::Greater)
    }

    /// The part before the point, as `cut -d. -f1` gives it for a number that `bc` printed.
    #[must_use]
    pub fn whole(self) -> u128 {
        self.digits / 10u128.pow(self.scale)
    }

    /// `printf "%.2f"` of the system (GNU coreutils on x86-64): the number is first rounded to the nearest
    /// number of the extended precision (64 binary digits), and that one is then rounded to two decimals, to
    /// the even digit if it lies exactly between two. A decimal like 6.045 therefore goes up or down
    /// depending on which side its binary neighbour lies.
    ///
    /// # Errors
    /// If the number is zero or too large for the arithmetic used here (above 10^6).
    pub fn two_decimals(self) -> Result<String> {
        let ten = 10u128.pow(self.scale);
        if self.digits == 0 {
            return Ok("0.00".into());
        }
        if self.digits / ten >= 1_000_000 || self.scale > 12 {
            return Err(Error::Invalid("number out of the range of the rounding".into()));
        }
        // m = digits · 2^k / 10^scale with 2^63 <= m < 2^64, rounded to the nearest (even) integer. For numbers
        // below one k grows beyond what 128 bits hold; such numbers do not occur as cutoffs.
        let mut k: u32 = 0;
        while (self.digits << (k + 1)) / ten < (1u128 << 64) && k < 70 {
            k += 1;
        }
        let scaled = self.digits << k;
        let (mut m, rest) = (scaled / ten, scaled % ten);
        if rest * 2 > ten || (rest * 2 == ten && m % 2 == 1) {
            m += 1;
        }
        // m / 2^k to two decimals
        let hundredths = m * 100;
        let (mut q, r) = (hundredths >> k, hundredths & ((1u128 << k) - 1));
        let half = 1u128 << (k - 1);
        if r > half || (r == half && q % 2 == 1) {
            q += 1;
        }
        Ok(format!("{}.{:02}", q / 100, q % 100))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn printf_rounds_through_extended_precision() {
        // 5.4 + (RMT - 0.5) · 3/4 for these sphere radii, and what `printf "%.2f"` of coreutils printed
        let seen = [
            ("5.985", "5.99"),
            ("6.015", "6.01"),
            ("6.045", "6.05"),
            ("6.075", "6.07"),
            ("6.105", "6.11"),
            ("6.135", "6.14"),
            ("6.165", "6.16"),
            ("6.195", "6.20"),
            ("6.225", "6.22"),
            ("6.255", "6.26"),
            ("6.285", "6.28"),
            ("6.315", "6.32"),
            ("6.345", "6.34"),
            ("6.375", "6.38"),
            ("6.405", "6.41"),
            ("6.435", "6.43"),
            ("6.465", "6.47"),
            ("6.495", "6.49"),
            ("6.000000", "6.00"),
            ("6.3375", "6.34"),
            ("7", "7.00"),
            ("7.5", "7.50"),
            ("2.0", "2.00"),
            ("10.125", "10.12"),
        ];
        for (text, printed) in seen {
            assert_eq!(Decimal::parse(text).unwrap().two_decimals().unwrap(), printed, "{text}");
        }
    }

    #[test]
    fn comparisons_and_parts() {
        let r = Decimal::parse("2.2100").unwrap();
        assert!(r.below("2.35") && r.above("1.25") && !r.below("2.21") && !r.above("2.21"));
        assert_eq!(Decimal::parse("14.0").unwrap().whole(), 14);
        assert!(Decimal::parse("1.2e3").is_err() && Decimal::parse("-1").is_err() && Decimal::parse("").is_err());
    }
}

#[cfg(test)]
mod tenth {
    use super::minus_tenth;

    #[test]
    fn as_bc_prints_it() {
        assert_eq!(minus_tenth("-6.800").unwrap(), "-6.900");
        assert_eq!(minus_tenth(" -0.950 ").unwrap(), "-1.050");
        assert_eq!(minus_tenth("-0.5").unwrap(), "-.6");
        assert_eq!(minus_tenth("0.350").unwrap(), ".250");
        assert_eq!(minus_tenth("-12").unwrap(), "-12.1");
        assert_eq!(minus_tenth("0.1").unwrap(), "0");
        assert!(minus_tenth("-6.8x").is_err());
    }
}
