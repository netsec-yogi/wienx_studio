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

/// The test of the forces (`testconv -p :FORnnn` for every atom, as `run_lapw -fc` asks it).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ForceTest {
    /// Whether every component of the force on every atom has settled within the limit.
    pub converged: bool,
    /// The limit in mRy/bohr, as given.
    pub limit: String,
    /// Per atom the difference that was compared with the limit, as `bc` prints it, and the component it
    /// belongs to (`XCO`, `YCO` or `ZCO`): the one that has not settled, if there is one.
    pub atoms: Vec<(String, &'static str)>,
}

impl ForceTest {
    /// The words as they stand in the day file: the verdict, the limit, and per atom the first four characters
    /// of its difference and its component.
    #[must_use]
    pub fn words(&self) -> String {
        let mut out = format!("{} {}", u8::from(self.converged), self.limit);
        for (difference, component) in &self.atoms {
            let short: String = difference.chars().take(4).collect();
            out.push_str(&format!(" {short} {component}"));
        }
        out
    }
}

/// The test of the forces: for every atom and each of the three components in the lines `:FORnnn` of the
/// record (columns 33 to 47, 48 to 62 and 63 to 77), half the sum of the distances of the last value from the
/// two before it must be below the limit. The lines of partial and of total forces are not told apart, as in
/// the original. An atom with fewer than three lines has not settled.
///
/// # Errors
/// If the limit is not a decimal number.
pub fn forces(scf: &str, limit: &str, atoms: usize) -> Result<ForceTest> {
    let cut = Decimal::parse(limit)?;
    let unit = 10i128.pow(DIGITS - 16);
    let lines: Vec<&str> = scf.lines().filter(|l| l.contains(":FOR")).collect();
    let mut all = true;
    let mut of_atoms = Vec::with_capacity(atoms);
    for atom in 1..=atoms {
        let label = format!(":FOR{atom:03}");
        let own: Vec<&&str> = lines.iter().filter(|l| l.contains(&label)).collect();
        let component = |from: usize| -> (bool, String) {
            let values: Vec<&str> = own
                .iter()
                .map(|l| l.get(from..(from + 15).min(l.len())).unwrap_or("").trim())
                .collect();
            let [.., v3, v2, v1] = values[..] else {
                return (false, "0".into());
            };
            let (Ok(v1), Ok(v2), Ok(v3)) = (Decimal::parse(v1), Decimal::parse(v2), Decimal::parse(v3)) else {
                return (false, "0".into());
            };
            let (d1, d2) = (Decimal(v3.0 - v1.0).abs(), Decimal(v2.0 - v1.0).abs());
            let difference = Decimal((d1.0 + d2.0) / 2 / unit * unit);
            (difference < cut, difference.bc(16))
        };
        let (x, y, z) = (component(32), component(47), component(62));
        // the component that is named: y if it has not settled, else z if that has not, else x
        let (settled, difference, name) = if !y.0 {
            (false, y.1, "YCO")
        } else if !z.0 {
            (false, z.1, "ZCO")
        } else {
            (x.0, x.1, "XCO")
        };
        all &= settled;
        of_atoms.push((difference, name));
    }
    Ok(ForceTest {
        converged: all,
        limit: limit.to_string(),
        atoms: of_atoms,
    })
}

/// The force on one atom as the mixer prints it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AtomForce {
    /// Number of the inequivalent atom, from one.
    pub atom: usize,
    /// `|F|` and the components in the local coordinates of the atom, mRy/bohr.
    pub local: [f64; 4],
    /// The components along the axes of the lattice (`:FGL`), mRy/bohr, if they are printed.
    pub lattice: Option<[f64; 3]>,
    /// True for a total force (with the part of the valence states), false for a partial one.
    pub total: bool,
}

/// The forces in the lines `:FORnnn` and `:FGLnnn` of the record of one iteration (`case.scfm`).
#[must_use]
pub fn printed_forces(scfm: &str) -> Vec<AtomForce> {
    let number = |l: &str, from: usize, width: usize| -> Option<f64> {
        l.get(from..(from + width).min(l.len()))?.trim().parse().ok()
    };
    let mut list: Vec<AtomForce> = Vec::new();
    for l in scfm.lines() {
        let Some(atom) = l.get(4..7).and_then(|t| t.trim().parse::<usize>().ok()) else {
            continue;
        };
        if l.starts_with(":FOR") {
            if let (Some(f), Some(x), Some(y), Some(z)) = (
                number(l, 17, 15),
                number(l, 32, 15),
                number(l, 47, 15),
                number(l, 62, 15),
            ) {
                list.push(AtomForce {
                    atom,
                    local: [f, x, y, z],
                    lattice: None,
                    total: l.contains("total forces"),
                });
            }
        } else if l.starts_with(":FGL") {
            if let (Some(x), Some(y), Some(z), Some(of)) = (
                number(l, 29, 16),
                number(l, 45, 16),
                number(l, 61, 16),
                list.iter_mut().find(|f| f.atom == atom),
            ) {
                of.lattice = Some([x, y, z]);
            }
        }
    }
    list
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn forces_settle_component_by_component() {
        let line = |atom: usize, f: [&str; 3], kind: &str| {
            format!(
                ":FOR{atom:03}: {atom:3}.ATOM{:>15}{:>15}{:>15}{:>15} {kind} forces\n",
                "9.000", f[0], f[1], f[2]
            )
        };
        let mut scf = String::new();
        for z in ["10.000", "10.400", "10.500"] {
            scf.push_str(&line(1, ["0.000", "0.000", z], "partial"));
            scf.push_str(&line(2, ["1.000", "-2.000", "0.000"], "partial"));
        }
        // atom 1: (|10.0 - 10.5| + |10.4 - 10.5|) / 2 = 0.3
        let t = forces(&scf, "0.5", 2).unwrap();
        assert!(t.converged);
        assert_eq!(t.words(), "1 0.5 0 XCO 0 XCO");
        let t = forces(&scf, "0.3", 2).unwrap();
        assert!(!t.converged);
        assert_eq!(t.atoms[0], (".3000000000000000".to_string(), "ZCO"));
        assert_eq!(t.words(), "0 0.3 .300 ZCO 0 XCO");
        // a total force with six decimals is compared with the partial ones before it
        scf.push_str(&line(1, ["0.000000", "0.000000", "12.500000"], "total"));
        scf.push_str(&line(2, ["1.000000", "-2.000000", "0.000000"], "total"));
        let t = forces(&scf, "0.5", 2).unwrap();
        assert_eq!(t.atoms[0], ("2.0500000000000000".to_string(), "ZCO"));
        // an atom without three lines, or with stars, has not settled
        assert!(!forces(&scf, "0.5", 3).unwrap().converged);
        assert!(
            !forces(&line(1, ["0.0", "0.0", "0.0"], "partial").repeat(2), "0.5", 1)
                .unwrap()
                .converged
        );
        assert!(forces(&scf, "x", 1).is_err());
        let printed = printed_forces(&format!(
            "{}:FGL001:   1.ATOM            {:>16}{:>16}{:>16} total forces\n",
            line(1, ["0.000000", "0.000000", "12.500000"], "total"),
            "0.000000000",
            "0.000000000",
            "12.500000000"
        ));
        assert_eq!(printed.len(), 1);
        assert_eq!(printed[0].local, [9.0, 0.0, 0.0, 12.5]);
        assert_eq!(printed[0].lattice, Some([0.0, 0.0, 12.5]));
        assert!(printed[0].total);
    }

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
