//! The cutoffs that `init_lapw` chooses from the sizes of the spheres ("precision switches").

use crate::decimal::Decimal;
use wienx_core::{Error, Result};

/// What the user may fix; everything left open is chosen by [`choose`].
#[derive(Clone, Debug, Default)]
pub struct Wishes {
    /// `-prec`: 0 to 3 (the default of the script is 1).
    pub precision: Option<u8>,
    /// `-rkmax`.
    pub rkmax: Option<String>,
    /// `-lvns`, between 4 and 10.
    pub lvns: Option<u32>,
    /// `-gmax`.
    pub gmax: Option<String>,
    /// `-fftfac`.
    pub fftfac: Option<String>,
}

/// The cutoffs of a calculation, as the texts that go into the input files.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Choices {
    /// Product of the smallest sphere radius and the largest plane wave, with two decimals.
    pub rkmax: String,
    /// Largest angular momentum of the non-spherical potential in the spheres.
    pub lvns: u32,
    /// Largest plane wave of density and potential.
    pub gmax: String,
    /// Enhancement of the Fourier mesh of `lapw0`, with two decimals.
    pub fftfac: String,
    /// The smallest sphere radius as it stands in the struct file, for the report.
    pub smallest_radius: String,
    /// The atomic number of the atom with the smallest sphere.
    pub its_number: u32,
    /// A hydrogen sphere below 0.70 bohr.
    pub small_hydrogen: bool,
    /// A sphere below 1.25 bohr.
    pub small_sphere: bool,
    /// A sphere above 2.35 bohr.
    pub large_sphere: bool,
}

/// The sphere radii and atomic numbers that the script reads from a struct file: columns 42 to 50 and from
/// column 56 of every line that holds `rmt` in any case, as words.
fn spheres(structure: &str) -> Result<Vec<(String, String)>> {
    let lines: Vec<&str> = structure
        .lines()
        .filter(|l| l.to_ascii_lowercase().contains("rmt"))
        .collect();
    let columns = |from: usize, to: usize| -> Vec<String> {
        lines
            .iter()
            .flat_map(|l| {
                let part: String = l.chars().skip(from - 1).take(to + 1 - from).collect();
                part.split_whitespace().map(str::to_string).collect::<Vec<_>>()
            })
            .collect()
    };
    let (radii, numbers) = (columns(42, 50), columns(56, usize::MAX - 1));
    if radii.is_empty() || radii.len() != numbers.len() {
        return Err(Error::Invalid(
            "the lines with RMT= of the struct file do not give one radius and one atomic number each".into(),
        ));
    }
    Ok(radii.into_iter().zip(numbers).collect())
}

/// `base + (r - 0.5) · 3/4`, capped at `cap`; exact, as `bc -l` computes it.
fn sloped(base: &str, radius: Decimal, cap: &str) -> Result<Decimal> {
    sloped_by(base, radius, 75, cap)
}

/// `base + (r - 0.5) · hundredths/100`, capped at `cap`.
fn sloped_by(base: &str, radius: Decimal, hundredths: u128, cap: &str) -> Result<Decimal> {
    let half = Decimal::parse("0.5")?.with_scale(radius.scale);
    let radius = radius.with_scale(half.scale);
    if radius.digits < half.digits {
        return Err(Error::Invalid("a sphere radius below 0.5 bohr".into()));
    }
    // (r - 0.5) · 75 / 100, or · 400 / 100 at the highest precision
    let slope = Decimal {
        digits: (radius.digits - half.digits) * hundredths,
        scale: radius.scale + 2,
    };
    let base = Decimal::parse(base)?.with_scale(slope.scale);
    let value = Decimal {
        digits: base.digits + slope.digits,
        scale: slope.scale,
    };
    let cap = Decimal::parse(cap)?;
    Ok(if value.order(cap) == std::cmp::Ordering::Greater {
        cap
    } else {
        value
    })
}

/// The name (first two columns) of the first atom whose sphere is larger than 2.35 bohr: at the precisions 2
/// and 3 the script sets the spheres of that element to 2.35 and starts again at `symmetry`.
///
/// # Errors
/// If the sphere lines of the file cannot be read as the script reads them.
pub fn first_large(structure: &str) -> Result<Option<String>> {
    let names = crate::configurations::symbols(structure);
    for (i, (radius, _)) in spheres(structure)?.iter().enumerate() {
        if Decimal::parse(radius)?.above("2.35") {
            return Ok(names.get(i).cloned());
        }
    }
    Ok(None)
}

/// The choices of `init_lapw -prec 0` to `-prec 3` for the spheres of this struct file.
///
/// # Errors
/// If the precision is another one, or the sphere lines of the file cannot be read as the script reads them.
pub fn choose(structure: &str, wishes: &Wishes) -> Result<Choices> {
    let precision = wishes.precision.unwrap_or(1);
    if precision > 3 {
        return Err(Error::Invalid(format!(
            "-prec {precision}: the precision is 0, 1, 2 or 3"
        )));
    }
    let spheres = spheres(structure)?;
    let mut smallest = (Decimal::parse("9.0")?, "9.0".to_string(), "999".to_string());
    let (mut small_hydrogen, mut small_sphere, mut large_sphere) = (false, false, false);
    for (radius_text, number_text) in &spheres {
        let radius = Decimal::parse(radius_text)?;
        let number = Decimal::parse(number_text)?;
        if radius.order(smallest.0) == std::cmp::Ordering::Less {
            smallest = (radius, radius_text.clone(), number_text.clone());
        }
        small_hydrogen |= number.order(Decimal::parse("1.0")?) == std::cmp::Ordering::Equal && radius.below("0.70");
        small_sphere |= radius.below("1.25");
        large_sphere |= radius.above("2.35");
    }
    let z: u32 = smallest
        .2
        .split('.')
        .next()
        .and_then(|t| t.parse().ok())
        .ok_or_else(|| Error::Invalid(format!("atomic number '{}' in the struct file", smallest.2)))?;
    let radius = smallest.0;
    let transition = (z > 20 && z < 31) || (z > 38 && z < 49) || (z > 71 && z < 81) || z > 88;
    let rare_earth = z > 56 && z < 72;
    let rkmax = match &wishes.rkmax {
        Some(given) => Decimal::parse(given)?,
        None => match (precision, small_hydrogen, small_sphere) {
            (3, true, _) => Decimal::parse("3.75")?,
            (3, _, true) => Decimal::parse("7.50")?,
            (3, _, _) if transition => sloped_by("5.6", radius, 400, "11.0")?,
            (3, _, _) if rare_earth => sloped_by("6.6", radius, 400, "12.")?,
            (3, _, _) => sloped_by("4.6", radius, 400, "10.0")?,
            (2, true, _) => Decimal::parse("3.50")?,
            (2, _, true) => Decimal::parse("7.00")?,
            (2, _, _) if transition => sloped("7.4", radius, "8.5")?,
            (2, _, _) if rare_earth => sloped("8.4", radius, "9.5")?,
            (2, _, _) => sloped("6.4", radius, "7.5")?,
            (1, true, _) => Decimal::parse("3.00")?,
            (1, _, true) => Decimal::parse("6.00")?,
            (1, _, _) if transition => sloped("6.4", radius, "7.5")?,
            (1, _, _) if rare_earth => sloped("7.4", radius, "8.5")?,
            (1, _, _) => sloped("5.4", radius, "6.5")?,
            (_, true, _) => Decimal::parse("2.75")?,
            (_, _, true) => Decimal::parse("5.00")?,
            // at this level the rare earths count with the transition metals
            _ if transition || rare_earth => sloped("5.40", radius, "6.5")?,
            _ => sloped("4.40", radius, "5.5")?,
        },
    };
    // At the highest precision a cell with one atom of some elements gets a larger GMAX and with it a mesh
    // factor of its own, which then stands also against -fftfac (the script sets it where it sets GMAX).
    let alone = spheres.len() == 1 && precision == 3 && !small_hydrogen && !small_sphere && wishes.gmax.is_none();
    let special = match z {
        2 | 10 | 18 | 36 | 80 if alone => Some("5.0"),
        54 | 86 if alone => Some("4.5"),
        19 | 37 | 55 | 87 if alone => Some("4.0"),
        _ => None,
    };
    let gmax = wishes.gmax.clone().unwrap_or_else(|| {
        match (small_hydrogen, small_sphere, precision) {
            (true, _, 3) => "40.0",
            (_, true, 3) => "30.0",
            (_, _, 3) if special.is_some() => "40.0",
            (_, _, 3) => "25.0",
            (true, _, 2) => "30.0",
            (_, true, 2) => "25.0",
            (_, _, 2) => "20.0",
            (true, _, _) => "25.0",
            (_, true, _) => "20.0",
            (_, _, 1) => "16.0",
            _ => "14.0",
        }
        .to_string()
    });
    let fftfac = match (special, &wishes.fftfac) {
        (Some(factor), _) => Decimal::parse(factor)?,
        (None, Some(given)) => Decimal::parse(given)?,
        (None, None) => Decimal::parse(match (small_hydrogen, small_sphere, precision) {
            (true, _, 2 | 3) => "4.0",
            (_, _, 2 | 3) | (true, _, _) | (_, true, 1) => "3.0",
            _ => "2.0",
        })?,
    };
    Ok(Choices {
        rkmax: rkmax.two_decimals()?,
        lvns: wishes.lvns.unwrap_or(match precision {
            3 => 8,
            1 | 2 => 6,
            _ => 4,
        }),
        gmax,
        fftfac: fftfac.two_decimals()?,
        smallest_radius: smallest.1,
        its_number: z,
        small_hydrogen,
        small_sphere,
        large_sphere,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn file(atoms: &[(&str, f64, f64)]) -> String {
        let mut w = String::from("title\nF   LATTICE,NONEQUIV.ATOMS:  1\n");
        for (name, rmt, z) in atoms {
            w.push_str(&format!(
                "{name:<10} NPT=  781  R0=0.00010000 RMT={rmt:10.4}   Z:{z:5.1}\n"
            ));
        }
        w
    }

    #[test]
    fn the_levels_of_the_script() {
        let c = choose(&file(&[("Si", 2.21, 14.0)]), &Wishes::default()).unwrap();
        assert_eq!(
            (c.rkmax.as_str(), c.lvns, c.gmax.as_str(), c.fftfac.as_str()),
            ("6.50", 6, "16.0", "2.00")
        );
        assert_eq!((c.smallest_radius.as_str(), c.its_number), ("2.2100", 14));
        // 5.4 + 1.34 · 0.75 = 6.405, which printf rounds up
        let c = choose(&file(&[("Ga", 2.2, 31.0), ("O", 1.84, 8.0)]), &Wishes::default()).unwrap();
        assert_eq!(c.rkmax, "6.41");
        let c = choose(&file(&[("Fe", 2.0, 26.0)]), &Wishes::default()).unwrap();
        assert_eq!(c.rkmax, "7.50");
        let c = choose(&file(&[("Fe", 1.5, 26.0)]), &Wishes::default()).unwrap();
        assert_eq!(c.rkmax, "7.15");
        let c = choose(&file(&[("Gd", 2.5, 64.0)]), &Wishes::default()).unwrap();
        assert_eq!((c.rkmax.as_str(), c.large_sphere), ("8.50", true));
        let c = choose(&file(&[("O", 1.2, 8.0), ("H", 0.6, 1.0)]), &Wishes::default()).unwrap();
        assert_eq!(
            (c.rkmax.as_str(), c.gmax.as_str(), c.fftfac.as_str()),
            ("3.00", "25.0", "3.00")
        );
        let c = choose(&file(&[("O", 1.2, 8.0), ("C", 1.3, 6.0)]), &Wishes::default()).unwrap();
        assert_eq!(
            (c.rkmax.as_str(), c.gmax.as_str(), c.fftfac.as_str()),
            ("6.00", "20.0", "3.00")
        );
        let low = Wishes {
            precision: Some(0),
            ..Wishes::default()
        };
        let c = choose(&file(&[("Si", 2.21, 14.0)]), &low).unwrap();
        assert_eq!(
            (c.rkmax.as_str(), c.lvns, c.gmax.as_str(), c.fftfac.as_str()),
            ("5.50", 4, "14.0", "2.00")
        );
        let c = choose(&file(&[("Gd", 1.5, 64.0)]), &low).unwrap();
        assert_eq!(c.rkmax, "6.15");
    }

    #[test]
    fn wishes_are_kept() {
        let w = Wishes {
            rkmax: Some("7".into()),
            lvns: Some(4),
            gmax: Some("12".into()),
            fftfac: Some("2.5".into()),
            precision: None,
        };
        let c = choose(&file(&[("Si", 2.21, 14.0)]), &w).unwrap();
        assert_eq!(
            (c.rkmax.as_str(), c.lvns, c.gmax.as_str(), c.fftfac.as_str()),
            ("7.00", 4, "12", "2.50")
        );
        let high = Wishes {
            precision: Some(2),
            ..Wishes::default()
        };
        // 6.4 + 1.71 · 0.75 is above the cap
        let c = choose(&file(&[("Si", 2.21, 14.0)]), &high).unwrap();
        assert_eq!(
            (c.rkmax.as_str(), c.lvns, c.gmax.as_str(), c.fftfac.as_str()),
            ("7.50", 6, "20.0", "3.00")
        );
        let c = choose(&file(&[("Fe", 1.5, 26.0), ("O", 1.3, 8.0)]), &high).unwrap();
        assert_eq!(c.rkmax, "7.00"); // 6.4 + 0.8 · 0.75
        let highest = Wishes {
            precision: Some(3),
            ..Wishes::default()
        };
        let c = choose(&file(&[("Fe", 1.5, 26.0), ("O", 1.3, 8.0)]), &highest).unwrap();
        assert_eq!(
            (c.rkmax.as_str(), c.lvns, c.gmax.as_str(), c.fftfac.as_str()),
            ("7.80", 8, "25.0", "3.00") // 4.6 + 0.8 · 4
        );
        let c = choose(&file(&[("Fe", 2.0, 26.0)]), &highest).unwrap();
        assert_eq!(c.rkmax, "11.00");
        // one atom of a noble gas: a larger GMAX, and a mesh factor that also stands against a wish
        let wished = Wishes {
            precision: Some(3),
            fftfac: Some("2.5".into()),
            ..Wishes::default()
        };
        let c = choose(&file(&[("Ne", 2.0, 10.0)]), &wished).unwrap();
        assert_eq!((c.gmax.as_str(), c.fftfac.as_str()), ("40.0", "5.00"));
        let c = choose(&file(&[("Ne", 2.0, 10.0), ("Ne", 2.0, 10.0)]), &wished).unwrap();
        assert_eq!((c.gmax.as_str(), c.fftfac.as_str()), ("25.0", "2.50"));
        assert_eq!(
            first_large(&file(&[("Fe", 2.0, 26.0), ("Cs", 2.5, 55.0), ("I", 2.4, 53.0)]))
                .unwrap()
                .as_deref(),
            Some("Cs")
        );
        assert_eq!(first_large(&file(&[("Fe", 2.35, 26.0)])).unwrap(), None);
        assert!(choose(
            &file(&[("Si", 2.21, 14.0)]),
            &Wishes {
                precision: Some(4),
                ..Wishes::default()
            }
        )
        .is_err());
    }
}
