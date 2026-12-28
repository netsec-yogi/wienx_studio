//! A series of volumes for the equation of state.
//!
//! WIEN2k does this with three tools: `x optimize` (choice 1) writes one struct file per change of the volume,
//! with the lattice parameters scaled and everything else as in the struct file of the initialised case; the
//! script `optimize.job` runs the cycle for each of them; `eplot_lapw` and `x eosfit` collect the `:VOL` and
//! `:ENE` lines and fit. This module holds what is particular to the series: the struct files (as the
//! original writes them, name and numbers), the choice of the next volume, and the report of the fit. The
//! cycle itself is run by `calculate`.

use wienx_core::fortran::{fixed, fixed_or_stars};
use wienx_core::{Error, Result};
use wienx_scf::eos::{self, Fit, Order};

/// What `calculate -volumes` was asked for.
#[derive(Clone, Debug)]
pub(crate) struct Series {
    /// Changes of the volume in per cent of the volume of the initialised struct file, in the order given.
    pub changes: Vec<f64>,
    /// Order of the Birch-Murnaghan form.
    pub order: Order,
    /// How many calculations at the fitted minimum may follow the series.
    pub refinements: u32,
    /// The minimum counts as found when it lies within this many per cent of a calculated volume.
    pub tolerance: f64,
}

/// A volume that was calculated.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Point {
    /// Change of the volume in per cent.
    pub change: f64,
    /// Volume in bohr³, from the `:VOL` line.
    pub volume: f64,
    /// Total energy in Ry, from the `:ENE` line.
    pub energy: f64,
}

/// The largest change of the volume accepted, per cent.
const LARGEST: f64 = 50.0;

impl Series {
    /// From the words of the options: `-volumes P1,P2,…`, `-eos 2|3`, `-refine N`, `-vtol PERCENT`.
    pub(crate) fn new(
        changes: &str,
        order: Option<&str>,
        refinements: Option<&str>,
        tolerance: Option<&str>,
    ) -> Result<Self> {
        let invalid = |message: String| Error::Invalid(message);
        let changes: Vec<f64> = changes
            .split(',')
            .map(|word| {
                word.trim()
                    .parse::<f64>()
                    .ok()
                    .filter(|p| p.is_finite() && p.abs() <= LARGEST)
                    .ok_or_else(|| {
                        invalid(format!(
                            "-volumes: {word:?} is not a change of the volume in per cent between -{LARGEST} and {LARGEST}"
                        ))
                    })
            })
            .collect::<Result<_>>()?;
        let order = match order {
            None | Some("3") => Order::Third,
            Some("2") => Order::Second,
            Some(other) => return Err(invalid(format!("-eos: the order is 2 or 3, not {other}"))),
        };
        let needed = if order == Order::Third { 4 } else { 3 };
        let mut sorted = changes.clone();
        sorted.sort_by(f64::total_cmp);
        if sorted.windows(2).any(|w| w[1] - w[0] < 0.005) {
            // the names of the struct files carry two decimals
            return Err(invalid(
                "-volumes: two changes of the volume are the same to two decimals".into(),
            ));
        }
        if changes.len() < needed || changes.len() > 41 {
            return Err(invalid(format!(
                "-volumes: the Birch-Murnaghan form of order {} needs at least {needed} volumes (at most 41), got {}",
                if needed == 4 { 3 } else { 2 },
                changes.len()
            )));
        }
        let refinements = match refinements {
            None => 1,
            Some(word) => word
                .parse::<u32>()
                .ok()
                .filter(|n| *n <= 10)
                .ok_or_else(|| invalid(format!("-refine: a number of calculations from 0 to 10, not {word}")))?,
        };
        let tolerance = match tolerance {
            None => 0.1,
            Some(word) => word
                .parse::<f64>()
                .ok()
                .filter(|t| *t > 0.0 && *t <= 5.0)
                .ok_or_else(|| {
                    invalid(format!(
                        "-vtol: per cent of the volume, above 0 and at most 5, not {word}"
                    ))
                })?,
        };
        Ok(Self {
            changes,
            order,
            refinements,
            tolerance,
        })
    }

    /// The change of the volume to calculate next, or none if the series is done: first the changes asked
    /// for; then, as often as refinements are allowed, the fitted minimum, unless the volume calculated
    /// last already is the minimum within the tolerance. `refined` counts the refinements made.
    ///
    /// The minimum of a fit that lies outside the volumes calculated is followed by at most half the width of
    /// the series beyond its edge: an extrapolated minimum is a direction, not a position.
    pub(crate) fn next(&self, points: &[Point]) -> Result<Option<f64>> {
        if let Some(change) = self
            .changes
            .iter()
            .find(|c| !points.iter().any(|p| same(p.change, **c)))
        {
            return Ok(Some(*change));
        }
        let refined = points
            .iter()
            .filter(|p| !self.changes.iter().any(|c| same(p.change, *c)))
            .count() as u32;
        if refined >= self.refinements {
            return Ok(None);
        }
        let fit = fit(points, self.order)?;
        if self.settled(points, &fit) {
            return Ok(None);
        }
        let (low, high) = points
            .iter()
            .fold((f64::MAX, f64::MIN), |(l, h), p| (l.min(p.change), h.max(p.change)));
        let reach = 0.5 * (high - low);
        let wanted = ((fit.volume / reference(points) - 1.0) * 100.0).clamp(low - reach, high + reach);
        // two decimals, as the names of the struct files carry them
        let wanted = (wanted * 100.0).round() / 100.0;
        if points.iter().any(|p| same(p.change, wanted)) || wanted.abs() > LARGEST {
            return Ok(None);
        }
        Ok(Some(wanted))
    }

    /// Whether the volume calculated last is the minimum of the fit within the tolerance.
    pub(crate) fn settled(&self, points: &[Point], fit: &Fit) -> bool {
        points
            .last()
            .is_some_and(|p| ((p.volume - fit.volume) / fit.volume).abs() * 100.0 <= self.tolerance)
    }
}

/// Two changes of the volume that give the same struct file.
fn same(a: f64, b: f64) -> bool {
    (a - b).abs() < 0.005
}

/// The fit of the points.
pub(crate) fn fit(points: &[Point], order: Order) -> Result<Fit> {
    let pairs: Vec<(f64, f64)> = points.iter().map(|p| (p.volume, p.energy)).collect();
    eos::fit(&pairs, order)
}

/// The volume of the initialised struct file, from the points (the volume of a point is this one times one
/// plus its change, up to the six decimals of the lattice parameters).
pub(crate) fn reference(points: &[Point]) -> f64 {
    let sum: f64 = points.iter().map(|p| p.volume / (1.0 + p.change / 100.0)).sum();
    sum / points.len() as f64
}

/// The name of a struct file of the series without its ending, as `x optimize` forms it: the case,
/// `_vol_` and the change as `F7.2` with underscores for blanks (`si_vol___-5.00`).
pub(crate) fn name(case: &str, change: f64) -> String {
    format!(
        "{case}_vol_{}",
        fixed(change, 7, 2).unwrap_or_default().replace(' ', "_")
    )
}

/// The six numbers of the fourth line of a struct file, read as Fortran reads `6F10.6`: fields of ten
/// columns, an empty one is zero, one without a decimal point has six decimals.
fn fourth_line(structure: &str) -> Result<[f64; 6]> {
    let line = structure
        .lines()
        .nth(3)
        .ok_or_else(|| Error::Invalid("the struct file has no line of lattice parameters".into()))?;
    let mut out = [0.0; 6];
    for (n, value) in out.iter_mut().enumerate() {
        let field: String = line.chars().skip(10 * n).take(10).filter(|c| *c != ' ').collect();
        if field.is_empty() {
            continue;
        }
        let number: f64 = field
            .parse()
            .map_err(|_| Error::Invalid(format!("the struct file has no lattice parameters in {line:?}")))?;
        *value = if field.contains('.') { number } else { number / 1e6 };
    }
    Ok(out)
}

/// The lattice parameters `a, b, c` of a struct file, in the units of the file.
pub(crate) fn lattice(structure: &str) -> Result<[f64; 3]> {
    let all = fourth_line(structure)?;
    if all[..3].iter().any(|v| *v <= 0.0) {
        return Err(Error::Invalid(
            "the struct file has a lattice parameter that is not positive".into(),
        ));
    }
    Ok([all[0], all[1], all[2]])
}

/// The struct file with its volume changed by `change` per cent at constant ratios a:b:c, as `x optimize`
/// (choice 1) writes it: every line but the fourth as it is (79 columns), there `a`, `b` and `c` times the
/// cube root of the factor, all six numbers in the format `6F10.6`.
///
/// The original takes the cube root with the exponent `1./3.` of single precision, 0.3333333432674408; that
/// is kept, so the files are the same (it changes the eighth digit of the factor, which the six decimals of
/// the file show for long lattice parameters and large changes).
pub(crate) fn scaled(structure: &str, change: f64) -> Result<String> {
    lattice(structure)?;
    let mut numbers = fourth_line(structure)?;
    let factor = (1.0 + change / 100.0).powf(f64::from(1.0_f32 / 3.0_f32));
    let mut fourth = String::new();
    for (n, value) in numbers.iter_mut().enumerate() {
        if n < 3 {
            *value *= factor;
        }
        fourth.push_str(&fixed_or_stars(*value, 10, 6));
    }
    if fourth.contains('*') {
        return Err(Error::Invalid(format!(
            "the lattice parameters {numbers:?} do not fit the format of the struct file"
        )));
    }
    let mut out = String::with_capacity(structure.len());
    for (n, row) in rows(structure).enumerate() {
        if n == 3 {
            // written with its own format, without blanks behind
            out.push_str(&fourth);
        } else {
            out.push_str(&padded(row));
        }
        out.push('\n');
    }
    Ok(out)
}

/// The rows of a file as Fortran reads them: ended by a line feed only.
fn rows(text: &str) -> impl Iterator<Item = &str> {
    text.strip_suffix('\n').unwrap_or(text).split('\n')
}

/// A row as the original copies it (`A79`): 79 characters, with blanks behind.
fn padded(row: &str) -> String {
    let row: String = row.chars().take(79).collect();
    format!("{row:<79}")
}

/// A struct file as text with one character per byte: titles and labels in an old encoding pass through
/// unchanged, as through the original.
pub(crate) fn read_bytewise(path: &str) -> Result<String> {
    Ok(wienx_core::files::read(path)?.iter().map(|b| char::from(*b)).collect())
}

/// The bytes of a text read by [`read_bytewise`].
pub(crate) fn bytewise(text: &str) -> Vec<u8> {
    text.chars()
        .map(|c| u8::try_from(u32::from(c)).unwrap_or(b'?'))
        .collect()
}

/// The template of the series, `CASE_initial.struct`: read if it is there and not `fresh`; else made from
/// `CASE.struct`, as the original makes it (rows of 79 characters). The second value says whether it was made.
pub(crate) fn template(case: &str, fresh: bool) -> Result<(String, bool)> {
    let file = format!("{case}_initial.struct");
    if !fresh && std::fs::metadata(&file).is_ok_and(|m| m.len() > 0) {
        return Ok((read_bytewise(&file)?, false));
    }
    let given = read_bytewise(&format!("{case}.struct"))?;
    let text: String = rows(&given).map(|row| padded(row) + "\n").collect();
    crate::programs::replace(&file, &bytewise(&text))?;
    Ok((text, true))
}

/// `wienx optimize CASE -volumes P1,P2,…`: the struct files of a series of volumes, as `x optimize` with its
/// choice 1 writes them. `CASE_initial.struct` is the template: it is used if it is there, as by the
/// original, and else made from `CASE.struct`. The job script of the original is not written: the series
/// is run by `wienx calculate -volumes`.
pub fn optimize(case: &str, options: &[&str]) -> Result<bool> {
    let changes: Vec<f64> = match options {
        ["-volumes", list] => list
            .split(',')
            .map(|w| {
                w.trim()
                    .parse::<f64>()
                    .ok()
                    .filter(|p| p.is_finite() && p.abs() <= LARGEST)
            })
            .collect::<Option<_>>()
            .ok_or_else(|| {
                Error::Invalid(format!(
                    "-volumes: changes of the volume in per cent between -{LARGEST} and {LARGEST}, separated by commas"
                ))
            })?,
        _ => {
            return Err(Error::Invalid(
                "optimize needs -volumes P1,P2,... (changes of the volume in per cent); the other choices of \
                 x optimize (c/a, b/a, several parameters) are not available"
                    .into(),
            ))
        }
    };
    let (initial, made) = template(case, false)?;
    if made {
        println!("{case}_initial.struct made from {case}.struct; it is the template from now on, unless it is removed");
    } else {
        println!("using {case}_initial.struct as template");
    }
    for change in changes {
        let file = format!("{}.struct", name(case, change));
        wienx_core::files::write(&file, bytewise(&scaled(&initial, change)?))?;
        println!("{file}");
    }
    Ok(true)
}

/// `wienx eosfit CASE [-eos 2|3]`: the Birch-Murnaghan fit of the volumes and energies in `CASE.vol` (two
/// numbers per line, bohr³ and Ry), written to `CASE.outputeos` and printed.
pub fn eosfit(case: &str, options: &[&str]) -> Result<bool> {
    let order = match options {
        [] | ["-eos", "3"] => Order::Third,
        ["-eos", "2"] => Order::Second,
        _ => return Err(Error::Invalid("eosfit takes -eos 2 or -eos 3 (the default)".into())),
    };
    let file = format!("{case}.vol");
    let mut points = Vec::new();
    for line in wienx_core::files::read_to_string(&file)?
        .lines()
        .filter(|l| !l.trim().is_empty())
    {
        let numbers: Vec<f64> = line.split_whitespace().filter_map(|w| w.parse().ok()).collect();
        let [volume, energy] = numbers[..] else {
            return Err(Error::Invalid(format!(
                "{file}: a line holds a volume and an energy, not {line:?}"
            )));
        };
        points.push(Point {
            change: 0.0,
            volume,
            energy,
        });
    }
    // the changes are those from the volume of CASE_initial.struct if the series was made here, else from
    // the middle of the volumes
    let middle = points.iter().map(|p| p.volume).sum::<f64>() / points.len().max(1) as f64;
    for p in &mut points {
        p.change = (p.volume / middle - 1.0) * 100.0;
    }
    let fit = fit(&points, order)?;
    let lattice = std::fs::read_to_string(format!("{case}_initial.struct"))
        .or_else(|_| std::fs::read_to_string(format!("{case}.struct")))
        .ok()
        .and_then(|s| lattice(&s).ok());
    let text = report(&points, &fit, lattice.map(|l| (l, middle)));
    wienx_core::files::write(format!("{case}.outputeos"), &text)?;
    print!("{text}");
    Ok(true)
}

/// `case.vol`, the input of `x eosfit`: volume and energy of every point, by volume.
pub(crate) fn vol_file(points: &[Point]) -> String {
    let mut sorted = points.to_vec();
    sorted.sort_by(|a, b| a.volume.total_cmp(&b.volume));
    sorted
        .iter()
        .map(|p| format!("{:14.5} {:18.8}\n", p.volume, p.energy))
        .collect()
}

/// `case.outputeos`: the fit in words, with the table of the points.
/// `initial`: lattice parameters and the volume they belong to.
pub(crate) fn report(points: &[Point], fit: &Fit, initial: Option<([f64; 3], f64)>) -> String {
    let at_minimum = initial.map_or(String::new(), |(l, volume)| {
        let scale = (fit.volume / volume).cbrt();
        format!(
            "a, b, c at V0 (bohr)             {:15.6}{:15.6}{:15.6}\n",
            l[0] * scale,
            l[1] * scale,
            l[2] * scale
        )
    });
    let mut text = format!(
        "Equation of state: Birch-Murnaghan, order {}\n\
         E = E0 + 9/16*B*V0*[(eta**2-1)**3*BP + (eta**2-1)**2*(6-4*eta**2)],  eta = (V0/V)**(1/3)\n\
         Pressure = 3/2*B*(eta**7 - eta**5)*(1 + 3/4*(BP-4)*[eta**2 - 1])\n\
         B in GPa with 1 Ry/bohr**3 = {:.4} GPa (x eosfit of WIEN2k: 14703.6)\n\
         {}\n\n\
         V0 (bohr**3), B (GPa), BP, E0 (Ry) {:15.4}{:15.4}{:15.4}{:18.6}\n\
         {}minimum {} the volumes calculated\n\n\
         {:>12} {:>13} {:>16} {:>14} {:>15}\n",
        if fit.order == Order::Third { 3 } else { 2 },
        eos::GPA_PER_RY_BOHR3,
        if fit.order == Order::Third {
            "BP fitted"
        } else {
            "BP = 4 (second order)"
        },
        fit.volume,
        fit.bulk_modulus,
        fit.derivative,
        fit.energy,
        at_minimum,
        if fit.bracketed { "within" } else { "OUTSIDE" },
        "change(%)",
        "vol",
        "energy",
        "de(fit)",
        "Pressure(GPa)"
    );
    let mut sorted = points.to_vec();
    sorted.sort_by(|a, b| a.volume.total_cmp(&b.volume));
    for p in &sorted {
        text.push_str(&format!(
            "{:12.2} {:13.4} {:16.6} {:14.6} {:15.3}\n",
            p.change,
            p.volume,
            p.energy,
            fit.energy_at(p.volume) - p.energy,
            fit.pressure_at(p.volume)
        ));
    }
    text.push_str(&format!("{:>43} {:14.6}\n", "Sigma:", fit.residual));
    text
}

#[cfg(test)]
mod tests {
    use super::*;

    const SI: &str = "Si diamond\nF   LATTICE,NONEQUIV.ATOMS:  1227_Fd-3m\nMODE OF CALC=RELA unit=bohr\n \
                      10.262500 10.262500 10.262500 90.000000 90.000000 90.000000\nATOM   1: X=0.12500000\n";

    fn points(series: &Series, exact: &Fit, reference: f64) -> Vec<Point> {
        series
            .changes
            .iter()
            .map(|c| {
                let volume = reference * (1.0 + c / 100.0);
                Point {
                    change: *c,
                    volume,
                    energy: exact.energy_at(volume),
                }
            })
            .collect()
    }

    #[test]
    fn struct_files_get_the_names_and_the_numbers_of_optimize() {
        assert_eq!(name("si", -5.0), "si_vol___-5.00");
        assert_eq!(name("si", 0.0), "si_vol____0.00");
        assert_eq!(name("dir/si", 10.0), "dir/si_vol___10.00");
        assert_eq!(name("si", 2.5), "si_vol____2.50");
        let smaller = scaled(SI, -10.0).unwrap();
        let rows: Vec<&str> = smaller.lines().collect();
        // 10.2625 * 0.9**(1/3) = 9.908335
        assert_eq!(rows[3], "  9.908335  9.908335  9.908335 90.000000 90.000000 90.000000");
        assert!(rows.iter().enumerate().all(|(n, r)| n == 3 || r.len() == 79));
        // one character per byte, both ways
        assert_eq!(bytewise("M\u{e4}rz"), vec![b'M', 0xe4, b'r', b'z']);
        assert_eq!(rows[0].trim_end(), "Si diamond");
        assert_eq!(rows[4].trim_end(), "ATOM   1: X=0.12500000");
        assert_eq!(lattice(&scaled(SI, 0.0).unwrap()).unwrap(), [10.2625; 3]);
        assert!(scaled("one line\n", 1.0).is_err());
    }

    #[test]
    fn the_series_comes_first_and_then_the_fitted_minimum() {
        let series = Series::new("-6,-3,0,3,6", None, Some("2"), None).unwrap();
        // a curve whose minimum lies 1.4 per cent above the reference volume of 270 bohr³
        let exact = Fit {
            order: Order::Third,
            volume: 270.0 * 1.014,
            energy: -1160.0,
            bulk_modulus: 90.0,
            derivative: 4.2,
            residual: 0.0,
            largest: 0.0,
            bracketed: true,
        };
        let mut done = Vec::new();
        for expected in [-6.0, -3.0, 0.0, 3.0, 6.0] {
            assert_eq!(series.next(&done).unwrap(), Some(expected));
            done.push(
                points(
                    &Series {
                        changes: vec![expected],
                        ..series.clone()
                    },
                    &exact,
                    270.0,
                )[0],
            );
        }
        // the last volume of the series is not the minimum: the minimum follows, to two decimals
        assert_eq!(series.next(&done).unwrap(), Some(1.4));
        done.push(
            points(
                &Series {
                    changes: vec![1.4],
                    ..series.clone()
                },
                &exact,
                270.0,
            )[0],
        );
        // now it is, and the second refinement is not needed
        assert_eq!(series.next(&done).unwrap(), None);
        assert!(series.settled(&done, &fit(&done, Order::Third).unwrap()));
        assert!((reference(&done) - 270.0).abs() < 1e-9);

        // no refinement asked for: the series is all
        let plain = Series::new("-6,-3,0,3,6", None, Some("0"), None).unwrap();
        assert_eq!(plain.next(&done[..5]).unwrap(), None);
    }

    #[test]
    fn a_minimum_outside_is_followed_by_half_the_width_only() {
        let series = Series::new("0,2,4,6", None, None, None).unwrap();
        let exact = Fit {
            order: Order::Third,
            volume: 270.0 * 0.80,
            energy: -1160.0,
            bulk_modulus: 90.0,
            derivative: 4.2,
            residual: 0.0,
            largest: 0.0,
            bracketed: true,
        };
        let done = points(&series, &exact, 270.0);
        assert_eq!(series.next(&done).unwrap(), Some(-3.0));
    }

    #[test]
    fn options_are_checked() {
        assert!(Series::new("-4,0,4", None, None, None).is_err());
        assert!(Series::new("-4,0,4", Some("2"), None, None).is_ok());
        assert!(Series::new("-4,0,4,x", None, None, None).is_err());
        assert!(Series::new("-4,0,4,60", None, None, None).is_err());
        assert!(Series::new("-4,0,4,4.001", None, None, None).is_err());
        assert!(Series::new("-4,0,4,8", Some("4"), None, None).is_err());
        assert!(Series::new("-4,0,4,8", None, Some("11"), None).is_err());
        assert!(Series::new("-4,0,4,8", None, None, Some("0")).is_err());
        let s = Series::new("-4, 0,4,8", Some("3"), Some("3"), Some("0.02")).unwrap();
        assert_eq!((s.changes.len(), s.refinements, s.tolerance), (4, 3, 0.02));
    }

    #[test]
    fn the_files_of_the_fit_name_what_was_found() {
        let series = Series::new("-6,-3,0,3,6", None, None, None).unwrap();
        let exact = Fit {
            order: Order::Third,
            volume: 272.0,
            energy: -1160.0,
            bulk_modulus: 90.0,
            derivative: 4.2,
            residual: 0.0,
            largest: 0.0,
            bracketed: true,
        };
        let done = points(&series, &exact, 270.0);
        let found = fit(&done, Order::Third).unwrap();
        let text = report(&done, &found, Some(([10.0, 10.0, 12.0], 270.0)));
        assert!(text.contains("a, b, c at V0"));
        assert!(
            text.contains("       272.0000        90.0000         4.2000      -1160.000000"),
            "{text}"
        );
        assert!(text.contains("minimum within the volumes calculated"));
        assert_eq!(
            text.lines()
                .filter(|l| l.trim_start().starts_with('-') || l.contains("  0.00 "))
                .count(),
            3
        );
        let vol = vol_file(&done);
        assert_eq!(vol.lines().count(), 5);
        assert!(vol.lines().next().unwrap().trim_start().starts_with("253.80000  "));
    }
}
