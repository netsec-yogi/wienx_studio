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
use wienx_scf::{shape, surface};

/// What a series changes from point to point.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Vary {
    /// The volume at constant ratios a:b:c (`x optimize`, choice 1).
    Volume,
    /// The ratio c/a at constant volume, with b = a (`x optimize`, choice 2).
    Ratio,
    /// Volume and ratio c/a on a grid, with b = a (`x optimize`, choice 8).
    Both,
}

impl Vary {
    /// The word of the record of events.
    pub(crate) fn word(self) -> &'static str {
        match self {
            Vary::Volume => "volume",
            Vary::Ratio => "ratio",
            Vary::Both => "both",
        }
    }
}

/// Which ratio of lattice parameters a series of ratios changes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Axis {
    /// c/a: with b = a for hexagonal, rhombohedral and tetragonal lattices (`x optimize`, choice 2), at
    /// constant b/a for lattices with a and b different (choice 3).
    C,
    /// b/a at constant c/a (choice 4).
    B,
}

impl Axis {
    /// The option that asks for it.
    pub(crate) fn option(self) -> &'static str {
        match self {
            Axis::C => "-coa",
            Axis::B => "-boa",
        }
    }

    /// The ratio in words, also the word of the record of events.
    pub(crate) fn label(self) -> &'static str {
        match self {
            Axis::C => "c/a",
            Axis::B => "b/a",
        }
    }

    /// The ratio that stays as it is when a and b differ.
    pub(crate) fn other(self) -> &'static str {
        match self {
            Axis::C => "b/a",
            Axis::B => "c/a",
        }
    }

    /// The part of the names of the struct files, as `x optimize` has it, also the ending of the report.
    pub(crate) fn tag(self) -> &'static str {
        match self {
            Axis::C => "coa",
            Axis::B => "boa",
        }
    }
}

/// What `calculate -volumes` was asked for.
#[derive(Clone, Debug)]
pub(crate) struct Series {
    /// What is changed.
    pub vary: Vary,
    /// Of a series of ratios: which ratio.
    pub axis: Axis,
    /// Changes in per cent of the volume (or of the ratio c/a) of the initialised struct file, in the order
    /// given.
    pub changes: Vec<f64>,
    /// Order of the Birch-Murnaghan form.
    pub order: Order,
    /// How many calculations at the fitted minimum may follow the series.
    pub refinements: u32,
    /// The minimum counts as found when it lies within this many per cent of a calculated volume.
    pub tolerance: f64,
    /// Of a grid of volumes and ratios: the changes of c/a in per cent, and the tolerance of c/a.
    pub ratios: Vec<f64>,
    /// See `ratios`.
    pub ratio_tolerance: f64,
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
    /// Of a series of volumes and ratios: the change of c/a in per cent, and the lattice parameters a and c
    /// of the struct file of the point, bohr.
    pub plane: Option<[f64; 3]>,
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
            vary: Vary::Volume,
            axis: Axis::C,
            changes,
            order,
            refinements,
            tolerance,
            ratios: Vec::new(),
            ratio_tolerance: 0.0,
        })
    }

    /// From the words of the options of a series of ratios: `-coa P1,P2,…` or `-boa P1,P2,…`, `-refine N`,
    /// `-ctol PERCENT`.
    pub(crate) fn of_ratio(
        axis: Axis,
        changes: &str,
        refinements: Option<&str>,
        tolerance: Option<&str>,
    ) -> Result<Self> {
        let invalid = |message: String| Error::Invalid(message);
        let (option, label) = (axis.option(), axis.label());
        let changes: Vec<f64> = changes
            .split(',')
            .map(|word| {
                word.trim()
                    .parse::<f64>()
                    .ok()
                    .filter(|p| p.is_finite() && p.abs() <= LARGEST)
                    .ok_or_else(|| {
                        invalid(format!(
                            "{option}: {word:?} is not a change of {label} in per cent between -{LARGEST} and {LARGEST}"
                        ))
                    })
            })
            .collect::<Result<_>>()?;
        let mut sorted = changes.clone();
        sorted.sort_by(f64::total_cmp);
        if sorted.windows(2).any(|w| w[1] - w[0] < 0.005) {
            return Err(invalid(format!(
                "{option}: two changes of {label} are the same to two decimals"
            )));
        }
        if changes.len() < 3 || changes.len() > 41 {
            return Err(invalid(format!(
                "{option}: the fit needs at least 3 ratios (at most 41), got {}",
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
                .ok_or_else(|| invalid(format!("-ctol: per cent of {label}, above 0 and at most 5, not {word}")))?,
        };
        Ok(Self {
            vary: Vary::Ratio,
            axis,
            changes,
            order: Order::Third,
            refinements,
            tolerance,
            ratios: Vec::new(),
            ratio_tolerance: 0.0,
        })
    }

    /// A grid of volumes and ratios: `-volumes P1,P2,… -coa Q1,Q2,…` with `-refine N`, `-vtol` and `-ctol`.
    /// Every volume is calculated at every ratio, so at least three of each (the harmonic surface has six
    /// parameters) and at most 81 points.
    pub(crate) fn of_both(
        volumes: &str,
        ratios: &str,
        refinements: Option<&str>,
        tolerance: Option<&str>,
        ratio_tolerance: Option<&str>,
    ) -> Result<Self> {
        let invalid = |message: String| Error::Invalid(message);
        // the checks of the two lists are those of the series of one kind, but for the number of volumes
        let volumes_alone = Self::new(volumes, Some("2"), refinements, tolerance)?;
        let ratios_alone = Self::of_ratio(Axis::C, ratios, refinements, ratio_tolerance)?;
        let points = volumes_alone.changes.len() * ratios_alone.changes.len();
        if points > 81 {
            return Err(invalid(format!(
                "-volumes with -coa: every volume is calculated at every ratio, {points} calculations; at most 81"
            )));
        }
        Ok(Self {
            vary: Vary::Both,
            axis: Axis::C,
            changes: volumes_alone.changes,
            order: Order::Third,
            refinements: volumes_alone.refinements,
            tolerance: volumes_alone.tolerance,
            ratios: ratios_alone.changes,
            ratio_tolerance: ratios_alone.tolerance,
        })
    }

    /// How many points the series proper has.
    pub(crate) fn size(&self) -> usize {
        match self.vary {
            Vary::Both => self.changes.len() * self.ratios.len(),
            _ => self.changes.len(),
        }
    }

    /// The point to calculate next, or none: the change of the series (of the volume, or of c/a for a series
    /// of ratios) and, for a grid, the change of c/a (else zero). A grid goes volume by volume, every ratio
    /// in turn, as `x optimize` numbers its files; then come the refinements at the minimum of the surface.
    pub(crate) fn next_point(&self, points: &[Point]) -> Result<Option<(f64, f64)>> {
        if self.vary != Vary::Both {
            return Ok(self.next(points)?.map(|change| (change, 0.0)));
        }
        let done = |v: f64, r: f64| {
            points
                .iter()
                .any(|p| same(p.change, v) && p.plane.is_some_and(|plane| same(plane[0], r)))
        };
        for v in &self.changes {
            for r in &self.ratios {
                if !done(*v, *r) {
                    return Ok(Some((*v, *r)));
                }
            }
        }
        if points.len() - self.size() >= self.refinements as usize {
            return Ok(None);
        }
        let fit = surface_fit(points)?;
        let Some(minimum) = Minimum::of(points, &fit) else {
            return Ok(None);
        };
        if self.surface_settled(points, &minimum) {
            return Ok(None);
        }
        // as for one parameter: a minimum outside the grid is followed by half its width beyond the edge
        let clamp = |wanted: f64, all: &[f64]| {
            let (low, high) = all
                .iter()
                .fold((f64::MAX, f64::MIN), |(l, h), c| (l.min(*c), h.max(*c)));
            let reach = 0.5 * (high - low);
            (wanted.clamp(low - reach, high + reach) * 100.0).round() / 100.0
        };
        let wanted = (
            clamp(minimum.volume_change, &self.changes),
            clamp(minimum.ratio_change, &self.ratios),
        );
        if done(wanted.0, wanted.1) || wanted.0.abs() > LARGEST || wanted.1.abs() > LARGEST {
            return Ok(None);
        }
        Ok(Some(wanted))
    }

    /// Whether the point calculated last is the minimum of the surface within both tolerances.
    pub(crate) fn surface_settled(&self, points: &[Point], minimum: &Minimum) -> bool {
        points
            .last()
            .and_then(|p| p.plane.map(|plane| (p.change, plane[0])))
            .is_some_and(|(v, r)| {
                ((1.0 + v / 100.0) / (1.0 + minimum.volume_change / 100.0) - 1.0).abs() * 100.0 <= self.tolerance
                    && ((1.0 + r / 100.0) / (1.0 + minimum.ratio_change / 100.0) - 1.0).abs() * 100.0
                        <= self.ratio_tolerance
            })
    }

    /// Whether the minimum lies within the volumes and the ratios calculated.
    pub(crate) fn surface_bracketed(points: &[Point], minimum: &Minimum) -> bool {
        let inside = |wanted: f64, of: fn(&Point) -> f64| {
            let (low, high) = points
                .iter()
                .fold((f64::MAX, f64::MIN), |(l, h), p| (l.min(of(p)), h.max(of(p))));
            wanted >= low && wanted <= high
        };
        inside(minimum.volume_change, |p| p.change) && inside(minimum.ratio_change, |p| p.plane.map_or(0.0, |x| x[0]))
    }

    /// The name of the struct file of a change, without its ending.
    pub(crate) fn name(&self, case: &str, change: f64) -> String {
        match self.vary {
            Vary::Volume => name(case, change),
            Vary::Ratio => ratio_name(case, self.axis, change),
            Vary::Both => unreachable!("a grid names its files by two changes"),
        }
    }

    /// The name of the struct file of a point, without its ending.
    pub(crate) fn name_of(&self, case: &str, (change, ratio): (f64, f64)) -> String {
        match self.vary {
            Vary::Both => grid_name(case, change, ratio),
            _ => self.name(case, change),
        }
    }

    /// The struct file of a point, from the template.
    pub(crate) fn changed(&self, initial: &str, (change, ratio): (f64, f64)) -> Result<String> {
        match self.vary {
            Vary::Volume => scaled(initial, change),
            Vary::Ratio => shaped(initial, self.axis, change),
            Vary::Both => on_grid(initial, change, ratio),
        }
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
        if self.vary == Vary::Ratio {
            let fit = ratio_fit(points)?;
            let Some((minimum, _)) = fit.minimum else {
                return Ok(None);
            };
            if self.ratio_settled(points, &fit) {
                return Ok(None);
            }
            // the search of the fit ends half the width of the series beyond its edge
            let wanted = (minimum * 100.0).round() / 100.0;
            if points.iter().any(|p| same(p.change, wanted)) || wanted.abs() > LARGEST {
                return Ok(None);
            }
            return Ok(Some(wanted));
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

impl Series {
    /// Whether the ratio calculated last is the minimum of the fit within the tolerance (per cent of c/a).
    pub(crate) fn ratio_settled(&self, points: &[Point], fit: &shape::Fit) -> bool {
        match (points.last(), fit.minimum) {
            (Some(p), Some((minimum, _))) => (p.change - minimum).abs() / (1.0 + minimum / 100.0) <= self.tolerance,
            _ => false,
        }
    }
}

/// The minimum of a harmonic surface, in the terms of the series.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Minimum {
    /// Change of the volume from the structure given, per cent.
    pub volume_change: f64,
    /// Change of c/a from the structure given, per cent.
    pub ratio_change: f64,
    /// Volume, bohr³.
    pub volume: f64,
    /// c/a.
    pub ratio: f64,
}

/// What of the structure given the points of a grid imply: the product a²c at no change of the volume, c/a
/// at no change of the ratio, and the volume of the cell over a²c (all the mean over the points, which
/// agree to the digits of the struct files).
pub(crate) fn grid_reference(points: &[Point]) -> Option<[f64; 3]> {
    let planes: Vec<(&Point, [f64; 3])> = points.iter().filter_map(|p| p.plane.map(|x| (p, x))).collect();
    if planes.is_empty() {
        return None;
    }
    let n = planes.len() as f64;
    let mean = |f: &dyn Fn(&Point, [f64; 3]) -> f64| planes.iter().map(|(p, x)| f(p, *x)).sum::<f64>() / n;
    Some([
        mean(&|p, [_, a, c]| a * a * c / (1.0 + p.change / 100.0)),
        mean(&|_, [r, a, c]| c / a / (1.0 + r / 100.0)),
        mean(&|p, [_, a, c]| p.volume / (a * a * c)),
    ])
}

/// The lattice parameters a and c at a change of the volume and of c/a in per cent, in double precision
/// (the files themselves are made by [`on_grid`], as the original makes them).
pub(crate) fn grid_lattice(reference: [f64; 3], volume_change: f64, ratio_change: f64) -> (f64, f64) {
    let ratio = reference[1] * (1.0 + ratio_change / 100.0);
    let a = (reference[0] * (1.0 + volume_change / 100.0) / ratio).cbrt();
    (a, a * ratio)
}

impl Minimum {
    /// Of a fitted surface, if its stationary point is a minimum with positive lattice parameters.
    pub(crate) fn of(points: &[Point], fit: &surface::Fit) -> Option<Self> {
        let [product, ratio, factor] = grid_reference(points)?;
        if !(fit.is_minimum() && fit.a > 0.0 && fit.c > 0.0) {
            return None;
        }
        Some(Self {
            volume_change: (fit.a * fit.a * fit.c / product - 1.0) * 100.0,
            ratio_change: (fit.c / fit.a / ratio - 1.0) * 100.0,
            volume: fit.a * fit.a * fit.c * factor,
            ratio: fit.c / fit.a,
        })
    }
}

/// The harmonic surface fitted to the energies of a grid against the lattice parameters a and c.
pub(crate) fn surface_fit(points: &[Point]) -> Result<surface::Fit> {
    let triples: Vec<(f64, f64, f64)> = points
        .iter()
        .filter_map(|p| p.plane.map(|[_, a, c]| (a, c, p.energy)))
        .collect();
    surface::fit(&triples)
}

/// The name of a struct file of a grid without its ending, as `x optimize` forms it: the case, `_v+c_`, and
/// the changes of volume and c/a, each as `F7.2` with underscores for blanks (`mg_v+c___-3.00___2.00`).
pub(crate) fn grid_name(case: &str, change: f64, ratio: f64) -> String {
    let number = |x: f64| fixed(x, 7, 2).unwrap_or_default().replace(' ', "_");
    format!("{case}_v+c_{}{}", number(change), number(ratio))
}

/// The struct file with its volume changed by `change` per cent and its ratio c/a by `ratio` per cent, with
/// b = a, as `x optimize` (choice 8) writes it. The original holds the product a*b*c, before and after the
/// change of the volume, and c/a in single precision; that is kept, so the files are the same.
pub(crate) fn on_grid(structure: &str, change: f64, ratio: f64) -> Result<String> {
    let numbers = fourth_line(structure)?;
    let [a, b, c] = lattice(structure)?;
    let product = f64::from((a * b * c) as f32);
    let product = f64::from((product * (1.0 + change / 100.0)) as f32);
    let old = f64::from((c / a) as f32);
    let a = (product / ((1.0 + ratio / 100.0) * old)).powf(1.0 / 3.0);
    let c = product / a / a;
    with_fourth_line(structure, [a, a, c, numbers[3], numbers[4], numbers[5]])
}

/// `case.ene` and `case.latparam`, the input of `eosfit6` as `parabolfit_lapw -t 2` prepares it: the energy
/// of every point, and its lattice parameters a and c.
pub(crate) fn surface_files(points: &[Point]) -> (String, String) {
    let mut out = (String::new(), String::new());
    for (p, [_, a, c]) in points.iter().filter_map(|p| p.plane.map(|x| (p, x))) {
        out.0.push_str(&format!("{:20.8}\n", p.energy));
        out.1.push_str(&format!("{a:12.6}{c:12.6}\n"));
    }
    out
}

/// `case.outputvc`: the harmonic surface in words, with the table of the points.
pub(crate) fn surface_report(points: &[Point], fit: &surface::Fit) -> String {
    let mut text = format!(
        "Energy against the lattice parameters a (= b) and c: harmonic surface (parabolfit_lapw -t 2, eosfit6 of WIEN2k)\n\
         E = x1 + x2(a-x3)^2 + x4(c-x5)^2 + x6(a-x3)(c-x5)\n\
         no odd or higher terms: good only in a narrow range around the minimum\n\n\
         x1 (Ry), x3, x5 (bohr)            {:18.6}{:15.6}{:15.6}\n\
         x2, x4, x6 (Ry/bohr**2)           {:18.6}{:15.6}{:15.6}\n\
         eigenvalues (both positive for a minimum) {:12.3e}{:12.3e}\n",
        fit.energy, fit.a, fit.c, fit.curvatures[0], fit.curvatures[1], fit.curvatures[2], fit.eigenvalues[0],
        fit.eigenvalues[1]
    );
    match Minimum::of(points, fit) {
        Some(m) => text.push_str(&format!(
            "\nminimum: V (bohr**3), c/a           {:18.4}{:15.6}\n\
             change of V and of c/a (%)        {:18.4}{:15.4}\n\
             minimum {} the volumes and ratios calculated\n",
            m.volume,
            m.ratio,
            m.volume_change,
            m.ratio_change,
            if Series::surface_bracketed(points, &m) {
                "within"
            } else {
                "OUTSIDE"
            }
        )),
        None => text
            .push_str("\nNO MINIMUM: the stationary point of the surface is not one (an eigenvalue is not positive)\n"),
    }
    text.push_str(&format!(
        "\n{:>10} {:>10} {:>12} {:>12} {:>13} {:>16} {:>14}\n",
        "dV(%)", "dc/a(%)", "a", "c", "vol", "energy", "de(fit)"
    ));
    for (p, [r, a, c]) in points.iter().filter_map(|p| p.plane.map(|x| (p, x))) {
        text.push_str(&format!(
            "{:10.2} {:10.2} {:12.6} {:12.6} {:13.4} {:16.6} {:14.6}\n",
            p.change,
            r,
            a,
            c,
            p.volume,
            p.energy,
            fit.energy_at(a, c) - p.energy
        ));
    }
    text.push_str(&format!("{:>77} {:14.8}\n", "Sigma:", fit.sigma));
    if !fit.overdetermined {
        text.push_str("six points for six parameters: the surface passes through every point\n");
    }
    text
}

/// The polynomial fit of the energies against the changes of the ratio.
pub(crate) fn ratio_fit(points: &[Point]) -> Result<shape::Fit> {
    let pairs: Vec<(f64, f64)> = points.iter().map(|p| (p.change, p.energy)).collect();
    shape::fit(&pairs)
}

/// The name of a struct file of a series of ratios without its ending, as `x optimize` forms it
/// (`mg_coa___-2.00`).
pub(crate) fn ratio_name(case: &str, axis: Axis, change: f64) -> String {
    format!(
        "{case}_{}_{}",
        axis.tag(),
        fixed(change, 7, 2).unwrap_or_default().replace(' ', "_")
    )
}

/// The lattice type of a struct file: the first three columns of its second line, without blanks.
fn lattice_type(structure: &str) -> String {
    structure
        .lines()
        .nth(1)
        .map(|line| line.chars().take(3).filter(|c| *c != ' ').collect())
        .unwrap_or_default()
}

/// Two lattice parameters that the struct file gives as the same.
fn equal(x: f64, y: f64) -> bool {
    (x - y).abs() < 5e-7 * x.abs().max(y.abs())
}

/// Whether a ratio of a struct file can be varied with its symmetry kept.
///
/// With a = b (choice 2 of `x optimize`, and the grid of choice 8, which set b = a): c/a of a hexagonal or
/// rhombohedral lattice, or of a tetragonal one (P, B or F with right angles and c different from a; a
/// primitive cell may have any angle between a and b).
/// With a and b different (choices 3 and 4, which keep the other ratio): c/a or b/a of a lattice of type P,
/// B, F, CXY, CYZ or CXZ, whatever its angles, which stay. Two lattice parameters that are equal and would
/// differ afterwards are refused: the struct file may have symmetry operations that exchange them.
/// `x optimize` tests none of this.
pub(crate) fn ratio_allowed(structure: &str, axis: Axis, grid: bool) -> Result<()> {
    lattice(structure)?;
    let [a, b, c, alpha, beta, gamma] = fourth_line(structure)?;
    let kind = lattice_type(structure);
    let (option, label) = (axis.option(), axis.label());
    let refused = |why: &str| Err(Error::Invalid(format!("{option}: {why}")));
    if !equal(a, b) {
        if grid {
            return refused(
                "a and b differ: volume and c/a together are varied with b = a, for hexagonal, rhombohedral \
                 and tetragonal lattices only",
            );
        }
        if !matches!(kind.as_str(), "P" | "B" | "F" | "CXY" | "CYZ" | "CXZ") {
            return refused(&format!(
                "a and b differ in a lattice of type {kind}, which needs a = b"
            ));
        }
        let kept = match axis {
            // c changes against a and b
            Axis::C => vec![(a, c, "a = c"), (b, c, "b = c")],
            // b changes against a and c, and a = b is excluded already
            Axis::B => vec![(b, c, "b = c")],
        };
        if let Some((_, _, which)) = kept.iter().find(|(x, y, _)| equal(*x, *y)) {
            return refused(&format!(
                "{which} in the struct file, and another {label} would end that: its symmetry operations may \
                 exchange the two axes, and the changed cell would be calculated wrongly"
            ));
        }
        return Ok(());
    }
    if axis == Axis::B {
        return refused(
            "a = b in the struct file, and another b/a would end that: its symmetry operations may exchange \
             the two axes (hexagonal, rhombohedral and tetragonal lattices have c/a to vary, with -coa)",
        );
    }
    let only = "; with a = b the ratio c/a is varied for hexagonal, rhombohedral and tetragonal lattices";
    match kind.as_str() {
        "H" | "R" => {}
        "P" | "B" | "F" => {
            // an angle left blank or zero is 90 degrees, as the programs read it
            let right = |angle: f64| angle == 0.0 || (angle - 90.0).abs() < 1e-6;
            // a primitive cell with a = b and c at right angles to both may have any angle in the plane (a
            // hexagonal cell given as P has 120 degrees)
            let in_plane = right(gamma) || kind == "P";
            if !(right(alpha) && right(beta) && in_plane) {
                return refused(&format!("the lattice is not tetragonal (a = b and right angles){only}"));
            }
            if equal(a, c) && right(gamma) {
                return refused(
                    "a = b = c: with the symmetry operations of a cubic lattice in the struct file another \
                     ratio would be calculated wrongly",
                );
            }
        }
        other => return refused(&format!("the lattice type is {other}{only}")),
    }
    Ok(())
}

/// The ratio of a struct file that a series changes, as `x optimize` holds it: in single precision.
pub(crate) fn ratio(structure: &str, axis: Axis) -> Result<f64> {
    let [a, b, c] = lattice(structure)?;
    Ok(f64::from(match axis {
        Axis::C => (c / a) as f32,
        Axis::B => (b / a) as f32,
    }))
}

/// The lattice parameters with a ratio changed by `change` per cent at constant volume, as `x optimize`
/// makes them: c/a with b = a if a and b are the same (choice 2), else c/a at the b/a given (choice 3) or
/// b/a at the c/a given (choice 4).
///
/// The original holds the product `a*b*c` and the ratios `c/a` and `b/a` in single precision (they are not
/// declared) and takes the cube root with the exponent `1./3.` of single precision. That is kept, so the
/// files are the same: at a change of zero the lattice parameters are those given to seven digits, not to
/// all.
pub(crate) fn ratio_lattice([a, b, c]: [f64; 3], axis: Axis, change: f64) -> [f64; 3] {
    let product = f64::from((a * b * c) as f32);
    let of_c = f64::from((c / a) as f32);
    let factor = 1.0 + change / 100.0;
    let third = f64::from(1.0_f32 / 3.0_f32);
    if axis == Axis::C && equal(a, b) {
        let new = factor * of_c;
        let a = (product / new).powf(third);
        return [a, a, a * new];
    }
    let of_b = f64::from((b / a) as f32);
    match axis {
        Axis::C => {
            let a = (product / (factor * of_c) / of_b).powf(third);
            [a, a * of_b, a * factor * of_c]
        }
        Axis::B => {
            let a = (product / (factor * of_b) / of_c).powf(third);
            [a, a * factor * of_b, a * of_c]
        }
    }
}

/// What a series of ratios keeps beside the volume: `b = a` (choice 2 of `x optimize`) or the other ratio
/// (choices 3 and 4).
pub(crate) fn kept([a, b, _]: [f64; 3], axis: Axis) -> &'static str {
    if axis == Axis::C && equal(a, b) {
        "b = a"
    } else {
        axis.other()
    }
}

/// The struct file with a ratio changed by `change` per cent, as `x optimize` (choices 2 to 4) writes it.
pub(crate) fn shaped(structure: &str, axis: Axis, change: f64) -> Result<String> {
    let numbers = fourth_line(structure)?;
    let new = ratio_lattice(lattice(structure)?, axis, change);
    with_fourth_line(structure, [new[0], new[1], new[2], numbers[3], numbers[4], numbers[5]])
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
    for value in numbers.iter_mut().take(3) {
        *value *= factor;
    }
    with_fourth_line(structure, numbers)
}

/// A struct file with other numbers in its fourth line (`6F10.6`), every other line as it is (79 columns).
fn with_fourth_line(structure: &str, numbers: [f64; 6]) -> Result<String> {
    let fourth: String = numbers.iter().map(|value| fixed_or_stars(*value, 10, 6)).collect();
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
    let numbers = |option: &str, list: &str| -> Result<Vec<f64>> {
        list.split(',')
            .map(|w| {
                w.trim()
                    .parse::<f64>()
                    .ok()
                    .filter(|p| p.is_finite() && p.abs() <= LARGEST)
            })
            .collect::<Option<_>>()
            .ok_or_else(|| {
                Error::Invalid(format!(
                    "{option}: changes in per cent between -{LARGEST} and {LARGEST}, separated by commas"
                ))
            })
    };
    let mut axis = Axis::C;
    let (vary, changes) = match options {
        ["-volumes", list] => (Vary::Volume, numbers("-volumes", list)?),
        ["-coa", list] => (Vary::Ratio, numbers("-coa", list)?),
        ["-boa", list] => {
            axis = Axis::B;
            (Vary::Ratio, numbers("-boa", list)?)
        }
        ["-volumes", volumes, "-coa", ratios] | ["-coa", ratios, "-volumes", volumes] => {
            let (volumes, ratios) = (numbers("-volumes", volumes)?, numbers("-coa", ratios)?);
            let (initial, made) = template(case, false)?;
            if made {
                println!("{case}_initial.struct made from {case}.struct; it is the template from now on, unless it is removed");
            } else {
                println!("using {case}_initial.struct as template");
            }
            ratio_allowed(&initial, Axis::C, true)?;
            for v in &volumes {
                for r in &ratios {
                    let file = format!("{}.struct", grid_name(case, *v, *r));
                    wienx_core::files::write(&file, bytewise(&on_grid(&initial, *v, *r)?))?;
                    println!("{file}");
                }
            }
            return Ok(true);
        }
        _ => {
            return Err(Error::Invalid(
                "optimize needs -volumes P1,P2,... (changes of the volume in per cent), -coa Q1,Q2,... or -boa \
                 Q1,Q2,... (changes of c/a or of b/a at constant volume) or -volumes with -coa (every volume at \
                 every ratio); the other choices of x optimize (a and c, three and four parameters) are not \
                 available"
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
    if vary == Vary::Ratio {
        ratio_allowed(&initial, axis, false)?;
    }
    for change in changes {
        let (file, text) = match vary {
            Vary::Volume => (name(case, change), scaled(&initial, change)?),
            Vary::Ratio => (ratio_name(case, axis, change), shaped(&initial, axis, change)?),
            Vary::Both => unreachable!("written above"),
        };
        let file = format!("{file}.struct");
        wienx_core::files::write(&file, bytewise(&text))?;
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
            plane: None,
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

/// `wienx parabolfit CASE`: the harmonic surface of `eosfit6` (as `parabolfit_lapw -t 2` runs it) fitted to
/// the energies in `CASE.ene` (one per line, Ry) and the lattice parameters a and c in `CASE.latparam` (two
/// per line, bohr); printed and written to `CASE.outputvc`.
pub fn parabolfit(case: &str, options: &[&str]) -> Result<bool> {
    if !options.is_empty() {
        return Err(Error::Invalid(
            "parabolfit takes no options: it fits two lattice parameters (parabolfit_lapw -t 2); three and \
             four are not available"
                .into(),
        ));
    }
    let column = |file: &str| -> Result<Vec<Vec<f64>>> {
        wienx_core::files::read_to_string(file)?
            .lines()
            .filter(|l| !l.trim().is_empty())
            .map(|line| {
                line.split_whitespace()
                    .map(|w| {
                        w.parse::<f64>()
                            .map_err(|_| Error::Invalid(format!("{file}: {line:?} is not numbers")))
                    })
                    .collect()
            })
            .collect()
    };
    let (energies, lattice) = (column(&format!("{case}.ene"))?, column(&format!("{case}.latparam"))?);
    if energies.len() != lattice.len() || energies.iter().any(|e| e.len() != 1) || lattice.iter().any(|l| l.len() != 2)
    {
        return Err(Error::Invalid(format!(
            "{case}.ene holds one energy per line and {case}.latparam the lattice parameters a and c of the same \
             line: {} and {} lines",
            energies.len(),
            lattice.len()
        )));
    }
    // without a struct file beside them the points have no changes: the volume is a²c here
    let points: Vec<Point> = energies
        .iter()
        .zip(&lattice)
        .map(|(e, l)| Point {
            change: 0.0,
            volume: l[0] * l[0] * l[1],
            energy: e[0],
            plane: Some([0.0, l[0], l[1]]),
        })
        .collect();
    let fit = surface_fit(&points)?;
    let text = format!(
        "Parabolic equation of state: E = x1 + x2(a-x3)^2 + x4(c-x5)^2 + x6(a-x3)(c-x5)\n\
         Fitparameter are\n{:18.6}{:18.6}{:18.6}{:18.6}\n{:18.6}{:18.6}\n\
         eigenvalues{:12.3e}{:12.3e}\n                  Sigma:    {:14.8}\n",
        fit.energy,
        fit.curvatures[0],
        fit.a,
        fit.curvatures[1],
        fit.c,
        fit.curvatures[2],
        fit.eigenvalues[0],
        fit.eigenvalues[1],
        fit.sigma
    );
    wienx_core::files::write(format!("{case}.outputvc"), &text)?;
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

/// `case.outputcoa`: the fit of a series of ratios in words, with the table of the points.
/// `initial`: the lattice parameters of the template and its ratio c/a.
pub(crate) fn ratio_report(points: &[Point], fit: &shape::Fit, axis: Axis, initial: ([f64; 3], f64)) -> String {
    let (lattice, ratio) = initial;
    let label = axis.label();
    let kept = match kept(lattice, axis) {
        "b = a" => "constant volume".to_string(),
        other => format!("constant volume and {other}"),
    };
    let mut text = format!(
        "Energy against {label} at {kept}: polynomial of degree {} in the change x of {label} in per cent\n\
         (eplot_lapw -t {} of WIEN2k: degree 4){}\n\n\
         {label} of the structure given        {ratio:15.6}\n",
        fit.degree,
        axis.tag(),
        if fit.overdetermined {
            ""
        } else {
            "\nno more points than coefficients: the curve passes through every point"
        }
    );
    for (n, c) in fit.plain_coefficients().iter().enumerate() {
        text.push_str(&format!("a{} (Ry / %**{n})                    {c:24.12e}\n", n + 1));
    }
    match fit.minimum {
        Some((change, energy)) => {
            let l = ratio_lattice(lattice, axis, change);
            text.push_str(&format!(
                "\nminimum: change (%), {label}, E (Ry)  {change:15.4}{:15.6}{energy:18.6}\n\
                 a, b, c at the minimum (bohr)     {:15.6}{:15.6}{:15.6}\n\
                 minimum {} the ratios calculated\n",
                ratio * (1.0 + change / 100.0),
                l[0],
                l[1],
                l[2],
                if fit.bracketed { "within" } else { "OUTSIDE" }
            ));
        }
        None => text.push_str(
            "\nNO MINIMUM between the ratios calculated or within half their width beyond: the energies do not \
             curve upwards there\n",
        ),
    }
    text.push_str(&format!(
        "\n{:>12} {:>12} {:>13} {:>16} {:>14}\n",
        "change(%)", label, "vol", "energy", "de(fit)"
    ));
    let mut sorted = points.to_vec();
    sorted.sort_by(|a, b| a.change.total_cmp(&b.change));
    for p in &sorted {
        text.push_str(&format!(
            "{:12.2} {:12.6} {:13.4} {:16.6} {:14.6}\n",
            p.change,
            ratio * (1.0 + p.change / 100.0),
            p.volume,
            p.energy,
            fit.energy_at(p.change) - p.energy
        ));
    }
    text.push_str(&format!("{:>56} {:14.6}\n", "Sigma:", fit.residual));
    text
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
                    plane: None,
                }
            })
            .collect()
    }

    #[test]
    fn ratios_are_changed_at_constant_volume_for_the_lattices_that_have_one() {
        let hcp = "Mg\nH   LATTICE,NONEQUIV.ATOMS:  1194_P63/mmc\nMODE OF CALC=RELA unit=bohr\n  \
                   6.065800  6.065800  9.848300 90.000000 90.000000120.000000\nATOM   1: X=0.33333333\n";
        assert!(ratio_allowed(hcp, Axis::C, false).is_ok());
        assert_eq!(ratio_name("mg", Axis::C, -2.0), "mg_coa___-2.00");
        let [a, b, c] = lattice(&shaped(hcp, Axis::C, 4.0).unwrap()).unwrap();
        assert!(a == b && (c / a / (9.8483 / 6.0658) - 1.04).abs() < 1e-6);
        assert!((a * b * c / (6.0658 * 6.0658 * 9.8483) - 1.0).abs() < 1e-6);
        // every other line as it is, the angles too
        let made = shaped(hcp, Axis::C, 4.0).unwrap();
        assert!(made.lines().nth(3).unwrap().ends_with(" 90.000000 90.000000120.000000"));
        assert_eq!(made.lines().next().unwrap().trim_end(), "Mg");
        // a cubic lattice, an orthorhombic one and a centred lattice of another kind are refused
        assert!(ratio_allowed(SI, Axis::C, false)
            .unwrap_err()
            .to_string()
            .contains("a = b = c"));
        let other = |kind: &str, fourth: &str| format!("t\n{kind:<4}LATTICE\nMODE\n{fourth}\nATOM\n");
        let tetragonal = " 10.000000 10.000000 12.000000 90.000000 90.000000 90.000000";
        assert!(ratio_allowed(&other("B", tetragonal), Axis::C, false).is_ok());
        assert!(ratio_allowed(&other("CXY", tetragonal), Axis::C, false).is_err());
        let hexagonal_as_p = " 10.000000 10.000000 12.000000 90.000000 90.000000120.000000";
        assert!(ratio_allowed(&other("P", hexagonal_as_p), Axis::C, false).is_ok());
        // a and b different: c/a at the b/a given, or b/a at the c/a given (choices 3 and 4 of x optimize)
        let orthorhombic = other("CXY", " 10.000000 11.000000 12.000000 90.000000 90.000000 90.000000");
        for axis in [Axis::C, Axis::B] {
            assert!(ratio_allowed(&orthorhombic, axis, false).is_ok());
            // the grid sets b = a
            assert!(ratio_allowed(&orthorhombic, axis, true)
                .unwrap_err()
                .to_string()
                .contains("a and b differ"));
            let [a, b, c] = lattice(&orthorhombic).unwrap();
            let [x, y, z] = ratio_lattice([a, b, c], axis, 5.0);
            // the volume stays, the ratio asked for grows by 5 per cent, the other ratio stays
            assert!((x * y * z / (a * b * c) - 1.0).abs() < 1e-6);
            let (changed, kept) = match axis {
                Axis::C => ((z / x) / (c / a), (y / x) / (b / a)),
                Axis::B => ((y / x) / (b / a), (z / x) / (c / a)),
            };
            assert!(
                (changed - 1.05).abs() < 1e-6 && (kept - 1.0).abs() < 1e-6,
                "{changed} {kept}"
            );
        }
        assert_eq!(ratio_name("case", Axis::B, 2.5), "case_boa____2.50");
        // two equal lattice parameters that would differ afterwards: refused, whichever ratio
        let two_equal = other("P", " 10.000000 12.000000 12.000000 90.000000 90.000000 90.000000");
        assert!(ratio_allowed(&two_equal, Axis::C, false)
            .unwrap_err()
            .to_string()
            .contains("b = c"));
        assert!(ratio_allowed(&two_equal, Axis::B, false)
            .unwrap_err()
            .to_string()
            .contains("b = c"));
        assert!(ratio_allowed(&other("P", tetragonal), Axis::B, false)
            .unwrap_err()
            .to_string()
            .contains("a = b"));
        // a = c stays a = c when b/a changes at the c/a given
        let a_is_c = other("P", " 10.000000 12.000000 10.000000 90.000000 90.000000 90.000000");
        assert!(ratio_allowed(&a_is_c, Axis::B, false).is_ok());
        assert!(ratio_allowed(&a_is_c, Axis::C, false)
            .unwrap_err()
            .to_string()
            .contains("a = c"));
        // a hexagonal lattice needs a = b
        assert!(ratio_allowed(
            &other("H", " 10.000000 11.000000 12.000000 90.000000 90.000000120.000000"),
            Axis::C,
            false
        )
        .is_err());
        // the series: at least three ratios, its own tolerance, the minimum of the polynomial next
        assert!(Series::of_ratio(Axis::C, "-2,2", None, None).is_err());
        let series = Series::of_ratio(Axis::C, "-4,-2,0,2,4", None, None).unwrap();
        let energy = |x: f64| -400.0 + 3e-5 * (x - 1.27) * (x - 1.27);
        let mut done: Vec<Point> = Vec::new();
        for expected in [-4.0, -2.0, 0.0, 2.0, 4.0, 1.27] {
            assert_eq!(series.next(&done).unwrap(), Some(expected));
            done.push(Point {
                change: expected,
                volume: 313.8,
                energy: energy(expected),
                plane: None,
            });
        }
        assert_eq!(series.next(&done).unwrap(), None);
        let fit = ratio_fit(&done).unwrap();
        assert!(series.ratio_settled(&done, &fit));
        let text = ratio_report(
            &done,
            &fit,
            Axis::C,
            ([6.0658, 6.0658, 9.8483], ratio(hcp, Axis::C).unwrap()),
        );
        assert!(
            text.contains("minimum within the ratios calculated") && text.contains("1.2700"),
            "{text}"
        );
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
