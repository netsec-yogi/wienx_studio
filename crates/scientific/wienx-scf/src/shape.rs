//! Total energy against the change of a ratio of lattice parameters (c/a at constant volume), fitted with a
//! polynomial.
//!
//! WIEN2k does this in `eplot_lapw -t coa`: gnuplot fits `a1 + a2 x + a3 x² + a4 x³ + a5 x⁴` to the energies
//! against the change `x` of the ratio in per cent and draws both; the minimum is read off the drawing. The
//! fit is a linear least-squares problem with one solution, which is found here directly (the iteration of
//! gnuplot from its starting values ends at the same one). With fewer than five points the degree is the
//! number of points less one, where the original has more parameters than points. The minimum is the lowest
//! stationary point of the polynomial with the energy curving upwards, looked for between the smallest and
//! the largest change and half that width beyond: a polynomial says nothing further out.
//!
//! Units: changes in per cent, energies in Ry.

use wienx_core::{Error, Result};

/// The highest degree, that of the original.
pub const HIGHEST: usize = 4;

/// A fitted polynomial.
#[derive(Clone, Debug, PartialEq)]
pub struct Fit {
    /// Degree of the polynomial.
    pub degree: usize,
    /// Coefficients from the constant on, of `t = (change - centre) / half_width`, for the energy less `mean`.
    coefficients: Vec<f64>,
    centre: f64,
    half_width: f64,
    mean: f64,
    /// Change at the minimum (per cent) and the energy there (Ry); none if the curve has no minimum within
    /// the changes and half their width beyond.
    pub minimum: Option<(f64, f64)>,
    /// True if the minimum lies between the smallest and the largest change of the points.
    pub bracketed: bool,
    /// Root of the mean of the squared differences between the points and the curve, Ry. Zero when there
    /// are no more points than coefficients: the curve then passes through every point.
    pub residual: f64,
    /// The largest difference between a point and the curve, Ry.
    pub largest: f64,
    /// True if there are more points than coefficients, so that the differences say something.
    pub overdetermined: bool,
}

impl Fit {
    fn scaled(&self, change: f64) -> f64 {
        (change - self.centre) / self.half_width
    }

    /// The energy of the curve at a change, Ry.
    #[must_use]
    pub fn energy_at(&self, change: f64) -> f64 {
        let t = self.scaled(change);
        self.mean + self.coefficients.iter().rev().fold(0.0, |sum, c| sum * t + c)
    }

    /// The slope of the curve at a change, Ry per per cent.
    #[must_use]
    pub fn slope_at(&self, change: f64) -> f64 {
        let t = self.scaled(change);
        let slope = self
            .coefficients
            .iter()
            .enumerate()
            .skip(1)
            .rev()
            .fold(0.0, |sum, (k, c)| sum * t + k as f64 * c);
        slope / self.half_width
    }

    /// The coefficients of the powers of the change itself, from the constant on, as the original prints
    /// them (`a1` to `a5`): the energy in Ry is their polynomial in the change in per cent.
    #[must_use]
    pub fn plain_coefficients(&self) -> Vec<f64> {
        // expand sum c_k ((x - centre)/half_width)^k
        let mut out = vec![0.0; self.coefficients.len()];
        for (k, c) in self.coefficients.iter().enumerate() {
            // (x - centre)^k = sum_j binomial(k, j) x^j (-centre)^(k-j)
            let mut binomial = 1.0;
            for (j, slot) in out.iter_mut().enumerate().take(k + 1) {
                *slot += c / self.half_width.powi(k as i32) * binomial * (-self.centre).powi((k - j) as i32);
                binomial = binomial * (k - j) as f64 / (j + 1) as f64;
            }
        }
        out[0] += self.mean;
        out
    }
}

/// Fits a polynomial to points `(change in per cent, energy in Ry)`: of degree four, or of the number of
/// different changes less one if that is smaller.
///
/// # Errors
/// If there are fewer than three different changes or a value is not finite.
pub fn fit(points: &[(f64, f64)]) -> Result<Fit> {
    if points.iter().any(|(x, e)| !(x.is_finite() && e.is_finite())) {
        return Err(Error::Invalid(
            "fit of the ratio: changes and energies must be finite".into(),
        ));
    }
    let mut changes: Vec<f64> = points.iter().map(|p| p.0).collect();
    changes.sort_by(f64::total_cmp);
    let different = if changes.is_empty() {
        0
    } else {
        1 + changes.windows(2).filter(|w| w[1] - w[0] > 1e-9).count()
    };
    if different < 3 {
        return Err(Error::Invalid(format!(
            "fit of the ratio: at least three different changes are needed, got {different}"
        )));
    }
    let (low, high) = (changes[0], changes[changes.len() - 1]);
    let degree = HIGHEST.min(different - 1);
    let (centre, half_width) = (0.5 * (low + high), 0.5 * (high - low));
    let mean = points.iter().map(|p| p.1).sum::<f64>() / points.len() as f64;
    let t: Vec<f64> = points.iter().map(|p| (p.0 - centre) / half_width).collect();
    let e: Vec<f64> = points.iter().map(|p| p.1 - mean).collect();
    let coefficients = crate::eos::polynomial(&t, &e, degree)
        .ok_or_else(|| Error::Invalid("fit of the ratio: the changes do not determine a polynomial".into()))?;
    let mut out = Fit {
        degree,
        coefficients,
        centre,
        half_width,
        mean,
        minimum: None,
        bracketed: false,
        residual: 0.0,
        largest: 0.0,
        overdetermined: different > degree + 1,
    };
    // stationary points where the slope turns from falling to rising, on a fine grid and then by bisection
    let reach = half_width;
    let (from, to) = (low - reach, high + reach);
    let steps = 4000;
    let at = |n: usize| from + (to - from) * n as f64 / steps as f64;
    let mut best: Option<(f64, f64)> = None;
    for n in 0..steps {
        let (mut a, mut b) = (at(n), at(n + 1));
        if !(out.slope_at(a) < 0.0 && out.slope_at(b) >= 0.0) {
            continue;
        }
        for _ in 0..80 {
            let middle = 0.5 * (a + b);
            if out.slope_at(middle) < 0.0 {
                a = middle;
            } else {
                b = middle;
            }
        }
        let change = 0.5 * (a + b);
        let energy = out.energy_at(change);
        if best.is_none_or(|(_, lowest)| energy < lowest) {
            best = Some((change, energy));
        }
    }
    out.minimum = best;
    out.bracketed = best.is_some_and(|(change, _)| change >= low && change <= high);
    let differences: Vec<f64> = points.iter().map(|(x, e)| out.energy_at(*x) - e).collect();
    out.residual = (differences.iter().map(|d| d * d).sum::<f64>() / differences.len() as f64).sqrt();
    out.largest = differences.iter().fold(0.0_f64, |m, d| m.max(d.abs()));
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A curve like that of an hcp metal: minimum 1.3 per cent above the ratio given, 0.2 mRy deep at 4 per
    /// cent, a little skew.
    fn energy(x: f64) -> f64 {
        let d = x - 1.3;
        -400.123_456 + 2.6e-5 * d * d - 1.1e-6 * d * d * d + 4.0e-8 * d * d * d * d
    }

    #[test]
    fn a_quartic_is_found_again_with_its_minimum() {
        let points: Vec<(f64, f64)> = [-4.0, -2.0, 0.0, 2.0, 4.0, 6.0]
            .iter()
            .map(|x| (*x, energy(*x)))
            .collect();
        let fit = fit(&points).unwrap();
        assert_eq!(fit.degree, 4);
        assert!(fit.overdetermined && fit.bracketed);
        let (change, lowest) = fit.minimum.unwrap();
        assert!((change - 1.3).abs() < 1e-6, "{change}");
        assert!((lowest + 400.123_456).abs() < 1e-11);
        assert!(fit.residual < 1e-11 && fit.largest < 1e-11);
        assert!((fit.energy_at(3.0) - energy(3.0)).abs() < 1e-11);
        // the coefficients of the powers of the change give the same curve
        let plain = fit.plain_coefficients();
        let by_powers = plain.iter().rev().fold(0.0, |sum, c| sum * 3.0 + c);
        assert!((by_powers - energy(3.0)).abs() < 1e-9);
    }

    #[test]
    fn few_points_give_a_lower_degree_and_a_minimum_outside_is_named() {
        // three points: a parabola through them
        let points: Vec<(f64, f64)> = [-2.0, 0.0, 2.0].iter().map(|x| (*x, energy(*x))).collect();
        let parabola = fit(&points).unwrap();
        assert_eq!(parabola.degree, 2);
        assert!(!parabola.overdetermined && parabola.residual < 1e-11);
        assert!((parabola.minimum.unwrap().0 - 1.3).abs() < 0.1);
        // points on one side of the minimum: found beyond the edge, and said so
        let points: Vec<(f64, f64)> = [-6.0, -4.0, -2.0, 0.0].iter().map(|x| (*x, energy(*x))).collect();
        let outside = fit(&points).unwrap();
        assert!(!outside.bracketed);
        assert!(outside.minimum.is_some_and(|(change, _)| change > 0.0 && change <= 3.0));
        // energies that only fall: no minimum
        let falling: Vec<(f64, f64)> = [-2.0, 0.0, 2.0, 4.0].iter().map(|x| (*x, -0.001 * x)).collect();
        assert_eq!(fit(&falling).unwrap().minimum, None);
        // too few, or the same change twice
        assert!(fit(&[(0.0, 1.0), (1.0, 2.0)]).is_err());
        assert!(fit(&[(0.0, 1.0), (0.0, 1.0), (1.0, 2.0)]).is_err());
    }
}
