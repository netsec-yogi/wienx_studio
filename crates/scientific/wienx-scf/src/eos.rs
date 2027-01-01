//! Equation of state: total energy against volume, fitted with the Birch-Murnaghan form.
//!
//! Third order (F. Birch, Phys. Rev. 71, 809 (1947)):
//!
//! ```text
//! E(V) = E0 + 9/16 B0 V0 [ (eta^2 - 1)^3 B0' + (eta^2 - 1)^2 (6 - 4 eta^2) ],   eta = (V0/V)^(1/3)
//! P(V) = 3/2 B0 (eta^7 - eta^5) (1 + 3/4 (B0' - 4) (eta^2 - 1))
//! ```
//!
//! Second order: the same with `B0' = 4`. With `x = V^(-2/3)` the third-order form is a polynomial of degree
//! three in `x` and the second-order form one of degree two, so the fit is a linear least-squares problem
//! with one solution; `eosfit` of WIEN2k minimises the same sum of squares by iteration (`lmdif`) from a
//! starting guess. From the polynomial, with `y = x/x0 - 1` at its minimum `x0`:
//! `B0 = 4/9 E_yy / V0` and `B0' = 4 + 2/3 E_yyy / E_yy`.
//!
//! Units: energies in Ry, volumes in bohr³, the bulk modulus in GPa. One Ry/bohr³ is 14710.5 GPa (CODATA
//! 2018: 2.179 872 361 1e-18 J / (0.529 177 210 903e-10 m)³). `eosfit` of WIEN2k uses 14703.6, so its bulk
//! moduli are those of this module times 14703.6/14710.5 (0.05 % smaller); the other three parameters do not
//! depend on the constant.

use wienx_core::{Error, Result};

/// GPa in one Ry/bohr³.
pub const GPA_PER_RY_BOHR3: f64 = 14_710.507_6;

/// The order of the Birch-Murnaghan form.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Order {
    /// `B0'` fixed at 4; at least three points.
    Second,
    /// `B0'` fitted; at least four points.
    Third,
}

/// A fitted equation of state.
#[derive(Clone, Debug, PartialEq)]
pub struct Fit {
    /// Order of the form.
    pub order: Order,
    /// Volume at the minimum, bohr³.
    pub volume: f64,
    /// Energy at the minimum, Ry.
    pub energy: f64,
    /// Bulk modulus at the minimum, GPa.
    pub bulk_modulus: f64,
    /// Its derivative with respect to pressure; 4 for the second order.
    pub derivative: f64,
    /// Root of the mean of the squared differences between the points and the curve, Ry.
    pub residual: f64,
    /// The largest difference between a point and the curve, Ry.
    pub largest: f64,
    /// True if the minimum lies between the smallest and the largest volume of the points.
    pub bracketed: bool,
}

impl Fit {
    /// The energy of the curve at a volume, Ry.
    #[must_use]
    pub fn energy_at(&self, volume: f64) -> f64 {
        let eta2 = (self.volume / volume).powf(2.0 / 3.0);
        let b = self.bulk_modulus / GPA_PER_RY_BOHR3;
        self.energy
            + 9.0 / 16.0
                * b
                * self.volume
                * ((eta2 - 1.0).powi(3) * self.derivative + (eta2 - 1.0).powi(2) * (6.0 - 4.0 * eta2))
    }

    /// The pressure of the curve at a volume, GPa.
    #[must_use]
    pub fn pressure_at(&self, volume: f64) -> f64 {
        let eta = (self.volume / volume).cbrt();
        1.5 * self.bulk_modulus
            * (eta.powi(7) - eta.powi(5))
            * (1.0 + 0.75 * (self.derivative - 4.0) * (eta * eta - 1.0))
    }
}

/// Linear least squares: the coefficients `c` that make `sum_k c_k rows[i][k]` closest to `e[i]`, from the
/// normal equations by Gaussian elimination with pivoting. For a handful of unknowns in scaled variables.
pub(crate) fn least_squares(rows: &[Vec<f64>], e: &[f64]) -> Option<Vec<f64>> {
    let n = rows.first()?.len();
    let mut a = vec![vec![0.0_f64; n + 1]; n];
    for (row, ei) in rows.iter().zip(e) {
        for i in 0..n {
            for j in 0..n {
                a[i][j] += row[i] * row[j];
            }
            a[i][n] += row[i] * ei;
        }
    }
    let scale = a
        .iter()
        .map(|row| row[..n].iter().fold(0.0_f64, |m, v| m.max(v.abs())))
        .fold(0.0, f64::max);
    for column in 0..n {
        let pivot = (column..n).max_by(|i, j| a[*i][column].abs().total_cmp(&a[*j][column].abs()))?;
        if a[pivot][column].abs() <= 1e-12 * scale {
            return None;
        }
        a.swap(column, pivot);
        for row in 0..n {
            if row != column {
                let factor = a[row][column] / a[column][column];
                for k in column..=n {
                    let upper = a[column][k];
                    a[row][k] -= factor * upper;
                }
            }
        }
    }
    Some((0..n).map(|i| a[i][n] / a[i][i]).collect())
}

/// A polynomial fit of degree `degree` to the points `(t, e)`: the coefficients from the constant on.
pub(crate) fn polynomial(t: &[f64], e: &[f64], degree: usize) -> Option<Vec<f64>> {
    let rows: Vec<Vec<f64>> = t
        .iter()
        .map(|ti| (0..=degree).map(|k| ti.powi(k as i32)).collect())
        .collect();
    least_squares(&rows, e)
}

/// Fits the Birch-Murnaghan form to points `(volume in bohr³, energy in Ry)`.
///
/// # Errors
/// If there are fewer different volumes than the order needs (three for the second, four for the third), a
/// value is not a positive finite volume or a finite energy, or the fitted curve has no minimum (the energies
/// do not curve upwards: the range of volumes misses the minimum by far, or the energies are not converged).
pub fn fit(points: &[(f64, f64)], order: Order) -> Result<Fit> {
    let degree = match order {
        Order::Second => 2,
        Order::Third => 3,
    };
    if points
        .iter()
        .any(|(v, e)| !(v.is_finite() && *v > 0.0 && e.is_finite()))
    {
        return Err(Error::Invalid(
            "equation of state: volumes must be positive and energies finite".into(),
        ));
    }
    let mut volumes: Vec<f64> = points.iter().map(|p| p.0).collect();
    volumes.sort_by(f64::total_cmp);
    let different = 1 + volumes.windows(2).filter(|w| w[1] - w[0] > 1e-9 * w[1]).count();
    if points.is_empty() || different <= degree {
        return Err(Error::Invalid(format!(
            "equation of state: the Birch-Murnaghan form of order {degree} needs at least {} different volumes, got {}",
            degree + 1,
            if points.is_empty() { 0 } else { different }
        )));
    }
    let (smallest, largest) = (volumes[0], volumes[volumes.len() - 1]);
    // x = V^(-2/3), measured from the middle of its range in units of that middle; energies from their mean
    let x: Vec<f64> = points.iter().map(|p| p.0.powf(-2.0 / 3.0)).collect();
    let middle = 0.5 * (smallest.powf(-2.0 / 3.0) + largest.powf(-2.0 / 3.0));
    let mean = points.iter().map(|p| p.1).sum::<f64>() / points.len() as f64;
    let t: Vec<f64> = x.iter().map(|xi| xi / middle - 1.0).collect();
    let e: Vec<f64> = points.iter().map(|p| p.1 - mean).collect();
    let no_minimum = || {
        Error::Invalid(
            "equation of state: the energies have no minimum that the Birch-Murnaghan form can describe; check \
             that every calculation converged and that the volumes lie around the minimum"
                .into(),
        )
    };
    let c = polynomial(&t, &e, degree).ok_or_else(no_minimum)?;
    let (c1, c2, c3) = (c[1], c[2], c.get(3).copied().unwrap_or(0.0));
    // the stationary point with positive curvature
    let t0 = if c3.abs() < 1e-14 * c2.abs().max(1e-300) {
        if c2 <= 0.0 {
            return Err(no_minimum());
        }
        -c1 / (2.0 * c2)
    } else {
        let discriminant = c2 * c2 - 3.0 * c3 * c1;
        if discriminant <= 0.0 {
            return Err(no_minimum());
        }
        // of the two roots of c1 + 2 c2 t + 3 c3 t^2 the one where 2 c2 + 6 c3 t = +2 sqrt(discriminant),
        // written so that nothing cancels
        let root = discriminant.sqrt();
        if c2 >= 0.0 {
            -c1 / (c2 + root)
        } else {
            (root - c2) / (3.0 * c3)
        }
    };
    let x0 = middle * (1.0 + t0);
    if !(x0.is_finite() && x0 > 0.0) {
        return Err(no_minimum());
    }
    let volume = x0.powf(-1.5);
    // derivatives with respect to y = x/x0 - 1 = (t - t0)/(1 + t0)
    let scale = 1.0 + t0;
    let second = (2.0 * c2 + 6.0 * c3 * t0) * scale * scale;
    let third = 6.0 * c3 * scale * scale * scale;
    if second.is_nan() || second <= 0.0 {
        return Err(no_minimum());
    }
    let mut out = Fit {
        order,
        volume,
        energy: mean + c[0] + c1 * t0 + c2 * t0 * t0 + c3 * t0 * t0 * t0,
        bulk_modulus: 4.0 / 9.0 * second / volume * GPA_PER_RY_BOHR3,
        derivative: match order {
            Order::Second => 4.0,
            Order::Third => 4.0 + 2.0 / 3.0 * third / second,
        },
        residual: 0.0,
        largest: 0.0,
        bracketed: volume >= smallest && volume <= largest,
    };
    let differences: Vec<f64> = points.iter().map(|(v, e)| out.energy_at(*v) - e).collect();
    out.residual = (differences.iter().map(|d| d * d).sum::<f64>() / differences.len() as f64).sqrt();
    out.largest = differences.iter().fold(0.0_f64, |m, d| m.max(d.abs()));
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn curve(order: Order, derivative: f64) -> Fit {
        Fit {
            order,
            volume: 270.0,
            energy: -1160.123456,
            bulk_modulus: 88.5,
            derivative,
            residual: 0.0,
            largest: 0.0,
            bracketed: true,
        }
    }

    fn sample(of: &Fit, percent: &[f64]) -> Vec<(f64, f64)> {
        percent
            .iter()
            .map(|p| {
                let v = of.volume * (1.0 + p / 100.0);
                (v, of.energy_at(v))
            })
            .collect()
    }

    #[test]
    fn the_parameters_of_a_curve_are_recovered() {
        for (order, derivative) in [(Order::Third, 4.3), (Order::Third, 2.9), (Order::Second, 4.0)] {
            let exact = curve(order, derivative);
            // volumes that are not centred on the minimum
            let found = fit(&sample(&exact, &[-9.0, -6.0, -3.0, 0.5, 3.0, 6.0, 12.0]), order).unwrap();
            assert!((found.volume - exact.volume).abs() < 1e-8, "{found:?}");
            assert!((found.energy - exact.energy).abs() < 1e-11, "{found:?}");
            assert!((found.bulk_modulus - exact.bulk_modulus).abs() < 1e-6, "{found:?}");
            assert!((found.derivative - exact.derivative).abs() < 1e-6, "{found:?}");
            assert!(
                found.residual < 1e-11 && found.largest < 1e-11 && found.bracketed,
                "{found:?}"
            );
        }
        // the smallest number of points
        let exact = curve(Order::Third, 4.3);
        assert!(
            (fit(&sample(&exact, &[-6.0, -2.0, 2.0, 6.0]), Order::Third)
                .unwrap()
                .volume
                - 270.0)
                .abs()
                < 1e-7
        );
        assert!(
            (fit(&sample(&curve(Order::Second, 4.0), &[-4.0, 0.0, 4.0]), Order::Second)
                .unwrap()
                .volume
                - 270.0)
                .abs()
                < 1e-7
        );
    }

    #[test]
    fn pressure_is_the_slope_of_the_energy() {
        let c = curve(Order::Third, 4.6);
        assert!(c.pressure_at(c.volume).abs() < 1e-12);
        for v in [240.0, 262.0, 281.0, 300.0] {
            let h = 1e-3;
            let slope = (c.energy_at(v + h) - c.energy_at(v - h)) / (2.0 * h);
            assert!((c.pressure_at(v) + slope * GPA_PER_RY_BOHR3).abs() < 1e-5, "{v}");
        }
        // the bulk modulus is -V dP/dV at the minimum
        let h = 1e-3;
        let b = -c.volume * (c.pressure_at(c.volume + h) - c.pressure_at(c.volume - h)) / (2.0 * h);
        assert!((b - c.bulk_modulus).abs() < 1e-5);
    }

    #[test]
    fn noise_shows_in_the_residual_and_a_minimum_outside_is_reported() {
        let exact = curve(Order::Third, 4.3);
        let mut points = sample(&exact, &[-8.0, -4.0, 0.0, 4.0, 8.0]);
        for (n, p) in points.iter_mut().enumerate() {
            p.1 += if n % 2 == 0 { 2e-5 } else { -2e-5 };
        }
        let found = fit(&points, Order::Third).unwrap();
        assert!(found.residual > 5e-6 && found.residual < 3e-5, "{found:?}");
        assert!((found.volume - 270.0).abs() < 0.5);
        // all volumes above the minimum: the fit extrapolates and says so
        let outside = fit(&sample(&exact, &[3.0, 5.0, 7.0, 9.0, 11.0]), Order::Third).unwrap();
        assert!(!outside.bracketed);
        assert!((outside.volume - 270.0).abs() < 1e-5);
    }

    #[test]
    fn what_cannot_be_fitted_is_refused() {
        let exact = curve(Order::Third, 4.3);
        assert!(fit(&sample(&exact, &[-4.0, 0.0, 4.0]), Order::Third).is_err());
        assert!(fit(&sample(&exact, &[-4.0, 4.0]), Order::Second).is_err());
        assert!(fit(&[], Order::Second).is_err());
        // the same volume several times does not count as several
        assert!(fit(&sample(&exact, &[-4.0, 0.0, 0.0, 0.0, 4.0]), Order::Third).is_err());
        assert!(fit(&[(100.0, 1.0), (-110.0, 0.9), (120.0, 1.0)], Order::Second).is_err());
        assert!(fit(&[(100.0, 1.0), (110.0, f64::NAN), (120.0, 1.0)], Order::Second).is_err());
        // energies that curve downwards have no minimum
        assert!(fit(&[(100.0, 0.0), (110.0, 0.1), (120.0, 0.0)], Order::Second).is_err());
    }
}
