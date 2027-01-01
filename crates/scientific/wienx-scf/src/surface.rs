//! Total energy against two lattice parameters, fitted with a harmonic form.
//!
//! WIEN2k does this with `parabolfit_lapw -t 2` and the program `eosfit6`: for a tetragonal or hexagonal
//! cell with the lattice parameters `a` (= `b`) and `c`,
//!
//! ```text
//! E(a, c) = x1 + x2 (a - x3)^2 + x4 (c - x5)^2 + x6 (a - x3)(c - x5)
//! ```
//!
//! is fitted to the energies by an iteration within bounds (`dn2fb` of PORT, the minimum at most 4 % from
//! the point of lowest energy). The form is a general polynomial of degree two in `a` and `c`, so the fit is
//! a linear least-squares problem with one solution, found here directly; `x3`, `x5` and `x1` follow from it
//! as the stationary point and its energy. It is a minimum if both eigenvalues of the matrix
//! `[[x2, x6/2], [x6/2, x4]]` are positive, which the original prints and warns about.
//!
//! As the original says of its fit: it is harmonic only, without odd or higher terms, and describes the
//! energies well only in a narrow range around the minimum.
//!
//! Units: lattice parameters in bohr, energies in Ry.

use wienx_core::{Error, Result};

/// A fitted harmonic surface.
#[derive(Clone, Debug, PartialEq)]
pub struct Fit {
    /// `x1`: the energy at the stationary point, Ry.
    pub energy: f64,
    /// `x3` and `x5`: the lattice parameters `a` and `c` at the stationary point, bohr.
    pub a: f64,
    /// See `a`.
    pub c: f64,
    /// `x2`, `x4` and `x6`: the curvatures, Ry/bohr².
    pub curvatures: [f64; 3],
    /// The eigenvalues of `[[x2, x6/2], [x6/2, x4]]`, the smaller first.
    pub eigenvalues: [f64; 2],
    /// `Sigma` of the original: the root of the sum of the squared differences between the points and the
    /// surface over the number of points less one, Ry.
    pub sigma: f64,
    /// The largest difference between a point and the surface, Ry.
    pub largest: f64,
    /// True if there are more points than the six parameters.
    pub overdetermined: bool,
}

impl Fit {
    /// Whether the stationary point is a minimum.
    #[must_use]
    pub fn is_minimum(&self) -> bool {
        self.eigenvalues[0] > 0.0
    }

    /// The energy of the surface at lattice parameters `a` and `c`, Ry.
    #[must_use]
    pub fn energy_at(&self, a: f64, c: f64) -> f64 {
        let (da, dc) = (a - self.a, c - self.c);
        self.energy + self.curvatures[0] * da * da + self.curvatures[1] * dc * dc + self.curvatures[2] * da * dc
    }
}

/// Fits the harmonic form to points `(a, c, energy)`.
///
/// # Errors
/// If there are fewer than six points, a value is not finite, the points do not determine the six parameters
/// (fewer than three different values of `a` or of `c`, or all on one line), or the surface has no
/// stationary point.
pub fn fit(points: &[(f64, f64, f64)]) -> Result<Fit> {
    if points
        .iter()
        .any(|(a, c, e)| !(a.is_finite() && c.is_finite() && e.is_finite()))
    {
        return Err(Error::Invalid(
            "fit of the energy surface: lattice parameters and energies must be finite".into(),
        ));
    }
    let undetermined = || {
        Error::Invalid(
            "fit of the energy surface: the points do not determine a surface of second degree in a and c (at \
             least six points, with three different values of each and not on one line)"
                .into(),
        )
    };
    if points.len() < 6 {
        return Err(undetermined());
    }
    let n = points.len() as f64;
    let mean = |f: fn(&(f64, f64, f64)) -> f64| points.iter().map(f).sum::<f64>() / n;
    let (a0, c0, e0) = (mean(|p| p.0), mean(|p| p.1), mean(|p| p.2));
    let width =
        |centre: f64, f: fn(&(f64, f64, f64)) -> f64| points.iter().map(|p| (f(p) - centre).abs()).fold(0.0, f64::max);
    let (sa, sc) = (width(a0, |p| p.0), width(c0, |p| p.1));
    if sa <= 0.0 || sc <= 0.0 {
        return Err(undetermined());
    }
    // in u = (a - a0)/sa and w = (c - c0)/sc: E - e0 = k0 + k1 u + k2 w + k3 u² + k4 w² + k5 u w
    let rows: Vec<Vec<f64>> = points
        .iter()
        .map(|(a, c, _)| {
            let (u, w) = ((a - a0) / sa, (c - c0) / sc);
            vec![1.0, u, w, u * u, w * w, u * w]
        })
        .collect();
    let energies: Vec<f64> = points.iter().map(|p| p.2 - e0).collect();
    let k = crate::eos::least_squares(&rows, &energies).ok_or_else(undetermined)?;
    // the stationary point: 2 k3 u + k5 w = -k1, k5 u + 2 k4 w = -k2
    let determinant = 4.0 * k[3] * k[4] - k[5] * k[5];
    if determinant.abs() <= 1e-12 * (k[3].abs() + k[4].abs() + k[5].abs()).powi(2) {
        return Err(Error::Invalid(
            "fit of the energy surface: the fitted surface has no stationary point (it is flat along a \
             direction): the energies do not curve in both lattice parameters"
                .into(),
        ));
    }
    let u = (-2.0 * k[4] * k[1] + k[5] * k[2]) / determinant;
    let w = (-2.0 * k[3] * k[2] + k[5] * k[1]) / determinant;
    let curvatures = [k[3] / (sa * sa), k[4] / (sc * sc), k[5] / (sa * sc)];
    // eigenvalues of the symmetric matrix [[x2, x6/2], [x6/2, x4]]
    let (half_trace, off) = (0.5 * (curvatures[0] + curvatures[1]), 0.5 * curvatures[2]);
    let spread = (0.25 * (curvatures[0] - curvatures[1]).powi(2) + off * off).sqrt();
    let mut out = Fit {
        energy: e0 + k[0] + 0.5 * (k[1] * u + k[2] * w),
        a: a0 + sa * u,
        c: c0 + sc * w,
        curvatures,
        eigenvalues: [half_trace - spread, half_trace + spread],
        sigma: 0.0,
        largest: 0.0,
        overdetermined: points.len() > 6,
    };
    let differences: Vec<f64> = points.iter().map(|(a, c, e)| out.energy_at(*a, *c) - e).collect();
    out.sigma = (differences.iter().map(|d| d * d).sum::<f64>() / (n - 1.0)).sqrt();
    out.largest = differences.iter().fold(0.0_f64, |m, d| m.max(d.abs()));
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn exact() -> Fit {
        Fit {
            energy: -801.336_808,
            a: 6.0658,
            c: 9.8434,
            curvatures: [0.062, 0.011, 0.031],
            eigenvalues: [0.0, 0.0],
            sigma: 0.0,
            largest: 0.0,
            overdetermined: true,
        }
    }

    fn grid(surface: &Fit) -> Vec<(f64, f64, f64)> {
        let mut points = Vec::new();
        for a in [5.95, 6.02, 6.09, 6.16] {
            for c in [9.6, 9.8, 10.0] {
                points.push((a, c, surface.energy_at(a, c)));
            }
        }
        points
    }

    #[test]
    fn a_harmonic_surface_is_found_again() {
        let surface = exact();
        let found = fit(&grid(&surface)).unwrap();
        assert!((found.a - surface.a).abs() < 1e-9 && (found.c - surface.c).abs() < 1e-9);
        assert!((found.energy - surface.energy).abs() < 1e-11);
        for (x, y) in found.curvatures.iter().zip(surface.curvatures) {
            assert!((x - y).abs() < 1e-9, "{found:?}");
        }
        assert!(found.is_minimum() && found.overdetermined && found.sigma < 1e-11);
        // the eigenvalues of [[0.062, 0.0155], [0.0155, 0.011]]
        let expected = 0.0365 - (0.0255_f64.powi(2) + 0.0155_f64.powi(2)).sqrt();
        assert!((found.eigenvalues[0] - expected).abs() < 1e-9);
    }

    #[test]
    fn a_saddle_is_not_a_minimum_and_too_little_is_refused() {
        let saddle = Fit {
            curvatures: [0.062, -0.011, 0.0],
            ..exact()
        };
        let found = fit(&grid(&saddle)).unwrap();
        assert!(!found.is_minimum() && found.eigenvalues[0] < 0.0 && found.eigenvalues[1] > 0.0);
        let surface = exact();
        let points = grid(&surface);
        assert!(fit(&points[..5]).is_err());
        // two values of c only: the curvature along c is not determined
        let thin: Vec<_> = points.iter().copied().filter(|p| p.1 < 9.9).collect();
        assert!(fit(&thin).is_err());
        // no curvature along c at all
        let flat = Fit {
            curvatures: [0.062, 0.0, 0.0],
            ..exact()
        };
        assert!(fit(&grid(&flat))
            .unwrap_err()
            .to_string()
            .contains("no stationary point"));
    }
}
