//! Scalar-relativistic radial equation (Koelling and Harmon, J. Phys. C 10, 3107 (1977)).
//!
//! With `t = ln r`, `P = r u` and the scaled small component `Q`, in Rydberg units with `c = 2/alpha`:
//!
//! ```text
//! dP/dt = r (c + (E-V)/c) Q + P
//! dQ/dt = -Q + r [ l(l+1) / (r^2 (c + (E-V)/c)) - (E-V)/c ] P
//! ```
//!
//! Spin-orbit coupling is left out here; WIEN2k adds it later as a second variation.

use wien2k_core::constants::legacy::SPEED_OF_LIGHT;
use wien2k_core::{Error, Result};
use wien2k_math::mesh::RadialMesh;

/// Outward solution, not normalized.
#[derive(Debug, Clone)]
pub struct RadialSolution {
    /// Large component times r, `r u(r)`.
    pub large: Vec<f64>,
    /// Small component times r, multiplied by `c/2` as in WIEN2k.
    pub small: Vec<f64>,
    /// `r du/dr` of the large component.
    pub large_slope: Vec<f64>,
    /// `r d/dr` of the small component, scaled like `small`.
    pub small_slope: Vec<f64>,
    /// `u` at the last mesh point.
    pub value: f64,
    /// `du/dr` at the last mesh point.
    pub slope: f64,
    /// Sign changes of `u` from the fourth mesh point on.
    pub nodes: usize,
}

/// Relativistic treatment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Relativity {
    /// Scalar-relativistic, with the speed of light WIEN2k uses.
    Scalar,
    /// Non-relativistic limit, using `c = 1e10` as WIEN2k does.
    None,
}

/// Coefficients of an implicit Adams-Moulton step: `y_k = y_(k-1) + (y'_k + sum history_i y'_i) / g`.
struct AdamsMoulton {
    history: [f64; 4],
    g: f64,
}

const ORDER_4: AdamsMoulton = AdamsMoulton {
    history: [0.0, 1.0 / 9.0, -5.0 / 9.0, 19.0 / 9.0],
    g: 8.0 / 3.0,
};
const ORDER_5: AdamsMoulton = AdamsMoulton {
    history: [-19.0 / 251.0, 106.0 / 251.0, -264.0 / 251.0, 646.0 / 251.0],
    g: 720.0 / 251.0,
};

/// Integrates outward from the nucleus to the end of the mesh (`outwinb.f`).
///
/// * `rv` - `r V(r)` in Hartree, one value per mesh point
/// * `energy` - in Hartree
/// * `z` - nuclear charge; below 0.9 the regular solution without a nucleus is started
///
/// The first three points use the small-r power law; the fourth uses a 4th-order and the rest a
/// 5th-order Adams-Moulton step. The step is implicit but linear, so it is solved exactly.
///
/// # Errors
/// If the mesh has fewer than 4 points, lengths differ, `z` is too large for a point nucleus, or the
/// solution stops being finite.
pub fn integrate_outward(
    mesh: &RadialMesh,
    rv: &[f64],
    energy: f64,
    l: usize,
    z: f64,
    relativity: Relativity,
) -> Result<RadialSolution> {
    let r = mesh.r();
    let n = r.len();
    if n < 4 || rv.len() != n {
        return Err(Error::Invalid(format!(
            "need a mesh of at least 4 points and as many potential values, got {n} and {}",
            rv.len()
        )));
    }
    let c = match relativity {
        Relativity::Scalar => 2.0 * SPEED_OF_LIGHT,
        Relativity::None => 1e10,
    };
    let e = 2.0 * energy;
    let dt = mesh.dx();
    let lf = l as f64;
    let centrifugal = lf * (lf + 1.0);

    // Behaviour near the nucleus: P ~ r^s, Q ~ ratio r^sq.
    let (s, sq, ratio) = if z < 0.9 {
        (lf + 1.0, lf, lf / c)
    } else {
        let a = 2.0 * z / c;
        let s2 = centrifugal + 1.0 - a * a;
        if s2 <= 0.0 {
            return Err(Error::Invalid(format!("no regular point-nucleus solution for Z = {z}")));
        }
        (s2.sqrt(), s2.sqrt(), (s2.sqrt() - 1.0) / a)
    };

    let (mut p, mut q) = (vec![0.0; n], vec![0.0; n]);
    let (mut dp, mut dq) = (vec![0.0; n], vec![0.0; n]);
    for k in 0..3 {
        p[k] = r[k].powf(s);
        q[k] = r[k].powf(sq) * ratio;
        dp[k] = dt * s * p[k];
        dq[k] = dt * sq * q[k];
    }

    let mut nodes = 0;
    for k in 3..n {
        let h = dt * r[k];
        let phi = (e - 2.0 * rv[k] / r[k]) * h / c;
        let u = h * c + phi;
        let y = -centrifugal * dt * dt / u + phi;
        let step = if k == 3 { &ORDER_4 } else { &ORDER_5 };
        let g = step.g;
        let past = |d: &[f64]| -> f64 {
            // history[0] belongs to k-4, which does not exist for k = 3 (its weight is then zero)
            (1..=k.min(4))
                .rev()
                .map(|back| step.history[4 - back] * d[k - back])
                .sum()
        };
        let (bp, bq) = (p[k - 1] * g + past(&dp), q[k - 1] * g + past(&dq));
        // Solve  g P = bp + u Q + dt P,  g Q = bq - dt Q - y P
        let det = g * g - dt * dt + u * y;
        p[k] = (bp * (g + dt) + bq * u) / det;
        q[k] = (bq * (g - dt) - bp * y) / det;
        dp[k] = u * q[k] + dt * p[k];
        dq[k] = -dt * q[k] - y * p[k];
        if p[k] * p[k - 1] < 0.0 {
            nodes += 1;
        }
    }
    if !(p[n - 1].is_finite() && q[n - 1].is_finite()) {
        return Err(Error::Invalid(format!(
            "radial solution diverged for l = {l}, E = {energy} Ha"
        )));
    }

    let slopes = |f: &[f64], d: &[f64], scale: f64| -> Vec<f64> {
        (0..n).map(|k| scale * (d[k] / (dt * r[k]) - f[k] / r[k])).collect()
    };
    let half_c = 0.5 * c;
    let (large_slope, small_slope) = (slopes(&p, &dp, 1.0), slopes(&q, &dq, half_c));
    let value = p[n - 1] / r[n - 1];
    let slope = large_slope[n - 1] / r[n - 1];
    q.iter_mut().for_each(|x| *x *= half_c);
    Ok(RadialSolution {
        large: p,
        small: q,
        large_slope,
        small_slope,
        value,
        slope,
        nodes,
    })
}
