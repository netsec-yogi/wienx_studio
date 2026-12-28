//! The next step of an optimization of atomic positions from the positions and forces of the steps before it.
//!
//! The variables are Cartesian coordinates in bohr, three per atom, and the gradients of the energy in Ry/bohr
//! (minus the forces). Every method is a function of the whole history: nothing but the recorded geometries is
//! needed to go on after an interruption. There is no line search; a step is limited in length instead, and a
//! pair of steps whose gradients do not show a positive curvature is left out of the model.
//!
//! * [`Method::Bfgs`]: the inverse Hessian is built up from all steps by the update of Broyden, Fletcher,
//!   Goldfarb and Shanno, starting from one over a stiffness.
//! * [`Method::Lbfgs`]: the same update applied to the last few steps only (two-loop recursion of Nocedal),
//!   starting from the curvature of the last one.
//! * [`Method::ConjugateGradient`]: directions by Polak and Ribière, restarted when they stop to descend, with
//!   the length of a step from the curvature that the last step showed along its direction (a secant).

use wienx_core::{Error, Result};

/// How the next step is chosen.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method {
    /// Quasi-Newton with the full inverse Hessian.
    Bfgs,
    /// Quasi-Newton with a limited memory.
    Lbfgs,
    /// Conjugate gradients.
    ConjugateGradient,
}

impl Method {
    /// From the name used on the command line.
    ///
    /// # Errors
    /// If the name is not one of `bfgs`, `lbfgs`, `cg`.
    pub fn parse(name: &str) -> Result<Self> {
        match name {
            "bfgs" => Ok(Method::Bfgs),
            "lbfgs" => Ok(Method::Lbfgs),
            "cg" => Ok(Method::ConjugateGradient),
            other => Err(Error::Invalid(format!(
                "the method {other} is not one of bfgs, lbfgs, cg"
            ))),
        }
    }

    /// The name used on the command line.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Method::Bfgs => "bfgs",
            Method::Lbfgs => "lbfgs",
            Method::ConjugateGradient => "cg",
        }
    }
}

/// One geometry that has been calculated.
#[derive(Clone, Debug, PartialEq)]
pub struct Point {
    /// The coordinates, bohr.
    pub x: Vec<f64>,
    /// The gradient of the energy with respect to them, Ry/bohr.
    pub g: Vec<f64>,
}

/// The stiffness assumed before any curvature is known, Ry/bohr²: that of a strong bond, so that a first step
/// is rather too short than too long.
pub const STIFFNESS: f64 = 0.5;

/// Steps that the limited-memory method keeps.
const MEMORY: usize = 8;

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn difference(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(x, y)| x - y).collect()
}

/// The pairs (step, change of the gradient) of a history whose curvature is positive.
fn pairs(history: &[Point]) -> Vec<(Vec<f64>, Vec<f64>)> {
    history
        .windows(2)
        .map(|w| (difference(&w[1].x, &w[0].x), difference(&w[1].g, &w[0].g)))
        .filter(|(s, y)| {
            let sy = dot(s, y);
            sy > 1.0e-10 * (dot(s, s) * dot(y, y)).sqrt() && sy > 0.0
        })
        .collect()
}

fn bfgs(history: &[Point], g: &[f64]) -> Vec<f64> {
    let n = g.len();
    let mut h = vec![vec![0.0; n]; n];
    for (i, row) in h.iter_mut().enumerate() {
        row[i] = 1.0 / STIFFNESS;
    }
    for (s, y) in pairs(history) {
        let rho = 1.0 / dot(&s, &y);
        let hy: Vec<f64> = h.iter().map(|row| dot(row, &y)).collect();
        let yhy = dot(&y, &hy);
        // H ← (1 − ρ s yᵀ) H (1 − ρ y sᵀ) + ρ s sᵀ
        for i in 0..n {
            for j in 0..n {
                h[i][j] += -rho * (s[i] * hy[j] + hy[i] * s[j]) + (rho * rho * yhy + rho) * s[i] * s[j];
            }
        }
    }
    h.iter().map(|row| -dot(row, g)).collect()
}

fn lbfgs(history: &[Point], g: &[f64]) -> Vec<f64> {
    let all = pairs(history);
    let kept = &all[all.len().saturating_sub(MEMORY)..];
    let mut q = g.to_vec();
    let mut alphas = Vec::with_capacity(kept.len());
    for (s, y) in kept.iter().rev() {
        let alpha = dot(s, &q) / dot(s, y);
        for (qi, yi) in q.iter_mut().zip(y) {
            *qi -= alpha * yi;
        }
        alphas.push(alpha);
    }
    let gamma = kept.last().map_or(1.0 / STIFFNESS, |(s, y)| dot(s, y) / dot(y, y));
    for qi in &mut q {
        *qi *= gamma;
    }
    for ((s, y), alpha) in kept.iter().zip(alphas.iter().rev()) {
        let beta = dot(y, &q) / dot(s, y);
        for (qi, si) in q.iter_mut().zip(s) {
            *qi += (alpha - beta) * si;
        }
    }
    q.iter().map(|v| -v).collect()
}

fn conjugate_gradient(history: &[Point]) -> Vec<f64> {
    // the directions follow from the gradients alone
    let mut direction: Vec<f64> = history[0].g.iter().map(|v| -v).collect();
    for w in history.windows(2) {
        let (old, new) = (&w[0].g, &w[1].g);
        let beta = (dot(new, &difference(new, old)) / dot(old, old)).max(0.0);
        let next: Vec<f64> = new.iter().zip(&direction).map(|(g, d)| -g + beta * d).collect();
        // a direction that does not descend: start again along the gradient
        direction = if beta.is_finite() && dot(&next, new) < 0.0 {
            next
        } else {
            new.iter().map(|v| -v).collect()
        };
    }
    let last = &history[history.len() - 1];
    let slope = dot(&last.g, &direction);
    let dd = dot(&direction, &direction);
    if dd == 0.0 {
        return direction;
    }
    // the curvature along the last step, if it is positive; else twice the length of that step
    let length = match history.len().checked_sub(2).map(|i| &history[i]) {
        None => -slope / (STIFFNESS * dd),
        Some(before) => {
            let (s, y) = (difference(&last.x, &before.x), difference(&last.g, &before.g));
            let (ss, sy) = (dot(&s, &s), dot(&s, &y));
            if sy > 1.0e-10 * (ss * dot(&y, &y)).sqrt() && sy > 0.0 {
                -slope / (sy / ss * dd)
            } else {
                2.0 * (ss / dd).sqrt()
            }
        }
    };
    direction.iter().map(|d| length * d).collect()
}

/// The step that follows the last point of `history`, in the coordinates of the points.
///
/// Coordinates come in threes, one atom each; `weights[i]` is the factor between the coordinates of atom `i`
/// here and its distance in space (the square root of the number of atoms that move with it, see the caller).
/// The step is shortened as a whole until no atom moves farther than `largest` bohr.
///
/// # Errors
/// If the history is empty or its points do not have the same length.
pub fn step(method: Method, history: &[Point], weights: &[f64], largest: f64) -> Result<Vec<f64>> {
    let Some(last) = history.last() else {
        return Err(Error::Invalid("no geometry to start from".into()));
    };
    let n = last.x.len();
    if history.iter().any(|p| p.x.len() != n || p.g.len() != n) || n != 3 * weights.len() {
        return Err(Error::Invalid(
            "the geometries do not have the same number of coordinates".into(),
        ));
    }
    let mut step = match method {
        Method::Bfgs => bfgs(history, &last.g),
        Method::Lbfgs => lbfgs(history, &last.g),
        Method::ConjugateGradient => conjugate_gradient(history),
    };
    // never uphill: a model gone wrong gives way to the gradient
    if step.iter().any(|v| !v.is_finite()) || dot(&step, &last.g) > 0.0 {
        step = last.g.iter().map(|g| -g / STIFFNESS).collect();
    }
    let farthest = step
        .chunks(3)
        .zip(weights)
        .map(|(d, w)| dot(d, d).sqrt() / w)
        .fold(0.0f64, f64::max);
    if farthest > largest {
        for v in &mut step {
            *v *= largest / farthest;
        }
    }
    Ok(step)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A valley with unequal stiffness and a coupling between two atoms; its minimum is at `MINIMUM`.
    const MINIMUM: [f64; 6] = [0.3, -0.2, 0.1, 1.0, 0.5, -0.4];

    fn gradient(x: &[f64]) -> Vec<f64> {
        let k = [0.9, 0.3, 0.15, 0.6, 0.25, 0.4];
        let d: Vec<f64> = x.iter().zip(MINIMUM).map(|(a, b)| a - b).collect();
        let mut g: Vec<f64> = d.iter().zip(k).map(|(d, k)| k * d).collect();
        g[0] += 0.2 * d[3];
        g[3] += 0.2 * d[0];
        g[2] += 0.1 * d[4];
        g[4] += 0.1 * d[2];
        // a little anharmonic
        g[1] += 0.3 * d[1].powi(3);
        g
    }

    fn steps_to_converge(method: Method) -> usize {
        let mut history = vec![Point {
            x: vec![0.0; 6],
            g: gradient(&[0.0; 6]),
        }];
        for n in 1..200 {
            let last = history[history.len() - 1].clone();
            if last.g.iter().fold(0.0f64, |m, g| m.max(g.abs())) < 1.0e-5 {
                for (x, m) in last.x.iter().zip(MINIMUM) {
                    assert!((x - m).abs() < 1.0e-3, "{method:?}: {x} for {m}");
                }
                return n;
            }
            let s = step(method, &history, &[1.0, 1.0], 0.3).expect("step");
            for d in s.chunks(3) {
                assert!(dot(d, d).sqrt() <= 0.3 + 1.0e-12);
            }
            let x: Vec<f64> = last.x.iter().zip(&s).map(|(a, b)| a + b).collect();
            history.push(Point { g: gradient(&x), x });
        }
        panic!("{method:?} does not converge");
    }

    #[test]
    fn every_method_finds_the_minimum() {
        let (bfgs, lbfgs, cg) = (
            steps_to_converge(Method::Bfgs),
            steps_to_converge(Method::Lbfgs),
            steps_to_converge(Method::ConjugateGradient),
        );
        // the quasi-Newton methods learn the six curvatures in about as many steps
        assert!(bfgs <= 20, "bfgs {bfgs}");
        assert!(lbfgs <= 25, "lbfgs {lbfgs}");
        assert!(cg <= 60, "cg {cg}");
    }

    #[test]
    fn first_step_follows_the_force_and_is_limited() {
        let start = Point {
            x: vec![0.0; 6],
            g: vec![0.0, 0.0, -0.01, 0.0, 0.2, 0.0],
        };
        for method in [Method::Bfgs, Method::Lbfgs, Method::ConjugateGradient] {
            let s = step(method, std::slice::from_ref(&start), &[1.0, 1.0], 10.0).expect("step");
            assert!(
                (s[2] - 0.02).abs() < 1e-12 && (s[4] + 0.4).abs() < 1e-12,
                "{method:?} {s:?}"
            );
            // the second atom stands for four: its coordinate is twice its distance
            let s = step(method, std::slice::from_ref(&start), &[1.0, 2.0], 0.1).expect("step");
            assert!(
                (s[4] + 0.2).abs() < 1e-12 && (s[2] - 0.01).abs() < 1e-12,
                "{method:?} {s:?}"
            );
        }
    }

    #[test]
    fn a_fixed_coordinate_stays_fixed() {
        // gradients of the first atom are zero in every point: no method moves it
        let mut history = vec![Point {
            x: vec![0.0; 6],
            g: vec![0.0, 0.0, 0.0, 0.1, -0.2, 0.05],
        }];
        for method in [Method::Bfgs, Method::Lbfgs, Method::ConjugateGradient] {
            history.truncate(1);
            for _ in 0..4 {
                let last = history[history.len() - 1].clone();
                let s = step(method, &history, &[1.0, 1.0], 0.2).expect("step");
                assert_eq!(&s[..3], &[0.0; 3], "{method:?}");
                let x: Vec<f64> = last.x.iter().zip(&s).map(|(a, b)| a + b).collect();
                let mut g = gradient(&x);
                g[..3].fill(0.0);
                history.push(Point { x, g });
            }
        }
    }

    #[test]
    fn names_and_refusals() {
        assert_eq!(Method::parse("lbfgs").unwrap().name(), "lbfgs");
        assert!(Method::parse("newton").is_err());
        assert!(step(Method::Bfgs, &[], &[], 0.1).is_err());
        let p = Point {
            x: vec![0.0; 3],
            g: vec![0.0; 3],
        };
        assert!(step(Method::Bfgs, &[p], &[1.0, 1.0], 0.1).is_err());
    }
}
