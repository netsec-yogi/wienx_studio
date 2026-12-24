//! Numerical verification that the user can run from the application.
//!
//! Every test measures a number on this machine, now, and compares it with a stated tolerance.
//! Nothing is stored in advance except the tolerances.

use serde::Serialize;
use std::time::Instant;
use wienx_atomic::dirac::{Normalization, Shell, Solver, SPEED_OF_LIGHT};
use wienx_linear_algebra::{verify, Backend, Reference};
use wienx_math::{harmonics::spherical_harmonics, mesh::RadialMesh};

/// One test with its measured error.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Test {
    /// Stable identifier.
    pub id: String,
    /// Short name.
    pub name: String,
    /// What is tested and against what.
    pub description: String,
    /// The measured quantity.
    pub quantity: String,
    /// `passed` or `failed`.
    pub status: &'static str,
    /// Measured value; `f64::MAX` stands for a computation that failed outright.
    pub measured: f64,
    /// Largest value that passes.
    pub tolerance: f64,
}

/// Result of a verification run.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Verification {
    /// Linear-algebra backend that was tested.
    pub backend: String,
    /// Start of the run.
    pub started_at: String,
    /// Duration in milliseconds.
    pub duration_ms: f64,
    /// The tests.
    pub tests: Vec<Test>,
}

fn test(id: &str, name: &str, description: &str, quantity: &str, measured: f64, tolerance: f64) -> Test {
    // JSON has no infinity or NaN.
    let measured = if measured.is_finite() { measured } else { f64::MAX };
    Test {
        id: id.into(),
        name: name.into(),
        description: description.into(),
        quantity: quantity.into(),
        status: if measured <= tolerance { "passed" } else { "failed" },
        measured,
        tolerance,
    }
}

/// Largest relative error of Dirac energies of hydrogen-like ions against Sommerfeld's formula.
fn dirac_error() -> f64 {
    let c = SPEED_OF_LIGHT;
    let mut worst: f64 = 0.0;
    for z in [1.0, 14.0, 47.0, 92.0] {
        let mesh = RadialMesh::with_step(1e-6 / z, 0.012, 1601);
        let v: Vec<f64> = mesh.r().iter().map(|r| -z / r).collect();
        let solver = Solver {
            r: mesh.r(),
            dx: mesh.dx(),
            v: &v,
            z,
            c,
            tolerance: 1e-13,
            max_corrections: 60,
            normalization: Normalization::MeshOnly,
        };
        for (n, kappa) in [(1, -1), (2, -1), (2, 1), (2, -2), (3, 2), (4, -4), (5, 1), (6, -1)] {
            let Ok(shell) = Shell::new(n, kappa) else {
                return f64::INFINITY;
            };
            let a = z / c;
            let k = f64::from(kappa.abs());
            let reduced = f64::from(n) - k + (k * k - a * a).sqrt();
            let root = (1.0 + (a / reduced).powi(2)).sqrt();
            let exact = -c * c * (a / reduced).powi(2) / (root * (1.0 + root));
            match solver.bound_state(shell, shell.start_energy(z), shell.start_slope()) {
                Ok(s) if s.converged => worst = worst.max((s.energy / exact - 1.0).abs()),
                _ => return f64::INFINITY,
            }
        }
    }
    worst
}

/// Largest error of Unsöld's theorem, Σ_m |Y_lm|² = (2l+1)/4π, for l ≤ 10 in several directions.
fn harmonics_error() -> f64 {
    let lmax = 10;
    let mut worst: f64 = 0.0;
    for direction in [
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        [0.3, -0.4, 0.5],
        [-1.0, 2.0, -3.0],
        [1e-3, 1.0, 1e-3],
    ] {
        let y = spherical_harmonics(direction, lmax);
        let mut start = 0;
        for l in 0..=lmax {
            let sum: f64 = y[start..start + 2 * l + 1].iter().map(|c| c.norm_sqr()).sum();
            worst = worst.max((sum - (2 * l + 1) as f64 / (4.0 * std::f64::consts::PI)).abs());
            start += 2 * l + 1;
        }
    }
    worst
}

/// Run every test.
pub fn run() -> Verification {
    let started_at = wienx_project::now();
    let clock = Instant::now();
    let backend = Reference;
    let mut tests: Vec<Test> = verify::run(&backend)
        .into_iter()
        .map(|c| {
            test(
                &format!("linear-algebra.{}", c.id),
                c.name,
                c.description,
                c.quantity,
                c.measured,
                c.tolerance,
            )
        })
        .collect();
    tests.push(test(
        "radial.dirac-hydrogenic",
        "Radial Dirac solver: hydrogen-like ions",
        "Bound-state energies of 8 shells (1s to 6s) for Z = 1, 14, 47 and 92 against Sommerfeld's exact formula.",
        "max |E / E_exact − 1|",
        dirac_error(),
        1e-8,
    ));
    tests.push(test(
        "math.spherical-harmonics-sum",
        "Spherical harmonics: sum rule",
        "Unsöld's theorem Σ_m |Y_lm|² = (2l+1)/4π for l up to 10 in five directions.",
        "max |Σ_m |Y_lm|² − (2l+1)/4π|",
        harmonics_error(),
        1e-13,
    ));
    Verification {
        backend: backend.name().to_string(),
        started_at,
        duration_ms: clock.elapsed().as_secs_f64() * 1e3,
        tests,
    }
}
