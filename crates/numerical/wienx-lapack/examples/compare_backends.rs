//! Times the generalized Hermitian eigenproblem `H C = S C Λ` with each backend and measures the
//! error of the results: `cargo run --release -p wienx-lapack --example compare_backends [N...]`.
//!
//! The matrices imitate those of an LAPW calculation only in kind (complex Hermitian, `S` well
//! conditioned); the numbers say how the libraries compare on this machine, nothing more.

use std::time::Instant;
use wienx_faer::Faer;
use wienx_lapack::Lapack;
use wienx_linear_algebra::verify::Sequence;
use wienx_linear_algebra::{Backend, Complex64, Matrix, Reference};

/// Largest size for which the residuals are evaluated (with the plain triple loop of `Matrix`).
const RESIDUAL_LIMIT: usize = 1200;

fn main() {
    let sizes: Vec<usize> = std::env::args().skip(1).filter_map(|a| a.parse().ok()).collect();
    let sizes = if sizes.is_empty() {
        vec![200, 600, 1200, 2400]
    } else {
        sizes
    };
    println!(
        "{:>6} {:<20} {:>10} {:>12} {:>12} {:>14}",
        "n", "backend", "seconds", "residual", "CᴴSC − 1", "Δλ to LAPACK"
    );
    for n in sizes {
        let mut random = Sequence::new(7 + n as u64);
        let h = random.hermitian(n);
        // S = 1 + small Hermitian part: positive definite, like an overlap matrix.
        let b = random.hermitian(n);
        let s = Matrix::from_fn(n, n, |i, j| {
            b[(i, j)] * (0.3 / n as f64)
                + if i == j {
                    Complex64::new(1.0, 0.0)
                } else {
                    Complex64::new(0.0, 0.0)
                }
        });
        let mut lapack_values: Option<Vec<f64>> = None;
        let backends: [(&dyn Backend, usize); 3] = [(&Lapack, usize::MAX), (&Faer, usize::MAX), (&Reference, 200)];
        for (backend, limit) in backends {
            if n > limit {
                continue;
            }
            let start = Instant::now();
            let eigen = match backend.generalized_hermitian_eigen(&h, &s) {
                Ok(e) => e,
                Err(e) => {
                    println!("{n:>6} {:<20} failed: {e}", backend.name());
                    continue;
                }
            };
            let seconds = start.elapsed().as_secs_f64();
            let (residual, orthonormality) = if n <= RESIDUAL_LIMIT {
                let c = &eigen.vectors;
                let hc = h.multiply(c).expect("shapes");
                let sc = s.multiply(c).expect("shapes");
                let scl = Matrix::from_fn(n, n, |i, j| sc[(i, j)] * eigen.values[j]);
                let residual = hc.max_difference(&scl) / h.max_abs();
                let orthonormality = c
                    .adjoint()
                    .multiply(&sc)
                    .expect("shapes")
                    .max_difference(&Matrix::identity(n));
                (format!("{residual:12.2e}"), format!("{orthonormality:12.2e}"))
            } else {
                (format!("{:>12}", "-"), format!("{:>12}", "-"))
            };
            let difference = match &lapack_values {
                Some(reference) => format!(
                    "{:14.2e}",
                    reference
                        .iter()
                        .zip(&eigen.values)
                        .fold(0.0f64, |m, (a, b)| m.max((a - b).abs()))
                ),
                None => format!("{:>14}", "-"),
            };
            if lapack_values.is_none() {
                lapack_values = Some(eigen.values.clone());
            }
            println!(
                "{n:>6} {:<20} {seconds:10.3} {residual} {orthonormality} {difference}",
                backend.name()
            );
        }
    }
}
