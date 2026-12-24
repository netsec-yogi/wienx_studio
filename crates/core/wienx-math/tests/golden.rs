//! Comparison with values computed by the original WIEN2k 24.1 routines
//! (`validation/make_golden.sh`).

use wienx_math::{bessel, coupling, harmonics, mesh::RadialMesh};

fn golden(name: &str) -> Vec<Vec<f64>> {
    let path = format!("{}/../../../validation/golden/{name}.txt", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let rows: Vec<Vec<f64>> = text
        .lines()
        .map(|l| l.split_whitespace().map(|t| t.parse().unwrap()).collect())
        .collect();
    assert!(!rows.is_empty());
    rows
}

#[test]
fn spherical_harmonics_match() {
    let mut worst = 0.0_f64;
    for row in golden("ylm") {
        let y = harmonics::spherical_harmonics([row[0], row[1], row[2]], 10)[row[3] as usize];
        worst = worst.max((y.re - row[4]).abs()).max((y.im - row[5]).abs());
    }
    assert!(worst < 5e-15, "largest difference {worst:e}");
}

#[test]
fn bessel_functions_match() {
    let (mut large, mut small) = (0.0_f64, 0.0_f64);
    for row in golden("bessel") {
        let (x, l) = (row[0], row[1] as usize);
        let j = bessel::spherical_bessel(12, x);
        let d = bessel::spherical_bessel_derivatives(&j, x);
        let relative = ((j[l] - row[2]) / row[2]).abs().max((d[l] - row[3]).abs());
        if x > 0.1 {
            large = large.max(relative)
        } else {
            small = small.max((j[l] - row[2]).abs())
        }
    }
    assert!(large < 2e-12, "x > 0.1: largest difference {large:e}");
    // The original truncates its series here; see spherical_bessel.
    assert!(small < 3e-10, "x <= 0.1: largest difference {small:e}");
    println!("bessel: {large:e} for x > 0.1, {small:e} for x <= 0.1");
}

#[test]
fn gaunt_coefficients_match() {
    let mut worst = 0.0_f64;
    for row in golden("gaunt") {
        let i: Vec<i32> = row[..6].iter().map(|&v| v as i32).collect();
        worst = worst.max((coupling::gaunt([i[0], i[1], i[2]], [i[3], i[4], i[5]]) - row[6]).abs());
    }
    assert!(worst < 1e-14, "largest difference {worst:e}");
}

#[test]
fn radial_integrals_match() {
    for row in golden("integral") {
        let mesh = RadialMesh::with_step(row[1], row[2], row[0] as usize);
        let f: Vec<f64> = mesh.r().iter().map(|r| r * r * (-1.3 * r).exp()).collect();
        let sum = mesh.integrate(&f);
        assert!(
            (sum - row[3]).abs() <= 1e-14 * row[3].abs(),
            "n = {}: {sum:e} instead of {:e}",
            row[0],
            row[3]
        );
    }
}
