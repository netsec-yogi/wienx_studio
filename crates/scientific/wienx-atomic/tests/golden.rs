//! Comparison with the original `outwinb.f` and with exact hydrogen energies.

use wienx_atomic::scalar_relativistic::{integrate_outward, Relativity};
use wienx_math::mesh::RadialMesh;

#[test]
fn outward_integration_matches_the_original() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../validation/golden/outwin.txt");
    let text = std::fs::read_to_string(path).unwrap();
    let (mut worst, mut rows) = (0.0_f64, 0);
    for line in text.lines() {
        let v: Vec<f64> = line.split_whitespace().map(|t| t.parse().unwrap()).collect();
        let mesh = RadialMesh::new(1e-5, 2.3, 781).unwrap();
        let rv: Vec<f64> = mesh.r().iter().map(|r| -v[0] * (-1.1 * r).exp() - 0.2 * r).collect();
        let relativity = if v[1] == 1.0 {
            Relativity::Scalar
        } else {
            Relativity::None
        };
        let s = integrate_outward(&mesh, &rv, v[3], v[2] as usize, v[0], relativity).unwrap();
        assert_eq!(s.nodes, v[4] as usize, "nodes in: {line}");
        let ours = [
            s.value,
            s.slope,
            s.large[99],
            s.small[99],
            s.large[780],
            s.small[780],
            s.large_slope[399],
            s.small_slope[399],
        ];
        for (a, b) in ours.iter().zip(&v[5..]) {
            worst = worst.max((a - b).abs() / b.abs().max(1e-300));
        }
        rows += 1;
    }
    assert_eq!(rows, 24);
    println!("outwin: largest relative difference {worst:e}");
    assert!(worst < 1e-9, "largest relative difference {worst:e}");
}

/// The non-relativistic hydrogen 1s orbital satisfies u'/u = -1 at every radius at E = -1/2 Ha.
#[test]
fn hydrogen_ground_state() {
    let mesh = RadialMesh::new(1e-5, 3.0, 981).unwrap();
    let rv = vec![-1.0; 981];
    let s = integrate_outward(&mesh, &rv, -0.5, 0, 1.0, Relativity::None).unwrap();
    assert_eq!(s.nodes, 0);
    assert!((s.slope / s.value + 1.0).abs() < 1e-6, "{}", s.slope / s.value);
}

#[test]
fn bad_input_is_an_error() {
    let mesh = RadialMesh::new(1e-5, 2.0, 10).unwrap();
    assert!(integrate_outward(&mesh, &[0.0; 9], 0.0, 0, 1.0, Relativity::Scalar).is_err());
    assert!(integrate_outward(&mesh, &[0.0; 10], 0.0, 0, 200.0, Relativity::Scalar).is_err());
}
