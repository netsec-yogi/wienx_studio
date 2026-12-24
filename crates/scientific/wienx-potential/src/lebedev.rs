//! Angular integration points on the unit sphere as `lapw0` chooses them (`gpointL.f`).

use crate::lebedev_data::{GRIDS, IMAGES};
use std::f64::consts::PI;

/// Largest `L` of the angular rule (`lmax2X`).
pub const LMAX2X: usize = 80;

/// Lebedev-Laikov grid for harmonics up to `luse`: directions and weights that sum to `4π`.
///
/// The grid is the largest tabulated one with at most `2 (luse + 1)²` points, and never smaller
/// than 266 points. Points follow the order of the table, orbit by orbit.
///
/// # Panics
/// If `luse` exceeds [`LMAX2X`].
pub fn grid(luse: usize) -> (Vec<[f64; 3]>, Vec<f64>) {
    assert!(luse <= LMAX2X, "angular rule beyond the compiled limit");
    let lbig = luse + 1;
    let wanted = (lbig * lbig * 2).max(266);
    let (_, orbits) = GRIDS
        .iter()
        .rev()
        .find(|(n, _)| *n <= wanted)
        .expect("the smallest grid has 266 points");
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for &(code, a, b, v) in *orbits {
        let (a, b, c) = match code {
            1 => (1.0, 0.0, 0.0),
            2 => (0.5f64.sqrt(), 0.0, 0.0),
            3 => ((1.0f64 / 3.0).sqrt(), 0.0, 0.0),
            4 => (a, (1.0 - 2.0 * a * a).sqrt(), 0.0),
            5 => (a, (1.0 - a * a).sqrt(), 0.0),
            _ => (a, b, (1.0 - a * a - b * b).sqrt()),
        };
        let value = |k: i8| {
            let x = [0.0, a, b, c][k.unsigned_abs() as usize];
            if k < 0 {
                -x
            } else {
                x
            }
        };
        for image in IMAGES[code as usize - 1] {
            let (x, y, z) = (value(image[0]), value(image[1]), value(image[2]));
            let r = (x * x + y * y + z * z).sqrt();
            points.push([x / r, y / r, z / r]);
            weights.push(v);
        }
    }
    let mut sum = 0.0;
    for w in &weights {
        sum += w;
    }
    let scale = 4.0 * PI / sum;
    for w in &mut weights {
        *w *= scale;
    }
    (points, weights)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sizes_follow_the_order_of_the_rule() {
        assert_eq!(grid(0).0.len(), 266);
        assert_eq!(grid(10).0.len(), 266);
        assert_eq!(grid(13).0.len(), 350);
        assert_eq!(grid(14).0.len(), 434);
        assert_eq!(grid(80).0.len(), 5810);
    }

    #[test]
    fn integrates_polynomials_on_the_sphere() {
        // ∫ x^2a y^2b z^2c dΩ = 4π (2a-1)!!(2b-1)!!(2c-1)!! / (2(a+b+c)+1)!!
        let odd = |n: i32| (1..=n).rev().step_by(2).map(f64::from).product::<f64>();
        for luse in [4, 13, 20] {
            let (points, weights) = grid(luse);
            assert!(points
                .iter()
                .all(|p| ((p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) - 1.0).abs() < 1e-14));
            for (a, b, c) in [(0, 0, 0), (1, 0, 0), (1, 1, 0), (2, 1, 1), (3, 2, 1), (4, 4, 2)] {
                let sum: f64 = points
                    .iter()
                    .zip(&weights)
                    .map(|(p, w)| w * p[0].powi(2 * a) * p[1].powi(2 * b) * p[2].powi(2 * c))
                    .sum();
                let exact = 4.0 * PI * odd(2 * a - 1) * odd(2 * b - 1) * odd(2 * c - 1) / odd(2 * (a + b + c) + 1);
                assert!((sum - exact).abs() < 1e-13, "{luse} {a}{b}{c}: {sum} {exact}");
            }
            let mixed: f64 = points
                .iter()
                .zip(&weights)
                .map(|(p, w)| w * p[0] * p[1].powi(3) * p[2])
                .sum();
            assert!(mixed.abs() < 1e-14);
        }
    }
}
