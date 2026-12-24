//! Discrete Fourier transforms on a three-dimensional grid.
//!
//! Convention (that of FFTW, which WIEN2k calls): neither direction is normalised,
//!
//! ```text
//! forward:   F(k) = Σ_r f(r) exp(−2πi (k₁r₁/n₁ + k₂r₂/n₂ + k₃r₃/n₃))
//! backward:  f(r) = Σ_k F(k) exp(+2πi (k₁r₁/n₁ + k₂r₂/n₂ + k₃r₃/n₃))
//! ```
//!
//! so forward followed by backward multiplies by `n₁n₂n₃`. Negative frequencies are stored at
//! `n − |k|`; [`Grid::index_of`] does that folding.
//!
//! Scientific code calls the [`Transform`] trait. [`Direct`] evaluates the sums as written and is
//! the yardstick; [`Fast`] uses the pure-Rust library `rustfft`.

use rustfft::{FftDirection, FftPlanner};

pub use num_complex::Complex64;

/// Failures of a transform.
#[derive(Debug, Clone, thiserror::Error, PartialEq, Eq)]
pub enum Error {
    /// The number of values does not fit the grid.
    #[error("{values} values for a {}×{}×{} grid", size[0], size[1], size[2])]
    Shape {
        /// Grid size.
        size: [usize; 3],
        /// Number of values given.
        values: usize,
    },
    /// A grid dimension is zero.
    #[error("a {}×{}×{} grid has no points", .0[0], .0[1], .0[2])]
    Empty([usize; 3]),
}

/// Result alias using [`Error`].
pub type Result<T> = std::result::Result<T, Error>;

/// Direction of a transform.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Direction {
    /// Exponent −2πi k·r/n.
    Forward,
    /// Exponent +2πi k·r/n.
    Backward,
}

/// Values on an `n₁×n₂×n₃` grid, the first index running fastest (Fortran order).
#[derive(Debug, Clone, PartialEq)]
pub struct Grid {
    size: [usize; 3],
    data: Vec<Complex64>,
}

impl Grid {
    /// Grid of zeros.
    ///
    /// # Errors
    /// If a dimension is zero.
    pub fn zeros(size: [usize; 3]) -> Result<Self> {
        if size.contains(&0) {
            return Err(Error::Empty(size));
        }
        Ok(Self {
            size,
            data: vec![Complex64::new(0.0, 0.0); size[0] * size[1] * size[2]],
        })
    }

    /// Grid from its values in Fortran order.
    ///
    /// # Errors
    /// If a dimension is zero or the number of values is not `n₁n₂n₃`.
    pub fn from_values(size: [usize; 3], data: Vec<Complex64>) -> Result<Self> {
        if size.contains(&0) {
            return Err(Error::Empty(size));
        }
        if data.len() != size[0] * size[1] * size[2] {
            return Err(Error::Shape {
                size,
                values: data.len(),
            });
        }
        Ok(Self { size, data })
    }

    /// Grid size.
    pub fn size(&self) -> [usize; 3] {
        self.size
    }

    /// Number of grid points.
    pub fn len(&self) -> usize {
        self.data.len()
    }

    /// Always false: a grid has at least one point.
    pub fn is_empty(&self) -> bool {
        false
    }

    /// Values in Fortran order.
    pub fn values(&self) -> &[Complex64] {
        &self.data
    }

    /// Values in Fortran order, for writing.
    pub fn values_mut(&mut self) -> &mut [Complex64] {
        &mut self.data
    }

    /// Position of the point with integer coordinates `k`, each taken modulo the grid size, so
    /// that negative frequencies and coordinates fold to the upper end.
    pub fn index_of(&self, k: [i64; 3]) -> usize {
        let [a, b, c] = [0, 1, 2].map(|d| k[d].rem_euclid(self.size[d] as i64) as usize);
        a + self.size[0] * (b + self.size[1] * c)
    }

    /// Multiply every value by a real factor.
    pub fn scale(&mut self, factor: f64) {
        for v in &mut self.data {
            *v *= factor;
        }
    }

    /// Apply `line` to every line of the grid along dimension `axis`.
    fn for_each_line(&mut self, axis: usize, mut line: impl FnMut(&mut [Complex64])) {
        let n = self.size[axis];
        let stride = self.size[..axis].iter().product::<usize>();
        let block = stride * n;
        let mut buffer = vec![Complex64::new(0.0, 0.0); n];
        for start in (0..self.data.len()).step_by(block) {
            for offset in 0..stride {
                let first = start + offset;
                for (i, b) in buffer.iter_mut().enumerate() {
                    *b = self.data[first + i * stride];
                }
                line(&mut buffer);
                for (i, b) in buffer.iter().enumerate() {
                    self.data[first + i * stride] = *b;
                }
            }
        }
    }
}

/// A three-dimensional transform, in place.
pub trait Transform: Send + Sync {
    /// Name shown in reports.
    fn name(&self) -> &'static str;

    /// Replace the values of the grid by their transform.
    fn transform(&self, grid: &mut Grid, direction: Direction);
}

/// The defining sums, one dimension after the other: `n₁n₂n₃ (n₁+n₂+n₃)` operations. For
/// verification only.
#[derive(Debug, Clone, Copy, Default)]
pub struct Direct;

impl Transform for Direct {
    fn name(&self) -> &'static str {
        "direct sums"
    }

    fn transform(&self, grid: &mut Grid, direction: Direction) {
        let sign = if direction == Direction::Forward { -1.0 } else { 1.0 };
        for axis in 0..3 {
            let n = grid.size[axis];
            // exp(±2πi m/n) for m = 0..n; the product k·r is reduced modulo n exactly.
            let phases: Vec<Complex64> = (0..n)
                .map(|m| Complex64::from_polar(1.0, sign * 2.0 * std::f64::consts::PI * m as f64 / n as f64))
                .collect();
            let mut out = vec![Complex64::new(0.0, 0.0); n];
            grid.for_each_line(axis, |line| {
                for (k, o) in out.iter_mut().enumerate() {
                    let mut sum = Complex64::new(0.0, 0.0);
                    for (r, v) in line.iter().enumerate() {
                        sum += v * phases[k * r % n];
                    }
                    *o = sum;
                }
                line.copy_from_slice(&out);
            });
        }
    }
}

/// Fast transform with `rustfft` (mixed radix, Rader and Bluestein algorithms: any grid size,
/// `O(N log N)`), one dimension after the other.
#[derive(Debug, Clone, Copy, Default)]
pub struct Fast;

impl Transform for Fast {
    fn name(&self) -> &'static str {
        "rustfft (pure Rust)"
    }

    fn transform(&self, grid: &mut Grid, direction: Direction) {
        let direction = if direction == Direction::Forward {
            FftDirection::Forward
        } else {
            FftDirection::Inverse
        };
        let mut planner = FftPlanner::<f64>::new();
        for axis in 0..3 {
            let plan = planner.plan_fft(grid.size[axis], direction);
            let mut scratch = vec![Complex64::new(0.0, 0.0); plan.get_inplace_scratch_len()];
            grid.for_each_line(axis, |line| plan.process_with_scratch(line, &mut scratch));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic values in [−1, 1).
    fn random(size: [usize; 3], seed: u64) -> Grid {
        let mut state = seed;
        let mut next = move || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        };
        let data = (0..size[0] * size[1] * size[2])
            .map(|_| Complex64::new(next(), next()))
            .collect();
        Grid::from_values(size, data).unwrap()
    }

    fn max_difference(a: &Grid, b: &Grid) -> f64 {
        a.values()
            .iter()
            .zip(b.values())
            .fold(0.0, |m, (x, y)| m.max((x - y).norm()))
    }

    #[test]
    fn fast_agrees_with_the_defining_sums() {
        // Powers of two, mixed radices as in WIEN2k meshes (2, 3, 5), primes, and a 1.
        for size in [[8, 4, 16], [6, 10, 15], [7, 11, 13], [54, 1, 9], [30, 36, 25]] {
            for direction in [Direction::Forward, Direction::Backward] {
                let original = random(size, 42);
                let (mut direct, mut fast) = (original.clone(), original.clone());
                Direct.transform(&mut direct, direction);
                Fast.transform(&mut fast, direction);
                let scale = direct.values().iter().fold(0.0f64, |m, v| m.max(v.norm()));
                assert!(
                    max_difference(&direct, &fast) < 1e-13 * scale,
                    "{size:?} {direction:?} {}",
                    max_difference(&direct, &fast) / scale
                );
            }
        }
    }

    #[test]
    fn a_plane_wave_transforms_to_one_point() {
        let size = [6, 10, 15];
        let k = [2i64, -3, 7];
        for backend in [&Direct as &dyn Transform, &Fast] {
            let mut grid = Grid::zeros(size).unwrap();
            for r3 in 0..size[2] {
                for r2 in 0..size[1] {
                    for r1 in 0..size[0] {
                        let phase = 2.0
                            * std::f64::consts::PI
                            * (k[0] as f64 * r1 as f64 / 6.0
                                + k[1] as f64 * r2 as f64 / 10.0
                                + k[2] as f64 * r3 as f64 / 15.0);
                        let at = grid.index_of([r1 as i64, r2 as i64, r3 as i64]);
                        grid.values_mut()[at] = Complex64::from_polar(1.0, phase);
                    }
                }
            }
            backend.transform(&mut grid, Direction::Forward);
            let peak = grid.index_of(k);
            for (i, v) in grid.values().iter().enumerate() {
                let expected = if i == peak { 900.0 } else { 0.0 };
                assert!((v - expected).norm() < 1e-10, "{} {i} {v}", backend.name());
            }
        }
    }

    #[test]
    fn round_trip_and_parseval() {
        let size = [12, 9, 20];
        let n = (size[0] * size[1] * size[2]) as f64;
        let original = random(size, 7);
        let norm = |g: &Grid| g.values().iter().map(Complex64::norm_sqr).sum::<f64>();
        for backend in [&Direct as &dyn Transform, &Fast] {
            let mut grid = original.clone();
            backend.transform(&mut grid, Direction::Forward);
            assert!(
                (norm(&grid) / (n * norm(&original)) - 1.0).abs() < 1e-13,
                "{}",
                backend.name()
            );
            backend.transform(&mut grid, Direction::Backward);
            grid.scale(1.0 / n);
            assert!(max_difference(&grid, &original) < 1e-13, "{}", backend.name());
        }
    }

    #[test]
    fn bad_grids_are_refused() {
        assert_eq!(Grid::zeros([4, 0, 2]), Err(Error::Empty([4, 0, 2])));
        assert!(matches!(
            Grid::from_values([2, 2, 2], vec![Complex64::new(0.0, 0.0); 7]),
            Err(Error::Shape { values: 7, .. })
        ));
        let grid = Grid::zeros([4, 5, 6]).unwrap();
        assert_eq!(grid.index_of([-1, 0, 0]), 3);
        assert_eq!(grid.index_of([0, -1, -1]), 4 * (4 + 5 * 5));
    }
}
