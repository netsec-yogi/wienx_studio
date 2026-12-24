//! Logarithmic radial mesh and its quadrature.

/// Mesh `r_i = r0 exp(i dx)`, `i = 0..n`.
#[derive(Debug, Clone, PartialEq)]
pub struct RadialMesh {
    r0: f64,
    dx: f64,
    r: Vec<f64>,
}

impl RadialMesh {
    /// Mesh of `n` points from `r0` to `rmax`. `None` unless `0 < r0 < rmax` and `n >= 2`.
    pub fn new(r0: f64, rmax: f64, n: usize) -> Option<Self> {
        if !(r0 > 0.0 && rmax > r0 && rmax.is_finite()) || n < 2 {
            return None;
        }
        Some(Self::with_step(r0, (rmax / r0).ln() / (n - 1) as f64, n))
    }

    /// Mesh with an explicit logarithmic step.
    pub fn with_step(r0: f64, dx: f64, n: usize) -> Self {
        Self {
            r0,
            dx,
            r: (0..n).map(|i| r0 * (dx * i as f64).exp()).collect(),
        }
    }

    /// Radii in bohr.
    pub fn r(&self) -> &[f64] {
        &self.r
    }

    /// Logarithmic step.
    pub fn dx(&self) -> f64 {
        self.dx
    }

    /// First radius.
    pub fn r0(&self) -> f64 {
        self.r0
    }

    /// Integral of `f(r) dr` over the first `f.len()` mesh points.
    ///
    /// Uses WIEN2k's rule (`charge.f`): end weights 17/48, 59/48, 43/48, 49/48 on `r f` for 8 or more
    /// points and Simpson-type formulas below that (its default, `ConOpt = .true.`). The part between the nucleus and `r0` is
    /// not included.
    ///
    /// # Panics
    /// If `f` is longer than the mesh.
    pub fn integrate(&self, f: &[f64]) -> f64 {
        assert!(f.len() <= self.r.len(), "function longer than mesh");
        if let [f0, f1] = *f {
            return 0.5 * (f0 + f1) * (self.r[1] - self.r[0]);
        }
        const END: [f64; 4] = [17.0 / 48.0, 59.0 / 48.0, 43.0 / 48.0, 49.0 / 48.0];
        let half: &[f64] = match f.len() {
            0 | 1 => return 0.0,
            3 => &[1.0 / 3.0, 4.0 / 3.0],
            4 => &[3.0 / 8.0, 9.0 / 8.0],
            5 => &[1.0 / 3.0, 4.0 / 3.0, 2.0 / 3.0],
            6 => &[17.0 / 48.0, 59.0 / 48.0, 44.0 / 48.0],
            7 => &[35.0 / 96.0, 113.0 / 96.0, 97.0 / 96.0, 86.0 / 96.0],
            _ => &END,
        };
        // Compensated (Neumaier) sum: total charge is a small difference of large numbers.
        let (mut sum, mut lost) = (0.0_f64, 0.0_f64);
        for (i, (&fi, &ri)) in f.iter().zip(&self.r).enumerate() {
            let weight = half.get(i.min(f.len() - 1 - i)).copied().unwrap_or(1.0);
            let term = weight * fi * ri;
            let next = sum + term;
            lost += if sum.abs() >= term.abs() {
                (sum - next) + term
            } else {
                (term - next) + sum
            };
            sum = next;
        }
        (sum + lost) * self.dx
    }
}
