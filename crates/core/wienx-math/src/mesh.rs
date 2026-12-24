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
        integrate(&self.r, self.dx, f)
    }
}

/// Integral of `f(r) dr` over logarithmic mesh points `r` with step `dx`; see [`RadialMesh::integrate`].
///
/// Terms are added in the order of WIEN2k's `charge.f`, with its compensated sum.
///
/// # Panics
/// If `f` is longer than `r`.
pub fn integrate(r: &[f64], dx: f64, f: &[f64]) -> f64 {
    let n = f.len();
    let g = |i: usize| r[i] * f[i];
    let sum = match n {
        0 | 1 => return 0.0,
        2 => return (f[0] + f[1]) * 0.5 * (r[1] - r[0]),
        3 => (g(0) + 4.0 * g(1) + g(2)) / 3.0,
        4 => (g(0) + 3.0 * (g(1) + g(2)) + g(3)) * 0.375,
        5 => (g(0) + 4.0 * g(1) + 2.0 * g(2) + 4.0 * g(3) + g(4)) / 3.0,
        6 => 17.0 / 48.0 * (g(0) + g(5)) + 59.0 / 48.0 * (g(1) + g(4)) + 44.0 / 48.0 * (g(2) + g(3)),
        7 => {
            35.0 / 96.0 * (g(0) + g(6))
                + 113.0 / 96.0 * (g(1) + g(5))
                + 97.0 / 96.0 * (g(2) + g(4))
                + 86.0 / 96.0 * g(3)
        }
        _ => {
            const T: [f64; 4] = [17.0 / 48.0, 59.0 / 48.0, 43.0 / 48.0, 49.0 / 48.0];
            let start = T[0] * g(0) + T[1] * g(1) + T[2] * g(2) + T[3] * g(3);
            let end = T[3] * g(n - 4) + T[2] * g(n - 3) + T[1] * g(n - 2) + T[0] * g(n - 1);
            let (mut middle, mut excess) = (0.0, 0.0);
            for i in 4..n - 4 {
                let y = g(i) - excess;
                let t = middle + y;
                excess = (t - middle) - y;
                middle = t;
            }
            start + end + middle - excess * 0.5
        }
    };
    sum * dx
}
