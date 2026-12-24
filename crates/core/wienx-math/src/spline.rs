//! Cubic splines through tabulated functions (`spline.f`, after Forsythe, Malcolm and Moler).

/// Spline `y_i + b_i d + c_i d^2 + e_i d^3` with `d = x - x_i`. The third derivative at each end is that
/// of the cubic through the four points there.
#[derive(Debug, Clone, PartialEq)]
pub struct Spline {
    b: Vec<f64>,
    c: Vec<f64>,
    d: Vec<f64>,
}

impl Spline {
    /// Spline through the points `(x, y)`, `x` increasing.
    ///
    /// # Panics
    /// If there are fewer than four points or the lengths differ.
    pub fn new(x: &[f64], y: &[f64]) -> Self {
        let n = x.len();
        assert!(n >= 4 && y.len() == n, "spline needs four points");
        let (mut b, mut c, mut d) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        d[0] = x[1] - x[0];
        c[1] = (y[1] - y[0]) / d[0];
        for i in 1..n - 1 {
            d[i] = x[i + 1] - x[i];
            b[i] = 2.0 * (d[i - 1] + d[i]);
            c[i + 1] = (y[i + 1] - y[i]) / d[i];
            c[i] = c[i + 1] - c[i];
        }
        b[0] = -d[0];
        b[n - 1] = -d[n - 2];
        c[0] = c[2] / (x[3] - x[1]) - c[1] / (x[2] - x[0]);
        c[n - 1] = c[n - 2] / (x[n - 1] - x[n - 3]) - c[n - 3] / (x[n - 2] - x[n - 4]);
        c[0] = c[0] * (d[0] * d[0]) / (x[3] - x[0]);
        c[n - 1] = -c[n - 1] * (d[n - 2] * d[n - 2]) / (x[n - 1] - x[n - 4]);
        for i in 1..n {
            let t = d[i - 1] / b[i - 1];
            b[i] -= t * d[i - 1];
            c[i] -= t * c[i - 1];
        }
        c[n - 1] /= b[n - 1];
        for i in (0..n - 1).rev() {
            c[i] = (c[i] - d[i] * c[i + 1]) / b[i];
        }
        b[n - 1] = (y[n - 1] - y[n - 2]) / d[n - 2] + d[n - 2] * (c[n - 2] + 2.0 * c[n - 1]);
        for i in 0..n - 1 {
            b[i] = (y[i + 1] - y[i]) / d[i] - d[i] * (c[i + 1] + 2.0 * c[i]);
            d[i] = (c[i + 1] - c[i]) / d[i];
            c[i] *= 3.0;
        }
        c[n - 1] *= 3.0;
        d[n - 1] = d[n - 2];
        Self { b, c, d }
    }

    /// First derivative at the points.
    pub fn slopes(&self) -> &[f64] {
        &self.b
    }

    /// Coefficient of the cubic term in each interval: a sixth of the third derivative.
    pub fn third(&self) -> &[f64] {
        &self.d
    }

    /// First derivative at the points, every second one taken from the right end of its interval.
    ///
    /// Equal to [`slopes`](Self::slopes) up to rounding. `sevald.f`, which remembers the last interval,
    /// evaluates a sweep over the points this way.
    pub fn slopes_by_sweep(&self, x: &[f64]) -> Vec<f64> {
        (0..self.b.len())
            .map(|j| {
                let i = j - j % 2;
                let dx = x[j] - x[i];
                self.b[i] + dx * (2.0 * self.c[i] + 3.0 * dx * self.d[i])
            })
            .collect()
    }
}

/// Derivative of `f(r)` tabulated at `r > 0`, continued to negative `r` as an odd function (`dergl.f`).
///
/// # Panics
/// As [`Spline::new`], for the doubled number of points.
pub fn derivative_of_odd(r: &[f64], f: &[f64]) -> Vec<f64> {
    let mirror = |v: &[f64]| -> Vec<f64> { v.iter().rev().map(|x| -x).chain(v.iter().copied()).collect() };
    Spline::new(&mirror(r), &mirror(f)).slopes()[r.len()..].to_vec()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cubic_is_exact() {
        let x: Vec<f64> = (0..9).map(|i| (0.2 * f64::from(i)).exp()).collect();
        let y: Vec<f64> = x.iter().map(|x| 1.0 - x + 0.5 * x.powi(3)).collect();
        let s = Spline::new(&x, &y);
        for ((x, a), b) in x.iter().zip(s.slopes()).zip(s.slopes_by_sweep(&x)) {
            assert!((a - (1.5 * x * x - 1.0)).abs() < 1e-11);
            assert!((a - b).abs() < 1e-11);
        }
        let odd: Vec<f64> = x.iter().map(|x| x - 0.1 * x.powi(3)).collect();
        for (x, d) in x.iter().zip(derivative_of_odd(&x, &odd)) {
            assert!((d - (1.0 - 0.3 * x * x)).abs() < 1e-11);
        }
    }
}
