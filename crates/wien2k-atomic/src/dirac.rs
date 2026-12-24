//! Bound states of the radial Dirac equation in a spherical potential.
//!
//! With energies in Hartree, `P = r g` and `Q = r c f` scaled as in WIEN2k obey
//!
//! ```text
//! dP/dr = -kappa/r P + (2c + (E - V)/c) Q
//! dQ/dr =  kappa/r Q - (E - V)/c P
//! ```
//!
//! The method is that of J. P. Desclaux (`resld.f`, `inouh.f`, `inth.f`): a power series next to the
//! nucleus, a five-point predictor-corrector outward to the classical turning point while nodes are
//! counted, the same formula inward from the exponential tail, and an energy correction from the jump of
//! `Q` where the two solutions meet.

use std::fmt;
use wien2k_core::{Error, Result};
use wien2k_math::mesh::integrate;

/// Speed of light used for relativistic calculations, in atomic units.
pub use wien2k_core::constants::legacy::SPEED_OF_LIGHT;
/// Speed of light that makes the equation nonrelativistic.
pub const NONRELATIVISTIC: f64 = 1e30;

/// Quantum numbers `n` and `kappa` of an electron shell.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Shell {
    /// Principal quantum number.
    pub n: i32,
    /// `-(l+1)` for `j = l + 1/2`, `l` for `j = l - 1/2`.
    pub kappa: i32,
}

impl Shell {
    /// Shell with `0 <= l < n` and `l <= 4`.
    ///
    /// # Errors
    /// If there is no such shell.
    pub fn new(n: i32, kappa: i32) -> Result<Self> {
        let shell = Self { n, kappa };
        if kappa == 0 || !(1..=9).contains(&n) || shell.l() >= n || shell.l() > 4 {
            return Err(Error::Invalid(format!("no shell has n={n}, kappa={kappa}")));
        }
        Ok(shell)
    }

    /// Orbital angular momentum.
    pub fn l(self) -> i32 {
        if self.kappa < 0 {
            -self.kappa - 1
        } else {
            self.kappa
        }
    }

    /// Number of electrons in the full shell.
    pub fn capacity(self) -> i32 {
        2 * self.kappa.abs()
    }

    /// WIEN2k's two-character name of `l` and `j`: `P*` is p1/2, `P ` is p3/2.
    pub fn symbol(self) -> &'static str {
        const NAMES: [[&str; 2]; 5] = [["S ", "S*"], ["P ", "P*"], ["D ", "D*"], ["F ", "F*"], ["G ", "G*"]];
        NAMES[self.l() as usize][usize::from(self.kappa > 0)]
    }

    /// Exponent of `r` in `P` and `Q` at a point nucleus of charge `z`.
    ///
    /// # Errors
    /// If the nuclear charge is too large for a bound state.
    pub fn origin_exponent(self, z: f64, c: f64) -> Result<f64> {
        let g2 = f64::from(self.kappa * self.kappa) - z * z / (c * c);
        if g2 > 0.0 {
            Ok(g2.sqrt())
        } else {
            Err(Error::Invalid(format!(
                "no {self} state exists for a nuclear charge of {z}"
            )))
        }
    }

    /// Energy to start the search with.
    pub fn start_energy(self, z: f64) -> f64 {
        let n = f64::from(self.n);
        -z * z / (4.0 * n * n)
    }

    /// Value of `Q / r^gamma` at the nucleus to start with; its sign makes the last lobe of `P` positive.
    pub fn start_slope(self) -> f64 {
        let sign = if (self.n - self.l()) % 2 == 0 { -1 } else { 1 };
        f64::from(sign * self.kappa.signum())
    }
}

impl fmt::Display for Shell {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}{}", self.n, self.symbol())
    }
}

/// Small differences between the copies of the solver in `lstart` and `lcore`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Normalization {
    /// `lstart`: Simpson's rule plus the charge below the first mesh point.
    WithOrigin,
    /// `lcore`: WIEN2k's general quadrature, from the first mesh point.
    MeshOnly,
}

/// A spherical potential and how to solve in it.
#[derive(Debug, Clone, Copy)]
pub struct Solver<'a> {
    /// Mesh points, an odd number of them, spaced logarithmically.
    pub r: &'a [f64],
    /// Logarithmic step.
    pub dx: f64,
    /// Potential in Hartree.
    pub v: &'a [f64],
    /// Charge of the point nucleus.
    pub z: f64,
    /// Speed of light.
    pub c: f64,
    /// Relative accuracy of the energy.
    pub tolerance: f64,
    /// Limit on the number of energy corrections.
    pub max_corrections: usize,
    /// Quadrature for the norm.
    pub normalization: Normalization,
}

/// Normalized bound state.
#[derive(Debug, Clone, PartialEq)]
pub struct BoundState {
    /// Energy in Hartree.
    pub energy: f64,
    /// `Q / r^gamma` at the nucleus.
    pub slope: f64,
    /// Large component times `r`.
    pub p: Vec<f64>,
    /// Small component times `r`.
    pub q: Vec<f64>,
    /// `dP/dr - P/r`, the radial derivative of the large component times `r`.
    pub dp: Vec<f64>,
    /// `dQ/dr - Q/r`
    pub dq: Vec<f64>,
    /// Number of points before the functions are set to zero.
    pub extent: usize,
    /// False if the corrections ran out before the energy reached the accuracy.
    pub converged: bool,
}

/// Why no bound state was found.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Failure {
    /// The potential including the centrifugal term is nowhere attractive.
    NotAttractive,
    /// There is no classically allowed region at the trial energies.
    NoAllowedRegion,
    /// The power series at the nucleus does not converge.
    Series,
    /// The start of the function has the wrong sign.
    WrongSign,
    /// The state would have positive energy.
    Unbound,
    /// Too many nodes at every energy above the potential minimum.
    TooManyNodes,
    /// Inner and outer solution have opposite signs.
    CannotMatch,
}

impl Failure {
    /// `NSTOP` code of the original program.
    pub fn code(self) -> i32 {
        match self {
            Self::NotAttractive => 17,
            Self::NoAllowedRegion => 28,
            Self::Series => 45,
            Self::WrongSign => 53,
            Self::Unbound => 206,
            Self::TooManyNodes => 210,
            Self::CannotMatch => 312,
        }
    }
}

impl fmt::Display for Failure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let text = match self {
            Self::NotAttractive => "the potential is not attractive",
            Self::NoAllowedRegion => "no classically allowed region",
            Self::Series => "the series at the nucleus does not converge",
            Self::WrongSign => "wrong sign at the nucleus",
            Self::Unbound => "the energy would be positive",
            Self::TooManyNodes => "too many nodes",
            Self::CannotMatch => "inner and outer solution do not match",
        };
        write!(f, "{text} (NSTOP={})", self.code())
    }
}

/// `x^n` as gfortran evaluates it for a variable integer exponent.
pub(crate) fn power(x: f64, n: i32) -> f64 {
    let (mut k, mut square) = (n.unsigned_abs(), x);
    let mut y = if k % 2 == 1 { x } else { 1.0 };
    while k > 1 {
        k >>= 1;
        square *= square;
        if k % 2 == 1 {
            y *= square;
        }
    }
    if n < 0 {
        1.0 / y
    } else {
        y
    }
}

/// The predictor-corrector: last five values of `r dP/dr`, `r dQ/dr`, and constants of the equation.
struct Stepper {
    p: [f64; 5],
    q: [f64; 5],
    kappa: f64,
    /// Energy over the speed of light.
    energy: f64,
    c: f64,
    two_c: f64,
    /// Step over 720, negative inward.
    step: f64,
}

impl Stepper {
    /// Advance `P, Q` by one point; returns also `dP/dr - P/r` and `dQ/dr - Q/r`.
    fn advance(&mut self, p: f64, q: f64, v: f64, r: f64) -> [f64; 4] {
        let predict = |y: f64, d: &[f64; 5]| {
            y + self.step * ((251.0 * d[0] + 2616.0 * d[2] + 1901.0 * d[4]) - (1274.0 * d[1] + 2774.0 * d[3]))
        };
        let correct = |y: f64, d: &[f64; 5]| {
            y + self.step * ((106.0 * d[1] + 646.0 * d[3] + 251.0 * d[4]) - (19.0 * d[0] + 264.0 * d[2]))
        };
        let (p1, q1) = (predict(p, &self.p), predict(q, &self.q));
        self.p.copy_within(1.., 0);
        self.q.copy_within(1.., 0);
        let w = (self.energy - v / self.c) * r;
        let (kappa, a) = (self.kappa, self.two_c * r + w);
        let slopes = |p: f64, q: f64| (-kappa * p + a * q, kappa * q - w * p);
        (self.p[4], self.q[4]) = slopes(p1, q1);
        // The mixture of both cancels the leading error term.
        const CORRECTED: f64 = 475.0 / 502.0;
        const PREDICTED: f64 = 27.0 / 502.0;
        let p = CORRECTED * correct(p, &self.p) + PREDICTED * p1;
        let q = CORRECTED * correct(q, &self.q) + PREDICTED * q1;
        (self.p[4], self.q[4]) = slopes(p, q);
        [p, q, self.p[4] / r - p / r, self.q[4] / r - q / r]
    }
}

impl Solver<'_> {
    /// Power series for the first five points, without the factor `r^gamma`.
    ///
    /// Returns `P`, `Q` and their logarithmic derivatives times the functions.
    fn series(&self, kappa: f64, gamma: f64, slope: f64, energy: f64) -> std::result::Result<[[f64; 5]; 4], Failure> {
        let zc = self.z / self.c;
        let (a1, a2) = (-zc, self.v[0] / self.c + zc / self.r[0] - energy);
        let mut pm = if kappa <= 0.0 {
            (kappa - gamma) / zc
        } else {
            zc / (kappa + gamma)
        } * slope;
        let mut qm = slope;
        let (mut p, mut q) = ([pm; 5], [qm; 5]);
        let (mut dp, mut dq) = ([pm * gamma; 5], [qm * gamma; 5]);
        for m in 1..=20 {
            let dm = f64::from(m) + gamma;
            let sum = dm * dm - kappa * kappa + a1 * a1;
            let qr = (self.c + self.c - a2) * qm;
            let pr = a2 * pm;
            (pm, qm) = (((dm - kappa) * qr - a1 * pr) / sum, ((dm + kappa) * pr + a1 * qr) / sum);
            // Like the original, stop once the points nearest to the nucleus have converged.
            let mut done = false;
            for i in 0..5 {
                let rm = power(self.r[i], m);
                let (tp, tq) = (pm * rm, qm * rm);
                if m > 1 && (tp / p[i]).abs() <= self.tolerance && (tq / q[i]).abs() <= self.tolerance {
                    done = true;
                }
                p[i] += tp;
                q[i] += tq;
                dp[i] += tp * dm;
                dq[i] += tq * dm;
            }
            if done {
                return Ok([p, q, dp, dq]);
            }
        }
        Err(Failure::Series)
    }

    /// Bound state `shell`, starting from `energy` and `slope`.
    ///
    /// # Errors
    /// The reason if there is none.
    ///
    /// # Panics
    /// If the mesh has fewer than 15 points, an even number of them, or fewer than the potential.
    pub fn bound_state(&self, shell: Shell, energy: f64, slope: f64) -> std::result::Result<BoundState, Failure> {
        let (r, v, z, c) = (self.r, self.v, self.z, self.c);
        let np = r.len();
        assert!(np >= 15 && np % 2 == 1 && v.len() == np, "unsuitable radial mesh");
        let kappa = f64::from(shell.kappa);
        let gamma = (kappa * kappa - z * z / (c * c)).sqrt();
        self.bound_state_with(shell, gamma, energy, slope)
    }

    pub(crate) fn bound_state_with(
        &self,
        shell: Shell,
        gamma: f64,
        energy: f64,
        slope: f64,
    ) -> std::result::Result<BoundState, Failure> {
        let (r, v, z, c) = (self.r, self.v, self.z, self.c);
        let np = r.len();
        let kappa = f64::from(shell.kappa);
        let l = shell.l();
        let centrifugal = f64::from(l * (l + 1) / 2);
        // Zeros of P, counting the one at the nucleus.
        let nodes = shell.n - l;
        let n = f64::from(shell.n);
        let effective = |i: usize| v[i] + centrifugal / (r[i] * r[i]);
        let floor = if l == 0 {
            -z * z / (1.5 * n * n)
        } else {
            let floor = (1..np).fold(effective(0), |m, i| if effective(i) <= m { effective(i) } else { m });
            if floor >= 0.0 {
                return Err(Failure::NotAttractive);
            }
            floor
        };
        let mut e = if energy <= floor { floor * 0.5 } else { energy };
        let step = match self.normalization {
            // The digits given in the original, which are not the double nearest to 1/720.
            Normalization::WithOrigin => self.dx * 0.138_888_888_888_888_8E-2,
            Normalization::MeshOnly => self.dx * (1.0 / 720.0),
        };

        let [mut p, mut q, mut dp, mut dq] = [(); 4].map(|()| vec![0.0; np]);
        let (mut matching, mut last) = (0, 0);
        let mut keep_matching = false;
        let mut found = 0;
        let mut corrections = 0;
        let (norm, converged) = loop {
            // Matching point: outermost point where the electron is classically allowed.
            if !keep_matching {
                loop {
                    matching = (0..=np - 7)
                        .rev()
                        .step_by(2)
                        .find(|&i| effective(i) - e <= 0.0)
                        .unwrap_or(0);
                    if matching > 4 {
                        break;
                    }
                    e *= 0.5;
                    if e >= -self.tolerance || found > nodes {
                        return Err(Failure::NoAllowedRegion);
                    }
                }
            }

            // Outward.
            let ec = e / c;
            let [sp, sq, sdp, sdq] = self.series(kappa, gamma, slope, ec)?;
            let mut stepper = Stepper {
                p: [0.0; 5],
                q: [0.0; 5],
                kappa,
                energy: ec,
                c,
                two_c: c + c,
                step,
            };
            found = 1;
            for i in 0..5 {
                let factor = r[i].powf(gamma);
                if i > 0 && p[i - 1] != 0.0 && sp[i] / p[i - 1] <= 0.0 {
                    found += 1;
                }
                p[i] = sp[i] * factor;
                q[i] = sq[i] * factor;
                stepper.p[i] = sdp[i] * factor;
                stepper.q[i] = sdq[i] * factor;
                dp[i] = stepper.p[i] / r[i] - p[i] / r[i];
                dq[i] = stepper.q[i] / r[i] - q[i] / r[i];
            }
            let sign = if nodes % 2 == 0 { -1.0 } else { 1.0 };
            if p[0] * sign <= 0.0 || sign * kappa * q[0] < 0.0 {
                return Err(Failure::WrongSign);
            }
            for i in 5..=matching {
                [p[i], q[i], dp[i], dq[i]] = stepper.advance(p[i - 1], q[i - 1], v[i], r[i]);
                if p[i - 1] != 0.0 && p[i] / p[i - 1] <= 0.0 {
                    found += 1;
                    if found > nodes {
                        break;
                    }
                }
            }
            if found > nodes {
                e *= 1.2;
                if e > floor {
                    continue;
                }
                return Err(Failure::TooManyNodes);
            }
            if found < nodes {
                e *= 0.8;
                if e < -self.tolerance {
                    continue;
                }
                return Err(Failure::Unbound);
            }

            // Inward from the point where the function has decayed.
            let (p_out, q_out) = (p[matching], q[matching]);
            if !keep_matching {
                last = (0..np)
                    .rev()
                    .step_by(2)
                    .find(|&i| (v[i] - e) * r[i] * r[i] <= 300.0)
                    .unwrap_or(0);
            }
            let decay = (-e * (2.0 + ec / c)).sqrt();
            let ratio = -decay / (c + c + ec);
            stepper.step = -step;
            if last < matching + 5 {
                return Err(Failure::CannotMatch);
            }
            for i in 0..5 {
                let j = last - i;
                p[j] = (-decay * r[j]).exp();
                q[j] = ratio * p[j];
                stepper.p[i] = -decay * p[j] * r[j];
                stepper.q[i] = ratio * stepper.p[i];
                dp[j] = stepper.p[i] / r[j] - p[j] / r[j];
                dq[j] = stepper.q[i] / r[j] - q[j] / r[j];
            }
            for j in (matching..=last - 5).rev() {
                [p[j], q[j], dp[j], dq[j]] = stepper.advance(p[j + 1], q[j + 1], v[j], r[j]);
            }
            let scale = p_out / p[matching];
            if scale <= 0.0 || scale.is_nan() {
                return Err(Failure::CannotMatch);
            }
            for f in [&mut p, &mut q, &mut dp, &mut dq] {
                f[matching..=last].iter_mut().for_each(|x| *x *= scale);
            }

            // Norm, and energy correction from the jump of Q.
            let density = |i: usize| p[i] * p[i] + q[i] * q[i];
            let norm = match self.normalization {
                Normalization::MeshOnly => {
                    let d: Vec<f64> = (0..=last).map(density).collect();
                    integrate(r, (r[1] / r[0]).ln(), &d)
                }
                Normalization::WithOrigin => {
                    let mut s = 3.0 * r[0] * density(0) / (self.dx * (gamma + gamma + 1.0));
                    for i in (2..=last).step_by(2) {
                        s = s + r[i] * density(i) + 4.0 * r[i - 1] * density(i - 1) + r[i - 2] * density(i - 2);
                    }
                    self.dx * (s + r[matching] * (q_out * q_out - q[matching] * q[matching])) * 0.3333333333333333
                }
            };
            let mut change = p[matching] * (q_out - q[matching]) * c / norm;
            let mut relative = (change / e).abs();
            if relative <= self.tolerance {
                break (norm, true);
            }
            while e + change >= 0.0 {
                change *= 0.5;
                relative *= 0.5;
                if relative <= self.tolerance {
                    return Err(Failure::Unbound);
                }
            }
            e += change;
            keep_matching = relative <= 0.1;
            corrections += 1;
            if corrections > self.max_corrections {
                break (norm, false);
            }
        };

        let norm = norm.sqrt();
        for f in [&mut p, &mut q, &mut dp, &mut dq] {
            f[..=last].iter_mut().for_each(|x| *x /= norm);
            f[last + 1..].fill(0.0);
        }
        Ok(BoundState {
            energy: e,
            slope: slope / norm,
            p,
            q,
            dp,
            dq,
            extent: last + 1,
            converged,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use wien2k_math::mesh::RadialMesh;

    fn hydrogenic(z: f64, c: f64, normalization: Normalization, shell: Shell) -> (RadialMesh, BoundState) {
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
            normalization,
        };
        let s = solver
            .bound_state(shell, shell.start_energy(z), shell.start_slope())
            .unwrap();
        (mesh, s)
    }

    /// Sommerfeld's formula for hydrogen-like ions.
    #[test]
    fn exact_dirac_energies() {
        let c = SPEED_OF_LIGHT;
        for z in [1.0, 14.0, 47.0, 92.0] {
            for (n, kappa) in [(1, -1), (2, -1), (2, 1), (2, -2), (3, 2), (4, -4), (5, 1), (6, -1)] {
                let shell = Shell::new(n, kappa).unwrap();
                let a = z / c;
                let k = f64::from(kappa.abs());
                let reduced = f64::from(n) - k + (k * k - a * a).sqrt();
                let root = (1.0 + (a / reduced).powi(2)).sqrt();
                let exact = -c * c * (a / reduced).powi(2) / (root * (1.0 + root));
                for rule in [Normalization::WithOrigin, Normalization::MeshOnly] {
                    let (_, s) = hydrogenic(z, c, rule, shell);
                    assert!(s.converged);
                    assert!(
                        (s.energy / exact - 1.0).abs() < 1e-8,
                        "{shell} Z={z}: {} {exact}",
                        s.energy
                    );
                }
            }
        }
    }

    #[test]
    fn nonrelativistic_limit() {
        for (n, kappa) in [(1, -1), (2, -1), (2, 1), (2, -2), (3, -3)] {
            let (mesh, s) = hydrogenic(
                10.0,
                NONRELATIVISTIC,
                Normalization::MeshOnly,
                Shell::new(n, kappa).unwrap(),
            );
            assert!((s.energy * f64::from(n * n) + 50.0).abs() < 1e-6);
            if n == 1 {
                for (r, p) in mesh.r().iter().zip(&s.p).take(s.extent) {
                    assert!((p - 2.0 * 10f64.powf(1.5) * r * (-10.0 * r).exp()).abs() < 1e-6);
                }
            }
        }
    }

    #[test]
    fn no_bound_state() {
        let mesh = RadialMesh::with_step(1e-4, 0.02, 601);
        let v: Vec<f64> = mesh.r().iter().map(|r| -1.0 / r * (-3.0 * r).exp()).collect();
        let solver = Solver {
            r: mesh.r(),
            dx: mesh.dx(),
            v: &v,
            z: 1.0,
            c: SPEED_OF_LIGHT,
            tolerance: 1e-13,
            max_corrections: 60,
            normalization: Normalization::MeshOnly,
        };
        let shell = Shell::new(3, -3).unwrap();
        assert!(solver.bound_state(shell, -0.05, shell.start_slope()).is_err());
        assert!(Shell::new(2, 2).is_err());
    }
}
