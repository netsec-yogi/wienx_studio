//! Bands and momenta beside a k-point from the momentum matrix elements at it (k·p).
//!
//! In the states `|n>` of a k-point the Hamiltonian of the point `k + q` is
//! `H_nm = (ε_n + q²) δ_nm + 2 q·p_nm` (Rydberg, `p = <n|-i∇|m>` in bohr⁻¹): exact for all states, and for the
//! lowest of a finite number of them as good as the higher ones are far. Its eigenvalues are the bands at
//! `k + q` and its eigenvectors `c` give the momenta there, `p'_nm = Σ c*_in p_ij c_jm + q δ_nm`, so that a mesh
//! of k-points can be made finer without a new diagonalisation of the full problem. The narrow places where two
//! bands meet and their velocities turn, which a mesh has to resolve for the plasma frequency of a metal, are
//! given exactly by the two bands themselves.
//!
//! The method for LAPW: C. Persson and C. Ambrosch-Draxl, Comput. Phys. Commun. 177, 280 (2007).

use crate::momentum::symmetrized;
use crate::valence::lattice::M3;
use num_complex::Complex64;
use wienx_core::{Error, Result};
use wienx_linear_algebra::{Backend, Matrix};

/// States of one k-point closer in energy than this, in Ry, are taken as degenerate.
pub const DEGENERATE: f64 = 1.0e-6;

/// The lowest states of one k-point with the momentum elements between them.
#[derive(Debug, Clone)]
pub struct Bands {
    size: usize,
    energies: Vec<f64>,
    /// Per Cartesian direction the matrix `p[i * size + j] = <i|p|j>`.
    p: [Vec<Complex64>; 3],
    /// Per state the part of `q²` that the states left out take away from it (see [`Bands::fit`]).
    curvature: Vec<f64>,
}

/// `f(0)`, ..., `f(n - 1)` in this order, worked out by at most `threads` threads at a time.
pub fn in_parallel<T: Send>(threads: usize, n: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let threads = threads.clamp(1, n.max(1));
    if threads == 1 {
        return (0..n).map(f).collect();
    }
    let chunk = n.div_ceil(threads);
    let f = &f;
    std::thread::scope(|scope| {
        let handles: Vec<_> = (0..n)
            .step_by(chunk)
            .map(|start| scope.spawn(move || (start..(start + chunk).min(n)).map(f).collect::<Vec<T>>()))
            .collect();
        handles
            .into_iter()
            .flat_map(|h| h.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic)))
            .collect()
    })
}

/// How well the bands beside a k-point meet the eigenvalues of its neighbours.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Fit {
    /// Largest difference to an eigenvalue of a neighbour before the fit, Ry.
    pub before: f64,
    /// The same after it.
    pub after: f64,
    /// Sum of the squares of the differences after the fit, Ry².
    pub squares: f64,
    /// How many eigenvalues were compared.
    pub compared: usize,
}

/// The bands at a point beside the k-point.
#[derive(Debug, Clone, PartialEq)]
pub struct Beside {
    /// Energies of the lowest bands, Ry, ascending.
    pub energies: Vec<f64>,
    /// For each of them the products of its own momentum, averaged over the operations: Re xx, yy, zz, xy, xz,
    /// yz. Degenerate states share the trace over their set.
    pub own: Vec<[f64; 6]>,
}

impl Fit {
    /// Takes the comparison of another k-point in.
    pub fn add(&mut self, other: &Fit) {
        self.before = self.before.max(other.before);
        self.after = self.after.max(other.after);
        self.squares += other.squares;
        self.compared += other.compared;
    }
}

impl Bands {
    /// From the energies of the lowest `energies.len()` states and the elements of the pairs `n1 <= n2` in the
    /// order `n1` ascending, then `n2` up to `total` states (that of `momentum::Elements`).
    ///
    /// # Errors
    /// If the pairs do not reach the states asked for.
    pub fn new(energies: &[f64], pairs: &[[Complex64; 3]], total: usize) -> Result<Self> {
        let size = energies.len();
        if size == 0 || size > total {
            return Err(Error::Invalid(format!(
                "k.p: {size} states asked for, the k-point has {total}"
            )));
        }
        let mut p: [Vec<Complex64>; 3] = std::array::from_fn(|_| vec![Complex64::default(); size * size]);
        for a in 0..size {
            for b in a..size {
                let Some(element) = pairs.get(((2 * total - a - 1) * a) / 2 + b) else {
                    return Err(Error::Invalid(format!(
                        "k.p: the momentum elements do not reach the pair of the states {} and {}",
                        a + 1,
                        b + 1
                    )));
                };
                for (matrix, value) in p.iter_mut().zip(element) {
                    matrix[a * size + b] = *value;
                    matrix[b * size + a] = value.conj();
                }
            }
        }
        Ok(Self {
            size,
            energies: energies.to_vec(),
            p,
            curvature: vec![0.0; size],
        })
    }

    fn hamiltonian(&self, q: [f64; 3]) -> Matrix {
        let n = self.size;
        let q2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
        Matrix::from_fn(n, n, |i, j| {
            let at = i * n + j;
            let mut value = (self.p[0][at] * q[0] + self.p[1][at] * q[1] + self.p[2][at] * q[2]) * 2.0;
            if i == j {
                // the diagonal is real: what the elements have there beside it is rounding
                value = Complex64::new(value.re + self.energies[i] + (1.0 - self.curvature[i]) * q2, 0.0);
            }
            value
        })
    }

    /// Fits what the states that are left out do to the bands, from the eigenvalues of neighbouring k-points.
    ///
    /// The states of the k-point are not all states: the higher ones are cut off, and the basis of LAPW at one
    /// k-point does not hold the states of another in full. Both press a band down in second order, by a
    /// multiple of `q²` that depends on what the state is made of (little for a free electron, most of `q²`
    /// for a d state). That multiple is found here for every state: `neighbours` are distances `q` with the
    /// eigenvalues that the full calculation has there, lowest first; the difference of each band to its
    /// eigenvalue is given back to the states by their share in the band, a few times over. Only the eigenvalues
    /// from `window.0` to `window.1` are compared for the result.
    ///
    /// # Errors
    /// If a diagonalisation fails.
    pub fn fit(
        &mut self,
        neighbours: &[([f64; 3], &[f64])],
        bands: usize,
        window: (f64, f64),
        threads: usize,
    ) -> Result<Fit> {
        let n = self.size;
        let mut fit = Fit::default();
        const ROUNDS: usize = 4;
        for round in 0..=ROUNDS {
            let mut sums = vec![(0.0, 0.0); n];
            let (mut worst, mut squares) = (0.0_f64, 0.0);
            let mut compared = 0;
            let beside: Vec<&([f64; 3], &[f64])> = neighbours
                .iter()
                .filter(|(q, _)| q[0] * q[0] + q[1] * q[1] + q[2] * q[2] >= 1.0e-12)
                .collect();
            let solved = in_parallel(threads, beside.len(), |i| {
                wienx_faer::Faer
                    .hermitian_eigen(&self.hamiltonian(beside[i].0))
                    .map_err(|e| Error::Invalid(format!("k.p: {e}")))
            });
            for ((q, actual), eigen) in beside.into_iter().zip(solved) {
                let eigen = eigen?;
                let q2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
                let c = eigen.vectors.as_slice();
                for band in 0..bands.min(n).min(actual.len()) {
                    let difference = eigen.values[band] - actual[band];
                    if actual[band] >= window.0 && actual[band] <= window.1 {
                        worst = worst.max(difference.abs());
                        squares += difference * difference;
                        compared += 1;
                    }
                    for (state, sum) in sums.iter_mut().enumerate() {
                        let share = c[band * n + state].norm_sqr();
                        sum.0 += share * difference / q2;
                        sum.1 += share;
                    }
                }
            }
            if round == 0 {
                fit.before = worst;
            }
            fit.after = worst;
            fit.squares = squares;
            fit.compared = compared;
            if round == ROUNDS {
                break;
            }
            for (curvature, (sum, shares)) in self.curvature.iter_mut().zip(&sums) {
                // a state that takes little part in the bands compared stays as it is
                if *shares > 0.5 {
                    *curvature += sum / shares;
                }
            }
        }
        Ok(fit)
    }

    /// Number of states.
    pub fn size(&self) -> usize {
        self.size
    }

    /// The bands at `k + q` up to the energy `limit` (at least the lowest `lower`) with the products of the
    /// momentum elements between them, averaged over the operations (Re xx, yy, zz, xy, xz, yz), for the pairs
    /// `n1 <= n2` with `n1` among the lowest `lower` bands: in the order `n1` ascending, then `n2`, as
    /// `case.symmat` has them.
    ///
    /// # Errors
    /// If the diagonalisation fails.
    pub fn pairs(&self, q: [f64; 3], lower: usize, limit: f64, operations: &[M3]) -> Result<(Vec<f64>, Vec<Vec<f64>>)> {
        let n = self.size;
        let lower = lower.min(n);
        let eigen = wienx_faer::Faer
            .hermitian_eigen(&self.hamiltonian(q))
            .map_err(|e| Error::Invalid(format!("k.p: {e}")))?;
        let keep = eigen.values.iter().filter(|e| **e <= limit).count().max(lower);
        let c = eigen.vectors.as_slice();
        // pc[a][i * keep + m] = Σ_j p_a(i, j) c(j, m)
        let pc: [Vec<Complex64>; 3] = std::array::from_fn(|a| {
            let mut out = vec![Complex64::default(); n * keep];
            for i in 0..n {
                let row = &self.p[a][i * n..(i + 1) * n];
                for m in 0..keep {
                    let column = &c[m * n..(m + 1) * n];
                    out[i * keep + m] = row.iter().zip(column).map(|(p, c)| p * c).sum();
                }
            }
            out
        });
        let mut rows = Vec::with_capacity(lower * keep);
        for left in 0..lower {
            for right in left..keep {
                let element: [Complex64; 3] = std::array::from_fn(|a| {
                    let mut sum: Complex64 = (0..n).map(|i| c[left * n + i].conj() * pc[a][i * keep + right]).sum();
                    let left_out: Complex64 = (0..n)
                        .map(|i| c[left * n + i].conj() * c[right * n + i] * self.curvature[i])
                        .sum();
                    if left == right {
                        sum += q[a];
                    }
                    sum - left_out * q[a]
                });
                rows.push(symmetrized(element, operations)[..6].to_vec());
            }
        }
        Ok((eigen.values[..keep].to_vec(), rows))
    }

    /// The lowest `keep` bands at `k + q` (`q` Cartesian in the axes of the elements, bohr⁻¹).
    ///
    /// # Errors
    /// If the diagonalisation fails.
    pub fn beside(&self, q: [f64; 3], keep: usize, operations: &[M3]) -> Result<Beside> {
        let n = self.size;
        let keep = keep.min(n);
        let h = self.hamiltonian(q);
        let eigen = wienx_faer::Faer
            .hermitian_eigen(&h)
            .map_err(|e| Error::Invalid(format!("k.p: {e}")))?;
        let c = eigen.vectors.as_slice();
        // pc[a][i * keep + m] = Σ_j p_a(i, j) c(j, m)
        let pc: [Vec<Complex64>; 3] = std::array::from_fn(|a| {
            let mut out = vec![Complex64::default(); n * keep];
            for i in 0..n {
                let row = &self.p[a][i * n..(i + 1) * n];
                for m in 0..keep {
                    let column = &c[m * n..(m + 1) * n];
                    out[i * keep + m] = row.iter().zip(column).map(|(p, c)| p * c).sum();
                }
            }
            out
        });
        let element = |left: usize, right: usize| -> [Complex64; 3] {
            std::array::from_fn(|a| {
                let mut sum: Complex64 = (0..n).map(|i| c[left * n + i].conj() * pc[a][i * keep + right]).sum();
                // the part of q that the states left out take away goes with the share of each state
                let left_out: Complex64 = (0..n)
                    .map(|i| c[left * n + i].conj() * c[right * n + i] * self.curvature[i])
                    .sum();
                if left == right {
                    sum += q[a];
                }
                sum -= left_out * q[a];
                sum
            })
        };
        let energies = eigen.values[..keep].to_vec();
        let mut own = Vec::with_capacity(keep);
        let mut start = 0;
        while start < keep {
            let mut end = start + 1;
            while end < keep && (energies[end] - energies[end - 1]).abs() < DEGENERATE {
                end += 1;
            }
            let mut trace = [0.0; 6];
            for left in start..end {
                for right in left..end {
                    let twice = if left == right { 1.0 } else { 2.0 };
                    let products = symmetrized(element(left, right), operations);
                    for (sum, value) in trace.iter_mut().zip(&products[..6]) {
                        *sum += twice * value;
                    }
                }
            }
            let share = trace.map(|t| t / (end - start) as f64);
            own.extend(std::iter::repeat_n(share, end - start));
            start = end;
        }
        Ok(Beside { energies, own })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const ONE: [M3; 1] = [[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]];

    /// Five states with made-up Hermitian elements.
    fn model() -> Bands {
        let energies = [-0.4, -0.1, 0.05, 0.3, 0.9];
        let total = 5;
        let mut pairs = Vec::new();
        let mut seed = 0.37_f64;
        let mut next = || {
            seed = (seed * 997.0 + 0.123).fract();
            seed - 0.5
        };
        for a in 0..total {
            for b in a..total {
                pairs.push(std::array::from_fn(|_| {
                    if a == b {
                        Complex64::new(next(), 0.0)
                    } else {
                        Complex64::new(next(), next())
                    }
                }));
            }
        }
        Bands::new(&energies, &pairs, total).unwrap()
    }

    #[test]
    fn at_the_point_itself_nothing_changes() {
        let bands = model();
        let found = bands.beside([0.0; 3], 5, &ONE).unwrap();
        for (n, e) in found.energies.iter().enumerate() {
            assert!((e - bands.energies[n]).abs() < 1e-13);
            for a in 0..3 {
                let p = bands.p[a][n * 5 + n].re;
                assert!((found.own[n][a] - p * p).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn the_momentum_is_half_the_slope_of_the_band() {
        let bands = model();
        let q = [0.03, -0.02, 0.05];
        let found = bands.beside(q, 4, &ONE).unwrap();
        let step = 1e-5;
        for a in 0..3 {
            let (mut up, mut down) = (q, q);
            up[a] += step;
            down[a] -= step;
            let (up, down) = (bands.beside(up, 4, &ONE).unwrap(), bands.beside(down, 4, &ONE).unwrap());
            for n in 0..4 {
                let slope = (up.energies[n] - down.energies[n]) / (2.0 * step) / 2.0;
                assert!(
                    (found.own[n][a] - slope * slope).abs() < 1e-8,
                    "band {n} direction {a}: {} against {}",
                    found.own[n][a],
                    slope * slope
                );
            }
        }
    }

    #[test]
    fn the_states_left_out_are_found_from_the_neighbours() {
        // the eigenvalues of the neighbours are those of the model with a part of q² taken from each state
        let mut truth = model();
        truth.curvature = vec![0.3, 0.05, 0.7, 0.6, 0.1];
        let steps = [
            [0.02, 0.0, 0.0],
            [-0.02, 0.0, 0.0],
            [0.0, 0.03, 0.0],
            [0.0, -0.03, 0.0],
            [0.0, 0.0, 0.025],
            [0.0, 0.0, -0.025],
        ];
        let energies: Vec<Vec<f64>> = steps
            .iter()
            .map(|q| truth.beside(*q, 5, &ONE).unwrap().energies)
            .collect();
        let neighbours: Vec<([f64; 3], &[f64])> =
            steps.iter().copied().zip(energies.iter().map(Vec::as_slice)).collect();
        let mut bands = model();
        let fit = bands.fit(&neighbours, 5, (-1.0, 2.0), 3).unwrap();
        assert!(fit.before > 1.0e-4 && fit.after < 0.05 * fit.before, "{fit:?}");
        assert_eq!(fit.compared, 30);
        // with the fit the momentum is still half the slope of the band
        let q = [0.01, -0.01, 0.012];
        let found = bands.beside(q, 4, &ONE).unwrap();
        let step = 1e-5;
        let (mut up, mut down) = (q, q);
        up[2] += step;
        down[2] -= step;
        let (up, down) = (bands.beside(up, 4, &ONE).unwrap(), bands.beside(down, 4, &ONE).unwrap());
        for n in 0..4 {
            let slope = (up.energies[n] - down.energies[n]) / (2.0 * step) / 2.0;
            assert!((found.own[n][2] - slope * slope).abs() < 1e-8);
        }
    }

    #[test]
    fn the_pairs_beside_the_point_keep_the_sum_over_the_states() {
        // the trace of p² over all states does not depend on the states it is taken in; q adds 2 q·tr(p) + n q²
        let bands = model();
        let q = [0.02, 0.01, -0.03];
        let (energies, rows) = bands.pairs(q, 5, f64::INFINITY, &ONE).unwrap();
        // up to an energy: fewer bands, the same pairs among them
        let (some, fewer) = bands.pairs(q, 2, energies[2] + 1e-9, &ONE).unwrap();
        assert_eq!((some.len(), fewer.len()), (3, 5));
        assert!((fewer[4][0] - rows[6][0]).abs() < 1e-13 && (fewer[0][1] - rows[0][1]).abs() < 1e-13);
        assert_eq!((energies.len(), rows.len()), (5, 15));
        let found = bands.beside(q, 5, &ONE).unwrap();
        let mut at = 0;
        for left in 0..5 {
            assert!((energies[left] - found.energies[left]).abs() < 1e-13);
            for a in 0..3 {
                assert!((rows[at][a] - found.own[left][a]).abs() < 1e-12);
            }
            at += 5 - left;
        }
        for a in 0..3 {
            let mut here = 0.0;
            let mut at = 0;
            for left in 0..5 {
                for right in left..5 {
                    here += if left == right { 1.0 } else { 2.0 } * rows[at][a];
                    at += 1;
                }
            }
            let mut there = 0.0;
            for i in 0..5 {
                for j in 0..5 {
                    let mut p = bands.p[a][i * 5 + j];
                    if i == j {
                        p += q[a];
                    }
                    there += p.norm_sqr();
                }
            }
            assert!((here - there).abs() < 1e-11, "{here} {there}");
        }
    }

    #[test]
    fn two_states_that_cross_keep_their_velocities_however_they_are_mixed() {
        // two degenerate states with the momenta +v and -v along z, given as their sum and difference: each
        // has no momentum of its own, the element between them is v
        let v = 0.3;
        let zero = Complex64::default();
        let pairs = vec![
            [zero, zero, zero],
            [zero, zero, Complex64::new(v, 0.0)],
            [zero, zero, zero],
        ];
        let bands = Bands::new(&[0.2, 0.2], &pairs, 2).unwrap();
        let at = bands.beside([0.0; 3], 2, &ONE).unwrap();
        assert!((at.own[0][2] - v * v).abs() < 1e-12 && (at.own[1][2] - v * v).abs() < 1e-12);
        // beside the point the two are the states with -v and +v
        let q = 0.01;
        let beside = bands.beside([0.0, 0.0, q], 2, &ONE).unwrap();
        assert!((beside.energies[0] - (0.2 + q * q - 2.0 * q * v)).abs() < 1e-12);
        assert!((beside.energies[1] - (0.2 + q * q + 2.0 * q * v)).abs() < 1e-12);
        assert!((beside.own[0][2] - (q - v) * (q - v)).abs() < 1e-12);
        assert!((beside.own[1][2] - (q + v) * (q + v)).abs() < 1e-12);
    }
}
