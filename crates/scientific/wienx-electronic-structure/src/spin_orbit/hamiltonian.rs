//! The Hamiltonian between the scalar-relativistic states of both spins and its eigenstates (`hmsec.F` and
//! `hsocalc.F` of `lapwso`).
//!
//! The basis are the states of the first spin followed by those of the second one (without spin polarization
//! the same states twice). The scalar-relativistic part is diagonal: the eigenvalues of `lapw1`. The
//! spin-orbit operator adds, for every atom, the radial integrals between the radial functions times the
//! matrix elements of `l·s` between the spherical harmonics and the spins.

use super::matching::Coefficients;
use super::radial::Integrals;
use super::rotation::Coupling;
use num_complex::Complex64;
use wienx_core::{Error, Result};
use wienx_linear_algebra::{Backend, Matrix};

/// The upper triangle of the Hamiltonian while it is set up, column by column.
#[derive(Debug, Clone, PartialEq)]
pub struct Hamiltonian {
    /// States of spin 0 and of spin 1.
    pub states: [usize; 2],
    n: usize,
    values: Vec<Complex64>,
}

/// The eigenstates inside the energy window.
#[derive(Debug, Clone, PartialEq)]
pub struct Solution {
    /// Eigenvalues, ascending, Ry.
    pub energies: Vec<f64>,
    /// For every eigenvalue the coefficients of the scalar-relativistic states, spin 0 first.
    pub vectors: Vec<Vec<Complex64>>,
}

impl Hamiltonian {
    /// The scalar-relativistic part: the eigenvalues of the two spins on the diagonal.
    pub fn new(first: &[f64], second: &[f64]) -> Self {
        let n = first.len() + second.len();
        let mut values = vec![Complex64::new(0.0, 0.0); n * n];
        for (i, e) in first.iter().chain(second).enumerate() {
            values[i * n + i] = Complex64::new(*e, 0.0);
        }
        Self {
            states: [first.len(), second.len()],
            n,
            values,
        }
    }

    /// Adds the spin-orbit operator of one atom of the cell (`hsocalc`).
    ///
    /// `coefficients` holds the coefficients of the states of each spin at the atom (one entry without spin
    /// polarization), `counts[l]` the number of radial functions of angular momentum `l`.
    pub fn add(
        &mut self,
        lmax: usize,
        counts: &[usize],
        coefficients: &[Coefficients],
        integrals: &Integrals,
        coupling: &Coupling,
        threads: usize,
    ) {
        let zero = Complex64::new(0.0, 0.0);
        let polarized = coefficients.len() == 2;
        let width = coefficients[0].width;
        // the places of (l, m, radial function) in the packed vectors
        let places: Vec<(usize, i32, usize)> = (1..=lmax)
            .flat_map(|l| {
                let li = l as i32;
                (-li..=li).flat_map(move |m| (0..counts[l]).map(move |f| (l, m, f)))
            })
            .collect();
        let length = places.len();
        // conj(coefficient) of every state at these places, per spin of the coefficients
        let packed: Vec<Vec<Complex64>> = coefficients
            .iter()
            .enumerate()
            .map(|(s, c)| {
                let states = if polarized { self.states[s] } else { self.states[0] };
                let mut out = vec![zero; states * length];
                for state in 0..states {
                    let all = c.state(state);
                    for (at, &(l, m, f)) in places.iter().enumerate() {
                        let lm = (l * l + l) as i32 + m;
                        out[state * length + at] = all[lm as usize * width + f].conj();
                    }
                }
                out
            })
            .collect();
        let [ne1, _] = self.states;
        let n = self.n;
        let band = |ib: usize| if ib < ne1 { (ib, 0) } else { (ib - ne1, 1) };
        let work = |first: usize, columns: &mut [Complex64]| {
            let mut t = [vec![zero; length], vec![zero; length]];
            for (offset, column) in columns.chunks_mut(n).enumerate() {
                let ibi = first + offset;
                let (iei, isi) = band(ibi);
                let isd = if polarized { isi } else { 0 };
                let initial = coefficients[isd].state(iei);
                for isf in 0..2 {
                    let isu = if polarized { isf } else { 0 };
                    for (at, &(l, mf, f2)) in places.iter().enumerate() {
                        let mut sum = zero;
                        for mi in mf - 1..=mf + 1 {
                            if mi.unsigned_abs() as usize <= l {
                                let lm = ((l * l + l) as i32 + mi) as usize;
                                let mut dd = zero;
                                for f1 in 0..counts[l] {
                                    dd += initial[lm * width + f1] * integrals.get(f1, f2, l, isd, isu);
                                }
                                sum += dd * coupling.get(l, mf, mi, isf, isi);
                            }
                        }
                        t[isf][at] = sum;
                    }
                }
                for ibf in 0..=ibi {
                    let (ief, isf) = band(ibf);
                    let isu = if polarized { isf } else { 0 };
                    let c = &packed[isu][ief * length..(ief + 1) * length];
                    let mut hso = zero;
                    for at in 0..length {
                        hso += c[at] * t[isf][at];
                    }
                    column[ibf] += if ibf == ibi { hso.conj() } else { hso };
                }
            }
        };
        let per = n.div_ceil(threads.max(1)).max(1);
        if threads <= 1 || n <= per {
            work(0, &mut self.values);
        } else {
            std::thread::scope(|scope| {
                for (part, columns) in self.values.chunks_mut(per * n).enumerate() {
                    let work = &work;
                    scope.spawn(move || work(part * per, columns));
                }
            });
        }
    }

    /// The eigenstates with eigenvalues above `emin` up to `emax`; all of them if `emax` is above 9.99 Ry, as
    /// the original has it.
    ///
    /// # Errors
    /// If the eigenvalue problem cannot be solved.
    pub fn solve(self, backend: &dyn Backend, emin: f64, emax: f64) -> Result<Solution> {
        let n = self.n;
        let mut values = self.values;
        for j in 0..n {
            // the diagonal is real up to rounding, and only one triangle was set up
            values[j * n + j] = Complex64::new(values[j * n + j].re, 0.0);
            for i in 0..j {
                values[i * n + j] = values[j * n + i].conj();
            }
        }
        let matrix = Matrix::from_column_major(n, n, values).map_err(|e| Error::Invalid(e.to_string()))?;
        let eigen = backend
            .hermitian_eigen(&matrix)
            .map_err(|e| Error::Invalid(format!("the spin-orbit eigenvalue problem: {e}")))?;
        drop(matrix);
        let all = emax > 9.99;
        let kept: Vec<usize> = (0..n)
            .filter(|&j| all || (eigen.values[j] > emin && eigen.values[j] <= emax))
            .collect();
        let vectors = eigen.vectors.as_slice();
        Ok(Solution {
            energies: kept.iter().map(|&j| eigen.values[j]).collect(),
            vectors: kept.iter().map(|&j| vectors[j * n..(j + 1) * n].to_vec()).collect(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use wienx_linear_algebra::reference::Reference;

    #[test]
    fn without_coupling_the_eigenvalues_of_both_spins_come_back_in_order() {
        let h = Hamiltonian::new(&[0.1, 0.5], &[0.2, 0.4]);
        let solution = h.solve(&Reference, 0.15, 0.45).expect("solution");
        assert_eq!(solution.energies.len(), 2);
        assert!((solution.energies[0] - 0.2).abs() < 1.0e-12 && (solution.energies[1] - 0.4).abs() < 1.0e-12);
        // 0.2 is the first state of the second spin
        assert!((solution.vectors[0][2].norm() - 1.0).abs() < 1.0e-12);
        let h = Hamiltonian::new(&[0.1, 0.5], &[0.2, 0.4]);
        assert_eq!(h.solve(&Reference, 0.15, 10.0).expect("solution").energies.len(), 4);
    }
}
