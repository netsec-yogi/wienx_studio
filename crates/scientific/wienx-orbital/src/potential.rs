//! The LDA+U potential and energy of one shell and one spin (`vldau.f`).

use crate::coulomb::Interaction;
use crate::Matrix;
use num_complex::Complex64;

/// How the part of the interaction that the density functional already holds is removed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DoubleCounting {
    /// "Around the mean field" (Czyzyk and Sawatzky 1994), `nsic = 0`: the occupations enter as their
    /// difference from the mean occupation of their spin.
    AroundMeanField,
    /// "Fully localized limit" (Anisimov et al. 1993; "SIC" in WIEN2k), `nsic = 1`.
    FullyLocalized,
    /// "Mean field Hubbard" (Anisimov et al. 1991), `nsic = 2`: the difference from the mean occupation of
    /// both spins; meant for a functional without spin polarization.
    MeanFieldHubbard,
}

impl DoubleCounting {
    /// From `nsic` of `case.inorb`.
    ///
    /// # Errors
    /// For the values the original has besides (3: an interpolation, 4: exact exchange), which are not
    /// available.
    pub fn from_number(n: i64) -> crate::Result<Self> {
        match n {
            0 => Ok(Self::AroundMeanField),
            1 => Ok(Self::FullyLocalized),
            2 => Ok(Self::MeanFieldHubbard),
            _ => Err(format!(
                "nsic = {n}: available are 0 (around the mean field), 1 (fully localized limit) and 2 (mean field Hubbard)"
            )),
        }
    }

    /// The number of the scheme in `case.inorb` (`nsic`).
    pub fn number(self) -> i64 {
        match self {
            Self::AroundMeanField => 0,
            Self::FullyLocalized => 1,
            Self::MeanFieldHubbard => 2,
        }
    }

    /// The word in `case.vorb*`.
    pub fn word(self) -> &'static str {
        match self {
            Self::AroundMeanField => " AMF",
            Self::FullyLocalized => " FLL",
            Self::MeanFieldHubbard => " MFH",
        }
    }

    /// The line in `case.scforb*`.
    pub fn title(self) -> &'static str {
        match self {
            Self::AroundMeanField => "Around the mean field method",
            Self::FullyLocalized => "Fully Localized Limit method",
            Self::MeanFieldHubbard => "Mean field Hubbard method",
        }
    }
}

/// Potential and energy of a shell for one spin.
#[derive(Clone, Debug)]
pub struct Shell {
    /// `V(m, m')`, Ry.
    pub potential: Matrix,
    /// What this spin adds to the total energy for one atom: half the interaction energy, less half the
    /// double counting, less `Tr(n V)`. Ry.
    pub correction: f64,
    /// Its parts as the original prints them: interaction energy (halved), double counting, `Tr(n V)`.
    pub parts: [f64; 3],
}

/// The potential for the spin of `own` from the density matrices of that spin and of the `other`.
pub fn shell(scheme: DoubleCounting, u: f64, j: f64, vee: &Interaction, own: &Matrix, other: &Matrix) -> Shell {
    let n = own.len();
    let mut d = [own.clone(), other.clone()];
    let trace = [0, 1].map(|s| (0..n).fold(0.0, |sum, m| sum + d[s][m][m].re));
    let mean = trace.map(|t| t / n as f64);
    let both = (mean[0] + mean[1]) / 2.0;
    let total = trace[0] + trace[1];
    for (s, matrix) in d.iter_mut().enumerate() {
        let shift = match scheme {
            DoubleCounting::AroundMeanField => mean[s],
            DoubleCounting::MeanFieldHubbard => both,
            DoubleCounting::FullyLocalized => continue,
        };
        for (m, row) in matrix.iter_mut().enumerate() {
            row[m] -= shift;
        }
    }
    let mut v = vec![vec![Complex64::new(0.0, 0.0); n]; n];
    let mut interaction = 0.0;
    for m in 0..n {
        for m1 in 0..n {
            for m2 in 0..n {
                for m3 in 0..n {
                    let direct = vee[m][m2][m1][m3];
                    let exchange = direct - vee[m][m2][m3][m1];
                    // in the order of the original's sums
                    v[m][m1] += direct * d[1][m2][m3];
                    v[m][m1] += exchange * d[0][m2][m3];
                    interaction += (direct * d[0][m][m1] * d[1][m2][m3]).re;
                    interaction += (exchange * d[0][m][m1] * d[0][m2][m3]).re;
                }
            }
        }
        if scheme == DoubleCounting::FullyLocalized {
            v[m][m] -= u * (total - 0.5);
            v[m][m] += j * (trace[0] - 0.5);
        }
    }
    let interaction = interaction / 2.0;
    let counted = if scheme == DoubleCounting::FullyLocalized {
        0.5 * u * total * (total - 1.0) - 0.5 * j * (trace[0] * (trace[0] - 1.0) + trace[1] * (trace[1] - 1.0))
    } else {
        0.0
    };
    let mut with_density = 0.0;
    for m in 0..n {
        for m1 in 0..n {
            with_density += (d[0][m][m1] * v[m1][m].conj()).re;
        }
    }
    Shell {
        potential: v,
        correction: interaction - counted / 2.0 - with_density,
        parts: [interaction, counted, with_density],
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coulomb::{interaction, slater_integrals};

    fn diagonal(values: &[f64]) -> Matrix {
        let n = values.len();
        (0..n)
            .map(|a| {
                (0..n)
                    .map(|b| Complex64::new(if a == b { values[a] } else { 0.0 }, 0.0))
                    .collect()
            })
            .collect()
    }

    #[test]
    fn without_j_the_fully_localized_potential_is_u_times_half_minus_the_occupation() {
        let vee = interaction(2, slater_integrals(2, 0.5, 0.0).expect("d"));
        let mut own = diagonal(&[1.0, 0.9, 0.3, 0.9, 1.0]);
        own[0][4] = Complex64::new(0.02, 0.01);
        own[4][0] = Complex64::new(0.02, -0.01);
        let other = diagonal(&[0.2, 0.1, 0.0, 0.1, 0.2]);
        let s = shell(DoubleCounting::FullyLocalized, 0.5, 0.0, &vee, &own, &other);
        for m in 0..5 {
            for m1 in 0..5 {
                // V(m, m') = U (δ/2 - n(m', m))
                let expected = Complex64::new(if m == m1 { 0.25 } else { 0.0 }, 0.0) - 0.5 * own[m1][m];
                assert!((s.potential[m][m1] - expected).norm() < 1e-14, "{m} {m1}");
            }
        }
        // both spins together: (U/2) Σ_σ Tr(n_σ - n_σ²) is the energy of the functional, and the correction
        // to the sum of eigenvalues is that less Tr(n V)
        let t = shell(DoubleCounting::FullyLocalized, 0.5, 0.0, &vee, &other, &own);
        let trace_of = |a: &Matrix, b: &Matrix| {
            (0..5)
                .flat_map(|i| (0..5).map(move |k| (i, k)))
                .map(|(i, k)| (a[i][k] * b[k][i]).re)
                .sum::<f64>()
        };
        let energy = 0.25 * ((4.1 - trace_of(&own, &own)) + (0.6 - trace_of(&other, &other)));
        let with_density = s.parts[2] + t.parts[2];
        assert!((s.correction + t.correction - (energy - with_density)).abs() < 1e-13);
    }

    #[test]
    fn around_the_mean_field_a_shell_filled_evenly_feels_nothing() {
        let vee = interaction(3, slater_integrals(3, 0.6, 0.05).expect("f"));
        let own = diagonal(&[0.4; 7]);
        let other = diagonal(&[0.1; 7]);
        let s = shell(DoubleCounting::AroundMeanField, 0.6, 0.05, &vee, &own, &other);
        assert!(s.potential.iter().flatten().all(|v| v.norm() < 1e-14) && s.correction.abs() < 1e-14);
        // the Hubbard mean field uses the mean of both spins: the potentials of the two spins are opposite
        let up = shell(DoubleCounting::MeanFieldHubbard, 0.6, 0.05, &vee, &own, &other);
        let down = shell(DoubleCounting::MeanFieldHubbard, 0.6, 0.05, &vee, &other, &own);
        assert!(up.potential[2][2].re < -1e-3);
        assert!((up.potential[2][2] + down.potential[2][2]).norm() < 1e-14);
    }
}
