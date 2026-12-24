//! Angular integration on the sphere and real lattice harmonics, as in `dstart`
//! (`gpoint.f`, `suml.f`, `sumfac.f`, `cub_xc_back.f`).

use wienx_core::{Error, Result};
use wienx_math::harmonics::ylm;

/// Largest `L` of the harmonics evaluated (`LMAX2`).
pub const LMAX2: usize = 10;
/// Bound on the order of the Gauss-Legendre rule (`LMAX1D`).
pub const LMAX1D: usize = 2 * LMAX2 + 1;

/// `GRULE`: positive nodes and their weights of the `n`-point Gauss-Legendre rule, largest node
/// first. Returns `(n + 1) / 2` of each.
fn grule(n: usize) -> (Vec<f64>, Vec<f64>) {
    let pi = 4.0 * 1f64.atan();
    let nf = n as f64;
    let m = n.div_ceil(2);
    let e1 = (n * (n + 1)) as f64;
    let (mut x, mut w) = (vec![0.0; m], vec![0.0; m]);
    for i in 1..=m {
        let t = (4 * i - 1) as f64 * pi / (4 * n + 2) as f64;
        let mut x0 = (1.0 - (1.0 - 1.0 / nf) / (8.0 * nf * nf)) * t.cos();
        let (mut pk, mut d1, mut dpn, mut d2pn, mut d3pn, mut d4pn, mut h) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        for _ in 0..3 {
            let mut pkm1 = 1.0;
            pk = x0;
            for k in 2..=n {
                let t1 = x0 * pk;
                let pkp1 = t1 - pkm1 - (t1 - pkm1) / k as f64 + t1;
                pkm1 = pk;
                pk = pkp1;
            }
            let den = 1.0 - x0 * x0;
            d1 = nf * (pkm1 - x0 * pk);
            dpn = d1 / den;
            d2pn = (2.0 * x0 * dpn - e1 * pk) / den;
            d3pn = (4.0 * x0 * d2pn + (2.0 - e1) * dpn) / den;
            d4pn = (6.0 * x0 * d3pn + (6.0 - e1) * d2pn) / den;
            let u = pk / dpn;
            let v = d2pn / dpn;
            h = -u * (1.0 + 0.5 * u * (v + u * (v * v - u * d3pn / (3.0 * dpn))));
            let p = pk + h * (dpn + 0.5 * h * (d2pn + h / 3.0 * (d3pn + 0.25 * h * d4pn)));
            let dp = dpn + h * (d2pn + 0.5 * h * (d3pn + h * d4pn / 3.0));
            h -= p / dp;
            x0 += h;
        }
        x[i - 1] = x0;
        let fx = d1 - h * e1 * (pk + 0.5 * h * (dpn + h / 3.0 * (d2pn + 0.25 * h * (d3pn + 0.2 * h * d4pn))));
        w[i - 1] = 2.0 * (1.0 - x[i - 1] * x[i - 1]) / (fx * fx);
    }
    if m + m > n {
        x[m - 1] = 0.0;
    }
    (x, w)
}

/// `GPOINT`: directions and weights of a product rule exact for harmonics up to `2 luse + 1`:
/// `luse + 1` Gauss-Legendre polar angles times `2 (luse + 1)` equidistant azimuths. The weights
/// sum to 4π.
pub fn gpoint(luse: usize) -> (Vec<[f64; 3]>, Vec<f64>) {
    let pi = 4.0 * 1f64.atan();
    let lbig = luse + 1;
    let (mut xx, mut wt) = grule(lbig);
    xx.resize(lbig, 0.0);
    wt.resize(lbig, 0.0);
    for i in lbig.div_ceil(2) + 1..=lbig {
        let j = i - lbig.div_ceil(2);
        wt[i - 1] = wt[j - 1];
        xx[i - 1] = -xx[j - 1];
    }
    let total = 2 * lbig * lbig;
    let mut weight = vec![0.0; total];
    let mut spt = vec![[0.0; 3]; total];
    for j in 1..=lbig {
        let z = xx[j - 1];
        let rxy = (1.0 - z * z).sqrt();
        for i in 0..2 * lbig {
            let phi = pi * (2 * i) as f64 / (2 * lbig) as f64;
            let index = lbig * i + j - 1;
            weight[index] = wt[j - 1];
            spt[index] = [phi.cos() * rxy, phi.sin() * rxy, z];
        }
    }
    let mut sum = 0.0;
    for w in &weight {
        sum += w;
    }
    let scale = 4.0 * pi / sum;
    for w in &mut weight {
        *w *= scale;
    }
    (spt, weight)
}

/// `SUML` for every entry of an LM list: the real lattice harmonics in a direction, which is
/// given in the local coordinate system of the atom. A negative `L` selects the sine-type
/// combination.
pub fn real_harmonics(direction: [f64; 3], lm: &[(i32, i32)]) -> Vec<f64> {
    let yl = ylm(direction, LMAX2);
    let sqrt2 = 2f64.sqrt();
    lm.iter()
        .map(|&(l, m)| {
            let ll = l.unsigned_abs() as usize;
            let odd = m % 2 == 1;
            // The factor in front is 1, -1, -i or i; only the real part of the product is kept.
            let (imaginary, sign, minu) = match (l < 0, odd) {
                (false, false) => (false, 1.0, 1.0),
                (false, true) => (false, -1.0, -1.0),
                (true, false) => (true, 1.0, -1.0),
                (true, true) => (true, -1.0, 1.0),
            };
            let part = |z: wienx_math::Complex64| sign * if imaginary { z.im } else { z.re };
            let y1 = yl[(ll * (ll + 1)).wrapping_add_signed(m as isize)];
            if m == 0 {
                part(y1)
            } else {
                let y2 = yl[(ll * (ll + 1)).wrapping_add_signed(-(m as isize))];
                part(wienx_math::Complex64::new(y1.re + y2.re * minu, y1.im + y2.im * minu)) / sqrt2
            }
        })
        .collect()
}

/// Coefficients of the cubic harmonics in terms of the real harmonics (`c_kub`), `[L][M]`.
fn c_kub() -> [[f64; 11]; 11] {
    let mut c = [[0.0; 11]; 11];
    c[0][0] = 1.0;
    c[3][2] = 1.0;
    c[4][0] = 0.5 * (7.0f64 / 3.0).sqrt();
    c[4][4] = 0.5 * (5.0f64 / 3.0).sqrt();
    c[6][0] = 0.5 * 0.5f64.sqrt();
    c[6][2] = 0.25 * 11f64.sqrt();
    c[6][4] = -0.5 * (7.0f64 / 2.0).sqrt();
    c[6][6] = -0.25 * 5f64.sqrt();
    c[7][2] = 0.5 * (13.0f64 / 6.0).sqrt();
    c[7][6] = 0.5 * (11.0f64 / 16.0).sqrt();
    c[8][0] = 0.125 * 33f64.sqrt();
    c[8][4] = 0.25 * (7.0f64 / 3.0).sqrt();
    c[8][8] = 0.125 * (65.0f64 / 3.0).sqrt();
    c[9][2] = 0.25 * 3f64.sqrt();
    c[9][4] = 0.5 * (17.0f64 / 6.0).sqrt();
    c[9][6] = -0.25 * 13f64.sqrt();
    c[9][8] = -0.5 * (7.0f64 / 6.0).sqrt();
    c[10][0] = 0.125 * (65.0f64 / 6.0).sqrt();
    c[10][2] = 0.125 * (247.0f64 / 6.0).sqrt();
    c[10][4] = -0.25 * (11.0f64 / 2.0).sqrt();
    c[10][6] = 0.0625 * (19.0f64 / 3.0).sqrt();
    c[10][8] = -0.125 * (187.0f64 / 6.0).sqrt();
    c[10][10] = -0.0625 * 85f64.sqrt();
    c
}

/// How the entries of a cubic LM list group into cubic harmonics.
#[derive(Debug, Clone, PartialEq)]
pub struct Cubic {
    /// For each cubic harmonic: position of its first entry in the LM list and the coefficients
    /// of the two or three entries it is made of (one coefficient of 1 for a single entry).
    groups: Vec<(usize, Vec<f64>)>,
}

impl Cubic {
    /// Groups of an LM list of a site with cubic point symmetry.
    ///
    /// # Errors
    /// If the list is not one of a cubic site.
    pub fn new(lm: &[(i32, i32)]) -> Result<Self> {
        let c = c_kub();
        let bad = || Error::Invalid("the LM list of a cubic atom is not a list of cubic harmonics".into());
        let coefficient = |l: i32, m: i32| -> Result<f64> {
            c.get(l.unsigned_abs() as usize)
                .and_then(|row| row.get(usize::try_from(m).ok()?))
                .copied()
                .ok_or_else(bad)
        };
        let mut groups = Vec::new();
        let mut i = 0;
        while i < lm.len() {
            let (l, m) = lm[i];
            let size = match (l, m) {
                (0, 0) | (-3, 2) => 1,
                (4 | 6 | -7 | -9, _) => 2,
                (8 | 10, _) => 3,
                _ => return Err(bad()),
            };
            if i + size > lm.len() {
                return Err(bad());
            }
            let coefficients = match size {
                1 => vec![1.0],
                _ => (0..size as i32)
                    .map(|n| coefficient(l, m + 4 * n))
                    .collect::<Result<_>>()?,
            };
            groups.push((i, coefficients));
            i += size;
        }
        Ok(Self { groups })
    }

    /// Number of cubic harmonics.
    pub fn len(&self) -> usize {
        self.groups.len()
    }

    /// True if there is none.
    pub fn is_empty(&self) -> bool {
        self.groups.is_empty()
    }

    /// `SUMFAC`: replace the leading values of `yy` (real harmonics of the LM list in one
    /// direction) by the cubic harmonics.
    ///
    /// For a harmonic made of three entries (`L` = 8 and 10) the original takes the second entry
    /// for the third as well; that is kept, see defect D-17 in `docs/NUMERICAL_ALGORITHMS.md`.
    pub fn combine(&self, yy: &mut [f64]) {
        for (n, (i, c)) in self.groups.iter().enumerate() {
            yy[n] = match c.len() {
                1 => yy[*i],
                2 => c[0] * yy[*i] + c[1] * yy[i + 1],
                _ => c[0] * yy[*i] + c[1] * yy[i + 1] + c[2] * yy[i + 1],
            };
        }
    }

    /// `cub_xc_back`: coefficients of the LM list from those of the cubic harmonics. Only the
    /// first entry of each group is set, as the convention of the density files requires.
    pub fn expand(&self, cubic: &[f64], out: &mut [f64]) {
        out.fill(0.0);
        for (n, (i, c)) in self.groups.iter().enumerate() {
            out[*i] = if c.len() == 1 { cubic[n] } else { cubic[n] / c[0] };
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rule_integrates_products_of_harmonics() {
        // Real harmonics of a non-cubic list are orthonormal under the rule.
        let lm = [
            (0, 0),
            (1, 0),
            (2, 0),
            (2, 2),
            (-2, 2),
            (3, 1),
            (-3, 1),
            (4, 3),
            (-5, 4),
            (6, 6),
        ];
        let (points, weights) = gpoint(7);
        assert_eq!(points.len(), 128);
        assert!((weights.iter().sum::<f64>() - 4.0 * std::f64::consts::PI).abs() < 1e-13);
        let mut gram = vec![vec![0.0; lm.len()]; lm.len()];
        for (p, w) in points.iter().zip(&weights) {
            let y = real_harmonics(*p, &lm);
            for a in 0..lm.len() {
                for b in 0..lm.len() {
                    gram[a][b] += w * y[a] * y[b];
                }
            }
        }
        for a in 0..lm.len() {
            for b in 0..lm.len() {
                let expected = if a == b { 1.0 } else { 0.0 };
                assert!((gram[a][b] - expected).abs() < 1e-13, "{a} {b} {}", gram[a][b]);
            }
        }
    }

    #[test]
    fn cubic_harmonics_are_normalised_and_invariant() {
        let lm = [
            (0, 0),
            (4, 0),
            (4, 4),
            (6, 0),
            (6, 4),
            (-3, 2),
            (6, 2),
            (6, 6),
            (-7, 2),
            (-7, 6),
        ];
        let cubic = Cubic::new(&lm).unwrap();
        assert_eq!(cubic.len(), 6);
        let (points, weights) = gpoint(8);
        let mut norm = vec![0.0; cubic.len()];
        let mut change: f64 = 0.0;
        for (p, w) in points.iter().zip(&weights) {
            let mut y = real_harmonics(*p, &lm);
            cubic.combine(&mut y);
            // A threefold rotation about (1,1,1) permutes the axes.
            let mut rotated = real_harmonics([p[1], p[2], p[0]], &lm);
            cubic.combine(&mut rotated);
            for n in 0..5 {
                assert!((y[n] - rotated[n]).abs() < 1e-12, "{n} {p:?}");
            }
            change = change.max((y[5] - rotated[5]).abs());
            for n in 0..cubic.len() {
                norm[n] += w * y[n] * y[n];
            }
        }
        for v in &norm[..5] {
            assert!((v - 1.0).abs() < 1e-12, "{v}");
        }
        // The L = 7 harmonic has the coefficient of dstart, sqrt(11/64), where every other WIEN2k
        // program has sqrt(11/24) (defect D-19): it is neither normalised nor invariant.
        assert!((norm[5] - (13.0 / 24.0 + 11.0 / 64.0)).abs() < 1e-12);
        assert!(change > 0.1);
        assert!(Cubic::new(&[(0, 0), (2, 0)]).is_err());
        assert!(Cubic::new(&[(0, 0), (4, 0)]).is_err());
    }
}
