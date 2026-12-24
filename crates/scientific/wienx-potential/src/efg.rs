//! Electric field gradient at the nucleus (`efg.f` of `lapw0`).
//!
//! The `L = 2` harmonics of the Coulomb potential near the nucleus, `V_2M(r) ≈ v_2M r²`, give the
//! traceless tensor of second derivatives. `lapw0` takes them at the nuclear radius, converts to
//! 10²¹ V/m², and diagonalizes the 3×3 tensor with a general eigenvalue routine (balancing,
//! reduction to Hessenberg form, QR iteration). That routine is reproduced step by step, because
//! the order of the eigenvalues, the scaling of the eigenvectors and the "angle with the old x
//! axis" that are printed all depend on how it proceeds.

use wienx_core::{Error, Result};

/// Square matrices are held with one unused row and column so that indices read as in the
/// original.
type M = [[f64; 4]; 4];

/// Atomic masses as the original stores them: written as single-precision constants.
const MASSES: [f32; 118] = [
    1., 4., 6.9, 9., 10.8, 12., 14., 16., 19., 20.2, 23., 24.3, 27., 28.1, 31., 32., 35.4, 40., 39.1, 40., 45., 47.9,
    50.9, 52., 54.9, 55.8, 58.9, 58.7, 63.5, 65.4, 69.7, 72.6, 74.9, 79., 79.9, 83.8, 85.5, 87.6, 88.9, 91.2, 92.9,
    95.9, 98., 101.1, 102.9, 106.4, 107.9, 112.4, 114.8, 118.7, 121.8, 127.6, 126.9, 131.3, 132.9, 137.3, 138.9, 140.1,
    140.9, 144.2, 145., 150.4, 152., 157.3, 158.9, 162.5, 164.9, 167.3, 168.9, 173., 175., 178.5, 180.9, 183.8, 186.2,
    190.2, 192.2, 195.1, 197., 200.6, 204.4, 207.2, 209., 209., 210., 222., 223., 226., 227., 232., 231., 238., 237.,
    244., 243., 247., 247., 251., 252., 257., 258., 259., 262., 261., 262., 266., 264., 269., 278., 281., 280., 285.,
    286., 289., 289., 293., 294., 294.,
];

/// Index (from zero) of the first mesh point at or beyond the nuclear radius
/// `2.2677e-5 A^(1/3)` bohr, or the number of points if there is none.
///
/// # Errors
/// For an atomic number outside 1…118, as the original stops there or reads outside its table.
pub fn nuclear_point(z: f64, r: &[f64]) -> Result<usize> {
    let number = z.round_ties_even();
    if !(1.0..=118.0).contains(&number) {
        return Err(Error::Invalid(format!("no nuclear radius for the atomic number {z}")));
    }
    let mass = f64::from(MASSES[number as usize - 1]);
    let rnuc = 2.2677e-5 * mass.powf(1.0 / 3.0);
    Ok(r.iter().position(|r| *r >= rnuc).unwrap_or(r.len()))
}

/// The `L = 2` components at the nuclear radius: total and the part that comes from the
/// interstitial potential on the sphere surface, each as `-V_2M(r_nuc)` and `SURFIN`.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Components {
    /// `(2,0)`: total, surface part.
    pub v20: [f64; 2],
    /// `(2,2)`.
    pub v22: [f64; 2],
    /// `(-2,2)`.
    pub v22m: [f64; 2],
    /// `(2,1)`.
    pub v21: [f64; 2],
    /// `(-2,1)`.
    pub v21m: [f64; 2],
}

/// The field gradient of one atom as `case.scf0` reports it.
#[derive(Debug, Clone, PartialEq)]
pub struct Gradient {
    /// The components in 10²¹ V/m².
    pub components: Components,
    /// The tensor in the local frame of the atom.
    pub tensor: [[f64; 3]; 3],
    /// Its eigenvalues in the order the routine finds them.
    pub principal: [f64; 3],
    /// Eigenvectors: `directions[i][j]` is component `i` of vector `j`, each scaled so that its
    /// largest component is one.
    pub directions: [[f64; 3]; 3],
    /// The eigenvalue of largest magnitude (`:EFG`).
    pub vzz: f64,
    /// Asymmetry `(V_xx - V_yy)/V_zz` (`:ETA`); zero if `|V_zz|` is at most 1e-6.
    pub eta: f64,
    /// Angle in degrees between the first eigenvector and the x axis, taking only the x
    /// components of the three vectors as the original does (`:ANG`).
    pub angle: f64,
    /// The tensor is zero and was not diagonalized.
    pub null: bool,
}

/// `EFG`: converts the components (in Ry/bohr² at the radius `rnot`) and diagonalizes.
///
/// # Errors
/// If the QR iteration does not converge.
pub fn gradient(mut c: Components, rnot: f64) -> Result<Gradient> {
    let pi = 4.0 * 1.0f64.atan();
    let efact = 0.02997925;
    let fac = 0.5 / (rnot * rnot) * (15.0f64 / 4.0 / pi).sqrt() * 324.13909 * efact;
    for pair in [&mut c.v20, &mut c.v22, &mut c.v22m, &mut c.v21, &mut c.v21m] {
        pair[0] *= fac;
        pair[1] *= fac;
    }
    let (v20, v22, v22m, v21, v21m) = (c.v20[0], c.v22[0], c.v22m[0], c.v21[0], c.v21m[0]);
    let s3 = 3.0f64.sqrt();
    let q = [
        [v22 - v20 / s3, v22m, v21],
        [v22m, -v22 - v20 / s3, v21m],
        [v21, v21m, 2.0 * v20 / s3],
    ];
    let mut mat: M = [[0.0; 4]; 4];
    for i in 0..3 {
        for j in 0..3 {
            mat[i + 1][j + 1] = q[i][j];
        }
    }
    let mut result = Gradient {
        components: c,
        tensor: q,
        principal: [0.0; 3],
        directions: [[0.0; 3]; 3],
        vzz: 0.0,
        eta: 0.0,
        angle: 0.0,
        null: false,
    };
    let mut eivec: M = [[0.0; 4]; 4];
    let (mut wr, mut wi) = ([0.0; 4], [0.0; 4]);
    match eigen3(&mut mat, &mut eivec, &mut wr, &mut wi) {
        0 => {}
        402 => {
            // the original prints what its arrays hold at that point: the diagonal as
            // eigenvalues and the unit matrix as directions
            result.null = true;
            for i in 0..3 {
                result.principal[i] = q[i][i];
                result.directions[i][i] = 1.0;
            }
            return Ok(result);
        }
        code => {
            return Err(Error::Invalid(format!(
                "the field-gradient tensor could not be diagonalized (code {code})"
            )))
        }
    }
    for i in 0..3 {
        result.principal[i] = wr[i + 1];
        for j in 0..3 {
            result.directions[i][j] = eivec[i + 1][j + 1];
        }
    }
    let e = &result.directions;
    let anorm = (e[0][0] * e[0][0] + e[0][1] * e[0][1] + e[0][2] * e[0][2]).sqrt();
    result.angle = (e[0][0] / anorm).acos() * 180.0 / (-1.0f64).acos();
    let tens = result.principal;
    // first smallest and first largest magnitude
    let (mut jmin, mut jmax) = (0, 0);
    for j in 1..3 {
        if tens[j].abs() < tens[jmin].abs() {
            jmin = j;
        }
        if tens[j].abs() > tens[jmax].abs() {
            jmax = j;
        }
    }
    if jmin == jmax {
        return Err(Error::Invalid(
            "the eigenvalues of the field-gradient tensor have equal magnitude".into(),
        ));
    }
    let jmiddle = 3 - jmax - jmin;
    let (vxx, vyy, vzz) = (tens[jmin], tens[jmiddle], tens[jmax]);
    result.vzz = vzz;
    if vzz.abs() > 0.000001 {
        result.eta = (vxx - vyy) / vzz;
    }
    Ok(result)
}

/// `EIGEN3` for a 3×3 matrix: zero on success, otherwise the code of the original
/// (402: null matrix, 403: no convergence).
fn eigen3(mat: &mut M, eivec: &mut M, wr: &mut [f64; 4], wi: &mut [f64; 4]) -> i32 {
    let eps = f64::EPSILON;
    let mut skal = [0.0; 4];
    let mut cnt = [0i32; 4];
    let Some((low, high)) = balan(mat, &mut skal) else {
        return 101;
    };
    let mut perm = [0usize; 4];
    elmhes(low, high, mat, &mut perm);
    elmtra(low, high, mat, &perm, eivec);
    let res = hqr2(low, high, mat, wr, wi, eivec, &mut cnt, eps);
    if res != 0 {
        return res + 400;
    }
    balbak(low, high, &skal, eivec);
    normal(eivec, wi);
    0
}

const N: usize = 3;

fn swap_in(m: &mut M, a: (usize, usize), b: (usize, usize)) {
    let t = m[a.0][a.1];
    m[a.0][a.1] = m[b.0][b.1];
    m[b.0][b.1] = t;
}

/// `BALAN` with basis 2: isolates eigenvalues and scales rows and columns. Returns `LOW` and
/// `HIGH` (`HIGH` can be zero), or `None` if the scaling does not end.
// The bounds change only right before the loop over them is started again.
#[allow(clippy::mut_range_bound)]
fn balan(mat: &mut M, skal: &mut [f64; 4]) -> Option<(usize, usize)> {
    let basis = 2.0;
    let b2 = basis * basis;
    let mut l = 1usize;
    let mut k = N;
    'rows: loop {
        for j in (1..=k).rev() {
            let mut r = 0.0;
            for i in 1..=k {
                if i != j {
                    r += mat[j][i].abs();
                }
            }
            if r == 0.0 {
                skal[k] = j as f64;
                if j != k {
                    for i in 1..=k {
                        swap_in(mat, (i, j), (i, k));
                    }
                    for i in l..=N {
                        swap_in(mat, (j, i), (k, i));
                    }
                }
                k -= 1;
                continue 'rows;
            }
        }
        break;
    }
    'columns: loop {
        for j in l..=k {
            let mut c = 0.0;
            for i in l..=k {
                if i != j {
                    c += mat[i][j].abs();
                }
            }
            if c == 0.0 {
                skal[l] = j as f64;
                if j != l {
                    for i in 1..=k {
                        swap_in(mat, (i, j), (i, l));
                    }
                    for i in l..=N {
                        swap_in(mat, (j, i), (l, i));
                    }
                }
                l += 1;
                continue 'columns;
            }
        }
        break;
    }
    let (low, high) = (l, k);
    for i in l..=k {
        skal[i] = 1.0;
    }
    let mut rounds = 0;
    'scale: loop {
        rounds += 1;
        if rounds > 10_000 {
            return None;
        }
        for i in l..=k {
            let (mut c, mut r) = (0.0, 0.0);
            for j in l..=k {
                if j != i {
                    c += mat[j][i].abs();
                    r += mat[i][j].abs();
                }
            }
            if c == 0.0 || r == 0.0 || !c.is_finite() || !r.is_finite() {
                // the loops below would not end; the original cannot get here after the isolation
                return None;
            }
            let mut g = r / basis;
            let mut f = 1.0;
            let s = c + r;
            while c < g {
                f *= basis;
                c *= b2;
            }
            g = r * basis;
            while c >= g {
                f /= basis;
                c /= b2;
            }
            if (c + r) / f < 0.95 * s {
                g = 1.0 / f;
                skal[i] *= f;
                for j in l..=N {
                    mat[i][j] *= g;
                }
                for j in 1..=k {
                    mat[j][i] *= f;
                }
                continue 'scale;
            }
        }
        break;
    }
    Some((low, high))
}

/// `BALBAK`: undoes the balancing on the eigenvectors.
fn balbak(low: usize, high: usize, skal: &[f64; 4], eivec: &mut M) {
    for i in low..=high {
        let s = skal[i];
        for j in 1..=N {
            eivec[i][j] *= s;
        }
    }
    for i in (1..low).rev() {
        let k = skal[i] as usize;
        for j in 1..=N {
            swap_in(eivec, (i, j), (k, j));
        }
    }
    for i in high + 1..=N {
        let k = skal[i] as usize;
        for j in 1..=N {
            swap_in(eivec, (i, j), (k, j));
        }
    }
}

/// `ELMHES`: reduction to upper Hessenberg form by elimination with pivoting.
fn elmhes(low: usize, high: usize, mat: &mut M, perm: &mut [usize; 4]) {
    for m in low + 1..high {
        let mut i = m;
        let mut x = 0.0f64;
        for j in m..=high {
            if mat[j][m - 1].abs() > x.abs() {
                x = mat[j][m - 1];
                i = j;
            }
        }
        perm[m] = i;
        if i != m {
            for j in m - 1..=N {
                swap_in(mat, (i, j), (m, j));
            }
            for j in 1..=high {
                swap_in(mat, (j, i), (j, m));
            }
        }
        if x != 0.0 {
            for i in m + 1..=high {
                let mut y = mat[i][m - 1];
                if y != 0.0 {
                    y /= x;
                    mat[i][m - 1] = y;
                    for j in m..=N {
                        mat[i][j] -= y * mat[m][j];
                    }
                    for j in 1..=high {
                        mat[j][m] += y * mat[j][i];
                    }
                }
            }
        }
    }
}

/// `ELMTRA`: the transformation matrix of [`elmhes`].
fn elmtra(low: usize, high: usize, mat: &M, perm: &[usize; 4], h: &mut M) {
    for i in 1..=N {
        for j in 1..=N {
            h[i][j] = 0.0;
        }
        h[i][i] = 1.0;
    }
    for i in (low + 1..high).rev() {
        let j = perm[i];
        for k in i + 1..=high {
            h[k][i] = mat[k][i - 1];
        }
        if i != j {
            for k in i..=high {
                h[i][k] = h[j][k];
                h[j][k] = 0.0;
            }
            h[j][i] = 1.0;
        }
    }
}

/// `COMDIV`: quotient of two complex numbers, zero for a zero divisor.
fn comdiv(ar: f64, ai: f64, br: f64, bi: f64) -> (f64, f64) {
    if br == 0.0 && bi == 0.0 {
        return (0.0, 0.0);
    }
    if br.abs() > bi.abs() {
        let t1 = bi / br;
        let t2 = t1 * bi + br;
        ((ar + t1 * ai) / t2, (ai - t1 * ar) / t2)
    } else {
        let t1 = br / bi;
        let t2 = t1 * br + bi;
        ((t1 * ar + ai) / t2, (t1 * ai - ar) / t2)
    }
}

/// `COMABS` as written: zero if either part is zero.
fn comabs(ar: f64, ai: f64) -> f64 {
    let (mut t1, mut t2) = (ar.abs(), ai.abs());
    if ar == 0.0 || ai == 0.0 {
        return 0.0;
    }
    if t2 > t1 {
        std::mem::swap(&mut t1, &mut t2);
    }
    if t2 == 0.0 {
        t1
    } else {
        t1 * (1.0 + (t2 / t1) * (t2 / t1)).sqrt()
    }
}

/// `HQR2`: eigenvalues and eigenvectors of an upper Hessenberg matrix by the QR method.
/// Returns 0, or 1 (bad order), 2 (null matrix), 3 (no convergence).
#[allow(clippy::too_many_arguments, clippy::many_single_char_names)]
fn hqr2(
    low: usize,
    high: usize,
    h: &mut M,
    wr: &mut [f64; 4],
    wi: &mut [f64; 4],
    eivec: &mut M,
    cnt: &mut [i32; 4],
    eps: f64,
) -> i32 {
    const MAXSTP: i32 = 100;
    let n = N;
    if low < 1 || high > n {
        return 1;
    }
    for i in 1..=n {
        if i < low || i > high {
            wr[i] = h[i][i];
            wi[i] = 0.0;
            cnt[i] = 0;
        } else {
            cnt[i] = -1;
        }
    }
    let (mut p, mut q, mut r, mut s, mut t, mut w, mut x, mut y, mut z);
    r = 0.0;
    t = 0.0;
    let mut en = high;
    'next: while en >= low && en >= 1 {
        let mut iter = 0;
        let na = en - 1;
        loop {
            let mut l = en;
            while l > low {
                if h[l][l - 1].abs() <= eps * (h[l - 1][l - 1].abs() + h[l][l].abs()) {
                    break;
                }
                l -= 1;
            }
            x = h[en][en];
            if l == en {
                wr[en] = x + t;
                h[en][en] = wr[en];
                wi[en] = 0.0;
                cnt[en] = iter;
                en = na;
                continue 'next;
            }
            y = h[na][na];
            w = h[en][na] * h[na][en];
            if l == na {
                p = (y - x) / 2.0;
                q = p * p + w;
                z = q.abs().sqrt();
                h[en][en] = x + t;
                x = h[en][en];
                h[na][na] = y + t;
                cnt[en] = -iter;
                cnt[na] = iter;
                if q >= 0.0 {
                    if p < 0.0 {
                        z = -z;
                    }
                    z += p;
                    wr[na] = x + z;
                    wr[en] = x - w / z;
                    wi[na] = 0.0;
                    wi[en] = 0.0;
                    x = h[en][na];
                    r = (x * x + z * z).sqrt();
                    p = x / r;
                    q = z / r;
                    for j in na..=n {
                        z = h[na][j];
                        h[na][j] = q * z + p * h[en][j];
                        h[en][j] = q * h[en][j] - p * z;
                    }
                    for i in 1..=en {
                        z = h[i][na];
                        h[i][na] = q * z + p * h[i][en];
                        h[i][en] = q * h[i][en] - p * z;
                    }
                    for i in low..=high {
                        z = eivec[i][na];
                        eivec[i][na] = q * z + p * eivec[i][en];
                        eivec[i][en] = q * eivec[i][en] - p * z;
                    }
                } else {
                    wr[na] = x + p;
                    wr[en] = wr[na];
                    wi[na] = z;
                    wi[en] = -z;
                }
                en -= 2;
                continue 'next;
            }
            if iter == MAXSTP {
                cnt[en] = MAXSTP + 1;
                return 3;
            }
            if iter % 10 == 0 && iter != 0 {
                t += x;
                for i in low..=en {
                    h[i][i] -= x;
                }
                s = h[en][na].abs() + h[na][en - 2].abs();
                x = 0.75 * s;
                y = x;
                w = -0.4375 * s * s;
            }
            iter += 1;
            let mut m = en - 2;
            loop {
                z = h[m][m];
                r = x - z;
                s = y - z;
                p = (r * s - w) / h[m + 1][m] + h[m][m + 1];
                q = h[m + 1][m + 1] - z - r - s;
                r = h[m + 2][m + 1];
                s = p.abs() + q.abs() + r.abs();
                p /= s;
                q /= s;
                r /= s;
                if m == l {
                    break;
                }
                if h[m][m - 1].abs() * (q.abs() + r.abs())
                    <= eps * p.abs() * (h[m - 1][m - 1].abs() + z.abs() + h[m + 1][m + 1].abs())
                {
                    break;
                }
                m -= 1;
            }
            for i in m + 2..=en {
                h[i][i - 2] = 0.0;
            }
            for i in m + 3..=en {
                h[i][i - 3] = 0.0;
            }
            for k in m..=na {
                if k != m {
                    p = h[k][k - 1];
                    q = h[k + 1][k - 1];
                    r = if k != na { h[k + 2][k - 1] } else { 0.0 };
                    x = p.abs() + q.abs() + r.abs();
                    if x == 0.0 {
                        continue;
                    }
                    p /= x;
                    q /= x;
                    r /= x;
                }
                s = (p * p + q * q + r * r).sqrt();
                if p < 0.0 {
                    s = -s;
                }
                if k != m {
                    h[k][k - 1] = -s * x;
                } else if l != m {
                    h[k][k - 1] = -h[k][k - 1];
                }
                p += s;
                x = p / s;
                y = q / s;
                z = r / s;
                q /= p;
                r /= p;
                for j in k..=n {
                    p = h[k][j] + q * h[k + 1][j];
                    if k != na {
                        p += r * h[k + 2][j];
                        h[k + 2][j] -= p * z;
                    }
                    h[k + 1][j] -= p * y;
                    h[k][j] -= p * x;
                }
                let j = (k + 3).min(en);
                for i in 1..=j {
                    p = x * h[i][k] + y * h[i][k + 1];
                    if k != na {
                        p += z * h[i][k + 2];
                        h[i][k + 2] -= p * r;
                    }
                    h[i][k + 1] -= p * q;
                    h[i][k] -= p;
                }
                for i in low..=high {
                    p = x * eivec[i][k] + y * eivec[i][k + 1];
                    if k != na {
                        p += z * eivec[i][k + 2];
                        eivec[i][k + 2] -= p * r;
                    }
                    eivec[i][k + 1] -= p * q;
                    eivec[i][k] -= p;
                }
            }
        }
    }

    // back substitution
    let mut norm = 0.0;
    let mut k = 1;
    for i in 1..=n {
        for j in k..=n {
            norm += h[i][j].abs();
        }
        k = i;
    }
    if norm == 0.0 {
        return 2;
    }
    z = 0.0;
    s = 0.0;
    for en in (1..=n).rev() {
        p = wr[en];
        q = wi[en];
        let na = en - 1;
        if q == 0.0 {
            let mut m = en;
            h[en][en] = 1.0;
            for i in (1..=na).rev() {
                w = h[i][i] - p;
                r = h[i][en];
                for j in m..=na {
                    r += h[i][j] * h[j][en];
                }
                if wi[i] < 0.0 {
                    z = w;
                    s = r;
                } else {
                    m = i;
                    if wi[i] == 0.0 {
                        if w != 0.0 {
                            h[i][en] = -r / w;
                        } else {
                            h[i][en] = -r / (eps * norm);
                        }
                    } else {
                        x = h[i][i + 1];
                        y = h[i + 1][i];
                        q = (wr[i] - p) * (wr[i] - p) + wi[i] * wi[i];
                        t = (x * s - z * r) / q;
                        h[i][en] = t;
                        if x.abs() > z.abs() {
                            h[i + 1][en] = (-r - w * t) / x;
                        } else {
                            h[i + 1][en] = (-s - y * t) / z;
                        }
                    }
                }
            }
        } else if q < 0.0 {
            let mut m = na;
            if h[en][na].abs() > h[na][en].abs() {
                h[na][na] = -(h[en][en] - p) / h[en][na];
                h[na][en] = -q / h[en][na];
            } else {
                let (re, im) = comdiv(-h[na][en], 0.0, h[na][na] - p, q);
                h[na][na] = re;
                h[na][en] = im;
            }
            h[en][na] = 1.0;
            h[en][en] = 0.0;
            for i in (1..na).rev() {
                w = h[i][i] - p;
                let mut ra = h[i][en];
                let mut sa = 0.0;
                for j in m..=na {
                    ra += h[i][j] * h[j][na];
                    sa += h[i][j] * h[j][en];
                }
                if wi[i] < 0.0 {
                    z = w;
                    r = ra;
                    s = sa;
                } else {
                    m = i;
                    if wi[i] == 0.0 {
                        let (re, im) = comdiv(-ra, -sa, w, q);
                        h[i][na] = re;
                        h[i][en] = im;
                    } else {
                        x = h[i][i + 1];
                        y = h[i + 1][i];
                        let mut vr = (wr[i] - p) * (wr[i] - p) + wi[i] * wi[i] - q * q;
                        let vi = 2.0 * q * (wr[i] - p);
                        if vr == 0.0 && vi == 0.0 {
                            vr = eps * norm * (w.abs() + q.abs() + x.abs() + y.abs() + z.abs());
                        }
                        let (re, im) = comdiv(x * r - z * ra + q * sa, x * s - z * sa - q * ra, vr, vi);
                        h[i][na] = re;
                        h[i][en] = im;
                        if x.abs() > z.abs() + q.abs() {
                            h[i + 1][na] = (-ra - w * h[i][na] + q * h[i][en]) / x;
                            h[i + 1][en] = (-sa - w * h[i][en] - q * h[i][na]) / x;
                        } else {
                            let (re, im) = comdiv(-r - y * h[i][na], -s - y * h[i][en], z, q);
                            h[i + 1][na] = re;
                            h[i + 1][en] = im;
                        }
                    }
                }
            }
        }
    }
    for i in 1..=n {
        if i < low || i > high {
            for j in i + 1..=n {
                eivec[i][j] = h[i][j];
            }
        }
    }
    for j in (low..=n).rev() {
        let m = if j <= high { j } else { high };
        if wi[j] < 0.0 {
            let l = j - 1;
            for i in low..=high {
                let (mut y, mut z) = (0.0, 0.0);
                for k in low..=m {
                    y += eivec[i][k] * h[k][l];
                    z += eivec[i][k] * h[k][j];
                }
                eivec[i][l] = y;
                eivec[i][j] = z;
            }
        } else if wi[j] == 0.0 {
            for i in low..=high {
                let mut z = 0.0;
                for k in low..=m {
                    z += eivec[i][k] * h[k][j];
                }
                eivec[i][j] = z;
            }
        }
    }
    0
}

/// `NORMAL`: scales each eigenvector so that its component of largest magnitude is one.
fn normal(v: &mut M, wi: &[f64; 4]) {
    let mut j = 1;
    while j <= N {
        if wi[j] == 0.0 {
            let mut maxi = v[1][j];
            for i in 2..=N {
                if v[i][j].abs() > maxi.abs() {
                    maxi = v[i][j];
                }
            }
            if maxi != 0.0 {
                maxi = 1.0 / maxi;
                for i in 1..=N {
                    v[i][j] *= maxi;
                }
            }
            j += 1;
        } else {
            if j == N {
                // a complex eigenvalue without its partner: nothing to scale
                break;
            }
            let (mut tr, mut ti) = (v[1][j], v[1][j + 1]);
            for i in 2..=N {
                if comabs(v[i][j], v[i][j + 1]) > comabs(tr, ti) {
                    tr = v[i][j];
                    ti = v[i][j + 1];
                }
            }
            if tr != 0.0 || ti != 0.0 {
                for i in 1..=N {
                    let (re, im) = comdiv(v[i][j], v[i][j + 1], tr, ti);
                    v[i][j] = re;
                    v[i][j + 1] = im;
                }
            }
            j += 2;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Eigenvalues and normalized eigenvectors of a symmetric matrix from the routine.
    fn solve(a: [[f64; 3]; 3]) -> ([f64; 3], [[f64; 3]; 3]) {
        let mut mat: M = [[0.0; 4]; 4];
        for i in 0..3 {
            for j in 0..3 {
                mat[i + 1][j + 1] = a[i][j];
            }
        }
        let mut eivec: M = [[0.0; 4]; 4];
        let (mut wr, mut wi) = ([0.0; 4], [0.0; 4]);
        assert_eq!(eigen3(&mut mat, &mut eivec, &mut wr, &mut wi), 0);
        assert_eq!(&wi[1..], &[0.0; 3]);
        let mut vectors = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                vectors[i][j] = eivec[i + 1][j + 1];
            }
        }
        ([wr[1], wr[2], wr[3]], vectors)
    }

    #[test]
    fn eigenpairs_of_symmetric_matrices() {
        for a in [
            [[2.0, -1.0, 0.5], [-1.0, 0.3, 0.7], [0.5, 0.7, -2.3]],
            [[1.0, 0.0, 0.0], [0.0, -3.0, 0.4], [0.0, 0.4, 2.0]],
            [[0.0, 1e-3, 0.0], [1e-3, 0.0, 2e3], [0.0, 2e3, 0.0]],
            [[4.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -3.0]],
        ] {
            let (values, vectors) = solve(a);
            let scale = a.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()));
            for j in 0..3 {
                let mut largest = 0.0f64;
                for i in 0..3 {
                    let av: f64 = (0..3).map(|k| a[i][k] * vectors[k][j]).sum();
                    assert!(
                        (av - values[j] * vectors[i][j]).abs() < 1e-12 * scale,
                        "{a:?}: pair {j}"
                    );
                    largest = largest.max(vectors[i][j].abs());
                }
                assert!((largest - 1.0).abs() < 1e-14, "largest component is one");
            }
            let trace = a[0][0] + a[1][1] + a[2][2];
            assert!((values.iter().sum::<f64>() - trace).abs() < 1e-12 * scale);
        }
    }

    #[test]
    fn axial_gradient() {
        // only V20: the tensor is diagonal, (-1, -1, 2) V20/√3, and the asymmetry is zero
        let c = Components {
            v20: [3.0, 1.0],
            ..Components::default()
        };
        let g = gradient(c, 2.0).unwrap();
        let fac = 0.5 / 4.0 * (15.0 / 4.0 / std::f64::consts::PI).sqrt() * 324.13909 * 0.02997925;
        assert!((g.components.v20[0] - 3.0 * fac).abs() < 1e-15);
        assert!((g.components.v20[1] - fac).abs() < 1e-15);
        assert!((g.vzz - 2.0 * 3.0 * fac / 3.0f64.sqrt()).abs() < 1e-14);
        assert_eq!(g.eta, 0.0);
        assert!(!g.null);
    }

    #[test]
    fn asymmetry_and_principal_axes() {
        // V22 alone: (1, -1, 0) V22; the largest magnitudes tie and the first one is V_zz, so
        // eta = (0 - (-V22))/V22 = 1
        let c = Components {
            v22: [1.0, 0.0],
            ..Components::default()
        };
        let g = gradient(c, 1.0).unwrap();
        assert!((g.eta.abs() - 1.0).abs() < 1e-14, "{}", g.eta);
        // a rotation about z by 30 degrees mixes V22 and V22M; the first eigenvector then makes
        // that angle (or its complement to 90 or 180 degrees) with the x axis
        let (cos, sin) = (60.0f64.to_radians().cos(), 60.0f64.to_radians().sin());
        let rotated = Components {
            v22: [cos, 0.0],
            v22m: [sin, 0.0],
            ..Components::default()
        };
        let g = gradient(rotated, 1.0).unwrap();
        let mut found = g.principal;
        found.sort_by(f64::total_cmp);
        let fac = g.components.v22[0] / cos;
        assert!((found[0] + fac).abs() < 1e-13 && found[1].abs() < 1e-13 && (found[2] - fac).abs() < 1e-13);
    }

    #[test]
    fn null_tensor_is_reported() {
        let g = gradient(Components::default(), 1.0).unwrap();
        assert!(g.null && g.vzz == 0.0 && g.eta == 0.0);
    }

    #[test]
    fn nuclear_radius() {
        // silicon: 2.2677e-5 * 28.1^(1/3) = 6.89e-5 bohr
        let r: Vec<f64> = (0..781).map(|j| 1e-4 * (0.013 * j as f64).exp()).collect();
        assert_eq!(nuclear_point(14.0, &r).unwrap(), 0);
        let fine: Vec<f64> = (0..781).map(|j| 1e-5 * (0.013 * j as f64).exp()).collect();
        let at = nuclear_point(14.0, &fine).unwrap();
        assert!(fine[at] >= 6.89e-5 && fine[at - 1] < 6.9e-5);
        assert!(nuclear_point(0.0, &r).is_err() && nuclear_point(119.0, &r).is_err());
        // the masses are single-precision constants
        assert_eq!(f64::from(MASSES[2]), 6.900000095367432);
    }
}
