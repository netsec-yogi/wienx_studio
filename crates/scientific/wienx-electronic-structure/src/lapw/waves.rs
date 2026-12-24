//! The basis functions of one k-point: plane waves up to the cutoff (`COORS`) and the plane waves that carry the
//! local orbitals (`LOPW`).

use super::atomic::Basis;
use super::lattice::{rotate, Geometry};
use super::{LOMAX, NMATMAX};
use num_complex::Complex64;
use std::fmt::Write as _;
use wienx_core::fortran::fixed_or_stars;
use wienx_core::{Error, Result};

/// Half-widths of the box of reciprocal lattice vectors that the original searches (`NVEC1`, `NVEC2`, `NVEC3`).
const NVEC: [i32; 3] = [35, 35, 95];

/// The basis of one k-point.
#[derive(Debug, Clone, PartialEq)]
pub struct Waves {
    /// Number of plane waves (`NV`).
    pub plane_waves: usize,
    /// Integer indices of `K` for every basis function: the plane waves in order of increasing `|k+K|`, then the
    /// plane waves chosen for the local orbitals (`KZZ`).
    pub indices: Vec<[i32; 3]>,
    /// Cartesian `k+K` of every basis function, bohr⁻¹ (`XK`, `YK`, `ZK`).
    pub vectors: Vec<[f64; 3]>,
    /// `|k+K|` of the plane waves (`RK`).
    pub lengths: Vec<f64>,
    /// Largest `|k+K|` times the smallest sphere radius (`RKMT`).
    pub rkmt: f64,
    /// What the original prints to `case.output1` while building the list.
    pub output: String,
    /// What it prints to `case.scf1`.
    pub scf: String,
}

/// State that `lapw1` carries from one k-point to the next.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Carry {
    /// Number of plane waves of the k-point before (`NV`; zero before the first).
    pub plane_waves: usize,
    /// True once the list of a k-point had to be cut because the matrix would exceed `NMATMAX` (`CUT`).
    pub cut: bool,
}

/// Number of local orbitals per atom set and `l`, as the routines here need them.
fn local_counts(basis: &Basis) -> Vec<Vec<usize>> {
    basis
        .atoms
        .iter()
        .map(|a| a.local.iter().map(Vec::len).collect())
        .collect()
}

/// Lists the plane waves `k+K` with `|k+K| <= rkm` for the k-point `k` (in the units of the k-list) and appends the
/// plane waves for the local orbitals of `basis`.
///
/// # Errors
/// If the search box of the original is too small (the original doubles it, which is not migrated), or no linearly
/// independent plane waves are found for a local orbital.
///
/// A list that would make the matrix larger than [`NMATMAX`] (divided by the square root of two in the `complex`
/// version) is cut at the last change of length below the limit, as in the original; `carry.cut` records it.
pub fn waves(
    geometry: &Geometry,
    basis: &Basis,
    rkm: f64,
    k: [f64; 3],
    complex: bool,
    carry: &mut Carry,
) -> Result<Waves> {
    let (br2, pia) = (&geometry.br2, &geometry.pia);
    let nlo = basis.local_orbitals;
    let cxz = geometry.lattice.get(0..3) == Some("CXZ");
    let sk = if geometry.ortho {
        [k[0] * pia[0], k[1] * pia[1], k[2] * pia[2]]
    } else {
        [
            k[0] * br2[0][0] + k[1] * br2[0][1] + k[2] * br2[0][2],
            k[0] * br2[1][0] + k[1] * br2[1][1] + k[2] * br2[1][2],
            k[0] * br2[2][0] + k[1] * br2[2][1] + k[2] * br2[2][2],
        ]
    };
    // Largest matrix: the complex version allows half the memory.
    let nmatmax1 = if complex {
        (NMATMAX as f64 / 2.0f64.sqrt()) as usize
    } else {
        NMATMAX
    };
    if nlo >= nmatmax1 {
        return Err(Error::Invalid(format!(
            "{nlo} local orbitals do not fit into a matrix of {nmatmax1} (NMATMAX)"
        )));
    }
    // One slot more than plane waves fit: the last one decides where the list is cut.
    let ndm1 = nmatmax1 + 1 - nlo;
    let mut output = String::new();
    let mut iplus = 0;
    let point = |ja: i32, jb: i32, jc: i32| -> ([f64; 3], f64) {
        let (a, b, c) = (f64::from(ja), f64::from(jb), f64::from(jc));
        let s = [
            sk[0] + a * br2[0][0] + b * br2[0][1] + c * br2[0][2],
            sk[1] + a * br2[1][0] + b * br2[1][1] + c * br2[1][2],
            sk[2] + a * br2[2][0] + b * br2[2][1] + c * br2[2][2],
        ];
        (s, (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt())
    };
    let (mut rk, mut xyz, mut kzz): (Vec<f64>, Vec<[f64; 3]>, Vec<[i32; 3]>);
    loop {
        let nvec = [NVEC[0] + iplus, NVEC[1] + iplus, NVEC[2] + iplus];
        rk = Vec::new();
        xyz = Vec::new();
        kzz = Vec::new();
        // Number of the list entry that the original counts in `N`; it can be one less than the list is long
        // once the list is full.
        let mut n = 0usize;
        for ja in -nvec[0] + 1..nvec[0] {
            for jb in -nvec[1] + 1..nvec[1] {
                for jc in -nvec[2] + 1..nvec[2] {
                    let (s, rkq) = point(ja, jb, jc);
                    // Without a shifted origin of k (NMR) the length compared with the cutoff is the same one.
                    if rkq > rkm {
                        continue;
                    }
                    n += 1;
                    if n > ndm1 {
                        n = ndm1;
                        carry.cut = true;
                    }
                    // Insert behind all waves that are not longer. Slot `n` is free, or holds the longest wave of
                    // a full list, which then drops out.
                    let mut m = n - 1;
                    while m > 0 && rk[m - 1] > rkq {
                        m -= 1;
                    }
                    if m + 1 >= ndm1 && rk.len() == ndm1 && rk[ndm1 - 1] < rkq {
                        // Longer than everything in a full list.
                        n -= 1;
                        continue;
                    }
                    let index = if geometry.ortho {
                        let mut q = [0; 3];
                        for i in 0..3 {
                            let x = s[i] / pia[i] - k[i];
                            q[i] = (x + 1.0e-2f64.copysign(x)) as i32;
                        }
                        q
                    } else if cxz {
                        [ja + jc, jb, -ja + jc]
                    } else {
                        [ja, jb, jc]
                    };
                    if rk.len() == ndm1 {
                        if m + 1 == ndm1 {
                            // Not longer than the last entry: it takes its place.
                            rk[m] = rkq;
                            xyz[m] = s;
                            kzz[m] = index;
                            continue;
                        }
                        rk.pop();
                        xyz.pop();
                        kzz.pop();
                    }
                    rk.insert(m, rkq);
                    xyz.insert(m, s);
                    kzz.insert(m, index);
                }
            }
        }
        if n >= ndm1 - 1 {
            // The matrix is full: cut where the length changes, so that no shell of equal lengths is split.
            carry.cut = true;
            let last = |i: usize| if i < rk.len() { rk[i] } else { 1.0e10 };
            let mut found = None;
            for j in 1..ndm1 {
                let i = ndm1 - j;
                if (last(i - 1) - last(i)).abs() > 1.0e-5 {
                    found = Some(i);
                    break;
                }
            }
            n = found.ok_or_else(|| Error::Invalid("all plane waves of a full matrix have the same length".into()))?;
        }
        rk.truncate(n);
        xyz.truncate(n);
        kzz.truncate(n);
        let n = rk.len();
        if carry.plane_waves == 0 {
            carry.plane_waves = n;
            iplus = 1;
            continue;
        } else if carry.plane_waves != n {
            let _ = writeln!(
                output,
                " coors: iplus,nv,n={:12}{:12}{:12}",
                iplus, carry.plane_waves, n
            );
            carry.plane_waves = n;
            iplus += 1;
            continue;
        }
        if n == 0 {
            return Err(Error::Invalid("no plane wave lies within the cutoff".into()));
        }
        // The faces of the box must lie outside the cutoff sphere.
        for sign in [-1, 1] {
            for (ja, jb, jc) in [(sign * nvec[0], 0, 0), (0, sign * nvec[1], 0), (0, 0, sign * nvec[2])] {
                if point(ja, jb, jc).1 < rk[n - 1] {
                    return Err(Error::Invalid(
                        "the box of reciprocal lattice vectors of the original (NVEC) is too small for this cell"
                            .into(),
                    ));
                }
            }
        }
        break;
    }
    let nv = rk.len();
    let rnn = geometry.rmt.iter().copied().fold(f64::INFINITY, f64::min);
    let rkmt = rk[nv - 1] * rnn;
    let mut scf = String::new();
    if nlo > 0 {
        local_waves(
            geometry,
            &local_counts(basis),
            nv,
            &mut kzz,
            &mut xyz,
            &mut output,
            &mut scf,
        )?;
    }
    Ok(Waves {
        plane_waves: nv,
        indices: kzz,
        vectors: xyz,
        lengths: rk,
        rkmt,
        output,
        scf,
    })
}

/// `LOPW`: for every local orbital of every atom set, `multiplicity (2l+1)` plane waves whose structure factors
/// times spherical harmonics are linearly independent.
fn local_waves(
    geometry: &Geometry,
    ilo: &[Vec<usize>],
    nv: usize,
    kzz: &mut Vec<[i32; 3]>,
    xyz: &mut Vec<[f64; 3]>,
    output: &mut String,
    scf: &mut String,
) -> Result<()> {
    let tpi = 8.0 * 1f64.atan();
    let mut check = 2.0e-2;
    let mut pass = 0;
    'pass: loop {
        check /= 2.0;
        kzz.truncate(nv);
        xyz.truncate(nv);
        let mut ia1 = 0;
        for (n, &mult) in geometry.multiplicity.iter().enumerate() {
            for l in 0..=LOMAX {
                for _ in 0..ilo[n][l] {
                    let (lmdn, lmup) = (l * l, (l + 1) * (l + 1));
                    let nbm = mult * (lmup - lmdn);
                    let mut hh: Vec<Vec<Complex64>> = Vec::new();
                    let mut index = 0;
                    for _ in 0..mult {
                        for _ in lmdn..lmup {
                            loop {
                                if index >= nv {
                                    if pass < 5 {
                                        pass += 1;
                                        let text = format!(
                                            ":INFO  : LOPW-exhausted for atom{:5} PASS{:2}  had to reduce check{}\n",
                                            n + 1,
                                            pass,
                                            fixed_or_stars(check, 9, 6)
                                        );
                                        output.push_str(&text);
                                        scf.push_str(&text);
                                        continue 'pass;
                                    }
                                    return Err(Error::Invalid("LOPW: Plane waves exhausted".into()));
                                }
                                let (kk, v) = (kzz[index], xyz[index]);
                                index += 1;
                                if nbm == 1 {
                                    kzz.push(kk);
                                    xyz.push(v);
                                    break;
                                }
                                let rkgm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                                let mut column = Vec::with_capacity(nbm);
                                for natx in 0..mult {
                                    let pos = geometry.positions[ia1 + natx];
                                    let sx = f64::from(kk[0]) * pos[0]
                                        + f64::from(kk[1]) * pos[1]
                                        + f64::from(kk[2]) * pos[2];
                                    let sf = Complex64::new((tpi * sx).cos(), (tpi * sx).sin());
                                    let yl = if rkgm <= 1.0e-5 {
                                        let mut y = vec![Complex64::new(0.0, 0.0); (LOMAX + 1) * (LOMAX + 1)];
                                        y[0] = Complex64::new(1.0, 0.0);
                                        y
                                    } else {
                                        let r1 = rotate(v, &geometry.rotij[ia1 + natx]);
                                        let r2 = rotate(r1, &geometry.rotloc[n]);
                                        wienx_math::harmonics::ylm(r2, LOMAX)
                                    };
                                    for y in &yl[lmdn..lmup] {
                                        column.push(sf * y);
                                    }
                                }
                                for other in &hh {
                                    let mut cc = Complex64::new(0.0, 0.0);
                                    for i in 0..nbm {
                                        cc += column[i] * other[i].conj();
                                    }
                                    for i in 0..nbm {
                                        column[i] -= cc * other[i];
                                    }
                                }
                                let mut hl = 0.0;
                                for c in &column {
                                    hl += (c.conj() * c).re;
                                }
                                if hl <= nbm as f64 * check {
                                    continue;
                                }
                                let hl = 1.0 / hl.sqrt();
                                for c in &mut column {
                                    *c *= hl;
                                }
                                hh.push(column);
                                kzz.push(kk);
                                xyz.push(v);
                                break;
                            }
                        }
                    }
                }
            }
            ia1 += mult;
        }
        return Ok(());
    }
}
