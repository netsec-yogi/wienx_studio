//! The radial functions of an atom and the radial integrals of the spin-orbit operator between them (`atpar.F`,
//! `abc.f`, `garadme.f`, `vderiv.f`, `cali.f`, `rint13.f` and `lagder.f` of `lapwso`).

use super::{LMAX, LOMAX};
use crate::lapw::radial::outwin;
use std::fmt::Write;
use wienx_core::fortran::{exponential, fixed_or_stars};
use wienx_core::{Error, Result};
use wienx_potential::system::Atom;

/// Speed of light in Hartree units as `lapwso` has it.
const LIGHT: f64 = 137.0359895;

/// What `case.vector` says about the basis of one atom: the same for both spins.
#[derive(Debug, Clone, PartialEq)]
pub struct Layout {
    /// True where the basis is LAPW, false for APW+lo, per angular momentum up to 12.
    pub lapw: Vec<bool>,
    /// Number of local-orbital energies in use per angular momentum 0 to 3 (`ilo`).
    pub ilo: [usize; LOMAX + 1],
    /// Basis functions that are local orbitals of this atom (`nlo`).
    pub orbitals: usize,
}

impl Layout {
    /// From the energies at the head of `case.vector`: `e` per angular momentum with 200 Ry added for APW+lo,
    /// `elo[l][k]` for the local orbitals. Returns the layout and the energies without the mark.
    pub fn new(e: &[f64], elo: &[Vec<f64>], multiplicity: usize, slots: usize) -> (Self, Vec<f64>) {
        let mut energies = e[..=LMAX].to_vec();
        let mut lapw = vec![true; LMAX + 1];
        for l in 0..=LMAX {
            if energies[l] > 150.0 {
                energies[l] -= 200.0;
                lapw[l] = false;
            }
        }
        let ecut = if slots > 3 { 99995.0 } else { 995.0 };
        let (mut ilo, mut orbitals) = ([0; LOMAX + 1], 0);
        for l in 0..=LOMAX {
            for k in 0..slots {
                if elo[l][k] < ecut {
                    ilo[l] = k + 1;
                    orbitals += (2 * l + 1) * multiplicity;
                }
            }
        }
        (Self { lapw, ilo, orbitals }, energies)
    }
}

/// The radial functions of one atom for one spin.
#[derive(Debug, Clone, PartialEq)]
pub struct Functions {
    /// Value of `u` at the sphere radius per angular momentum (`P`).
    pub p: Vec<f64>,
    /// Its radial derivative (`DP`).
    pub dp: Vec<f64>,
    /// Value of the energy derivative (`PE`).
    pub pe: Vec<f64>,
    /// Its radial derivative (`DPE`).
    pub dpe: Vec<f64>,
    /// Per angular momentum the large and small components of `r u`, of its energy derivative and of the local
    /// orbitals, in the order in which the coefficients of a wave function are kept (`radf`).
    pub functions: Vec<Vec<(Vec<f64>, Vec<f64>)>>,
    /// Coefficients of `u` in every local orbital, `[l][jlo]` (`ALO`).
    pub alo: Vec<Vec<f64>>,
    /// Coefficients of the energy derivative (`BLO`).
    pub blo: Vec<Vec<f64>>,
    /// Coefficients of the radial function of the local orbital itself (`CLO`).
    pub clo: Vec<Vec<f64>>,
}

/// `RINT13` of `lapwso`: the integral of the product of two radial functions with Simpson's rule, the radii
/// made by repeated multiplication.
#[allow(clippy::too_many_arguments)]
fn rint13(c1: f64, c2: f64, a: &[f64], b: &[f64], x: &[f64], y: &[f64], rnot: f64, dx: f64, jri: usize) -> f64 {
    let f = |j: usize| c1 * a[j - 1] * x[j - 1] + c2 * b[j - 1] * y[j - 1];
    let d = dx.exp();
    let mut j = 3 - jri % 2;
    let j1 = j - 1;
    let mut r = rnot * d.powi(j as i32 - 1);
    let r1 = r / d;
    let (mut z4, mut z2) = (0.0, 0.0);
    loop {
        z4 += r * f(j);
        if z4 == 0.0 {
            z4 = 2.0e-55;
        }
        r *= d;
        j += 1;
        if j >= jri {
            break;
        }
        z2 += r * f(j);
        r *= d;
        j += 1;
    }
    let p1 = rnot * f(1);
    let p2 = r1 * f(j1);
    let mut s = 2.0 * z2 + 4.0 * z4 + r * f(j) + p2;
    s = (dx * s + p1) / 3.0;
    if j1 > 1 {
        s += 0.5 * dx * (p1 + p2);
    }
    s
}

/// `CALI`: the integral of `f(r) r dx` over the mesh with Simpson's rule.
fn cali(f: &[f64], rx: &[f64], dx: f64) -> f64 {
    let n = f.len();
    let js = n - 2 * (n / 2) + 1;
    let mut sum1 = 0.0;
    let mut i = js;
    while i < n {
        sum1 += 2.0 * rx[i - 1] * f[i - 1] + rx[i] * f[i];
        i += 2;
    }
    if js == 1 {
        (sum1 + sum1 - rx[n - 1] * f[n - 1]) * dx / 3.0
    } else {
        (sum1 + sum1 - rx[n - 1] * f[n - 1] + rx[0] * f[0]) * dx / 3.0
    }
}

/// `LAGDER`: the derivative at `x[0]` of the polynomial through the points.
fn lagder(x: &[f64; 5], y: &[f64; 5]) -> f64 {
    let xu = x[0];
    let mut de = 0.0;
    for k in 1..5 {
        de += 1.0 / (xu - x[k]);
    }
    de *= y[0];
    for i in 1..5 {
        let mut anu = 1.0;
        for j in 1..5 {
            if j != i {
                anu *= xu - x[j];
            }
        }
        let mut ade = 1.0;
        for j in 0..5 {
            if j != i {
                ade *= x[i] - x[j];
            }
        }
        de += y[i] * anu / ade;
    }
    de
}

/// `VDERIV` for one potential: `V = (r V) / r` and its radial derivative from five points.
fn derivative(rv: &[f64], rx: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let n = rx.len();
    let v: Vec<f64> = (0..n).map(|i| rv[i] / rx[i]).collect();
    let der = (0..n)
        .map(|i| {
            let at: [usize; 5] = if i == 0 {
                [0, 1, 2, 3, 4]
            } else if i == 1 {
                [1, 0, 2, 3, 4]
            } else if i == n - 2 {
                [n - 2, n - 1, n - 3, n - 4, n - 5]
            } else if i == n - 1 {
                [n - 1, n - 2, n - 3, n - 4, n - 5]
            } else {
                [i, i - 1, i - 2, i + 1, i + 2]
            };
            lagder(&at.map(|j| rx[j]), &at.map(|j| v[j]))
        })
        .collect();
    (v, der)
}

/// The radial functions of an atom for one spin (`ATPAR` with `ABC`), and what the original prints about them.
///
/// `e` are the linearization energies without the mark of APW+lo, `elo[l][k]` those of the local orbitals,
/// `hdlo[l][k]` is true for a local orbital made from the second energy derivative, `vsp` is `r V` in Ry.
///
/// # Errors
/// If an atom has more radial functions for one angular momentum than there are places.
#[allow(clippy::too_many_arguments)]
pub fn functions(
    atom: &Atom,
    number: usize,
    spin: usize,
    lmax: usize,
    layout: &Layout,
    e: &[f64],
    elo: &[Vec<f64>],
    hdlo: &[Vec<bool>],
    slots: usize,
    vsp: &[f64],
    out: &mut String,
) -> Result<Functions> {
    const DELE: f64 = 2.0e-3;
    let (c1, c2) = (1.0, 1.0 / (LIGHT * LIGHT));
    let (dx, jri, rmt, z) = (atom.dx, atom.points, atom.rmt, atom.z);
    let rnot = rmt * (dx * (1.0 - jri as f64)).exp();
    let r: Vec<f64> = (0..jri).map(|i| rnot * (dx * i as f64).exp()).collect();
    let vr: Vec<f64> = vsp[..jri].iter().map(|v| v / 2.0).collect();
    let rint = |a: &[f64], b: &[f64], x: &[f64], y: &[f64]| rint13(c1, c2, a, b, x, y, rnot, dx, jri);
    // a solution at one energy, normalized: large and small component, value and slope at the sphere
    let solve = |eh: f64, l: usize| {
        let u = outwin(true, &vr, &r, dx, eh, l, z);
        let trx = 1.0 / rint(&u.a, &u.b, &u.a, &u.b).sqrt();
        let a: Vec<f64> = u.a.iter().map(|x| trx * x).collect();
        let b: Vec<f64> = u.b.iter().map(|x| trx * x).collect();
        (a, b, trx * u.value, trx * u.slope)
    };

    let _ = write!(
        out,
        "\n          ATOMIC PARAMETERS FOR {number:3}  SPIN={}\n\n           ENERGY PARAMETERS ARE",
        spin + 1
    );
    for v in &e[..=6] {
        out.push_str(&fixed_or_stars(*v, 7, 2));
    }
    out.push_str("\n for lo:\n");
    for k in 0..slots {
        out.push_str("          ");
        for l in 0..=LOMAX {
            out.push_str(&fixed_or_stars(elo[l][k], 9, 2));
        }
        out.push('\n');
    }
    out.push_str("\n           L     U(R)          U'(R)         DU/DE        DU'/DE      NORM-U'\n");

    let delei = 0.25 / DELE;
    let (mut p, mut dp, mut pe, mut dpe, mut pei) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut all: Vec<Vec<(Vec<f64>, Vec<f64>)>> = Vec::new();
    for l in 0..=lmax {
        let ei = e[l] / 2.0;
        let (ab, bb, uvb, duvb) = solve(ei - DELE, l);
        let (au, bu, uve, duve) = solve(ei + DELE, l);
        let mut uve = delei * (uve - uvb);
        let mut duve = delei * (duve - duvb);
        let mut ae: Vec<f64> = (0..jri).map(|m| delei * (au[m] - ab[m])).collect();
        let mut be: Vec<f64> = (0..jri).map(|m| delei * (bu[m] - bb[m])).collect();
        let (a, b, uv, duv) = solve(ei, l);
        let cross = rint(&a, &b, &ae, &be);
        let try_ = -cross;
        for m in 0..jri {
            ae[m] += try_ * a[m];
            be[m] += try_ * b[m];
        }
        uve += try_ * uv;
        duve += try_ * duv;
        let norm = rint(&ae, &be, &ae, &be);
        if l <= 6 {
            let _ = write!(out, "          {l:2}");
            for v in [uv, duv, uve, duve, norm] {
                out.push_str(&exponential(v, 21, 10, 'E'));
            }
            out.push('\n');
        }
        p.push(uv);
        dp.push(duv);
        pe.push(uve);
        dpe.push(duve);
        pei.push(norm);
        all.push(vec![(a, b), (ae, be)]);
    }

    // the local orbitals
    let none = || vec![vec![0.0; slots]; LOMAX + 1];
    let (mut plo, mut dplo, mut pi12, mut pe12, mut pr12) = (none(), none(), none(), none(), none());
    for l in 0..=LOMAX {
        for jlo in 0..layout.ilo[l] {
            if !layout.lapw[l] && jlo == 0 {
                continue;
            }
            if all[l].len() > slots {
                return Err(Error::Invalid(format!(
                    "atom {number}: more local orbitals for l={l} than case.in1 announces"
                )));
            }
            let ei = elo[l][jlo] / 2.0;
            let (a, b, uv, duv) = if hdlo[l].get(jlo).copied().unwrap_or(false) {
                // the second derivative with respect to the energy from five energies
                let deles = DELE * 2.0;
                let (a0, b0, uv0, duv0) = solve(ei, l);
                let mut uv = -30.0 * uv0;
                let mut duv = -30.0 * duv0;
                let mut ae: Vec<f64> = a0.iter().map(|x| -30.0 * x).collect();
                let mut be: Vec<f64> = b0.iter().map(|x| -30.0 * x).collect();
                for (shift, weight) in [(-2.0, -1.0), (-1.0, 16.0), (2.0, -1.0)] {
                    let (a1, b1, uv1, duv1) = solve(ei + shift * deles, l);
                    uv += weight * uv1;
                    duv += weight * duv1;
                    for m in 0..jri {
                        ae[m] += weight * a1[m];
                        be[m] += weight * b1[m];
                    }
                }
                let (a1, b1, uv1, duv1) = solve(ei + deles, l);
                let scale = 12.0 * 4.0 * deles * deles;
                (
                    (0..jri).map(|m| (ae[m] + 16.0 * a1[m]) / scale).collect::<Vec<f64>>(),
                    (0..jri).map(|m| (be[m] + 16.0 * b1[m]) / scale).collect::<Vec<f64>>(),
                    (uv + 16.0 * uv1) / scale,
                    (duv + 16.0 * duv1) / scale,
                )
            } else {
                solve(ei, l)
            };
            plo[l][jlo] = uv;
            dplo[l][jlo] = duv;
            pi12[l][jlo] = rint(&all[l][0].0, &all[l][0].1, &a, &b);
            pe12[l][jlo] = rint(&all[l][1].0, &all[l][1].1, &a, &b);
            pr12[l][jlo] = rint(&a, &b, &a, &b);
            all[l].push((a, b));
        }
    }

    // ABC
    let (mut alo, mut blo, mut clo) = (none(), none(), none());
    for l in 0..=LOMAX {
        for jlo in 0..layout.ilo[l] {
            if layout.lapw[l] {
                let xac = (plo[l][jlo] * dpe[l] - dplo[l][jlo] * pe[l]) * rmt * rmt;
                let xbc = -(plo[l][jlo] * dp[l] - dplo[l][jlo] * p[l]) * rmt * rmt;
                let c = xac * (xac + 2.0 * pi12[l][jlo]) + xbc * (xbc * pei[l] + 2.0 * pe12[l][jlo]) + pr12[l][jlo];
                let c = (1.0 / c.sqrt()).min(200.0);
                clo[l][jlo] = c;
                alo[l][jlo] = c * xac;
                blo[l][jlo] = c * xbc;
            } else if jlo == 0 {
                let norm = (1.0 + (p[l] / pe[l]).powi(2) * pei[l]).sqrt();
                alo[l][jlo] = 1.0 / norm;
                blo[l][jlo] = -p[l] / pe[l] / norm;
                clo[l][jlo] = 0.0;
            } else {
                let xbc = -p[l] / plo[l][jlo];
                let xac = (1.0 + pr12[l][jlo] * xbc * xbc + 2.0 * xbc * pi12[l][jlo]).sqrt();
                alo[l][jlo] = 1.0 / xac;
                blo[l][jlo] = 0.0;
                clo[l][jlo] = xbc / xac;
            }
            let _ = writeln!(
                out,
                "LO COEFFICIENT: l,A,B,C  {l:2}     {}{}{}",
                fixed_or_stars(alo[l][jlo], 12, 5),
                fixed_or_stars(blo[l][jlo], 12, 5),
                fixed_or_stars(clo[l][jlo], 12, 5)
            );
        }
    }
    Ok(Functions {
        p,
        dp,
        pe,
        dpe,
        functions: all,
        alo,
        blo,
        clo,
    })
}

/// The radial integrals of the spin-orbit operator of one atom (`ri_mat` of `GARADME`).
#[derive(Debug, Clone, PartialEq)]
pub struct Integrals {
    width: usize,
    values: Vec<f64>,
}

impl Integrals {
    /// Between the radial functions `i` of spin `si` and `j` of spin `sj` for angular momentum `l`.
    pub fn get(&self, i: usize, j: usize, l: usize, si: usize, sj: usize) -> f64 {
        self.values[(((l * 2 + si) * 2 + sj) * self.width + i) * self.width + j]
    }

    /// From the radial functions of every spin and the potentials `r V` in Ry.
    ///
    /// The integrand is `u_i u_j (dV/dr) / r` over the two factors `2c + (E - V) / 2c` of the two functions,
    /// the large components only. `averaged` takes the mean of the potentials of the two spins for `V` and its
    /// derivative (`kpot = 1` of a spin-polarized calculation); between different spins the mean of the two
    /// derivatives is taken in any case.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        atom: &Atom,
        lmax: usize,
        layout: &Layout,
        spins: &[Functions],
        e: &[Vec<f64>],
        elo: &[&[Vec<f64>]],
        vsp: &[&[f64]],
        averaged: bool,
    ) -> Self {
        let (dx, jri, rmt) = (atom.dx, atom.points, atom.rmt);
        let rx: Vec<f64> = (0..jri)
            .map(|i| rmt * ((i as f64 + 1.0 - jri as f64) * dx).exp())
            .collect();
        let potentials: Vec<(Vec<f64>, Vec<f64>)> = if averaged && vsp.len() == 2 {
            let mean: Vec<f64> = (0..jri).map(|i| (vsp[0][i] + vsp[1][i]) / 2.0).collect();
            let one = derivative(&mean, &rx);
            vec![one.clone(), one]
        } else {
            vsp.iter().map(|v| derivative(v, &rx)).collect()
        };
        let width = spins[0].functions.iter().map(Vec::len).max().unwrap_or(2);
        let mut out = Self {
            width,
            values: vec![0.0; (lmax + 1) * 4 * width * width],
        };
        let coc = 2.0 * LIGHT;
        let energy = |l: usize, irf: usize, s: usize| {
            if irf < 2 {
                e[s][l]
            } else if layout.lapw[l] {
                elo[s][l][irf - 2]
            } else {
                elo[s][l][irf - 1]
            }
        };
        let mut ame = vec![0.0; jri];
        for si in 0..spins.len() {
            for sj in 0..spins.len() {
                for l in 0..=lmax {
                    let count = spins[si].functions[l].len();
                    for i in 0..count {
                        for j in 0..count {
                            let (enei, enej) = (energy(l, i, si), energy(l, j, sj));
                            let (ui, uj) = (&spins[si].functions[l][i].0, &spins[sj].functions[l][j].0);
                            for ir in 0..jri {
                                let dnomi = coc + (enei - potentials[si].0[ir]) / coc;
                                let dnomj = coc + (enej - potentials[sj].0[ir]) / coc;
                                let dnom = dnomi * dnomj;
                                let vde = if si == sj {
                                    potentials[si].1[ir]
                                } else {
                                    (potentials[si].1[ir] + potentials[sj].1[ir]) / 2.0
                                };
                                ame[ir] = ui[ir] * uj[ir] * vde / rx[ir] / dnom;
                            }
                            let at = (((l * 2 + si) * 2 + sj) * width + i) * width + j;
                            out.values[at] = 2.0 * cali(&ame, &rx, dx);
                        }
                    }
                }
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mesh(n: usize) -> (Vec<f64>, f64, f64) {
        let (rnot, dx) = (1.0e-4, 0.02);
        ((0..n).map(|i| rnot * (dx * i as f64).exp()).collect(), rnot, dx)
    }

    #[test]
    fn both_rules_integrate_a_power_of_the_radius() {
        for n in [380, 381] {
            let (r, rnot, dx) = mesh(n);
            // ∫ r² dr = (R³ - r0³) / 3
            let exact = (r[n - 1].powi(3) - rnot.powi(3)) / 3.0;
            let (f, zero): (Vec<f64>, _) = (r.iter().map(|x| x * x).collect(), vec![0.0; n]);
            assert!((cali(&f, &r, dx) - exact).abs() < 1.0e-6 * exact);
            // RINT13 integrates a x dr, with the part inside the first point added as a triangle
            let all = rint13(1.0, 0.0, &r, &zero, &r, &zero, rnot, dx, n);
            assert!((all - exact).abs() < 1.0e-6 * exact);
        }
    }

    #[test]
    fn the_derivative_of_a_coulomb_potential() {
        let (r, _, _) = mesh(100);
        // r V = -2 Z gives V = -2 Z / r and dV/dr = 2 Z / r²
        let (v, der) = derivative(&vec![-20.0; 100], &r);
        for i in [0, 1, 50, 98, 99] {
            assert!((v[i] + 20.0 / r[i]).abs() < 1.0e-9 * v[i].abs());
            assert!((der[i] - 20.0 / (r[i] * r[i])).abs() < 1.0e-5 * der[i]);
        }
    }

    #[test]
    fn the_layout_follows_the_energies() {
        let mut e = vec![0.3; 13];
        e[1] = 200.3;
        let elo = vec![
            vec![-3.0, 999.0, 999.0],
            vec![0.3, -2.0, 999.0],
            vec![999.0; 3],
            vec![999.0; 3],
        ];
        let (layout, energies) = Layout::new(&e, &elo, 2, 3);
        assert_eq!(layout.ilo, [1, 2, 0, 0]);
        assert!(layout.lapw[0] && !layout.lapw[1]);
        assert_eq!(layout.orbitals, 2 + 2 * 6);
        assert!((energies[1] - 0.3).abs() < 1.0e-12);
    }
}
