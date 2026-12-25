//! The radial functions of the valence states inside a sphere (`ATPAR` and `ABC` of `lapw2`).
//!
//! `lapw2` does not read the linearization energies from `case.in1` but takes those that `lapw1` wrote at the
//! head of `case.vector`, and integrates the radial equation again.

use super::vector::Energies;
use crate::lapw::input::Input;
use crate::lapw::radial::{integral, outwin, Weights};
use crate::lapw::LOMAX;
use wienx_core::{Error, Result};
use wienx_potential::system::Atom;

/// Largest angular momentum of the wave functions that `lapw2` can use (`LMAX2`).
pub const LMAX2: usize = 10;

/// What `case.in1` tells `lapw2`.
#[derive(Debug, Clone, PartialEq)]
pub struct Basis {
    /// Largest angular momentum used (`LMAX2N`), at most [`LMAX2`].
    pub lmax: usize,
    /// Places for local orbitals per angular momentum (`nloat`).
    pub slots: usize,
    /// Per atom and angular momentum, the places of the local orbitals that are second energy derivatives.
    pub second: Vec<[Vec<bool>; LOMAX + 1]>,
    /// True if the largest angular momentum of `case.in1` had to be lowered.
    pub truncated: bool,
}

impl Basis {
    /// From `case.in1`.
    ///
    /// # Errors
    /// If a line names an angular momentum above 3.
    pub fn new(input: &Input) -> Result<Self> {
        let mut slots = 0;
        let mut marks = Vec::new();
        for atom in &input.atoms {
            let mut count = [0usize; LOMAX + 1];
            let mut mark = [None; LOMAX + 1];
            for line in &atom.lines {
                if line.l > LOMAX {
                    return Err(Error::Invalid(format!(
                        "case.in1: a line for L = {}, the largest that lapw2 knows is {LOMAX}",
                        line.l
                    )));
                }
                count[line.l] += 1;
                slots = slots.max(count[line.l]);
                if line.kind == 2 {
                    mark[line.l] = Some(count[line.l] - 1);
                }
            }
            marks.push(mark);
        }
        let slots = (slots + 1).max(3);
        let second = marks
            .iter()
            .map(|mark| {
                std::array::from_fn(|l| {
                    let mut flags = vec![false; slots];
                    if let Some(k) = mark[l] {
                        flags[k] = true;
                    }
                    flags
                })
            })
            .collect();
        let wanted = input.lmax.max(0) as usize;
        Ok(Self {
            lmax: wanted.min(LMAX2),
            slots,
            second,
            truncated: wanted > LMAX2,
        })
    }
}

/// A local orbital.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Local {
    /// Energy, Ry.
    pub energy: f64,
    /// False for the `lo` of APW+lo, which has no radial function of its own.
    pub own: bool,
    /// Value and radial derivative at the sphere radius (`PLO`, `DPLO`).
    pub p: f64,
    /// See `p`.
    pub dp: f64,
    /// Integrals with `u` and with its energy derivative (`PI12LO`, `PE12LO`).
    pub pi12: f64,
    /// See `pi12`.
    pub pe12: f64,
    /// Coefficients of `u`, of its energy derivative and of the function of the local orbital (`ALO`, `BLO`,
    /// `CLO`).
    pub a: f64,
    /// See `a`.
    pub b: f64,
    /// See `a`.
    pub c: f64,
    /// Large and small component of the radial function, zero if it has none (`A1LO`, `B1LO`).
    pub u: Vec<f64>,
    /// See `u`.
    pub small: Vec<f64>,
}

/// The radial functions of one inequivalent atom.
#[derive(Debug, Clone, PartialEq)]
pub struct Sphere {
    /// The radial mesh.
    pub r: Vec<f64>,
    /// Linearization energy of every angular momentum, Ry.
    pub e: Vec<f64>,
    /// True where the basis is LAPW, false for APW+lo.
    pub lapw: Vec<bool>,
    /// Value of `u` at the sphere radius, per angular momentum up to the largest used (`P`).
    pub p: Vec<f64>,
    /// Its radial derivative (`DP`).
    pub dp: Vec<f64>,
    /// Value of the energy derivative of `u` (`PE`).
    pub pe: Vec<f64>,
    /// Its radial derivative (`DPE`).
    pub dpe: Vec<f64>,
    /// Norm of the energy derivative (`PEI`).
    pub pei: Vec<f64>,
    /// Large component of `r u` per angular momentum (`RRAD1`).
    pub u: Vec<Vec<f64>>,
    /// Small component (`RRAD2`).
    pub u_small: Vec<Vec<f64>>,
    /// Large component of the energy derivative (`RADE1`).
    pub ue: Vec<Vec<f64>>,
    /// Small component of the energy derivative (`RADE2`).
    pub ue_small: Vec<Vec<f64>>,
    /// Local orbitals per angular momentum 0 to 3.
    pub local: [Vec<Local>; LOMAX + 1],
    /// Integrals between the local orbitals of one angular momentum, `[l][j][k]` (`PR12LO(j,k,l)`).
    pub pr12: [Vec<Vec<f64>>; LOMAX + 1],
    /// Basis functions that are local orbitals of this atom, of the atoms before it and of those after it
    /// (`nlo`, `nlov`, `nlon`).
    pub orbitals: [usize; 3],
}

/// Counts the local-orbital basis functions of an atom: one per place with an energy below 995, per `m` and
/// equivalent atom.
fn orbital_count(elo: &[Vec<f64>], multiplicity: usize) -> usize {
    let mut n = 0;
    for (l, places) in elo.iter().enumerate() {
        n += places.iter().filter(|e| **e < 995.0).count() * (2 * l + 1) * multiplicity;
    }
    n
}

/// Radial functions of atom `jatom` (counted from zero) for the energies of `case.vector`.
///
/// `vsp` is `r V` in Ry on the mesh of the atom (`case.vsp`).
///
/// # Errors
/// If the potential is shorter than the mesh or the energies do not fit the basis of `case.in1`.
pub fn sphere(
    atoms: &[Atom],
    jatom: usize,
    basis: &Basis,
    energies: &Energies,
    relativistic: bool,
    vsp: &[f64],
) -> Result<Sphere> {
    let atom = &atoms[jatom];
    let jri = atom.points;
    if vsp.len() < jri {
        return Err(Error::Invalid(format!(
            "the spherical potential of atom {} is shorter than its mesh",
            jatom + 1
        )));
    }
    if energies.e[jatom].len() <= LMAX2 || energies.slots > basis.slots {
        return Err(Error::Invalid(
            "case.vector does not fit case.in1: different numbers of energies".into(),
        ));
    }
    let r = atom.mesh();
    let (dx, z) = (atom.dx, atom.z);
    let vr: Vec<f64> = vsp[..jri].iter().map(|v| v / 2.0).collect();
    let w = Weights::new(relativistic);
    let rint = |a: &[f64], b: &[f64], x: &[f64], y: &[f64]| integral(w, a, b, x, y, &r, dx);

    let mut e: Vec<f64> = energies.e[jatom][..=LMAX2].to_vec();
    let mut lapw = vec![true; LMAX2 + 1];
    for l in 0..=LMAX2 {
        if e[l] > 150.0 {
            e[l] -= 200.0;
            lapw[l] = false;
        }
    }
    let elo = &energies.elo[jatom];
    let nlo = orbital_count(elo, atom.multiplicity);
    let nlov: usize = (0..jatom)
        .map(|i| orbital_count(&energies.elo[i], atoms[i].multiplicity))
        .sum();
    let nlon: usize = (jatom + 1..atoms.len())
        .map(|i| orbital_count(&energies.elo[i], atoms[i].multiplicity))
        .sum();

    let n = basis.lmax + 1;
    let (mut p, mut dp, mut pe, mut dpe, mut pei) =
        (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    let (mut u, mut u_small, mut ue, mut ue_small) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let dele = 2.0e-3;
    let delei = 0.25 / dele;
    for l in 0..n {
        let ei = e[l] / 2.0;
        // The energy derivative by a finite difference; the shift is in Hartree.
        let below = outwin(relativistic, &vr, &r, dx, ei - dele, l, z);
        let trx = 1.0 / rint(&below.a, &below.b, &below.a, &below.b).sqrt();
        let mut ae: Vec<f64> = below.a.iter().map(|x| trx * x).collect();
        let mut be: Vec<f64> = below.b.iter().map(|x| trx * x).collect();
        let uvb = trx * below.value;
        let duvb = trx * below.slope;
        let above = outwin(relativistic, &vr, &r, dx, ei + dele, l, z);
        let trx = 1.0 / rint(&above.a, &above.b, &above.a, &above.b).sqrt();
        let uve = delei * (trx * above.value - uvb);
        let duve = delei * (trx * above.slope - duvb);
        for m in 0..jri {
            ae[m] = delei * (trx * above.a[m] - ae[m]);
            be[m] = delei * (trx * above.b[m] - be[m]);
        }
        let at = outwin(relativistic, &vr, &r, dx, ei, l, z);
        let trx = 1.0 / rint(&at.a, &at.b, &at.a, &at.b).sqrt();
        p[l] = trx * at.value;
        dp[l] = trx * at.slope;
        let a: Vec<f64> = at.a.iter().map(|x| trx * x).collect();
        let b: Vec<f64> = at.b.iter().map(|x| trx * x).collect();
        // Orthogonal to the function itself.
        let cross = -rint(&a, &b, &ae, &be);
        for m in 0..jri {
            ae[m] += cross * a[m];
            be[m] += cross * b[m];
        }
        pe[l] = uve + cross * p[l];
        dpe[l] = duve + cross * dp[l];
        pei[l] = rint(&ae, &be, &ae, &be);
        u.push(a);
        u_small.push(b);
        ue.push(ae);
        ue_small.push(be);
    }

    // Local orbitals.
    let mut local: [Vec<Local>; LOMAX + 1] = Default::default();
    let mut pr12: [Vec<Vec<f64>>; LOMAX + 1] = Default::default();
    let rmt = atom.rmt;
    for l in 0..=LOMAX {
        let mut list: Vec<Local> = Vec::new();
        for (k, &energy) in elo[l].iter().enumerate() {
            if energy < 995.0 {
                // The `lo` of APW+lo has the first place and no function of its own.
                list.push(Local {
                    energy: elo[l][list.len()],
                    own: lapw[l] || k != 0,
                    u: vec![0.0; jri],
                    small: vec![0.0; jri],
                    ..Local::default()
                });
            }
        }
        if !list.is_empty() && l >= n {
            return Err(Error::Invalid(format!(
                "a local orbital with L = {l}, but case.in1 limits the wave functions to L = {}",
                basis.lmax
            )));
        }
        for (jlo, lo) in list.iter_mut().enumerate() {
            if !lo.own {
                continue;
            }
            let ei = lo.energy / 2.0;
            let scaled = |f: &[f64], t: f64| f.iter().map(|x| t * x).collect::<Vec<f64>>();
            if basis.second[jatom][l].get(jlo).copied().unwrap_or(false) {
                // The second energy derivative by a five-point formula.
                let deles = dele * 2.0;
                let f = outwin(relativistic, &vr, &r, dx, ei, l, z);
                let trx = 1.0 / rint(&f.a, &f.b, &f.a, &f.b).sqrt();
                let mut uv = -30.0 * trx * f.value;
                let mut duv = -30.0 * trx * f.slope;
                let mut ae: Vec<f64> = f.a.iter().map(|x| -30.0 * trx * x).collect();
                let mut be: Vec<f64> = f.b.iter().map(|x| -30.0 * trx * x).collect();
                let f = outwin(relativistic, &vr, &r, dx, ei - 2.0 * deles, l, z);
                let trx = 1.0 / rint(&f.a, &f.b, &f.a, &f.b).sqrt();
                uv -= trx * f.value;
                duv -= trx * f.slope;
                for m in 0..jri {
                    ae[m] -= trx * f.a[m];
                    be[m] -= trx * f.b[m];
                }
                let f = outwin(relativistic, &vr, &r, dx, ei - deles, l, z);
                let trx = 1.0 / rint(&f.a, &f.b, &f.a, &f.b).sqrt();
                uv += 16.0 * trx * f.value;
                duv += 16.0 * trx * f.slope;
                for m in 0..jri {
                    ae[m] += 16.0 * trx * f.a[m];
                    be[m] += 16.0 * trx * f.b[m];
                }
                let f = outwin(relativistic, &vr, &r, dx, ei + 2.0 * deles, l, z);
                let trx = 1.0 / rint(&f.a, &f.b, &f.a, &f.b).sqrt();
                uv -= trx * f.value;
                duv -= trx * f.slope;
                for m in 0..jri {
                    ae[m] -= trx * f.a[m];
                    be[m] -= trx * f.b[m];
                }
                let f = outwin(relativistic, &vr, &r, dx, ei + deles, l, z);
                let trx = 1.0 / rint(&f.a, &f.b, &f.a, &f.b).sqrt();
                let divisor = 12.0 * 4.0 * deles * deles;
                lo.p = (uv + 16.0 * trx * f.value) / divisor;
                lo.dp = (duv + 16.0 * trx * f.slope) / divisor;
                lo.u = (0..jri).map(|m| (ae[m] + 16.0 * trx * f.a[m]) / divisor).collect();
                lo.small = (0..jri).map(|m| (be[m] + 16.0 * trx * f.b[m]) / divisor).collect();
            } else {
                let f = outwin(relativistic, &vr, &r, dx, ei, l, z);
                let trx = 1.0 / rint(&f.a, &f.b, &f.a, &f.b).sqrt();
                lo.p = trx * f.value;
                lo.dp = trx * f.slope;
                lo.u = scaled(&f.a, trx);
                lo.small = scaled(&f.b, trx);
            }
            lo.pi12 = rint(&u[l], &u_small[l], &lo.u, &lo.small);
            lo.pe12 = rint(&ue[l], &ue_small[l], &lo.u, &lo.small);
        }
        let count = list.len();
        let mut pr = vec![vec![0.0; count]; count];
        for jlo in 0..count {
            for jlop in 0..count {
                if list[jlo].own && list[jlop].own {
                    pr[jlop][jlo] = rint(&list[jlop].u, &list[jlop].small, &list[jlo].u, &list[jlo].small);
                }
            }
        }
        // ABC
        for jlo in 0..count {
            let lo = &mut list[jlo];
            if lapw[l] {
                let mut xac = lo.p * dpe[l] - lo.dp * pe[l];
                xac = xac * rmt * rmt;
                let mut xbc = lo.p * dp[l] - lo.dp * p[l];
                xbc = -xbc * rmt * rmt;
                let mut c = xac * (xac + 2.0 * lo.pi12) + xbc * (xbc * pei[l] + 2.0 * lo.pe12) + pr[jlo][jlo];
                c = 1.0 / c.sqrt();
                if c > 2.0e2 {
                    c = 2.0e2;
                }
                lo.c = c;
                lo.a = c * xac;
                lo.b = c * xbc;
            } else if jlo == 0 {
                let norm = (1.0 + (p[l] / pe[l]).powi(2) * pei[l]).sqrt();
                lo.a = 1.0 / norm;
                lo.b = -p[l] / pe[l] / norm;
                lo.c = 0.0;
            } else {
                let xbc = -p[l] / lo.p;
                let xac = (1.0 + pr[jlo][jlo] * xbc.powi(2) + 2.0 * xbc * lo.pi12).sqrt();
                lo.a = 1.0 / xac;
                lo.b = 0.0;
                lo.c = xbc / xac;
            }
        }
        local[l] = list;
        pr12[l] = pr;
    }
    Ok(Sphere {
        r,
        e,
        lapw,
        p,
        dp,
        pe,
        dpe,
        pei,
        u,
        u_small,
        ue,
        ue_small,
        local,
        pr12,
        orbitals: [nlo, nlov, nlon],
    })
}

/// The numbers of a sphere as text, in the order of the dump that `validation/compare_alm.py` adds to the
/// original: boundary values, local orbitals, and every 37th point of the radial functions.
pub fn dump(number: usize, s: &Sphere) -> String {
    use std::fmt::Write as _;
    let e = |v: f64| format!("{v:26.17e}");
    let sample = |w: &mut String, f: &[f64]| {
        for m in (0..f.len()).step_by(37).chain([f.len() - 1]) {
            let _ = writeln!(w, "{}", e(f[m]));
        }
    };
    let mut w = format!(
        "ATOM {number:5} {:5} {:5} {:5}\n",
        s.orbitals[0], s.orbitals[1], s.orbitals[2]
    );
    for l in 0..s.p.len() {
        let _ = writeln!(
            w,
            "U {l:3} {} {}{}{}{}{}{}",
            if s.lapw[l] { 'T' } else { 'F' },
            e(s.e[l]),
            e(s.p[l]),
            e(s.dp[l]),
            e(s.pe[l]),
            e(s.dpe[l]),
            e(s.pei[l])
        );
        for f in [&s.u[l], &s.u_small[l], &s.ue[l], &s.ue_small[l]] {
            sample(&mut w, f);
        }
    }
    for l in 0..=LOMAX {
        for (jlo, lo) in s.local[l].iter().enumerate() {
            let _ = writeln!(
                w,
                "LO {l:3} {:3} {}{}{}{}{}{}{}{}",
                jlo + 1,
                if lo.own { 'T' } else { 'F' },
                e(lo.p),
                e(lo.dp),
                e(lo.pi12),
                e(lo.pe12),
                e(lo.a),
                e(lo.b),
                e(lo.c)
            );
            for k in 0..s.local[l].len() {
                let _ = writeln!(w, "{}", e(s.pr12[l][jlo][k]));
            }
            sample(&mut w, &lo.u);
            sample(&mut w, &lo.small);
        }
    }
    w
}
