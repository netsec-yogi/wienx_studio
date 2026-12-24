//! Coulomb potential of the electrons and nuclei (the first half of `lapw0.F`).
//!
//! Method of M. Weinert, J. Math. Phys. 22, 2433 (1981): the multipole moments of the true charge in
//! each sphere are replaced by a smooth pseudo-charge with the same moments, whose Fourier series
//! converges; that gives the potential between the spheres, and inside each sphere the potential
//! follows from the density there and the values on the sphere surface.

use crate::density::{Density, NCOM};
use crate::special::{c_kub, cdiv, cpowi, ksum, powi, sphbes, ylm3, zdr, zr, LMAX2};
use crate::system::{Atom, System};
use wienx_core::{Error, Result};
use wienx_density::superposition::in_parallel;
use wienx_math::mesh::integrate;
use wienx_math::spline::Spline;
use wienx_math::Complex64;

/// Size of the per-atom lists of the original (`NCOM+3`).
const SLOTS: usize = NCOM + 3;
/// Plane waves handled per parallel block.
const BLOCK: usize = 2048;
const ZERO: Complex64 = Complex64::new(0.0, 0.0);
const IMAG: Complex64 = Complex64::new(0.0, 1.0);

/// Parameters of the calculation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Settings {
    /// Order of the pseudo-charge polynomial (`NCON` of `case.in0`, 3 to 19; default 9).
    pub ncon: i32,
    /// Charge of the cell that a uniform background compensates (second number of `case.inm`).
    pub background: f64,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            ncon: 9,
            background: 0.0,
        }
    }
}

/// The Coulomb potential and intermediate results.
#[derive(Debug, Clone, PartialEq)]
pub struct Coulomb {
    /// Multipole moments of the charge in each sphere, nucleus included, with their `(L, M)` (`QQ`).
    pub sphere_moments: Vec<Vec<((i32, i32), Complex64)>>,
    /// The same with the moments of the interstitial plane waves continued into the sphere
    /// subtracted (`QQNEW`).
    pub moments: Vec<Vec<((i32, i32), Complex64)>>,
    /// Potential between the spheres: coefficient of each star, Ry (`POTK`).
    pub waves: Vec<Complex64>,
    /// Number of vectors in each star (`INST`).
    pub star_sizes: Vec<usize>,
    /// Lattice-harmonic components of the interstitial potential on each sphere (`CVOUT`).
    pub surface: Vec<Vec<Complex64>>,
    /// Potential in the spheres, `[atom][lm][point]`, Ry, for the lattice harmonics of the density.
    pub spheres: Vec<Vec<Vec<f64>>>,
    /// Spherical average of the potential on each sphere surface, Ry (`:VCOUL`, "VCOUL-ZERO").
    pub at_surface: Vec<f64>,
    /// Mean magnitude of the last ten plane-wave coefficients (`:VKCOUL`); `None` for ten or fewer.
    pub convergence: Option<f64>,
    /// Electrons in each sphere, less the share of a compensating background (`QEL`).
    pub electrons: Vec<f64>,
    /// For each atom on its radial mesh: half of the `L = 0` harmonic of the potential of the
    /// electrons plus `√4π Z/R`, the form the energy integral uses (`VCOUL2`).
    pub spherical_half: Vec<Vec<f64>>,
    /// Density of the compensating background, electrons per bohr³ (`delcc`).
    pub background_density: f64,
    /// For each atom and harmonic, the part of the potential that continues the interstitial
    /// potential into the sphere (`SURFIN`), at the mesh point of the nuclear radius
    /// (`nucleus`); empty for an atom whose mesh ends inside the nucleus.
    pub surface_at_nucleus: Vec<Vec<f64>>,
    /// Index of the first mesh point of each atom at or beyond the nuclear radius (`nuc`).
    pub nucleus: Vec<usize>,
    /// `RMT·|K|` of the last star (`RK` in `case.scf0`).
    pub rk: f64,
}

/// Lists of one atom as the original keeps them, in arrays of fixed size.
struct Lists {
    /// `LM`: harmonics of the file, then the `(L, -M)` partners.
    lm: Vec<(i32, i32)>,
    /// `LMMAX`.
    lmmax: usize,
    /// `LMMAX1`.
    lmmax1: usize,
    /// `LMMULT`: the complex harmonics of the multipoles.
    lmmult: Vec<(i32, i32)>,
    /// `LMMTMX`.
    lmmtmx: usize,
    qq: Vec<Complex64>,
    qqnew: Vec<Complex64>,
}

fn too_many() -> Error {
    Error::Invalid(format!("more than {SLOTS} harmonics for one atom"))
}

/// One member of a star with its phase.
type Member = ([i32; 3], Complex64);

/// `STERN` of `lapw0`: the star of `g` with the phase factor of each member.
pub fn stern(g: [i32; 3], system: &System) -> Vec<Member> {
    // The original's constant 6.283185307179586231995926937088 is this double.
    const TPI: f64 = std::f64::consts::TAU;
    let mut star: Vec<Member> = Vec::new();
    let mut counts: Vec<u32> = Vec::new();
    for op in &system.operations {
        let mut tk = 0.0;
        let mut k = [0; 3];
        for j in 0..3 {
            tk += op.translation[j] * f64::from(g[j]) * TPI;
            for l in 0..3 {
                k[j] += op.rotation[j][l] * g[l];
            }
        }
        let phase = Complex64::new(tk.cos(), tk.sin());
        if let Some(m) = star.iter().position(|(member, _)| *member == k) {
            star[m].1 += phase;
            counts[m] += 1;
        } else {
            star.push((k, phase));
            counts.push(1);
        }
    }
    for ((_, taup), count) in star.iter_mut().zip(&counts) {
        let n = f64::from(*count);
        *taup = if system.inversion {
            Complex64::new(taup.re / n, 0.0)
        } else {
            zdr(*taup, n)
        };
    }
    star
}

/// `YKAV`: the star of vector `g`, summed with phases, expanded in the spherical harmonics
/// `lmmult[..count]` about atom `atom` in its local frame.
fn ykav(star: &[Member], system: &System, atom: &Atom, lmmult: &[(i32, i32)], count: usize) -> Vec<Complex64> {
    let pi = std::f64::consts::PI;
    let mut yka = vec![ZERO; count];
    let position = system.positions[atom.first];
    let rot = &atom.rotation;
    let ind = star.len() as f64;
    let pi2 = 2.0 * pi;
    for (k, taup) in star {
        let v = system.lattice.cartesian(*k);
        let mut local = [0.0; 3];
        for (i, out) in local.iter_mut().enumerate() {
            let mut dot = 0.0;
            for j in 0..3 {
                dot += v[j] * rot[i][j];
            }
            *out = dot;
        }
        let yll = ylm3(local, LMAX2);
        let arg1 = f64::from(k[0]) * position[0];
        let arg2 = f64::from(k[1]) * position[1];
        let arg3 = f64::from(k[2]) * position[2];
        let arg = (arg1 + arg2 + arg3) * pi2;
        let cphs = zdr(Complex64::new(arg.cos(), arg.sin()) * *taup, ind);
        for (out, &(l, m)) in yka.iter_mut().zip(lmmult) {
            let ll = l.abs();
            let index = (ll * (ll + 1) + m) as usize;
            *out += cphs * yll[index].conj();
        }
    }
    yka
}

/// `MULTFC`: factors that turn the real lattice harmonics into complex spherical harmonics.
fn multfc(lm: &[(i32, i32)]) -> Vec<Complex64> {
    lm.iter()
        .map(|&(l, m)| {
            if m == 0 {
                return Complex64::new(1.0, 0.0);
            }
            let mut imag1 = Complex64::new(1.0, 0.0);
            let mut minu = 1.0;
            if l < 0 {
                imag1 = -IMAG;
                minu = -1.0;
            }
            if m % 2 == 1 {
                imag1 = -imag1;
                minu = -minu;
            }
            if m > 0 {
                minu = 1.0;
            }
            zr(zdr(imag1, 2.0f64.sqrt()), minu)
        })
        .collect()
}

fn kub(c: &[[f64; 11]; 11], l: i32, m: i32) -> Result<f64> {
    let (l, m) = (l.unsigned_abs() as usize, usize::try_from(m).unwrap_or(usize::MAX));
    if l > 10 || m > 10 {
        return Err(Error::Invalid(format!(
            "L={l} M={m} is not a cubic harmonic that lapw0 knows"
        )));
    }
    Ok(c[l][m])
}

/// `MULTSU` for a cubic site: moments of the cubic harmonics shared out among the spherical harmonics.
fn multsu_cubic(qq: &mut [Complex64], lm: &[(i32, i32)], lmmax: usize) -> Result<()> {
    let c = c_kub();
    let sqrt2 = 2.0f64.sqrt();
    let term = |q: Complex64, x: f64, y: f64, d: f64| zdr(zr(zr(q, x), y), d);
    let mut i = 0;
    while i < lmmax {
        let (l, m) = lm[i];
        let imag = if l < 0 {
            Complex64::new(0.0, -1.0)
        } else {
            Complex64::new(1.0, 0.0)
        };
        if l == 0 && m == 0 {
            i += 1;
        } else if l == -3 && m == 2 {
            qq[i] = zdr(qq[i] * imag, sqrt2);
            i += 1;
        } else if l == 4 || l == 6 || l == -7 || l == -9 {
            let sq1 = if m == 0 { 1.0 } else { sqrt2 };
            let c1 = kub(&c, l, m)?;
            let c2 = kub(&c, l, m + 4)?;
            let a = qq[i] * imag;
            let b = qq[i + 1] * imag;
            qq[i] = term(a, c1, c1, sq1) + term(b, c1, c2, sq1);
            qq[i + 1] = term(a, c1, c2, sqrt2) + term(b, c2, c2, sqrt2);
            i += 2;
        } else if l == 8 || l == 10 {
            let sq1 = if m == 0 { 1.0 } else { sqrt2 };
            let (a, b, cc) = (qq[i], qq[i + 1], qq[i + 2]);
            let c1 = kub(&c, l, m)?;
            let c2 = kub(&c, l, m + 4)?;
            let c3 = kub(&c, l, m + 8)?;
            qq[i] = term(a, c1, c1, sq1) + term(b, c1, c2, sq1) + term(cc, c1, c3, sq1);
            qq[i + 1] = term(a, c1, c2, sqrt2) + term(b, c2, c2, sqrt2) + term(cc, c2, c3, sqrt2);
            qq[i + 2] = term(a, c1, c3, sqrt2) + term(b, c2, c3, sqrt2) + term(cc, c3, c3, sqrt2);
            i += 3;
        } else {
            return Err(Error::Invalid(format!(
                "L={l} M={m} does not belong in the harmonics of a cubic site"
            )));
        }
    }
    Ok(())
}

/// `POTFAC`: normalisation of the volume and surface terms of a harmonic.
fn potfac(l: i32, m: i32, cubic: bool) -> Result<(f64, f64)> {
    let pi = std::f64::consts::PI;
    let vinf = if l == 0 { 1.0 / (4.0 * pi).sqrt() } else { 1.0 };
    let voutf = if !cubic || (l == 0 && m == 0) || (l == -3 && m == 2) {
        1.0
    } else {
        let c = kub(&c_kub(), l, m)?;
        0.5 / (c * c)
    };
    Ok((vinf, voutf))
}

/// `CoulInt`: running integral of `f(r) r dx` from the first mesh point, by the trapezoidal rule
/// with Euler-Maclaurin end corrections from a spline.
fn coulint(r: &[f64], dx: f64, f: &mut [f64]) {
    let n = f.len();
    let mut rx: Vec<f64> = (1..=n).map(|j| j as f64 * dx).collect();
    for (v, r) in f.iter_mut().zip(r) {
        *v *= r;
    }
    let spline = Spline::new(&rx, f);
    let (g, c) = (spline.slopes(), spline.third());
    rx[0] = 0.0;
    rx[1] = 0.5 * f[0] + f[1];
    let mut sum = rx[1];
    for j in 2..n {
        sum += f[j];
        rx[j] = sum;
    }
    f[0] = 0.0;
    for j in 1..n {
        f[j] = rx[j] - 0.5 * f[j] - (dx / 12.0) * (g[j] - g[0]) + (dx * dx * dx) / 120.0 * (c[j] - c[0]);
    }
    for v in f.iter_mut() {
        *v *= dx;
    }
}

/// Runs `term(j)` for the plane waves `from..to` on several threads and hands the results to
/// `add` one by one, descending if `down`. The order of `add` does not depend on the threads.
fn over_waves<T: Send>(
    from: usize,
    to: usize,
    down: bool,
    term: impl Fn(usize) -> Result<T> + Sync,
    mut add: impl FnMut(usize, T),
) -> Result<()> {
    let total = to.saturating_sub(from);
    let mut done = 0;
    while done < total {
        let size = BLOCK.min(total - done);
        let index = |i: usize| if down { to - 1 - done - i } else { from + done + i };
        let block = in_parallel(size, |i| term(index(i)));
        for (i, value) in block.into_iter().enumerate() {
            add(index(i), value?);
        }
        done += size;
    }
    Ok(())
}

/// The Coulomb potential of `density` in `system`.
///
/// # Errors
/// If the density does not fit the structure, a list of harmonics is not one `lapw0` can use, or a
/// sphere has no harmonic beyond `L = 0` (defect D-20 of the original).
pub fn coulomb(system: &System, density: &Density, settings: Settings) -> Result<Coulomb> {
    let pi = std::f64::consts::PI;
    let sqfp = (4.0 * pi).sqrt();
    let sqrt2 = 2.0f64.sqrt();
    let pi4 = 4.0 * pi;
    let ncon = settings.ncon;
    if !(3..=19).contains(&ncon) {
        return Err(Error::Invalid(format!("NCON = {ncon} is outside 3 to 19")));
    }
    let atoms = &system.atoms;
    if density.lm.len() != atoms.len() || density.vectors.is_empty() {
        return Err(Error::Invalid("the density does not belong to this structure".into()));
    }
    let lattice = &system.lattice;
    let delcc = settings.background / lattice.volume;
    let nkk = density.vectors.len();
    let rhok = &density.coefficients;

    // Lengths and stars of the plane waves.
    let mut absk = vec![0.0; nkk];
    for (j, k) in density.vectors.iter().enumerate().skip(1) {
        let av = lattice.cartesian(*k);
        absk[j] = (av[0] * av[0] + av[1] * av[1] + av[2] * av[2]).sqrt();
    }
    let star_sizes: Vec<usize> = std::iter::once(1)
        .chain(in_parallel(nkk - 1, |j| stern(density.vectors[j + 1], system).len()))
        .collect();

    // Lists of harmonics, and the multipole moments of the density in the spheres.
    let mut lists = Vec::new();
    let mut electrons = Vec::new();
    for (atom, (lm_file, clm)) in atoms.iter().zip(density.lm.iter().zip(&density.clm)) {
        let lmmax = lm_file.len();
        if lmmax > NCOM
            || lm_file
                .iter()
                .any(|&(l, m)| l.unsigned_abs() as usize > LMAX2 || m.abs() > l.abs())
        {
            return Err(Error::Invalid(format!(
                "atom {}: the harmonics of the density go beyond L = {LMAX2}",
                atom.name
            )));
        }
        if clm.iter().any(|f| f.len() != atom.points) {
            return Err(Error::Invalid(format!(
                "atom {}: density and radial mesh differ in length",
                atom.name
            )));
        }
        let mut lm = vec![(0, 0); SLOTS];
        lm[..lmmax].copy_from_slice(lm_file);
        let mut lmmax1 = lmmax;
        for lm1 in 0..lmmax {
            if lm[lm1].1 != 0 {
                lmmax1 += 1;
                if lmmax1 > SLOTS {
                    return Err(too_many());
                }
                lm[lmmax1 - 1] = (lm[lm1].0, -lm[lm1].1);
            }
        }
        let r = atom.mesh();
        let mut qq = vec![ZERO; SLOTS];
        for lm1 in 0..lmmax {
            let l = lm[lm1].0.abs();
            let value: Vec<f64> = clm[lm1].iter().zip(&r).map(|(c, r)| c * powi(*r, l)).collect();
            let qin = integrate(&r, atom.dx, &value);
            qq[lm1] = Complex64::new(-qin, 0.0);
            if l == 0 {
                electrons.push(qin - delcc * (pi4 / 3.0 * (atom.rmt * atom.rmt * atom.rmt)));
                qq[0] = zdr(qq[0], sqfp) + Complex64::new(atom.z / sqfp, 0.0);
            }
        }
        lists.push(Lists {
            lm,
            lmmax,
            lmmax1,
            lmmult: vec![(0, 0); SLOTS],
            lmmtmx: 0,
            qq,
            qqnew: vec![ZERO; SLOTS],
        });
    }

    // From lattice harmonics to spherical harmonics.
    for (atom, list) in atoms.iter().zip(&mut lists) {
        let lmmax = list.lmmax;
        if atom.cubic {
            list.lmmax1 = lmmax;
        } else {
            let mut ind = lmmax;
            for lm1 in 0..lmmax {
                if list.lm[lm1].1 != 0 {
                    list.qq[ind] = list.qq[lm1];
                    ind += 1;
                }
            }
        }
        if atom.cubic {
            multsu_cubic(&mut list.qq, &list.lm, list.lmmax1)?;
        } else {
            let fc = multfc(&list.lm[..list.lmmax1]);
            for (q, f) in list.qq.iter_mut().zip(&fc) {
                *q *= f;
            }
        }
        let mut lmmult1 = 0;
        for lm1 in 0..list.lmmax1 {
            lmmult1 += 1;
            list.qq[lmmult1 - 1] = list.qq[lm1];
            list.lmmult[lmmult1 - 1] = list.lm[lm1];
            if lmmult1 == 1 {
                continue;
            }
            let (here, before) = (list.lmmult[lmmult1 - 1], list.lmmult[lmmult1 - 2]);
            if here.0.abs() == before.0.abs() && here.1 == before.1 {
                let q = list.qq[lmmult1 - 1];
                list.qq[lmmult1 - 2] += q;
                lmmult1 -= 1;
            }
        }
        list.lmmtmx = lmmult1;
        if atom.cubic {
            for lm1 in 0..lmmax {
                let (l, m) = list.lm[lm1];
                if m != 0 {
                    list.lmmax1 += 1;
                    if list.lmmax1 > SLOTS {
                        return Err(too_many());
                    }
                    list.lm[list.lmmax1 - 1] = (l, -m);
                    list.lmmult[list.lmmax1 - 1] = (l, -m);
                }
            }
        }
    }

    // Moments of the plane-wave density continued into each sphere.
    for (atom, list) in atoms.iter().zip(&mut lists) {
        let llmm = list.lmmtmx;
        let count = if atom.cubic { list.lmmax } else { llmm };
        let ib_max = list.lmmult[..llmm].iter().map(|lm| lm.0.abs()).max().unwrap_or(0) as usize;
        let mut cq = vec![ZERO; llmm];
        let mut cwk = vec![ZERO; llmm];
        let lmmult = &list.lmmult;
        over_waves(
            1,
            nkk,
            true,
            |j| {
                if rhok[j].norm() <= 1e-14 {
                    return Ok(None);
                }
                let arg = atom.rmt * absk[j];
                let bes = sphbes(ib_max + 1, arg)?;
                let star = stern(density.vectors[j], system);
                let yka = ykav(&star, system, atom, lmmult, count.max(llmm));
                let rhokt = zdr(rhok[j], absk[j]);
                let terms: Vec<Complex64> = (0..llmm)
                    .map(|lm1| zr(rhokt * yka[lm1], bes[lmmult[lm1].0.unsigned_abs() as usize + 1]))
                    .collect();
                Ok(Some(terms))
            },
            |_, terms| {
                if let Some(terms) = terms {
                    for lm1 in 0..llmm {
                        ksum(&mut cq[lm1], terms[lm1], &mut cwk[lm1]);
                    }
                }
            },
        )?;
        for lm1 in 0..llmm {
            cq[lm1] -= zr(cwk[lm1], 0.5);
            let ll = list.lmmult[lm1].0.abs();
            let qout = pi4 * powi(atom.rmt, ll + 2);
            if ll == 0 {
                cq[lm1] += zdr(zdr(zr(rhok[0], atom.rmt), 3.0), sqfp);
            }
            cq[lm1] = zr(cq[lm1], qout) * cpowi(IMAG, ll as u32);
            list.qqnew[lm1] = list.qq[lm1] + cq[lm1];
        }
        if atom.cubic {
            let mut llmm = llmm;
            for lm1 in 0..list.lmmax {
                if list.lm[lm1].1 != 0 {
                    llmm += 1;
                    if llmm > SLOTS {
                        return Err(too_many());
                    }
                    list.qqnew[llmm - 1] = list.qqnew[lm1].conj();
                }
            }
        }
    }

    // Fourier coefficients of the pseudo-charge, then of the potential.
    let mut dfak = [1.0f64; 42];
    for i in 2..=41 {
        dfak[i] = dfak[i - 1] * (2 * i - 1) as f64;
    }
    let ibes = (ncon + 1) as usize;
    let imaga: Vec<Vec<Complex64>> = atoms
        .iter()
        .map(|atom| {
            (0..=LMAX2)
                .map(|ll| {
                    let mp = dfak[ibes + 1] / dfak[ll + 1];
                    zr(zr(cpowi(zdr(-IMAG, atom.rmt), ll as u32), mp), atom.multiplicity as f64)
                })
                .collect()
        })
        .collect();
    let mut potk = vec![ZERO; nkk];
    over_waves(
        1,
        nkk,
        false,
        |j| {
            let star = stern(density.vectors[j], system);
            let mut buf = ZERO;
            let mut arg = 0.0;
            let mut bes = Vec::new();
            for (jatom, (atom, list)) in atoms.iter().zip(&lists).enumerate() {
                if jatom == 0 || (atoms[jatom - 1].rmt - atom.rmt).abs() > 1e-6 {
                    arg = atom.rmt * absk[j];
                    bes = sphbes(ibes, arg)?;
                }
                let llmm = if atom.cubic { list.lmmax1 } else { list.lmmtmx };
                let yka = ykav(&star, system, atom, &list.lmmult, llmm);
                for lm1 in 0..llmm {
                    let ll = list.lmmult[lm1].0.abs();
                    let ncon1 = ncon - ll;
                    let cp = zr(zdr(imaga[jatom][ll as usize], powi(arg, ncon1 + 1)), bes[ibes])
                        * list.qqnew[lm1]
                        * yka[lm1].conj();
                    buf += cp;
                }
            }
            Ok(buf)
        },
        |j, buf| potk[j] = buf,
    )?;
    let tmp = 4.0 * pi / lattice.volume;
    let tmp1 = -8.0 * pi;
    for j in 1..nkk {
        potk[j] = zdr(
            zr(zr(zr(potk[j], tmp), star_sizes[j] as f64) - rhok[j], tmp1),
            absk[j] * absk[j],
        );
    }
    let mut rk = 0.0f64;
    for atom in atoms {
        rk = rk.max(atom.rmt * absk[nkk - 1]);
    }
    let convergence = (nkk > 10).then(|| potk[nkk - 10..].iter().map(|p| p.norm()).sum::<f64>() / 10.0);

    // The interstitial potential on each sphere, and the potential inside.
    let (mut surface, mut spheres, mut at_surface) = (Vec::new(), Vec::new(), Vec::new());
    let mut spherical_half = Vec::new();
    let (mut surface_at_nucleus, mut nucleus) = (Vec::new(), Vec::new());
    for (atom, (list, clm)) in atoms.iter().zip(lists.iter().zip(&density.clm)) {
        let llmm = list.lmmax;
        let jrj = atom.points;
        let r = atom.mesh();
        let ib_max = list.lmmult[..llmm].iter().map(|lm| lm.0.abs()).max().unwrap_or(0) as usize;
        let count = if atom.cubic { llmm } else { list.lmmtmx };
        // Which entry of the complex list belongs to each harmonic of the density.
        let mut slot = Vec::with_capacity(llmm);
        let mut lmmult1 = 0;
        for lm1 in 0..llmm {
            let (l, m) = (list.lm[lm1].0.abs(), list.lm[lm1].1);
            lmmult1 += 1;
            if lmmult1 != 1 {
                let before = list.lmmult[lmmult1 - 2];
                if l == before.0.abs() && m == before.1 {
                    lmmult1 -= 1;
                }
            }
            slot.push(lmmult1 - 1);
        }
        let mut cvout = vec![ZERO; llmm];
        let mut cwk = vec![ZERO; llmm];
        let lmmult = &list.lmmult;
        let lm = &list.lm;
        let potk_ref = &potk;
        let slot_ref = &slot;
        over_waves(
            1,
            nkk,
            true,
            |j| {
                if potk_ref[j].norm() <= 1e-15 {
                    return Ok(None);
                }
                let bes = sphbes(ib_max + 1, r[jrj - 1] * absk[j])?;
                let star = stern(density.vectors[j], system);
                let yka = ykav(&star, system, atom, lmmult, count.max(llmm));
                let terms: Vec<Complex64> = (0..llmm)
                    .map(|lm1| zr(potk_ref[j], bes[lm[lm1].0.unsigned_abs() as usize]) * yka[slot_ref[lm1]])
                    .collect();
                Ok(Some(terms))
            },
            |_, terms| {
                if let Some(terms) = terms {
                    for lm1 in 0..llmm {
                        ksum(&mut cvout[lm1], terms[lm1], &mut cwk[lm1]);
                    }
                }
            },
        )?;
        for lm1 in 0..llmm {
            cvout[lm1] -= zr(cwk[lm1], 0.5);
        }
        for lm1 in 0..llmm {
            let (l, m) = list.lm[lm1];
            if m != 0 {
                let mut imag1 = Complex64::new(1.0, 0.0);
                if l < 0 {
                    imag1 = -IMAG;
                }
                if m % 2 == 1 {
                    imag1 = -imag1;
                }
                cvout[lm1] = zr(cdiv(cvout[lm1], imag1), sqrt2);
            }
        }
        let nuc = crate::efg::nuclear_point(atom.z, &r)?;
        let mut surfaces = Vec::with_capacity(llmm);
        let mut v = Vec::with_capacity(llmm);
        for lm1 in 0..llmm {
            let (lsigned, m) = list.lm[lm1];
            let (vinf, voutf) = potfac(lsigned, m, atom.cubic)?;
            let l = lsigned.abs();
            let rldm1: Vec<f64> = r.iter().map(|r| powi(*r, l)).collect();
            let rldm2: Vec<f64> = r
                .iter()
                .map(|r| (1.0 - powi(r / atom.rmt, 2 * l + 1)) / powi(*r, l + 1))
                .collect();
            let (mut value, mut wldm): (Vec<f64>, Vec<f64>);
            if l == 0 && delcc.abs() > 1e-12 {
                value = (0..jrj).map(|j| clm[lm1][j] - delcc * r[j] * r[j] * pi4).collect();
                wldm = (0..jrj)
                    .map(|j| (clm[lm1][j] - delcc * r[j] * r[j] * pi4) * rldm2[j])
                    .collect();
            } else if l == 0 {
                value = clm[lm1].clone();
                wldm = (0..jrj).map(|j| clm[lm1][j] * rldm2[j]).collect();
            } else {
                value = (0..jrj).map(|j| clm[lm1][j] * rldm1[j]).collect();
                wldm = (0..jrj).map(|j| clm[lm1][j] * rldm2[j]).collect();
            }
            coulint(&r, atom.dx, &mut value);
            coulint(&r, atom.dx, &mut wldm);
            let il = cpowi(IMAG, l as u32);
            let lmod = if l == 0 { 1.0 } else { 0.0 };
            let mut column = Vec::with_capacity(jrj);
            let mut half = Vec::with_capacity(if lm1 == 0 { jrj } else { 0 });
            let mut at_nucleus = 0.0;
            for irad in 0..jrj {
                let vlin1 = value[irad] * rldm2[irad];
                let vlin2 = (wldm[jrj - 1] - wldm[irad]) * rldm1[irad];
                let mut volint = vlin1 + vlin2;
                volint = volint * 8.0 * pi / f64::from(2 * l + 1) * vinf;
                let surfin = zr(zr(zr(cvout[lm1], -4.0 * pi), powi(r[irad] / atom.rmt, l)) * il, voutf).re;
                let zshift = (-2.0 * atom.z / r[irad] + 2.0 * atom.z / atom.rmt) * sqfp;
                column.push(volint - surfin + lmod * zshift);
                if lm1 == 0 {
                    half.push((volint - surfin) / 2.0 + lmod * (atom.z / atom.rmt) * sqfp);
                }
                if irad == nuc {
                    at_nucleus = surfin;
                }
            }
            if nuc < jrj {
                surfaces.push(at_nucleus);
            }
            if lm1 == 0 {
                spherical_half.push(half);
            }
            v.push(column);
        }
        at_surface.push(v[0][jrj - 1] / sqfp);
        surface_at_nucleus.push(surfaces);
        nucleus.push(nuc);
        surface.push(cvout);
        spheres.push(v);
    }

    let labelled = |list: &Lists, values: &[Complex64], count: usize| -> Vec<((i32, i32), Complex64)> {
        (0..count).map(|i| (list.lmmult[i], values[i])).collect()
    };
    Ok(Coulomb {
        sphere_moments: lists.iter().map(|l| labelled(l, &l.qq, l.lmmtmx)).collect(),
        moments: atoms
            .iter()
            .zip(&lists)
            .map(|(a, l)| labelled(l, &l.qqnew, if a.cubic { l.lmmax1 } else { l.lmmtmx }))
            .collect(),
        waves: potk,
        star_sizes,
        surface,
        spheres,
        at_surface,
        convergence,
        electrons,
        spherical_half,
        background_density: delcc,
        surface_at_nucleus,
        nucleus,
        rk,
    })
}
