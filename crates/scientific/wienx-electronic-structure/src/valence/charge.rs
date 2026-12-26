//! The valence density inside a sphere and the partial charges (`l2main`, `csplit`, `p3splt`, `d5splt`,
//! `f7splt`, `psplit` of `lapw2`).
//!
//! For every lattice harmonic `(L, M)` of `case.in2` the density is
//! `ρ_LM(r) r² = Σ_k,n w Σ_ll' Σ_mm' G(l L l'; m M m') [A*_l'm' A_lm u_l u_l' + …]`,
//! with the terms of the energy derivative and of the local orbitals. The sum over the bands is taken first,
//! per pair `(l, l')`, then multiplied with the products of the radial functions.

use super::atomic::{Sphere, LMAX2};
use super::matching::Coefficients;
use crate::lapw::gaunt::gaunt;
use crate::lapw::LOMAX;
use num_complex::Complex64;
use wienx_core::{Error, Result};

/// Largest number of lattice harmonics per atom (`NCOM`).
pub const NCOM: usize = 121;

/// The lattice harmonics of one atom from its line in `case.in2` (format `(I3,I2)` repeated). The list ends
/// before the first entry with `L = 0` after the first one.
///
/// # Errors
/// If a field is not a number.
pub fn harmonics(line: &str) -> Result<Vec<(i32, i32)>> {
    let bytes = line.as_bytes();
    let field = |start: usize, width: usize| -> Result<i32> {
        let end = (start + width).min(bytes.len());
        let text = if start < end {
            line.get(start..end).unwrap_or("").trim()
        } else {
            ""
        };
        if text.is_empty() {
            return Ok(0);
        }
        text.parse()
            .map_err(|_| Error::Invalid(format!("case.in2: '{text}' in the list of LM is not a number")))
    };
    let mut list = Vec::new();
    for j in 0..NCOM {
        let (l, m) = (field(5 * j, 3)?, field(5 * j + 3, 2)?);
        if j > 0 && l == 0 {
            break;
        }
        list.push((l, m));
    }
    Ok(list)
}

/// A combination of the coefficients of several values of M, given the coefficient of each.
type Combine<'a> = dyn Fn(&dyn Fn(usize) -> Complex64) -> Complex64 + 'a;

/// `NOTRI`: true if three angular momenta fulfil the triangle rule with an even sum.
fn triangle(k: usize, l: usize, m: usize) -> bool {
    (k + l + m).is_multiple_of(2) && k + l >= m && k + m >= l && m + l >= k
}

/// Contributions to the charge of one real orbital from one band: from `u`, its energy derivative, the local
/// orbitals and the mixed terms.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
struct Parts {
    a: f64,
    b: f64,
    c: f64,
    ca: f64,
    ac: f64,
    cb: f64,
    bc: f64,
}

impl Parts {
    /// `A + B + c + ca + ac + cb + bc` in the order given.
    fn total(&self, order: Order) -> f64 {
        match order {
            Order::D => self.a + self.b + self.c + self.ca + self.ac + self.bc + self.cb,
            Order::P => self.a + self.b + self.c + self.ca + self.ac + self.cb + self.bc,
        }
    }
}

#[derive(Clone, Copy)]
enum Order {
    P,
    D,
}

/// Products of radial functions for one pair `(l, l')`.
struct Products {
    ua: Vec<f64>,
    ub: Vec<f64>,
    uab: Vec<f64>,
    uba: Vec<f64>,
    /// Local orbital of `l` with `u` and its derivative of `l'`, per place of `l`.
    u21: Vec<Vec<f64>>,
    ue21: Vec<Vec<f64>>,
    /// `u` and its derivative of `l` with the local orbital of `l'`, per place of `l'`.
    u12: Vec<Vec<f64>>,
    ue12: Vec<Vec<f64>>,
    /// `[place of l][place of l']`.
    u22: Vec<Vec<Vec<f64>>>,
}

/// What `lapw2` knows about the valence charge in one sphere after all k-points.
#[derive(Debug, Clone, PartialEq)]
pub struct SphereCharge {
    /// The lattice harmonics.
    pub lm: Vec<(i32, i32)>,
    /// `ρ_LM(r) r²` per harmonic on the radial mesh, as it goes to `case.clmval`.
    pub density: Vec<Vec<f64>>,
    /// Charge in the sphere (`:CHA`).
    pub total: f64,
    /// Partial charges (`XWT1`): 0 to 6 by angular momentum, from 7 on as `ISPLIT` asks for.
    pub partial: [f64; 22],
    /// Charge of s, p, d, f below the energy that separates semicore and valence states, and the energy-weighted
    /// charge (`:EPL`).
    pub low: [(f64, f64); 4],
    /// The same above that energy (`:EPH`).
    pub high: [(f64, f64); 4],
    /// The largest share of the energy derivative in the charge of one band and angular momentum, in percent,
    /// with the energy of the band and the angular momentum.
    pub derivative_share: (f64, f64, usize),
    /// If asked for: for every k-point and every band the energy, the charge of the band in the sphere of one
    /// atom in percent, and its parts in the order of `case.qtl` (s, p, the parts of p, d, the parts of d, f),
    /// in single precision as the original keeps them (`qtlstore`).
    pub states: Option<Vec<Vec<Vec<f32>>>>,
}

/// Sums the density of one inequivalent atom over k-points, bands and equivalent atoms.
pub struct Accumulator<'a> {
    sphere: &'a Sphere,
    lmax: usize,
    multiplicity: usize,
    isplit: i32,
    separation: f64,
    states: Option<Vec<Vec<Vec<f32>>>>,
    lm: Vec<(i32, i32)>,
    rho: Vec<Vec<f64>>,
    products: Vec<Option<Products>>,
    partial: [f64; 22],
    low: [(f64, f64); 4],
    high: [(f64, f64); 4],
    share: (f64, f64, usize),
    // per k-point
    tc100: Vec<Vec<f64>>,
    tcb100: Vec<Vec<f64>>,
    p: Vec<[Parts; 3]>,
    d: Vec<[Parts; 5]>,
    f: Vec<[Parts; 7]>,
}

impl<'a> Accumulator<'a> {
    /// For a sphere with `multiplicity` equivalent atoms. `relativistic` selects the weight of the small
    /// component, `separation` is the energy between semicore and valence states from the Fermi part.
    ///
    /// # Errors
    /// If `ISPLIT` asks for a decomposition that is not available.
    pub fn new(
        sphere: &'a Sphere,
        lmax: usize,
        multiplicity: usize,
        isplit: i32,
        lm: Vec<(i32, i32)>,
        relativistic: bool,
        separation: f64,
    ) -> Result<Self> {
        if isplit == 88 || isplit == 99 {
            return Err(Error::Invalid(format!(
                "ISPLIT = {isplit} (full density matrix of the partial charges) is not available"
            )));
        }
        let cin = if relativistic {
            1.0 / 137.0359895f64.powi(2)
        } else {
            4.0 * 1.0e-22
        };
        let n = sphere.r.len();
        let mut products = Vec::new();
        for l in 0..=lmax {
            for lp in 0..=lmax {
                let needed = lm.iter().any(|(ll, _)| triangle(ll.unsigned_abs() as usize, l, lp));
                if !needed {
                    products.push(None);
                    continue;
                }
                let s = sphere;
                let mix = |a1: &[f64], a2: &[f64], b1: &[f64], b2: &[f64]| -> Vec<f64> {
                    (0..n).map(|i| a1[i] * b1[i] + cin * a2[i] * b2[i]).collect()
                };
                let own = |l: usize| -> &[super::atomic::Local] {
                    if l <= LOMAX {
                        &s.local[l]
                    } else {
                        &[]
                    }
                };
                let zero = || vec![0.0; n];
                products.push(Some(Products {
                    ua: mix(&s.u[l], &s.u_small[l], &s.u[lp], &s.u_small[lp]),
                    ub: mix(&s.ue[l], &s.ue_small[l], &s.ue[lp], &s.ue_small[lp]),
                    uab: mix(&s.u[l], &s.u_small[l], &s.ue[lp], &s.ue_small[lp]),
                    uba: mix(&s.u[lp], &s.u_small[lp], &s.ue[l], &s.ue_small[l]),
                    u21: own(l)
                        .iter()
                        .map(|lo| {
                            if lo.own {
                                mix(&lo.u, &lo.small, &s.u[lp], &s.u_small[lp])
                            } else {
                                zero()
                            }
                        })
                        .collect(),
                    ue21: own(l)
                        .iter()
                        .map(|lo| {
                            if lo.own {
                                mix(&lo.u, &lo.small, &s.ue[lp], &s.ue_small[lp])
                            } else {
                                zero()
                            }
                        })
                        .collect(),
                    u12: own(lp)
                        .iter()
                        .map(|lo| {
                            if lo.own {
                                mix(&s.u[l], &s.u_small[l], &lo.u, &lo.small)
                            } else {
                                zero()
                            }
                        })
                        .collect(),
                    ue12: own(lp)
                        .iter()
                        .map(|lo| {
                            if lo.own {
                                mix(&s.ue[l], &s.ue_small[l], &lo.u, &lo.small)
                            } else {
                                zero()
                            }
                        })
                        .collect(),
                    u22: own(l)
                        .iter()
                        .map(|lo| {
                            own(lp)
                                .iter()
                                .map(|lop| {
                                    if lo.own && lop.own {
                                        mix(&lo.u, &lo.small, &lop.u, &lop.small)
                                    } else {
                                        zero()
                                    }
                                })
                                .collect()
                        })
                        .collect(),
                }));
            }
        }
        Ok(Self {
            sphere,
            lmax,
            multiplicity,
            isplit,
            separation,
            rho: vec![vec![0.0; n]; lm.len()],
            lm,
            products,
            partial: [0.0; 22],
            low: [(0.0, 0.0); 4],
            high: [(0.0, 0.0); 4],
            share: (0.0, 0.0, 0),
            states: None,
            tc100: Vec::new(),
            tcb100: Vec::new(),
            p: Vec::new(),
            d: Vec::new(),
            f: Vec::new(),
        })
    }

    fn places(&self, l: usize) -> usize {
        if l <= LOMAX {
            self.sphere.local[l].len()
        } else {
            0
        }
    }

    /// Adds equivalent atom `mu` (from zero) of a k-point: `c` holds the coefficients of the bands that are
    /// summed and `weights` their weights. The atoms of one k-point must follow each other, then
    /// [`Accumulator::finish_point`].
    pub fn add(&mut self, mu: usize, c: &Coefficients, weights: &[f64]) {
        let bands = weights.len();
        if mu == 0 {
            self.tc100 = vec![vec![0.0; bands]; LMAX2 + 1];
            self.tcb100 = vec![vec![0.0; bands]; LMAX2 + 1];
            self.p = vec![[Parts::default(); 3]; bands];
            self.d = vec![[Parts::default(); 5]; bands];
            self.f = vec![[Parts::default(); 7]; bands];
        }
        let n = self.sphere.r.len();
        let mult = self.multiplicity as f64;
        let imag = Complex64::new(0.0, 1.0);
        let (mut suma, mut sumb, mut sumab, mut sumba) =
            (vec![0.0; bands], vec![0.0; bands], vec![0.0; bands], vec![0.0; bands]);
        let mut buffer = vec![0.0; n];
        for ilm in 0..self.lm.len() {
            let (signed, mm) = self.lm[ilm];
            let ll = signed.unsigned_abs() as usize;
            let mut imag1 = Complex64::new(1.0, 0.0);
            if signed < 0 {
                imag1 = imag;
            }
            if mm % 2 == 1 {
                imag1 = -imag1;
            }
            for l in 0..=self.lmax {
                let places = self.places(l);
                for lp in 0..=self.lmax {
                    if !triangle(ll, l, lp) {
                        continue;
                    }
                    let places_p = self.places(lp);
                    for v in [&mut suma, &mut sumb, &mut sumab, &mut sumba] {
                        v.fill(0.0);
                    }
                    let mut sum21 = vec![vec![0.0; bands]; places];
                    let mut sume21 = vec![vec![0.0; bands]; places];
                    let mut sum12 = vec![vec![0.0; bands]; places_p];
                    let mut sume12 = vec![vec![0.0; bands]; places_p];
                    let mut sum22 = vec![vec![vec![0.0; bands]; places_p]; places];
                    for m in -(l as i32)..=l as i32 {
                        for mp in -(lp as i32)..=lp as i32 {
                            if -m + mm + mp != 0 {
                                continue;
                            }
                            let ly = (l * (l + 1)) as i32 + m;
                            let lpy = (lp * (lp + 1)) as i32 + mp;
                            let (ly, lpy) = (ly as usize, lpy as usize);
                            let gnt = gaunt([l as i32, ll as i32, lp as i32], [m, mm, mp]);
                            let g = imag1 * gnt;
                            for num in 0..bands {
                                let (a, b) = (c.alm[num][ly], c.blm[num][ly]);
                                let (ap, bp) = (c.alm[num][lpy].conj(), c.blm[num][lpy].conj());
                                suma[num] += (a * ap * g).re;
                                sumb[num] += (b * bp * g).re;
                                sumab[num] += (a * bp * g).re;
                                sumba[num] += (b * ap * g).re;
                            }
                            for jlo in 0..places {
                                for num in 0..bands {
                                    let x = c.clm[jlo][num][ly];
                                    sum21[jlo][num] += (x * c.alm[num][lpy].conj() * g).re;
                                    sume21[jlo][num] += (x * c.blm[num][lpy].conj() * g).re;
                                }
                            }
                            for jlop in 0..places_p {
                                for num in 0..bands {
                                    let x = c.clm[jlop][num][lpy].conj();
                                    sum12[jlop][num] += (c.alm[num][ly] * x * g).re;
                                    sume12[jlop][num] += (c.blm[num][ly] * x * g).re;
                                }
                            }
                            for jlo in 0..places {
                                for jlop in 0..places_p {
                                    for num in 0..bands {
                                        sum22[jlo][jlop][num] +=
                                            (c.clm[jlo][num][ly] * c.clm[jlop][num][lpy].conj() * g).re;
                                    }
                                }
                            }
                        }
                    }
                    if ll == 0 {
                        self.split(l, mu, c, &suma, &sumb, &sum12, &sum21, &sume12, &sume21, &sum22);
                    }
                    let dot = |v: &[f64]| -> f64 {
                        let mut s = 0.0;
                        for num in 0..bands {
                            s += v[num] * weights[num];
                        }
                        s
                    };
                    let Some(products) = &self.products[l * (self.lmax + 1) + lp] else {
                        continue;
                    };
                    let (sa, sb, sab, sba) = (dot(&suma), dot(&sumb), dot(&sumab), dot(&sumba));
                    for i in 0..n {
                        buffer[i] =
                            sa * products.ua[i] + sb * products.ub[i] + sab * products.uab[i] + sba * products.uba[i];
                    }
                    for jlo in 0..places {
                        let (s21, se21) = (dot(&sum21[jlo]), dot(&sume21[jlo]));
                        for i in 0..n {
                            buffer[i] = buffer[i] + s21 * products.u21[jlo][i] + se21 * products.ue21[jlo][i];
                        }
                    }
                    for jlop in 0..places_p {
                        let (s12, se12) = (dot(&sum12[jlop]), dot(&sume12[jlop]));
                        for i in 0..n {
                            buffer[i] = buffer[i] + s12 * products.u12[jlop][i] + se12 * products.ue12[jlop][i];
                        }
                    }
                    for jlo in 0..places {
                        for jlop in 0..places_p {
                            let s22 = dot(&sum22[jlo][jlop]);
                            for i in 0..n {
                                buffer[i] += s22 * products.u22[jlo][jlop][i];
                            }
                        }
                    }
                    for i in 0..n {
                        self.rho[ilm][i] += buffer[i] / mult;
                    }
                }
            }
        }
    }

    /// `csplit`: the charge of every band with angular momentum `l`, and its decomposition into real orbitals.
    #[allow(clippy::too_many_arguments)]
    fn split(
        &mut self,
        l: usize,
        mu: usize,
        c: &Coefficients,
        suma: &[f64],
        sumb: &[f64],
        sum12: &[Vec<f64>],
        sum21: &[Vec<f64>],
        sume12: &[Vec<f64>],
        sume21: &[Vec<f64>],
        sum22: &[Vec<Vec<f64>>],
    ) {
        let s = self.sphere;
        let sqfp = (4.0 * std::f64::consts::PI).sqrt();
        let mult = self.multiplicity as f64;
        let places = self.places(l);
        for num in 0..suma.len() {
            let tca = suma[num] * sqfp;
            let tcb = sumb[num] * sqfp * s.pei[l];
            let mut tc = tca + tcb;
            for jlo in 0..places {
                let lo = &s.local[l][jlo];
                let tc12h = sum12[jlo][num] * sqfp * lo.pi12;
                let tc21h = sum21[jlo][num] * sqfp * lo.pi12;
                let tce12h = sume12[jlo][num] * sqfp * lo.pe12;
                let tce21h = sume21[jlo][num] * sqfp * lo.pe12;
                tc = tc + tc12h + tc21h + tce12h + tce21h;
                for jlop in 0..places {
                    // SUM22(num,jlop,jlo) * PR12LO(jlop,jlo,l)
                    tc += sum22[jlo][jlop][num] * sqfp * s.pr12[l][jlop][jlo];
                }
            }
            self.tc100[l][num] += tc * 100.0;
            self.tcb100[l][num] += tcb * 100.0;
            let (alm, blm) = (&c.alm[num], &c.blm[num]);
            let clm = |jlo: usize, index: usize| c.clm[jlo][num][index];
            let sqrt2 = 2.0f64.sqrt();
            let (pi12, pe12): (Vec<f64>, Vec<f64>) = if l <= LOMAX {
                (
                    s.local[l].iter().map(|lo| lo.pi12).collect(),
                    s.local[l].iter().map(|lo| lo.pe12).collect(),
                )
            } else {
                (Vec::new(), Vec::new())
            };
            // One real orbital: `combine` builds it from the coefficients at the given indices.
            let orbital = |parts: &mut Parts, combine: &Combine<'_>| {
                let csuma = combine(&|i| alm[i]);
                let csumb = combine(&|i| blm[i]);
                parts.a += (csuma * csuma.conj() * 100.0 / mult).re;
                parts.b += (csumb * csumb.conj() * s.pei[l] * 100.0 / mult).re;
                for jlo in 0..places {
                    let csumc = combine(&|i| clm(jlo, i));
                    for jlop in 0..places {
                        parts.c += (combine(&|i| clm(jlop, i)) * csumc.conj() * 100.0 / mult).re;
                    }
                    parts.ca += (csumc * csuma.conj() * pi12[jlo] * 100.0 / mult).re;
                    parts.ac += (csuma * csumc.conj() * pi12[jlo] * 100.0 / mult).re;
                    parts.cb += (csumc * csumb.conj() * pe12[jlo] * 100.0 / mult).re;
                    parts.bc += (csumb * csumc.conj() * pe12[jlo] * 100.0 / mult).re;
                }
            };
            if l == 1 && self.isplit != 2 {
                let p = &mut self.p[num];
                orbital(&mut p[0], &|x| (x(3) - x(1)) / sqrt2);
                orbital(&mut p[1], &|x| (x(3) + x(1)) / sqrt2);
                orbital(&mut p[2], &|x| x(2));
            }
            if l == 2 {
                let d = &mut self.d[num];
                orbital(&mut d[0], &|x| x(6));
                orbital(&mut d[1], &|x| (x(8) + x(4)) / sqrt2);
                orbital(&mut d[2], &|x| (x(8) - x(4)) / sqrt2);
                orbital(&mut d[3], &|x| (x(7) - x(5)) / sqrt2);
                orbital(&mut d[4], &|x| (x(7) + x(5)) / sqrt2);
            }
            if l == 3 {
                // Only `u` and its derivative: the original leaves the local orbitals out here.
                let f = &mut self.f[num];
                let two = |parts: &mut Parts, combine: &Combine<'_>| {
                    let (csuma, csumb) = (combine(&|i| alm[i]), combine(&|i| blm[i]));
                    parts.a += (csuma * csuma.conj() * 100.0 / mult).re;
                    parts.b += (csumb * csumb.conj() * s.pei[l] * 100.0 / mult).re;
                };
                two(&mut f[0], &|x| x(12));
                two(&mut f[1], &|x| (x(13) + x(11)) / sqrt2);
                two(&mut f[2], &|x| (x(14) + x(10)) / sqrt2);
                two(&mut f[3], &|x| (x(15) + x(9)) / sqrt2);
                two(&mut f[4], &|x| (x(13) - x(11)) / sqrt2);
                two(&mut f[5], &|x| (x(14) - x(10)) / sqrt2);
                two(&mut f[6], &|x| (x(15) - x(9)) / sqrt2);
            }
        }
        if mu + 1 == self.multiplicity {
            for num in 0..suma.len() {
                self.tc100[l][num] /= mult;
                self.tcb100[l][num] /= mult;
            }
        }
    }

    /// `psplit`: after the last equivalent atom of a k-point, adds the charges of its bands to the partial
    /// charges. `energies` and `weights` belong to the bands that were summed.
    pub fn finish_point(&mut self, energies: &[f64], weights: &[f64]) {
        let keep = self.states.is_some();
        let mut of_point = Vec::new();
        for num in 0..weights.len() {
            let (e, w) = (energies[num], weights[num]);
            let mut row: Vec<f32> = Vec::new();
            if keep {
                let total = (0..=6).fold(0.0, |sum, l| sum + self.tc100[l][num]);
                row.extend([e as f32, total as f32]);
            }
            for l in 0..=6 {
                let tc = self.tc100[l][num];
                if keep && l < 4 {
                    row.push(tc as f32);
                }
                self.partial[l] += tc / 100.0 * w;
                if l < 4 {
                    let side = if e < self.separation {
                        &mut self.low[l]
                    } else {
                        &mut self.high[l]
                    };
                    side.0 += tc / 100.0 * w;
                    side.1 += e * tc / 100.0 * w;
                }
                let mut put = |i: usize, value: f64| {
                    self.partial[i] += value / 100.0 * w;
                    if keep {
                        row.push(value as f32);
                    }
                };
                let isplit = self.isplit;
                if isplit == 15 && l == 3 {
                    for (i, f) in self.f[num].iter().enumerate() {
                        put(15 + i, f.a + f.b);
                    }
                }
                if matches!(isplit, 5 | 8 | 15) && l == 2 {
                    for (i, d) in self.d[num].iter().enumerate() {
                        put(10 + i, d.total(Order::D));
                    }
                }
                if matches!(isplit, 6 | 8 | 15) && l == 1 {
                    for (i, p) in self.p[num].iter().enumerate() {
                        put(7 + i, p.total(Order::P));
                    }
                }
                if matches!(isplit, -2 | 2 | 3 | 4) && l == 2 {
                    let d = &self.d[num];
                    let (dz2, dx2y2, dxy) = (d[0].total(Order::D), d[1].total(Order::D), d[2].total(Order::D));
                    let dxzyz = (d[3].a + d[4].a)
                        + (d[3].b + d[4].b)
                        + (d[3].c + d[4].c)
                        + 2.0 * ((d[3].ac + d[4].ac) + (d[3].bc + d[4].bc));
                    match isplit {
                        -2 => {
                            put(10, dz2);
                            put(11, dxy);
                            put(12, dx2y2);
                            put(13, dxzyz);
                        }
                        3 | 4 => {
                            put(10, dz2);
                            put(11, dxy + dx2y2);
                            put(12, dxzyz);
                        }
                        _ => {
                            put(10, dz2 + dx2y2);
                            put(11, dxy + dxzyz);
                        }
                    }
                }
                if matches!(isplit, 1 | 4 | -2) && l == 1 {
                    let p = &self.p[num];
                    let pxy = (p[0].a + p[1].a)
                        + (p[0].b + p[1].b)
                        + (p[0].c + p[1].c)
                        + 2.0 * (p[0].ac + p[1].ac)
                        + 2.0 * (p[0].bc + p[1].bc);
                    put(7, p[2].total(Order::P));
                    put(8, pxy);
                }
                if self.tcb100[l][num] > self.share.0 {
                    self.share = (self.tcb100[l][num], e, l);
                }
            }
            of_point.push(row);
        }
        if let Some(states) = &mut self.states {
            states.push(of_point);
        }
    }

    /// From now on the charges of every single state are kept as well (mode `QTL` of the original).
    pub fn keep_states(&mut self) {
        self.states = Some(Vec::new());
    }

    /// The result after the last k-point: the charge in the sphere is integrated from the spherical part, and
    /// the harmonics with `M ≠ 0` get their factor √2.
    pub fn finish(mut self, dx: f64) -> SphereCharge {
        let sqfp = (4.0 * std::f64::consts::PI).sqrt();
        let total = wienx_math::mesh::integrate(&self.sphere.r, dx, &self.rho[0]) * 1.0 * sqfp;
        let sqrt2 = 2.0f64.sqrt();
        for (ilm, (_, m)) in self.lm.iter().enumerate() {
            if *m != 0 {
                for v in &mut self.rho[ilm] {
                    *v *= sqrt2;
                }
            }
        }
        SphereCharge {
            lm: self.lm,
            density: self.rho,
            total,
            partial: self.partial,
            low: self.low,
            high: self.high,
            derivative_share: self.share,
            states: self.states,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn list_of_harmonics_ends_at_the_second_zero() {
        let list = harmonics("  0 0  4 0  4 4  6 0  6 4 -3 2  0 0  0 0").expect("list");
        assert_eq!(list, vec![(0, 0), (4, 0), (4, 4), (6, 0), (6, 4), (-3, 2)]);
        assert_eq!(harmonics("  0 0").expect("list"), vec![(0, 0)]);
        assert!(harmonics("  0 0  x 0").is_err());
    }

    #[test]
    fn triangle_rule() {
        assert!(triangle(0, 2, 2));
        assert!(triangle(4, 2, 2));
        assert!(!triangle(6, 2, 2));
        assert!(!triangle(1, 2, 2));
    }
}
