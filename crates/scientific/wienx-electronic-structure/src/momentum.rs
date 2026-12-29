//! Momentum matrix elements between the bands of one k-point, `<ψ_n1,k | -i∇ | ψ_n2,k>`: what `optic` of WIEN2k
//! writes (C. Ambrosch-Draxl and J. O. Sofo, Comp. Phys. Commun. 175, 1 (2006)), and what the dielectric function
//! is made of.
//!
//! In a sphere, with `ψ = Σ C_lm^f u_l^f(r) Y_lm` (`f`: `u`, its energy derivative, the local orbitals with a
//! function of their own), the gradient connects `l` with `l ± 1`:
//! `<l+1| ∂ |l>` has the radial part `∫ u_l+1 (u_l' - l u_l / r) r² dr` and `<l| ∂ |l+1>` has
//! `∫ u_l (u_l+1' + (l+2) u_l+1 / r) r² dr`, with the angular factors of the spherical components `x ± iy` and `z`.
//! As in `optic` the derivative is taken from the small component of the scalar-relativistic radial function
//! (`r u' = 2 Q`), and only large components are integrated. Between the spheres, with
//! `ψ = Σ c(G) exp(i (k+G) r) / √Ω`: `Σ conj(c1(G1)) c2(G2) (k+G2) Θ(G1 - G2)`.
//!
//! `optic` works in the Cartesian axes of the crystal; here every atom keeps its local coordinate system, as in
//! the matching of [`crate::valence`], and the vector of a sphere is turned back afterwards.
//!
//! Not here: spin-orbit coupling (spinors), matrix elements with core states (XMCD), the restriction to chosen
//! atoms.

// The loops keep the index form of the formulas they implement.
#![allow(clippy::needless_range_loop)]

use crate::lapw::radial::Weights;
use crate::lapw::LOMAX;
use crate::overlap::{functions, invert, Matched, Setup};
use crate::valence::atomic::{self, Basis};
use crate::valence::lattice::{Geometry, M3};
use crate::valence::vector::{KPoint, Reader, Source};
use num_complex::Complex64;
use std::collections::HashMap;
use std::fmt::Write as _;
use wienx_core::fortran::{exponential, scientific};
use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_potential::System;

/// The largest angular momentum of the wave functions in the spheres (`LMAX` of `optic`).
pub const LMAX: usize = 8;

/// What `case.inop` says.
#[derive(Debug, Clone, PartialEq)]
pub struct Input {
    /// How many k-points are calculated at most, and the first of them, counted from one.
    pub points: usize,
    /// See `points`.
    pub first_point: usize,
    /// The bands with energies from `emin` to `emax` (Ry) are taken.
    pub emin: f64,
    /// See `emin`.
    pub emax: f64,
    /// The last band that is taken as the first of a pair (`NBvalMAX`).
    pub valence_last: usize,
    /// The columns of `case.symmat`, each 1 to 9: Re xx, yy, zz, xy, xz, yz, Im xy, xz, yz.
    pub columns: Vec<usize>,
    /// Whether the complex elements themselves are written (`case.mommat2`).
    pub elements: bool,
    /// Leaves out what `optic` of WIEN2k 24.1 leaves out between a local orbital and the functions of the
    /// angular momentum below it (see `radial`): only for the comparison with that program.
    pub as_optic: bool,
}

impl Input {
    /// Reads `case.inop`.
    ///
    /// # Errors
    /// If a line cannot be read, or the file asks for what is not available: matrix elements with core states
    /// (`XMCD`), plain elements instead of products (0 columns), single atoms.
    pub fn read(text: &str) -> Result<Self> {
        let bad = |what: &str| Error::Invalid(format!("case.inop: {what}"));
        let mut lines = text.lines();
        let mut numbers = |what: &str| -> Result<Vec<f64>> {
            let line = lines
                .next()
                .ok_or_else(|| bad(&format!("the line with {what} is missing")))?;
            if line.contains("XMCD") {
                return Err(bad("matrix elements with core states (XMCD) are not available"));
            }
            Ok(line
                .split_whitespace()
                .map_while(|w| w.replace(['d', 'D'], "e").parse::<f64>().ok())
                .collect())
        };
        let first = numbers("the number of k-points")?;
        let [points, first_point] = first[..] else {
            return Err(bad("the first line holds the number of k-points and the first k-point"));
        };
        let window = numbers("the energy window")?;
        if window.len() < 2 || window[0] >= window[1] {
            return Err(bad("the second line holds Emin and Emax (Ry), Emin below Emax"));
        }
        let count = numbers("the number of columns")?
            .first()
            .copied()
            .ok_or_else(|| bad("the number of columns cannot be read"))? as usize;
        if count == 0 {
            return Err(bad(
                "0 columns (the plain matrix elements of case.mme) are not available; they are written to \
                 case.mommat2 with ON in the line after the columns",
            ));
        }
        if count > 9 {
            return Err(bad("at most 9 columns"));
        }
        let mut columns = Vec::new();
        for _ in 0..count {
            let column = numbers("a column")?
                .first()
                .copied()
                .ok_or_else(|| bad("a column cannot be read"))? as usize;
            if !(1..=9).contains(&column) {
                return Err(bad("a column is a number from 1 to 9"));
            }
            columns.push(column);
        }
        let switch = lines.next().unwrap_or("OFF");
        let mut words = switch.split_whitespace();
        let elements = matches!(words.next(), Some("ON" | "on"));
        if words
            .next()
            .and_then(|w| w.parse::<usize>().ok())
            .is_some_and(|n| n > 0)
        {
            return Err(bad("matrix elements of single atoms are not available"));
        }
        Ok(Self {
            points: points.max(0.0) as usize,
            first_point: (first_point.max(1.0)) as usize,
            emin: window[0],
            emax: window[1],
            valence_last: window.get(2).map_or(usize::MAX, |v| v.max(0.0) as usize),
            columns,
            elements,
            as_optic: false,
        })
    }
}

/// The matrix elements of one k-point.
#[derive(Debug, Clone)]
pub struct Elements {
    /// Number of the k-point in `case.vector`, from one.
    pub point: usize,
    /// Its name.
    pub name: String,
    /// First and last band of the window, from one (`NEMIN`, `NEMAX`).
    pub first: usize,
    /// See `first`.
    pub last: usize,
    /// The last band that is the first of a pair.
    pub valence_last: usize,
    /// Energies of the bands of the window, Ry.
    pub energies: Vec<f64>,
    /// `<n1 | -i∇ | n2>` in bohr⁻¹ for `n1` from `first` to `valence_last` and `n2` from `n1` to `last`, in this
    /// order: Cartesian components in the axes of the crystal.
    pub p: Vec<[Complex64; 3]>,
}

impl Elements {
    /// The element of the pair `n1 <= n2` (band numbers from one), or `None` if it was not calculated.
    pub fn get(&self, n1: usize, n2: usize) -> Option<[Complex64; 3]> {
        if n1 < self.first || n1 > self.valence_last || n2 < n1 || n2 > self.last {
            return None;
        }
        let (a, width) = (n1 - self.first, self.last - self.first + 1);
        // the rows before this one have width, width - 1, ... pairs
        let before = a * width - a * a.saturating_sub(1) / 2;
        self.p.get(before + (n2 - n1)).copied()
    }
}

/// `RINT13` of `optic` with large components only: Simpson's rule on the logarithmic mesh, with the trapezoid
/// for the first interval of a mesh with an even number of points.
fn rint13(a: &[f64], x: &[f64], r0: f64, dx: f64) -> f64 {
    let jri = a.len().min(x.len());
    let d = dx.exp();
    let f = |j: usize| a[j - 1] * x[j - 1];
    let mut j = 3 - jri % 2;
    let j1 = j - 1;
    let mut r = r0 * d.powi(j as i32 - 1);
    let r1 = r / d;
    let (mut z4, mut z2) = (0.0, 0.0);
    loop {
        z4 += r * f(j);
        r *= d;
        j += 1;
        if j >= jri {
            break;
        }
        z2 += r * f(j);
        r *= d;
        j += 1;
    }
    let p1 = r0 * f(1);
    let p2 = r1 * f(j1);
    let mut s = 2.0 * z2 + 4.0 * z4 + r * f(j) + p2;
    s = (dx * s + p1) / 3.0;
    if j1 > 1 {
        s += 0.5 * dx * (p1 + p2);
    }
    s
}

/// The radial parts between the functions of `l + 1` and of `l` of one atom: `up[l][f1][f2]` belongs to
/// `<l+1, f1 | ∂ | l, f2>` and `down[l][f2][f1]` to `<l, f2 | ∂ | l+1, f1>`.
struct Radial {
    up: Vec<Vec<Vec<f64>>>,
    down: Vec<Vec<Vec<f64>>>,
}

fn radial(setup: &Setup, jatom: usize, as_optic: bool) -> Radial {
    let sphere = &setup.spheres[jatom];
    let atom = &setup.system.atoms[jatom];
    let root: Vec<f64> = sphere.r.iter().map(|r| r.sqrt()).collect();
    let over_root = |u: &[f64]| -> Vec<f64> { u.iter().zip(&root).map(|(u, s)| u / s).collect() };
    let (mut up, mut down) = (Vec::new(), Vec::new());
    for l in 0..setup.lmax {
        let (high, low) = (functions(sphere, l + 1), functions(sphere, l));
        let mut of_up = vec![vec![0.0; low.len()]; high.len()];
        let mut of_down = vec![vec![0.0; high.len()]; low.len()];
        for (f1, (u1, small1)) in high.iter().enumerate() {
            let scaled1 = over_root(u1);
            for (f2, (u2, small2)) in low.iter().enumerate() {
                let r = rint13(&scaled1, &over_root(u2), atom.r0, atom.dx);
                let d1 = 2.0 * rint13(u1, small2, atom.r0, atom.dx);
                let d2 = 2.0 * rint13(u2, small1, atom.r0, atom.dx);
                of_up[f1][f2] = d1 - l as f64 * r;
                of_down[f2][f1] = d2 + (l as f64 + 2.0) * r;
                // optic of WIEN2k 24.1 sets the factors between a local orbital of l + 1 and the functions u and
                // its energy derivative of l (HL5 to HL8 of mmatrix.f) only where l has a local orbital at the
                // same place; elsewhere they keep what they held before, which is zero
                if as_optic && f1 >= 2 && f2 < 2 && l < LOMAX {
                    let place = (0..sphere.local[l + 1].len())
                        .filter(|j| sphere.local[l + 1][*j].own)
                        .nth(f1 - 2);
                    let partner = place.and_then(|j| sphere.local[l].get(j)).is_some_and(|lo| lo.own);
                    if !partner {
                        of_up[f1][f2] = 0.0;
                        of_down[f2][f1] = 0.0;
                    }
                }
            }
        }
        up.push(of_up);
        down.push(of_down);
    }
    Radial { up, down }
}

/// Turns a Cartesian vector of the crystal into the local coordinates of an atom of the cell, as a matrix.
fn to_local(setup: &Setup, latom: usize, from_cartesian: &M3) -> M3 {
    let mut t = [[0.0; 3]; 3];
    for j in 0..3 {
        // the unit vector j in the units of the lists
        let v: [f64; 3] = std::array::from_fn(|i| from_cartesian[i][j]);
        let turned = setup.local(latom, v);
        for i in 0..3 {
            t[i][j] = turned[i];
        }
    }
    t
}

/// `<n1 | ∇ | n2>` of the spheres, added to `out` in the order of [`Elements::p`]; bands are slots of `matched`.
fn in_spheres(
    setup: &Setup,
    radial: &[Radial],
    matched: &Matched,
    pairs: &[(usize, usize)],
    from_cartesian: &M3,
    out: &mut [[Complex64; 3]],
) {
    let zero = Complex64::default();
    let i = Complex64::new(0.0, 1.0);
    for (latom, &jatom) in setup.owner.iter().enumerate() {
        let bands = &matched[latom];
        let table = &radial[jatom];
        let mut local = vec![[zero; 3]; pairs.len()];
        for l in 0..setup.lmax {
            let (up, down) = (&table.up[l], &table.down[l]);
            let (high, low) = (up.len(), down.len());
            let f0 = (2.0 * l as f64 + 1.0) * (2.0 * l as f64 + 3.0);
            for m in -(l as i32)..=l as i32 {
                let (lf, mf) = (l as f64, f64::from(m));
                let f1 = -((lf + mf + 1.0) * (lf + mf + 2.0) / f0).sqrt();
                let f3 = ((lf - mf + 1.0) * (lf - mf + 2.0) / f0).sqrt();
                let f5 = ((lf - mf + 1.0) * (lf + mf + 1.0) / f0).sqrt();
                let index = (l as i32 * (l as i32 + 1) + m) as usize;
                let above = ((l as i32 + 1) * (l as i32 + 2) + m) as usize;
                let (plus, minus) = (above + 1, above - 1);
                // for every band: Σ_f2 up[f1][f2] C_f2(l, m) per f1, and Σ_f1 down[f2][f1] C_f1(l+1, m') per f2
                let raised: Vec<Vec<Complex64>> = bands
                    .iter()
                    .map(|c| {
                        (0..high)
                            .map(|a| (0..low).map(|b| c[b][index] * up[a][b]).sum())
                            .collect()
                    })
                    .collect();
                let lowered = |at: usize| -> Vec<Vec<Complex64>> {
                    bands
                        .iter()
                        .map(|c| {
                            (0..low)
                                .map(|b| (0..high).map(|a| c[a][at] * down[b][a]).sum())
                                .collect()
                        })
                        .collect()
                };
                let (down_minus, down_plus, down_same) = (lowered(minus), lowered(plus), lowered(above));
                for (slot, &(n1, n2)) in pairs.iter().enumerate() {
                    let left = &bands[n1];
                    let with_up =
                        |at: usize| -> Complex64 { (0..high).map(|a| left[a][at].conj() * raised[n2][a]).sum() };
                    let with_down = |d: &[Vec<Complex64>]| -> Complex64 {
                        (0..low).map(|b| left[b][index].conj() * d[n2][b]).sum()
                    };
                    // x + iy, x - iy, z
                    let sx = with_up(plus) * f1 + with_down(&down_minus) * f3;
                    let sy = with_up(minus) * f3 + with_down(&down_plus) * f1;
                    let sz = (with_up(above) + with_down(&down_same)) * f5;
                    local[slot][0] += (sx + sy) / 2.0;
                    local[slot][1] += (sx - sy) / (i * 2.0);
                    local[slot][2] += sz;
                }
            }
        }
        // the gradient in the axes of the crystal: the transpose of the turn into the local axes
        let t = to_local(setup, latom, from_cartesian);
        for (slot, v) in local.iter().enumerate() {
            for a in 0..3 {
                out[slot][a] += (0..3).map(|b| v[b] * t[b][a]).sum::<Complex64>();
            }
        }
    }
}

/// `<n1 | Θ (-i∇) | n2>` between the spheres, added to `out`.
fn interstitial(
    setup: &Setup,
    point: &KPoint,
    first: usize,
    pairs: &[(usize, usize)],
    steps: &mut HashMap<[i32; 3], Complex64>,
    out: &mut [[Complex64; 3]],
) {
    let waves = setup.plane_waves(point);
    let bands = pairs.iter().map(|p| p.0.max(p.1)).max().map_or(0, |n| n + 1);
    let left_bands = pairs.iter().map(|p| p.0).max().map_or(0, |n| n + 1);
    let momenta: Vec<[f64; 3]> = (0..waves)
        .map(|g| setup.cartesian(std::array::from_fn(|i| point.k[i] + f64::from(point.indices[g][i]))))
        .collect();
    // folded[n1][G2] = Σ_G1 conj(c_n1(G1)) Θ(G1 - G2)
    let mut folded = vec![vec![Complex64::default(); waves]; left_bands];
    for g2 in 0..waves {
        for g1 in 0..waves {
            let g: [i32; 3] = std::array::from_fn(|i| point.indices[g1][i] - point.indices[g2][i]);
            let theta = *steps.entry(g).or_insert_with(|| setup.step(g));
            for (n1, row) in folded.iter_mut().enumerate() {
                row[g2] += point.vectors[first + n1][g1].conj() * theta;
            }
        }
    }
    debug_assert!(bands <= point.vectors.len() - first);
    for (slot, &(n1, n2)) in pairs.iter().enumerate() {
        let right = &point.vectors[first + n2];
        let mut sum = [Complex64::default(); 3];
        for g2 in 0..waves {
            let t = folded[n1][g2] * right[g2];
            for a in 0..3 {
                sum[a] += t * momenta[g2][a];
            }
        }
        for a in 0..3 {
            out[slot][a] += sum[a];
        }
    }
}

/// The matrix elements of the k-points of `case.vector` that `input` asks for; `each` is called with those of
/// one k-point after the other.
///
/// # Errors
/// If the files do not fit together, or `each` fails.
pub fn elements(
    structure: &Structure,
    in1: &str,
    vsp: &str,
    vector: Source,
    complex: bool,
    input: &Input,
    mut each: impl FnMut(Elements) -> Result<()>,
) -> Result<usize> {
    let system = System::new(structure)?;
    let atoms = system.atoms.len();
    let geometry = Geometry::new(structure, &system)?;
    let basis = Basis::new(&crate::lapw::input::read(in1, atoms)?)?;
    let lmax = LMAX.min(basis.lmax);
    let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
    let (_, potential) = wienx_core::radial_file::read_spherical(vsp, &points)?;
    let relativistic = !structure.mode.starts_with("NREL");
    let (mut reader, energies) = Reader::new(vector, atoms, complex)?;
    let spheres = (0..atoms)
        .map(|jatom| atomic::sphere(&system.atoms, jatom, &basis, &energies, relativistic, &potential[jatom]))
        .collect::<Result<Vec<_>>>()?;
    let owner: Vec<usize> = system
        .atoms
        .iter()
        .enumerate()
        .flat_map(|(jatom, atom)| std::iter::repeat_n(jatom, atom.multiplicity))
        .collect();
    let inverse = invert(&geometry.br1).ok_or_else(|| Error::Invalid("the lattice cannot be inverted".into()))?;
    let to_list: M3 = std::array::from_fn(|i| {
        std::array::from_fn(|j| (0..3).map(|k| inverse[i][k] * geometry.br2[k][j]).sum::<f64>())
    });
    let setup = Setup {
        system: &system,
        geometry: &geometry,
        spheres: &spheres,
        owner,
        lmax,
        ljmax: 0,
        weights: Weights::new(relativistic),
        to_list,
    };
    let tables: Vec<Radial> = (0..atoms).map(|jatom| radial(&setup, jatom, input.as_optic)).collect();
    let mut steps = HashMap::new();
    let (mut number, mut done) = (0, 0);
    let last_point = input.first_point.saturating_add(input.points).saturating_sub(1);
    while number < last_point {
        let Some(point) = reader.next_point()? else { break };
        number += 1;
        if number < input.first_point {
            continue;
        }
        // NEMIN and NEMAX of optic: the bands from Emin to Emax
        let first = point.energies.iter().filter(|e| **e < input.emin).count();
        let last = point.energies.iter().filter(|e| **e <= input.emax).count();
        if last <= first {
            return Err(Error::Invalid(format!(
                "k-point {number} has no band between {} and {} Ry",
                input.emin, input.emax
            )));
        }
        let size = last - first;
        let valence = input.valence_last.min(last).saturating_sub(first).min(size);
        let pairs: Vec<(usize, usize)> = (0..valence).flat_map(|a| (a..size).map(move |b| (a, b))).collect();
        let matched = setup.matched(&point, first..last)?;
        let mut gradient = vec![[Complex64::default(); 3]; pairs.len()];
        in_spheres(&setup, &tables, &matched, &pairs, &inverse, &mut gradient);
        // p = -i ∇ in the spheres
        let minus_i = Complex64::new(0.0, -1.0);
        let mut p: Vec<[Complex64; 3]> = gradient.iter().map(|v| v.map(|x| x * minus_i)).collect();
        interstitial(&setup, &point, first, &pairs, &mut steps, &mut p);
        each(Elements {
            point: number,
            name: point.name.clone(),
            first: first + 1,
            last,
            valence_last: first + valence,
            energies: point.energies[first..last].to_vec(),
            p,
        })?;
        done += 1;
    }
    Ok(done)
}

/// The symmetry operations as `optic` applies them to a vector of matrix elements: Cartesian, `[operation][i][j]`
/// with `turned(i) = Σ_j m[i][j] p(j)`.
///
/// # Errors
/// If the lattice cannot be set up.
pub fn operations(structure: &Structure) -> Result<Vec<M3>> {
    let system = System::new(structure)?;
    let geometry = Geometry::new(structure, &system)?;
    let br1 = geometry.br1;
    let inverse = invert(&br1).ok_or_else(|| Error::Invalid("the lattice cannot be inverted".into()))?;
    Ok(structure
        .operations
        .iter()
        .map(|op| {
            // IMAT(j1, j2) is line j2, column j1 of the file: opimat = BR1 IMAT BR1⁻¹, and the vector is turned
            // by its transpose
            let imat = |a: usize, b: usize| f64::from(op.rotation[b][a]);
            let mut opimat = [[0.0; 3]; 3];
            for j in 0..3 {
                for k in 0..3 {
                    for l in 0..3 {
                        for m in 0..3 {
                            opimat[j][k] += br1[j][l] * imat(l, m) * inverse[m][k];
                        }
                    }
                }
            }
            std::array::from_fn(|i| std::array::from_fn(|ii| opimat[ii][i]))
        })
        .collect())
}

/// The nine products of `case.symmat` for one pair, averaged over the operations: Re xx, yy, zz, xy, xz, yz and
/// Im xy, xz, yz of `p_a conj(p_b)`.
pub fn symmetrized(p: [Complex64; 3], operations: &[M3]) -> [f64; 9] {
    let mut sums = [Complex64::default(); 6];
    for m in operations {
        let o: [Complex64; 3] = std::array::from_fn(|i| (0..3).map(|j| p[j] * m[i][j]).sum());
        sums[0] += o[0] * o[0].conj();
        sums[1] += o[1] * o[1].conj();
        sums[2] += o[2] * o[2].conj();
        sums[3] += o[1] * o[0].conj();
        sums[4] += o[2] * o[0].conj();
        sums[5] += o[2] * o[1].conj();
    }
    let scale = 1.0 / operations.len().max(1) as f64;
    [
        sums[0].re * scale,
        sums[1].re * scale,
        sums[2].re * scale,
        sums[3].re * scale,
        sums[4].re * scale,
        sums[5].re * scale,
        sums[3].im * scale,
        sums[4].im * scale,
        sums[5].im * scale,
    ]
}

const HEADERS: [&str; 9] = [
    "Re <x><x>",
    "Re <y><y>",
    "Re <z><z>",
    "Re <x><y>",
    "Re <x><z>",
    "Re <y><z>",
    "Im <x><y>",
    "Im <x><z>",
    "Im <y><z>",
];

/// The first line of `case.symmat` and `case.mat_diag`.
pub fn head(columns: &[usize]) -> String {
    let mut out = format!("{:2}{:8}{}", "", "", columns.len());
    for column in columns {
        let _ = write!(out, "  {:>9}  ", HEADERS[column - 1]);
    }
    let _ = writeln!(out, "  {:>9}  ", "ALL");
    out
}

/// The first line of `case.mommat2`.
pub fn head_of_elements() -> String {
    "   Complex momentum matrix elements: (Re_x,Im_x),(Re_y,Im_y),(Re_z,Im_z)\n".to_string()
}

fn point_head(e: &Elements, input: &Input) -> String {
    format!(
        "\n   KP:{:6} NEMIN NEMAX : {:5}{:5} dE:{:6.1}{:6.1} K:{:>10}\n\n",
        e.point, e.first, e.last, input.emin, input.emax, e.name
    )
}

/// The texts of one k-point for `case.symmat`, `case.mat_diag` and, if asked for, `case.mommat2`. Pairs that
/// were not calculated (the first band above `NBvalMAX`) are written as zeros, as `optic` does.
pub fn records(e: &Elements, input: &Input, operations: &[M3]) -> (String, String, Option<String>) {
    let head = point_head(e, input);
    let (mut symmat, mut diagonal) = (head.clone(), head.clone());
    let mut plain = input.elements.then(|| head.clone());
    let width = e.last.to_string().len();
    let mut next = 0;
    for n1 in e.first..=e.last {
        for n2 in n1..=e.last {
            let p = if n1 <= e.valence_last {
                next += 1;
                e.p[next - 1]
            } else {
                [Complex64::default(); 3]
            };
            let products = symmetrized(p, operations);
            let mut line = format!("   {n1:4}{n2:4}");
            for column in &input.columns {
                line.push_str(&exponential(products[column - 1], 13, 6, 'E'));
            }
            line.push('\n');
            if n1 == n2 {
                diagonal.push_str(&line);
            }
            symmat.push_str(&line);
            if let Some(text) = plain.as_mut() {
                let _ = write!(text, "{n1:width$} {n2:width$} ");
                for v in p {
                    let _ = write!(text, "{} {} ", scientific(v.re, 13, 6), scientific(v.im, 13, 6));
                }
                let _ = writeln!(text, "{:13.8}", e.energies[n2 - e.first] - e.energies[n1 - e.first]);
            }
        }
    }
    (symmat, diagonal, plain)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_input_of_the_template_is_read() {
        let text =
            "99999 1       number of k-points, first k-point\n-5.0 3.0 9999 Emin, Emax for matrix elements, NBvalMAX\n\
                    2             number of choices\n1             Re xx\n3             Re zz\nOFF           ON/OFF\n";
        let input = Input::read(text).unwrap();
        assert_eq!((input.points, input.first_point), (99999, 1));
        assert_eq!((input.emin, input.emax, input.valence_last), (-5.0, 3.0, 9999));
        assert_eq!(input.columns, vec![1, 3]);
        assert!(!input.elements);
        assert!(Input::read(&text.replace("OFF ", "ON  ")).unwrap().elements);
        assert!(Input::read(&text.replace("2             number", "0             number")).is_err());
        assert!(Input::read(&text.replace("2             number", "XMCD 1 L23    number")).is_err());
        assert!(Input::read(&text.replace("OFF           ON/OFF", "OFF 1")).is_err());
    }

    /// Simpson's rule on the logarithmic mesh integrates `∫ a x dr` of smooth functions.
    #[test]
    fn the_radial_integral_is_that_of_the_functions() {
        for n in [781usize, 780] {
            let (r0, rmt) = (1e-4f64, 2.0f64);
            let dx = (rmt / r0).ln() / (n - 1) as f64;
            let r: Vec<f64> = (0..n).map(|j| r0 * (dx * j as f64).exp()).collect();
            let a: Vec<f64> = r.iter().map(|r| r * r).collect();
            let x: Vec<f64> = r.iter().map(|r| (-r).exp()).collect();
            // ∫ r² exp(-r) dr from r0 to rmt
            let exact = |r: f64| -(-r).exp() * (r * r + 2.0 * r + 2.0);
            let found = rint13(&a, &x, r0, dx);
            assert!(
                (found - (exact(rmt) - exact(r0))).abs() < 1e-8,
                "{n}: {found} {}",
                found - (exact(rmt) - exact(r0))
            );
        }
    }

    #[test]
    fn the_head_is_that_of_optic() {
        assert_eq!(head(&[1, 3]), "          2  Re <x><x>    Re <z><z>          ALL  \n");
    }

    /// Averaged over the cubic group a vector gives the same for all three axes and nothing off the diagonal.
    #[test]
    fn cubic_symmetry_makes_the_products_isotropic() {
        let mut operations = Vec::new();
        let permutations = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
        for p in permutations {
            for signs in 0..8 {
                let mut m = [[0.0; 3]; 3];
                for i in 0..3 {
                    m[i][p[i]] = if signs >> i & 1 == 1 { -1.0 } else { 1.0 };
                }
                operations.push(m);
            }
        }
        let p = [
            Complex64::new(0.3, 0.1),
            Complex64::new(-0.2, 0.4),
            Complex64::new(0.05, -0.6),
        ];
        let norm: f64 = p.iter().map(Complex64::norm_sqr).sum();
        let found = symmetrized(p, &operations);
        for a in 0..3 {
            assert!((found[a] - norm / 3.0).abs() < 1e-14);
        }
        for a in 3..9 {
            assert!(found[a].abs() < 1e-14);
        }
    }

    #[test]
    fn the_pairs_are_found_in_the_packed_order() {
        let p: Vec<[Complex64; 3]> = (0..9).map(|n| [Complex64::new(f64::from(n), 0.0); 3]).collect();
        // bands 3 to 6, pairs from the bands 3 to 5: (3,3..6), (4,4..6), (5,5..6)
        let e = Elements {
            point: 1,
            name: String::new(),
            first: 3,
            last: 6,
            valence_last: 5,
            energies: vec![0.0; 4],
            p,
        };
        assert_eq!(e.get(3, 3).unwrap()[0].re, 0.0);
        assert_eq!(e.get(3, 6).unwrap()[0].re, 3.0);
        assert_eq!(e.get(4, 4).unwrap()[0].re, 4.0);
        assert_eq!(e.get(5, 6).unwrap()[0].re, 8.0);
        assert!(e.get(6, 6).is_none());
        assert!(e.get(4, 3).is_none());
    }
}
