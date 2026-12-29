//! The dielectric function of the electrons from the momentum matrix elements: the imaginary part by the
//! tetrahedron method (`joint` of WIEN2k, its switch 4) and the real part by the Kramers-Kronig relation (`kram`).
//!
//! `Im ε_ab(ω) = (64 π² / (Ω ω²)) Σ_k w_k Σ_v<c Re[p_a p_b*] δ(E_c - E_v - ω)` in Rydberg atomic units (C.
//! Ambrosch-Draxl and J. O. Sofo, Comp. Phys. Commun. 175, 1 (2006)), the sum over k as an integral over the
//! tetrahedra of `case.kgen` with matrix elements and energies linear in each: the formulas of G. Lehmann and
//! M. Taut for a full lower and an empty upper band (`NOCULC`), and those of I. Mazin where the Fermi surface cuts
//! a tetrahedron (`OPT0`). `Re ε(ω) = δ_ab + (2/π) P ∫ ω' Im ε(ω') / (ω'² - ω²) dω'`.
//!
//! The numerical recipes are those of the original, formula by formula, on its energy mesh. One thing differs:
//! `joint` holds π in single precision (`DATA PI /3.141592654/` in a routine with implicit double precision),
//! which costs the eighth digit of its values; here it is the double precision number. Its Rydberg is a single
//! precision number as well (`PARAMETER (RYDeV=13.605698)`): that one is kept, because the energies of
//! `case.joint` are written with five decimals and `kram` works on the mesh as written. Not here: the other
//! switches of `joint` (densities of states, single band pairs, the plasma frequency of a metal, XMCD) and the
//! Drude term of `kram`.

// The integration routines keep the variable names and the order of operations of the routines they follow.
#![allow(
    clippy::many_single_char_names,
    clippy::needless_range_loop,
    clippy::too_many_arguments
)]

use crate::valence::tetrahedron::Tetrahedra;
use num_complex::Complex64;
use std::f64::consts::PI;
use std::fmt::Write as _;
use wienx_core::fortran::exponential;
use wienx_core::{Error, Result};

type M3 = [[f64; 3]; 3];

/// One Rydberg in eV as `kram` has it.
pub const RYDBERG_EV: f64 = 13.605698;

/// One Rydberg in eV as `joint` has it, a single precision number: it fixes the energy axis of `case.joint`.
fn rydberg_of_joint() -> f64 {
    f64::from(13.605_698_f32)
}

/// The unit of the energies of `case.joint`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Unit {
    /// eV.
    Ev,
    /// Rydberg.
    Ry,
}

impl Unit {
    fn label(self) -> &'static str {
        match self {
            Unit::Ev => "  [eV]",
            Unit::Ry => "  [Ry]",
        }
    }

    /// The factor from Rydberg.
    pub fn from_rydberg(self) -> f64 {
        match self {
            Unit::Ev => rydberg_of_joint(),
            Unit::Ry => 1.0,
        }
    }
}

/// What `case.injoint` says.
#[derive(Debug, Clone, PartialEq)]
pub struct JointInput {
    /// First and last band, and the last band that is the lower one of a pair, counted from one.
    pub first: usize,
    /// See `first`.
    pub last: usize,
    /// See `first`.
    pub lower_last: usize,
    /// The energy mesh in Ry: first energy, step, last energy.
    pub emin: f64,
    /// See `emin`.
    pub step: f64,
    /// See `emin`.
    pub emax: f64,
    /// Unit of the energies that are written.
    pub unit: Unit,
    /// How many columns of `case.symmat` are used.
    pub columns: usize,
    /// With switch 6 or 7 (the electrons at the Fermi energy): the damping of the Drude term of every column,
    /// in the unit of the output, and whether the bands are listed one by one (7).
    pub intraband: Option<(Vec<f64>, bool)>,
}

impl JointInput {
    /// Reads `case.injoint`.
    ///
    /// # Errors
    /// If a line cannot be read or the switch is not 4 (the imaginary part of the dielectric function), 6 or 7
    /// (the plasma frequency and the Drude term).
    pub fn read(text: &str) -> Result<Self> {
        let bad = |what: &str| Error::Invalid(format!("case.injoint: {what}"));
        let mut lines = text.lines();
        let mut line = |what: &str| {
            lines
                .next()
                .ok_or_else(|| bad(&format!("the line with {what} is missing")))
        };
        let numbers = |line: &str| -> Vec<f64> {
            line.split_whitespace()
                .map_while(|w| w.replace(['d', 'D'], "e").parse::<f64>().ok())
                .collect()
        };
        let bands = numbers(line("the bands")?);
        if bands.len() < 2 || bands[0] < 1.0 || bands[1] < bands[0] {
            return Err(bad("the first line holds the first and the last band"));
        }
        let (first, last) = (bands[0] as usize, bands[1] as usize);
        let lower_last = bands.get(2).map_or(last - 1, |v| v.max(0.0) as usize);
        let mesh = numbers(line("the energy mesh")?);
        let [emin, step, emax] = mesh[..] else {
            return Err(bad("the second line holds EMIN, DE and EMAX in Ry"));
        };
        if step <= 0.0 || emax <= emin {
            return Err(bad("the energy mesh needs a positive step and EMAX above EMIN"));
        }
        let unit_line = line("the unit")?;
        let head: String = unit_line.chars().take(4).collect::<String>().to_uppercase();
        let unit = if head.contains("EV") {
            Unit::Ev
        } else if unit_line.trim_start().starts_with("cm-1") {
            return Err(bad("energies in cm-1 are not available: give eV or ryd"));
        } else {
            Unit::Ry
        };
        let switch_line = line("the switch")?;
        if switch_line.contains("XMCD") {
            return Err(bad("XMCD is not available"));
        }
        let switch = numbers(switch_line)
            .first()
            .copied()
            .ok_or_else(|| bad("the switch cannot be read"))? as i64;
        if !matches!(switch, 4 | 6 | 7) {
            return Err(bad(&format!(
                "switch {switch} is not available: only 4, the imaginary part of the dielectric function summed \
                 over the bands, and 6 or 7, the plasma frequency and the Drude term"
            )));
        }
        let columns = numbers(line("the number of columns")?)
            .first()
            .copied()
            .ok_or_else(|| bad("the number of columns cannot be read"))? as usize;
        if !(1..=9).contains(&columns) {
            return Err(bad("the number of columns is 1 to 9"));
        }
        let intraband = if switch == 4 {
            None
        } else {
            let damping = numbers(line("the damping of the Drude term")?);
            if damping.len() < columns {
                return Err(bad(&format!(
                    "the line after the number of columns holds the damping of the Drude term for each of the \
                     {columns} columns"
                )));
            }
            Some((damping[..columns].to_vec(), switch == 7))
        };
        Ok(Self {
            first,
            last,
            lower_last,
            emin,
            step,
            emax,
            unit,
            columns,
            intraband,
        })
    }

    /// Number of points of the energy mesh (`JEND`).
    pub fn points(&self) -> usize {
        1 + ((self.emax - self.emin) / self.step) as usize
    }
}

/// `case.weight` as `joint` reads it: the Fermi energy and, for every k-point, the energies and the weights of
/// its bands.
#[derive(Debug, Clone, PartialEq)]
pub struct Occupation {
    /// Fermi energy, Ry.
    pub fermi: f64,
    /// Per k-point and band: energy in Ry and weight.
    pub states: Vec<Vec<(f64, f64)>>,
}

impl Occupation {
    /// Reads `case.weight`.
    ///
    /// # Errors
    /// If the file does not have the form `lapw2 -fermi` writes.
    pub fn read(text: &str) -> Result<Self> {
        let bad = |what: &str| Error::Invalid(format!("case.weight: {what}"));
        let real = |t: Option<&str>| t.and_then(wienx_core::fortran::read_real);
        let mut lines = text.lines();
        let fermi = real(lines.next().and_then(|l| l.get(..23.min(l.len()))))
            .ok_or_else(|| bad("the Fermi energy cannot be read"))?;
        let points: usize = lines
            .next()
            .and_then(|l| l.get(..8.min(l.len())))
            .and_then(|t| t.trim().parse().ok())
            .ok_or_else(|| bad("the number of k-points cannot be read"))?;
        let mut states = Vec::with_capacity(points);
        for k in 0..points {
            // (6X, I8, 1X, I8)
            let head = lines
                .next()
                .ok_or_else(|| bad(&format!("k-point {} is missing", k + 1)))?;
            let bands: usize = head
                .get(15..23.min(head.len()))
                .and_then(|t| t.trim().parse().ok())
                .ok_or_else(|| bad(&format!("the number of bands of k-point {} cannot be read", k + 1)))?;
            let mut of_point = Vec::with_capacity(bands);
            for _ in 0..bands {
                // (18X, E23.16, 1X, E23.16)
                let l = lines.next().ok_or_else(|| bad("the file ends inside a k-point"))?;
                let (Some(energy), Some(weight)) = (real(l.get(18..41)), real(l.get(42..65.min(l.len())))) else {
                    return Err(bad(&format!("a band of k-point {} cannot be read", k + 1)));
                };
                of_point.push((energy, weight));
            }
            states.push(of_point);
        }
        Ok(Self { fermi, states })
    }

    /// The number of bands that are full at every k-point with all others empty, and the gap above them in Ry:
    /// `None` if a band is filled in part or the number differs between the k-points (a metal, or occupations
    /// that were smeared).
    pub fn insulating(&self) -> Option<(usize, f64)> {
        let mut count = None;
        let (mut top, mut bottom) = (f64::NEG_INFINITY, f64::INFINITY);
        for states in &self.states {
            let share = states.first()?.1;
            if share <= 1.0e-15 {
                return None;
            }
            let mut full = 0;
            for (n, &(_, weight)) in states.iter().enumerate() {
                let filled = weight / share;
                if (filled - 1.0).abs() < 1.0e-8 && n == full {
                    full += 1;
                } else if filled.abs() > 1.0e-8 {
                    return None;
                }
            }
            if *count.get_or_insert(full) != full || full == 0 || full >= states.len() {
                return None;
            }
            top = top.max(states[full - 1].0);
            bottom = bottom.min(states[full].0);
        }
        count.map(|n| (n, bottom - top))
    }
}

/// `case.symmat`: the symmetrized products of the momentum matrix elements.
#[derive(Debug, Clone, PartialEq)]
pub struct Products {
    /// What every column is: `Re <x><x>` and so on.
    pub heads: Vec<String>,
    /// Per k-point: first and last band, and the columns of every pair `n1 <= n2` in the order of the file
    /// (`n1` ascending, then `n2`). The list may end early: pairs that are not there are not used.
    pub points: Vec<(usize, usize, Vec<Vec<f64>>)>,
}

impl Products {
    /// Reads `case.symmat`.
    ///
    /// # Errors
    /// If the file does not have the form `optic` writes, or was made with spin-orbit coupling.
    pub fn read(text: &str) -> Result<Self> {
        Self::read_as(text, false)
    }

    /// Reads `case.mat_diag`: the same for every band with itself, one row per band.
    ///
    /// # Errors
    /// If the file does not have the form `optic` writes, or was made with spin-orbit coupling.
    pub fn read_diagonal(text: &str) -> Result<Self> {
        Self::read_as(text, true)
    }

    fn read_as(text: &str, diagonal: bool) -> Result<Self> {
        let name = if diagonal { "case.mat_diag" } else { "case.symmat" };
        let bad = |what: &str| Error::Invalid(format!("{name}: {what}"));
        let mut lines = text.lines();
        let first = lines.next().ok_or_else(|| bad("the file is empty"))?;
        if first.starts_with("SO") {
            return Err(bad("it was made with spin-orbit coupling, which is not available"));
        }
        // (A2, 8X, I1, 10(2X, A9, 2X))
        let count: usize = first
            .get(10..11)
            .and_then(|t| t.parse().ok())
            .ok_or_else(|| bad("the number of columns cannot be read"))?;
        let heads: Vec<String> = (0..count)
            .map(|i| first.get(13 + 13 * i..22 + 13 * i).unwrap_or("").to_string())
            .collect();
        if heads.iter().any(|h| h.len() != 9) {
            return Err(bad("the heads of the columns cannot be read"));
        }
        let mut points = Vec::new();
        let mut current: Option<(usize, usize, Vec<Vec<f64>>)> = None;
        for line in lines {
            if line.contains("KP:") {
                // (/, 6X, I6, 15X, 2I5, ...)
                let (Some(nemin), Some(nemax)) = (
                    line.get(27..32).and_then(|t| t.trim().parse::<usize>().ok()),
                    line.get(32..37).and_then(|t| t.trim().parse::<usize>().ok()),
                ) else {
                    return Err(bad("the head of a k-point cannot be read"));
                };
                if let Some(done) = current.take() {
                    points.push(done);
                }
                current = Some((nemin, nemax, Vec::new()));
            } else if !line.trim().is_empty() {
                let Some(point) = current.as_mut() else {
                    return Err(bad("matrix elements stand before the first k-point"));
                };
                // (3X, 2I4, 9E13.6)
                let values: Option<Vec<f64>> = (0..count)
                    .map(|i| {
                        line.get(11 + 13 * i..24 + 13 * i)
                            .and_then(wienx_core::fortran::read_real)
                    })
                    .collect();
                point
                    .2
                    .push(values.ok_or_else(|| bad(&format!("the line '{line}' cannot be read")))?);
            }
        }
        if let Some(done) = current.take() {
            points.push(done);
        }
        for (k, (nemin, nemax, rows)) in points.iter().enumerate() {
            let size = nemax + 1 - nemin;
            let expected = if diagonal { size } else { size * (size + 1) / 2 };
            if rows.len() != expected {
                return Err(bad(&format!(
                    "k-point {} has {} {}, {expected} are expected",
                    k + 1,
                    rows.len(),
                    if diagonal { "bands" } else { "pairs of bands" }
                )));
            }
        }
        Ok(Self { heads, points })
    }
}

/// The energy mesh of the integration: `x(i) = emin + (i - 1) step`, `i` from 1 to `points`.
#[derive(Debug, Clone, Copy)]
struct Mesh {
    emin: f64,
    emax: f64,
    step: f64,
    points: usize,
}

/// `NOCULC`: one tetrahedron with the lower band full and the upper one empty at all corners. `d` are the
/// transition energies at the corners, `f[column][corner]` the matrix elements, `v` the volume.
fn noculc(mesh: Mesh, d: [f64; 4], f: &[[f64; 4]], v: f64, density: &mut [Vec<f64>]) {
    const TSMALL: f64 = 0.000_000_1;
    let (nu, no) = (1i64, mesh.points as i64);
    let efa = 1.0 / mesh.step;
    let det = mesh.step;
    let mut x = d;
    let mut fac: Vec<[f64; 4]> = f.to_vec();
    // ordering according to increasing energies
    for i in 1..=3 {
        let j = 4 - i;
        let mut mark = false;
        for k in 0..j {
            if x[k] <= x[k + 1] {
                continue;
            }
            for column in &mut fac {
                column.swap(k, k + 1);
            }
            x.swap(k, k + 1);
            mark = true;
        }
        if !mark {
            break;
        }
    }
    let [e0, e1, e2, e3] = x;
    if e0 > mesh.emax {
        return;
    }
    let index = |e: f64| ((e - mesh.emin + TSMALL) * efa + nu as f64 + 1.0) as i64;
    let (i0, i1, i2, i3) = (index(e0), index(e1), index(e2), index(e3));
    if no < i0 || nu >= i3 {
        return;
    }
    let (e21, e31, e41, e32, e42, e43) = (e1 - e0, e2 - e0, e3 - e0, e2 - e1, e3 - e1, e3 - e2);
    let mut iu = i0.max(nu);
    let mut e = mesh.emin + (iu - nu - 1) as f64 * det;
    let mut add = |i: i64, column: usize, value: f64| density[column][(i - 1) as usize] += value;
    // E0 < E < E1, E2, E3
    if iu < i1 && i1 != i0 {
        let f1 = v / (e21 * e31 * e41);
        let j = (i1 - 1).min(no);
        iu = i0.max(iu);
        // what does not depend on the energy, once per column: the same values as inside the loop
        let slopes: Vec<f64> = fac
            .iter()
            .map(|c| (c[1] - c[0]) / e21 + (c[2] - c[0]) / e31 + (c[3] - c[0]) / e41)
            .collect();
        for i in iu..=j {
            e += det;
            let mut dos1 = (e - e0) * (e - e0) * f1;
            let dos2 = (e - e0) * dos1;
            dos1 *= 3.0;
            for (nf, (c, f2)) in fac.iter().zip(&slopes).enumerate() {
                add(i, nf, dos1 * c[0] + dos2 * f2);
            }
        }
    }
    // E0, E1 < E < E2, E3
    if iu < i2 {
        if no < i1 {
            return;
        }
        if i2 != i1 {
            let f1 = v / e42;
            let b = f1 / e31;
            let (f3, f4) = (b / e32, b / e41);
            let j = (i2 - 1).min(no);
            iu = i1.max(iu);
            let factors: Vec<[f64; 4]> = fac
                .iter()
                .map(|c| {
                    let fac1 = (c[2] - c[0]) / e31 + (c[3] - c[1]) / e42 + (c[2] - c[1]) / e32;
                    let fac2 = (c[2] - c[0]) / e31 + (c[3] - c[1]) / e42 + (c[3] - c[0]) / e41;
                    let fac3 = c[0] + 2.0 * c[1] + (c[2] - c[0]) * e21 / e31;
                    let fac4 = 2.0 * c[0] + c[1] - (c[3] - c[1]) * e21 / e42;
                    [fac1, fac2, fac3, fac4]
                })
                .collect();
            for i in iu..=j {
                e += det;
                let dos3 = f3 * (e2 - e) * (e - e1);
                let dos4 = dos3 * (e - e1);
                let dos7 = f4 * (e3 - e) * (e - e0);
                let dos8 = dos7 * (e - e0);
                for (nf, [fac1, fac2, fac3, fac4]) in factors.iter().enumerate() {
                    add(i, nf, dos3 * fac3 + dos4 * fac1 + dos7 * fac4 + dos8 * fac2);
                }
            }
        }
    }
    // E0, E1, E2 < E < E3
    if no < i2 || i3 == i2 {
        return;
    }
    let f1 = v / (e43 * e42 * e41);
    let j = (i3 - 1).min(no);
    iu = i2.max(iu);
    let slopes: Vec<f64> = fac
        .iter()
        .map(|c| (c[3] - c[0]) / e41 + (c[3] - c[1]) / e42 + (c[3] - c[2]) / e43)
        .collect();
    for i in iu..=j {
        e += det;
        let mut dos1 = (e - e3) * (e - e3) * f1;
        let dos2 = (e - e3) * dos1;
        dos1 *= 3.0;
        for (nf, (c, f2)) in fac.iter().zip(&slopes).enumerate() {
            add(i, nf, dos1 * c[3] + dos2 * f2);
        }
    }
}

/// `INTA` and `INTB`: the part of a section of the tetrahedron on one side of the Fermi energy.
fn section(aa: f64, a0: [f64; 3], pi0: [f64; 3], pp: f64, dom: f64, pimean: f64) -> f64 {
    // ordering: the largest first
    let mut ind = [1usize; 3];
    for i in 0..2 {
        for j in i + 1..3 {
            if a0[i] > a0[j] {
                ind[j] += 1;
            } else {
                ind[i] += 1;
            }
        }
    }
    let (mut a, mut p) = ([0.0; 3], [0.0; 3]);
    for i in 0..3 {
        a[ind[i] - 1] = a0[i];
        p[ind[i] - 1] = pi0[i];
    }
    if aa <= a[2] {
        return 0.0;
    }
    if aa <= a[1] {
        let daa = aa - a[2];
        let dam = a[1] - a[2];
        let dal = a[0] - a[2];
        let dpi = daa * ((p[1] - p[2]) / dam + (p[0] - p[2]) / dal);
        let ar = 1.0 / dam / dal;
        return 0.5 * daa * daa * ar * dom * (pp + dom * (p[2] + dpi / 3.0));
    }
    if aa <= a[0] {
        let daa = a[0] - aa;
        let dam = a[0] - a[1];
        let das = a[0] - a[2];
        let dpi = daa * ((p[1] - p[0]) / dam + (p[2] - p[0]) / das);
        let ar = 1.0 / dam / das;
        return 0.5 * dom * (pp + dom * pimean - daa * daa * ar * (pp + dom * (p[0] + dpi / 3.0)));
    }
    0.5 * (pp + dom * pimean) * dom
}

/// `OPT0` (I. Mazin, 1984): one tetrahedron that the Fermi energy `eps` cuts. `e0` and `h0` are the energies of
/// the lower and of the upper band at the corners, `p0` the matrix elements.
///
/// Writes the points of the mesh that the transitions of the tetrahedron reach and returns their range.
fn opt0(
    mesh: Mesh,
    e0: [f64; 4],
    h0: [f64; 4],
    p0: [f64; 4],
    v: f64,
    eps: f64,
    y: &mut [f64],
) -> std::ops::Range<usize> {
    let om0: [f64; 4] = std::array::from_fn(|i| h0[i] - e0[i]);
    // ordering of the transition energies: the largest first
    let mut ind = [1usize; 4];
    for i in 0..3 {
        for j in i + 1..4 {
            if om0[i] > om0[j] {
                ind[j] += 1;
            } else {
                ind[i] += 1;
            }
        }
    }
    let (mut om, mut e, mut h, mut p) = ([0.0; 4], [0.0; 4], [0.0; 4], [0.0; 4]);
    for i in 0..4 {
        let jj = ind[i] - 1;
        om[jj] = om0[i];
        e[jj] = e0[i];
        h[jj] = h0[i];
        p[jj] = p0[i];
    }
    let numb = mesh.points as i64;
    let mn = (((om[3] - mesh.emin) / mesh.step) as i64 + 1).max(1);
    let mx = (((om[0] - mesh.emin) / mesh.step) as i64 + 1).min(numb);
    let third = |pi0: [f64; 3]| (pi0[0] + pi0[1] + pi0[2]) / 3.0;
    for i in mn..=mx {
        let omg = mesh.emin + (i - 1) as f64 * mesh.step;
        let value = if omg <= om[3] {
            0.0
        } else if omg <= om[2] {
            let dom = omg - om[3];
            let (dom1, dom2, dom3) = (om[0] - om[3], om[1] - om[3], om[2] - om[3]);
            let aa = (eps - e[3]) / dom;
            let bb = (eps - h[3]) / dom;
            let a0 = [(e[0] - e[3]) / dom1, (e[1] - e[3]) / dom2, (e[2] - e[3]) / dom3];
            let b0 = [(h[0] - h[3]) / dom1, (h[1] - h[3]) / dom2, (h[2] - h[3]) / dom3];
            let pi0 = [(p[0] - p[3]) / dom1, (p[1] - p[3]) / dom2, (p[2] - p[3]) / dom3];
            let f = dom / dom1 / dom2 / dom3;
            let pimean = third(pi0);
            let tt = section(aa, a0, pi0, p[3], dom, pimean);
            let g = section(bb, b0, pi0, p[3], dom, pimean);
            -6.0 * v * f * (g - tt)
        } else if omg <= om[1] {
            let omg3 = omg - om[2];
            let om23 = om[1] - om[2];
            let emdl = e[2] + (e[1] - e[2]) * omg3 / om23;
            let hmdl = h[2] + (h[1] - h[2]) * omg3 / om23;
            let pmdl = p[2] + (p[1] - p[2]) * omg3 / om23;
            let mut dom = omg - om[3];
            let mut dom1 = om[0] - om[3];
            let mut dom2 = om[1] - om[3];
            let mut dom3 = dom;
            let aa = (eps - e[3]) / dom;
            let a0 = [(e[0] - e[3]) / dom1, (e[1] - e[3]) / dom2, (emdl - e[3]) / dom3];
            let bb = (eps - h[3]) / dom;
            let b0 = [(h[0] - h[3]) / dom1, (h[1] - h[3]) / dom2, (hmdl - h[3]) / dom3];
            let pi0 = [(p[0] - p[3]) / dom1, (p[1] - p[3]) / dom2, (pmdl - p[3]) / dom3];
            let f = 1.0 / dom1 / dom2 * (om[1] - omg) / om23;
            let pimean = third(pi0);
            let tt = section(aa, a0, pi0, p[3], dom, pimean);
            let g = section(bb, b0, pi0, p[3], dom, pimean);
            let first = -f * (g - tt);
            dom = om[0] - omg;
            dom2 = om[0] - om[2];
            dom3 = dom1;
            dom1 = dom;
            let aa = -(e[0] - eps) / dom;
            let a0 = [-(e[0] - emdl) / dom1, -(e[0] - e[2]) / dom2, -(e[0] - e[3]) / dom3];
            let bb = -(h[0] - eps) / dom;
            let b0 = [-(h[0] - hmdl) / dom1, -(h[0] - h[2]) / dom2, -(h[0] - h[3]) / dom3];
            let pi0 = [-(p[0] - pmdl) / dom1, -(p[0] - p[2]) / dom2, -(p[0] - p[3]) / dom3];
            let f = 1.0 / dom2 / dom3 * (omg - om[2]) / om23;
            let pimean = third(pi0);
            let tt = section(aa, a0, pi0, p[0], dom, pimean);
            let g = section(bb, b0, pi0, p[0], dom, pimean);
            6.0 * v * (first - f * (g - tt))
        } else if omg <= om[0] {
            let dom = om[0] - omg;
            let (dom1, dom2, dom3) = (om[0] - om[1], om[0] - om[2], om[0] - om[3]);
            let aa = -(e[0] - eps) / dom;
            let a0 = [-(e[0] - e[1]) / dom1, -(e[0] - e[2]) / dom2, -(e[0] - e[3]) / dom3];
            let bb = -(h[0] - eps) / dom;
            let b0 = [-(h[0] - h[1]) / dom1, -(h[0] - h[2]) / dom2, -(h[0] - h[3]) / dom3];
            let pi0 = [-(p[0] - p[1]) / dom1, -(p[0] - p[2]) / dom2, -(p[0] - p[3]) / dom3];
            let f = dom / dom1 / dom2 / dom3;
            let pimean = third(pi0);
            let tt = section(aa, a0, pi0, p[0], dom, pimean);
            let g = section(bb, b0, pi0, p[0], dom, pimean);
            -6.0 * v * f * (g - tt)
        } else {
            0.0
        };
        y[(i - 1) as usize] = value;
    }
    if mn > mx {
        return 0..0;
    }
    (mn - 1) as usize..mx as usize
}

/// The derivative of a symmetric tensor with respect to the position of an atom, `T[a][b][c] = dε_ab/du_c`,
/// from its changes: `measured` holds displacements `u` of the atom with the change `D` of the tensor they made
/// (both Cartesian), `rotations` the rotations (Cartesian) of the operations that leave the site of the atom in
/// place. With `Σ_c T_abc u_c = D_ab`, the displacement `R u` makes the change `R D Rᵀ` for each of them; `T` is
/// the least-squares solution of all these equations.
///
/// # Errors
/// If the displacements and their images do not span the three directions.
pub fn derivative_by_position(measured: &[([f64; 3], M3)], rotations: &[M3]) -> Result<[M3; 3]> {
    let identity = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let rotations = if rotations.is_empty() {
        &[identity][..]
    } else {
        rotations
    };
    let mut uu = [[0.0; 3]; 3];
    let mut du = [[[0.0; 3]; 3]; 3];
    for (u, d) in measured {
        for r in rotations {
            let ru: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| r[i][j] * u[j]).sum());
            let rd: M3 = std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    (0..3)
                        .flat_map(|k| (0..3).map(move |l| (k, l)))
                        .map(|(k, l)| r[i][k] * d[k][l] * r[j][l])
                        .sum()
                })
            });
            for j in 0..3 {
                for i in 0..3 {
                    uu[i][j] += ru[i] * ru[j];
                }
                for (a, row) in du.iter_mut().enumerate() {
                    for (b, sums) in row.iter_mut().enumerate() {
                        sums[j] += rd[a][b] * ru[j];
                    }
                }
            }
        }
    }
    let scale = (uu[0][0] + uu[1][1] + uu[2][2]) / 3.0;
    if scale <= 0.0 {
        return Err(Error::Invalid("no displacement of the atom".into()));
    }
    let s: M3 = std::array::from_fn(|i| std::array::from_fn(|j| uu[i][j] / scale));
    let det = s[0][0] * (s[1][1] * s[2][2] - s[1][2] * s[2][1]) - s[0][1] * (s[1][0] * s[2][2] - s[1][2] * s[2][0])
        + s[0][2] * (s[1][0] * s[2][1] - s[1][1] * s[2][0]);
    if det.abs() < 1e-8 {
        return Err(Error::Invalid(
            "the displacements of an atom and their images do not span the three directions".into(),
        ));
    }
    let c = |a: usize, b: usize, c: usize, d: usize| s[a][b] * s[c][d] - s[a][d] * s[c][b];
    let inverse: M3 = [
        [c(1, 1, 2, 2), c(0, 2, 2, 1), c(0, 1, 1, 2)],
        [c(1, 2, 2, 0), c(0, 0, 2, 2), c(0, 2, 1, 0)],
        [c(1, 0, 2, 1), c(0, 1, 2, 0), c(0, 0, 1, 1)],
    ]
    .map(|row| row.map(|x| x / det / scale));
    Ok(std::array::from_fn(|a| {
        std::array::from_fn(|b| std::array::from_fn(|j| (0..3).map(|k| du[a][b][k] * inverse[k][j]).sum()))
    }))
}

/// What `joint` makes: the imaginary part of the dielectric function on the energy mesh.
#[derive(Debug, Clone, PartialEq)]
pub struct Joint {
    /// Heads of the columns: `Im_eps_xx` and so on.
    pub heads: Vec<String>,
    /// Volume of the cell, bohr³.
    pub volume: f64,
    /// Unit of the energies.
    pub unit: Unit,
    /// The energies.
    pub energies: Vec<f64>,
    /// Per column the values on the mesh.
    pub columns: Vec<Vec<f64>>,
    /// Bands that were used: first, last, and the last lower band of a pair.
    pub bands: (usize, usize, usize),
    /// Sum of the weights of the lowest band over the k-points: 2 without spin polarization, 1 for one spin.
    pub weight_sum: f64,
}

/// The head of a column of `case.joint` for a column of `case.symmat`, and whether its sign is turned (the
/// imaginary parts of the products, which make the real parts of the off-diagonal elements).
fn column_head(head: &str) -> Result<(String, bool)> {
    let real = head.starts_with("Re");
    let pair = head.get(4..8).unwrap_or("");
    let name = match pair {
        "x><x" => "xx",
        "y><y" => "yy",
        "z><z" => "zz",
        "x><y" => "xy",
        "x><z" => "xz",
        "y><z" => "yz",
        _ => return Err(Error::Invalid(format!("case.symmat: the column '{head}' is not known"))),
    };
    let diagonal = matches!(name, "xx" | "yy" | "zz");
    Ok(if real || diagonal {
        (format!("Im_eps_{name}"), false)
    } else {
        (format!("Re_eps_{name}"), true)
    })
}

/// `joint` with switch 4.
///
/// # Errors
/// If the files do not belong together.
pub fn joint(
    input: &JointInput,
    products: &Products,
    occupation: &Occupation,
    tetrahedra: &Tetrahedra,
    volume: f64,
) -> Result<Joint> {
    let points = occupation.states.len();
    if products.points.len() != points {
        return Err(Error::Invalid(format!(
            "case.symmat has {} k-points, case.weight has {points}: run optic and lapw2 -fermi for the same k-points",
            products.points.len()
        )));
    }
    let columns = input.columns.min(products.heads.len());
    let heads: Vec<(String, bool)> = products.heads[..columns]
        .iter()
        .map(|h| column_head(h))
        .collect::<Result<_>>()?;
    // the last lower band: not above what any k-point has matrix elements for
    let mut lower_last = input.lower_last;
    for (_, nemax, _) in &products.points {
        lower_last = lower_last.min(nemax.saturating_sub(1));
    }
    // energies and occupations: the weight of the lowest band of a k-point is its share of the zone
    let most = occupation.states.iter().map(Vec::len).max().unwrap_or(0);
    let last = input.last.min(most);
    lower_last = lower_last.min(last.saturating_sub(1));
    if input.first > last {
        return Err(Error::Invalid(format!(
            "case.injoint asks for the bands from {}, the k-points have at most {most}",
            input.first
        )));
    }
    let mut weight_sum = 0.0;
    let mut energy = vec![vec![0.0; last]; points];
    let mut filled = vec![vec![0.0; last]; points];
    for (k, states) in occupation.states.iter().enumerate() {
        let Some(&(_, lowest)) = states.first() else { continue };
        let share = if lowest > 1.0e-15 {
            weight_sum += lowest;
            lowest
        } else {
            1.0
        };
        for (n, &(e, w)) in states.iter().take(last).enumerate() {
            energy[k][n] = e;
            filled[k][n] = w / share;
        }
    }
    let mesh = Mesh {
        emin: input.emin,
        emax: input.emax,
        step: input.step,
        points: input.points(),
    };
    let mut density = vec![vec![0.0; mesh.points]; columns];
    let mut partial = vec![0.0; mesh.points];
    for &(multiplicity, corners) in &tetrahedra.list {
        let v = f64::from(multiplicity) * tetrahedra.volume;
        for lower in input.first..=lower_last {
            'pairs: for upper in lower + 1..=last {
                let (mut d, mut d1) = ([0.0; 4], [0.0; 4]);
                let mut f = vec![[0.0; 4]; columns];
                for (corner, &k) in corners.iter().enumerate() {
                    let (low, high) = (energy[k][lower - 1], energy[k][upper - 1]);
                    // as in the original: an energy of exactly zero stands for a band that the k-point lacks
                    if low == 0.0 || high == 0.0 {
                        continue 'pairs;
                    }
                    let (nemin, nemax, rows) = &products.points[k];
                    if lower < *nemin || upper > *nemax {
                        continue 'pairs;
                    }
                    let (a, b) = (lower - nemin + 1, upper - nemin + 1);
                    let index = ((2 * (nemax - nemin + 1) - a) * (a - 1)) / 2 + b;
                    let Some(row) = rows.get(index - 1) else {
                        continue 'pairs;
                    };
                    let occupied = filled[k][lower - 1] * (filled[k][lower - 1] - filled[k][upper - 1]);
                    for (column, values) in f.iter_mut().enumerate() {
                        let element = row[column];
                        values[corner] = if element.abs() < 1.0e-20 { 0.0 } else { element } * occupied;
                    }
                    d[corner] = high;
                    d1[corner] = low;
                }
                let occupied: f64 = corners
                    .iter()
                    .map(|&k| filled[k][lower - 1] * (filled[k][lower - 1] - filled[k][upper - 1]))
                    .sum();
                if occupied.abs() <= 1.0e-10 {
                    continue;
                }
                if (occupied - 4.0).abs() < 1.0e-10 {
                    let transitions: [f64; 4] = std::array::from_fn(|i| d[i] - d1[i]);
                    noculc(mesh, transitions, &f, v, &mut density);
                } else {
                    for (column, values) in f.iter().enumerate() {
                        let reached = opt0(mesh, d1, d, *values, v, occupation.fermi, &mut partial);
                        for (total, part) in density[column][reached.clone()].iter_mut().zip(&partial[reached]) {
                            *total += part;
                        }
                    }
                }
            }
        }
    }
    let ec = input.unit.from_rydberg();
    let factor = weight_sum / 2.0 * ec * ec * 64.0 * PI * PI / volume;
    let energies: Vec<f64> = (0..mesh.points)
        .map(|j| (input.emin + j as f64 * input.step) * ec)
        .collect();
    for (column, (_, turned)) in density.iter_mut().zip(&heads) {
        // the first point of the mesh is left as it is, as in the original
        for j in 1..mesh.points {
            let value = factor * column[j] / (energies[j] * energies[j]);
            column[j] = if *turned { -value } else { value };
        }
    }
    Ok(Joint {
        heads: heads.into_iter().map(|h| h.0).collect(),
        volume,
        unit: input.unit,
        energies,
        columns: density,
        bands: (input.first, last, lower_last),
        weight_sum,
    })
}

/// `eps2` of `drude.f`: the imaginary part of the Drude term for a squared plasma frequency, a damping and an
/// energy, all in one unit. Where the original has no value it puts 999.999.
fn drude_imaginary(plasma2: f64, damping: f64, w: f64) -> f64 {
    let h = w * (w * w + damping * damping);
    if h > f64::from(1.0e-9_f32) {
        damping * plasma2 / h
    } else {
        f64::from(999.999_f32)
    }
}

/// `eps1` of `drude.f`: the real part of the Drude dielectric function, `1 - ω_p² / (ω² + γ²)`.
fn drude_real(plasma2: f64, damping: f64, w: f64) -> f64 {
    1.0 - plasma2 / (w * w + damping * damping)
}

/// What `joint` makes with switch 6 or 7: the plasma frequency from the electrons at the Fermi energy.
#[derive(Debug, Clone, PartialEq)]
pub struct Intraband {
    /// The diagonal components that were asked for: `xx`, `yy`, `zz`.
    pub components: Vec<String>,
    /// Unit of the energies.
    pub unit: Unit,
    /// Volume of the cell, bohr³.
    pub volume: f64,
    /// Energies of the small mesh around the Fermi energy, relative to it.
    pub energies: Vec<f64>,
    /// Per component the weighted density of states on that mesh (`charge_xx` of the original's output).
    pub charges: Vec<Vec<f64>>,
    /// Per band that reaches the Fermi energy: its number and its share at the Fermi energy per component.
    pub bands: Vec<(usize, Vec<f64>)>,
    /// Per component the squared plasma frequency, in the unit squared. Those of two spins add up.
    pub plasma2: Vec<f64>,
    /// Sum of the weights of the lowest band over the k-points.
    pub weight_sum: f64,
}

/// How many steps of the mesh `joint` looks to either side of the Fermi energy (`npl`).
const AROUND_FERMI: usize = 10;

/// `joint` with switch 6 or 7: `ω_p,aa² = (16π/Ω) · 2 Σw · Σ_n ∫ |p_a,nn|² δ(ε_n − ε_F)` by the tetrahedron
/// method, with the products of `case.mat_diag`. Only the diagonal components among the columns are used.
///
/// # Errors
/// If the files do not belong together or no diagonal component is among the columns.
pub fn intraband(
    input: &JointInput,
    diagonal: &Products,
    occupation: &Occupation,
    tetrahedra: &Tetrahedra,
    volume: f64,
) -> Result<Intraband> {
    let points = occupation.states.len();
    if diagonal.points.len() != points {
        return Err(Error::Invalid(format!(
            "case.mat_diag has {} k-points, case.weight has {points}: run optic and lapw2 -fermi for the same \
             k-points",
            diagonal.points.len()
        )));
    }
    let columns = input.columns.min(diagonal.heads.len());
    let mut used = Vec::new();
    for (column, head) in diagonal.heads[..columns].iter().enumerate() {
        let name = match head.get(4..8).unwrap_or("") {
            "x><x" => "xx",
            "y><y" => "yy",
            "z><z" => "zz",
            _ => continue,
        };
        used.push((column, name.to_string()));
    }
    if used.is_empty() {
        return Err(Error::Invalid(
            "case.mat_diag: the plasma frequency needs a diagonal component (Re <x><x>, <y><y> or <z><z>) among \
             the columns"
                .into(),
        ));
    }
    let most = occupation.states.iter().map(Vec::len).max().unwrap_or(0);
    let last = input.last.min(most);
    if input.first > last {
        return Err(Error::Invalid(format!(
            "case.injoint asks for the bands from {}, the k-points have at most {most}",
            input.first
        )));
    }
    let mut weight_sum = 0.0;
    for states in &occupation.states {
        if let Some(&(_, lowest)) = states.first() {
            if lowest > 1.0e-15 {
                weight_sum += lowest;
            }
        }
    }
    // the mesh of the original: ten steps to either side of the Fermi energy, counted as it counts them
    let emin = occupation.fermi - AROUND_FERMI as f64 * input.step;
    let emax = occupation.fermi + AROUND_FERMI as f64 * input.step;
    let mesh = Mesh {
        emin,
        emax,
        step: input.step,
        points: 1 + ((emax - emin) / input.step) as usize,
    };
    if mesh.points <= AROUND_FERMI {
        return Err(Error::Invalid(
            "case.injoint: the step of the energy mesh is too small".into(),
        ));
    }
    let bands = last + 1 - input.first;
    let mut density = vec![vec![vec![0.0; mesh.points]; columns]; bands];
    for &(multiplicity, corners) in &tetrahedra.list {
        let v = f64::from(multiplicity) * tetrahedra.volume;
        'bands: for band in input.first..=last {
            let mut d = [0.0; 4];
            let mut f = vec![[0.0; 4]; columns];
            for (corner, &k) in corners.iter().enumerate() {
                let Some(&(energy, _)) = occupation.states[k].get(band - 1) else {
                    continue 'bands;
                };
                // as in the original: an energy of exactly zero stands for a band that the k-point lacks
                if energy == 0.0 {
                    continue 'bands;
                }
                let (nemin, nemax, rows) = &diagonal.points[k];
                if band < *nemin || band > *nemax {
                    continue 'bands;
                }
                let Some(row) = rows.get(band - nemin) else {
                    continue 'bands;
                };
                for (column, values) in f.iter_mut().enumerate() {
                    let element = row[column];
                    values[corner] = if element.abs() < 1.0e-20 { 0.0 } else { element };
                }
                d[corner] = energy;
            }
            noculc(mesh, d, &f, v, &mut density[band - input.first]);
        }
    }
    let ec = input.unit.from_rydberg();
    let share = weight_sum * 2.0;
    let factor = 16.0 * PI / volume * ec * ec;
    let total = |column: usize, j: usize| -> f64 { density.iter().map(|band| band[column][j]).sum() };
    Ok(Intraband {
        components: used.iter().map(|u| u.1.clone()).collect(),
        unit: input.unit,
        volume,
        energies: (0..mesh.points)
            .map(|j| (emin + j as f64 * input.step) * ec - occupation.fermi * ec)
            .collect(),
        charges: used
            .iter()
            .map(|u| (0..mesh.points).map(|j| share * total(u.0, j)).collect())
            .collect(),
        bands: density
            .iter()
            .enumerate()
            .filter(|(_, band)| band[0][AROUND_FERMI] > 1.0e-10)
            .map(|(n, band)| {
                (
                    input.first + n,
                    used.iter().map(|u| share * band[u.0][AROUND_FERMI]).collect(),
                )
            })
            .collect(),
        plasma2: used
            .iter()
            .map(|u| factor * (share * total(u.0, AROUND_FERMI)))
            .collect(),
        weight_sum,
    })
}

impl Intraband {
    /// The plasma frequencies, in the unit of the output; zero where the square is not positive.
    pub fn plasma(&self) -> Vec<f64> {
        self.plasma2.iter().map(|p| p.max(0.0).sqrt()).collect()
    }

    /// What the original prints into `case.outputjoint`: the damping, the weighted density of states around the
    /// Fermi energy, the bands one by one if asked for, and the plasma frequencies.
    pub fn output(&self, damping: &[f64], by_band: bool, one_spin: bool) -> String {
        let unit = self.unit.label();
        let line = |values: &[f64]| -> String { values.iter().map(|v| format!("{v:12.4}")).collect() };
        let mut out = String::from("\n   Lifetime broadening: \n\n      ");
        for c in &self.components {
            let _ = write!(out, "gamma_{c}    ");
        }
        out.truncate(out.trim_end().len());
        let _ = write!(out, "  {unit}\n\n {}\n\n   Energy{unit}     ", line(damping));
        for c in &self.components {
            let _ = write!(out, "charge_{c}          ");
        }
        out.truncate(out.trim_end().len());
        out.push_str("\n\n");
        for (j, e) in self.energies.iter().enumerate() {
            let _ = write!(out, "{e:13.5}");
            for column in &self.charges {
                let _ = write!(out, " {}", exponential(column[j], 18, 8, 'E'));
            }
            out.push('\n');
        }
        if by_band {
            out.push_str("\n\n   BAND ANALYSIS (contributions at Fermi energy): \n\n");
            for (band, values) in &self.bands {
                let _ = write!(out, "   BAND:{band:5}");
                for v in values {
                    let _ = write!(out, " {}", exponential(*v, 18, 8, 'E'));
                }
                out.push('\n');
            }
        }
        out.push_str("\n\n   Plasma frequencies: \n");
        if one_spin {
            out.push_str(
                "\n   !!! WARNING: spinpolarized case without SO:\nw_pl = sqrt( w_pl(up-spin)**2 + w_pl(dn-spin)**2 )!!!\n",
            );
        }
        out.push_str("\n     ");
        for c in &self.components {
            let _ = write!(out, "  w_p_{c}    ");
        }
        out.truncate(out.trim_end().len());
        let _ = writeln!(out, "  {unit}\n\n {}", line(&self.plasma()));
        out
    }

    /// The energies of the Drude curves: the mesh of `case.injoint` from its second point.
    fn drude_mesh(&self, input: &JointInput) -> Vec<f64> {
        let ec = self.unit.from_rydberg();
        (1..input.points())
            .map(|j| (input.emin + j as f64 * input.step) * ec)
            .collect()
    }

    /// The text of `case.joint` with switch 6 or 7: imaginary and real part of the Drude dielectric function
    /// of every component, for the damping given.
    pub fn joint_file(&self, input: &JointInput, damping: &[f64]) -> String {
        let mut names: Vec<String> = self.components.iter().map(|c| format!("Im(eps){c}")).collect();
        names.extend(self.components.iter().map(|c| format!("Re(eps){c}")));
        let mut out = format!("#  Energy{}   ", self.unit.label());
        for (i, name) in names.iter().enumerate() {
            // the format of the original holds three heads and starts a new line for the fourth
            if i > 0 && i % 3 == 0 {
                out.truncate(out.trim_end().len());
                out.push('\n');
            }
            let _ = write!(out, "{name}      ");
        }
        out.truncate(out.trim_end().len());
        out.push_str("\n#\n");
        for w in self.drude_mesh(input) {
            let _ = write!(out, "{w:13.6}");
            for (p, g) in self.plasma2.iter().zip(damping) {
                let _ = write!(out, " {}", exponential(drude_imaginary(*p, *g, w), 14, 6, 'E'));
            }
            for (p, g) in self.plasma2.iter().zip(damping) {
                let _ = write!(out, " {}", exponential(drude_real(*p, *g, w), 14, 6, 'E'));
            }
            out.push('\n');
        }
        out
    }

    /// The text of `case.sigma_intra`: the optical conductivity of the Drude term in 1/(Ω cm) and its loss
    /// function. With `as_original` in eV the conductivity carries the factor of the original, which is too
    /// large by the square of the Rydberg in eV.
    pub fn sigma_file(&self, input: &JointInput, damping: &[f64], as_original: bool) -> String {
        let mut out = String::from("      Energy      ");
        for c in &self.components {
            let _ = write!(out, "sigma_{c}       ");
        }
        for c in &self.components {
            let _ = write!(out, "eloss_{c}       ");
        }
        out.truncate(out.trim_end().len());
        let _ = writeln!(out, "\n     {}     [(Ohm cm)-1]", self.unit.label());
        // sigma = ε0 ω_p² γ / (ħ (ω² + γ²)): 134.59 per eV
        let ec = self.unit.from_rydberg();
        let per_ev = 134.59;
        let factor = if as_original {
            per_ev * rydberg_of_joint() * ec
        } else {
            per_ev * rydberg_of_joint() / ec
        };
        for w in self.drude_mesh(input) {
            let _ = write!(out, "{w:13.6}");
            for (p, g) in self.plasma2.iter().zip(damping) {
                let sigma = factor * (g * p / (w * w + g * g));
                let _ = write!(out, " {}", exponential(sigma, 14, 6, 'E'));
            }
            for (p, g) in self.plasma2.iter().zip(damping) {
                let (re, im) = (drude_real(*p, *g, w), drude_imaginary(*p, *g, w));
                let _ = write!(out, " {}", exponential(im / (im * im + re * re), 14, 6, 'E'));
            }
            out.push('\n');
        }
        out
    }
}

impl Joint {
    /// The text of `case.joint`.
    pub fn file(&self) -> String {
        let mut out = format!("#{}{:30}Vol = {:18.10}\n", self.heads.len(), "", self.volume);
        let _ = write!(out, "#  Energy{}     ", self.unit.label());
        for (i, head) in self.heads.iter().enumerate() {
            let _ = write!(
                out,
                "{head:9}{}",
                if i + 1 < self.heads.len() { "          " } else { "" }
            );
        }
        out.truncate(out.trim_end().len());
        out.push_str("\n#\n");
        for (j, e) in self.energies.iter().enumerate() {
            let _ = write!(out, "{e:13.5}");
            for column in &self.columns {
                let _ = write!(out, " {}", exponential(column[j], 18, 8, 'E'));
            }
            out.push('\n');
        }
        out
    }

    /// Reads `case.joint`.
    ///
    /// # Errors
    /// If the file does not have the form `joint` writes with switch 4.
    pub fn read(text: &str) -> Result<Self> {
        let bad = |what: &str| Error::Invalid(format!("case.joint: {what}"));
        let mut lines = text.lines();
        let first = lines.next().ok_or_else(|| bad("the file is empty"))?;
        let (Some(count), Some(volume)) = (
            first.get(1..2).and_then(|t| t.parse::<usize>().ok()),
            first.get(38..).and_then(wienx_core::fortran::read_real),
        ) else {
            return Err(bad("the first line does not hold the number of columns and the volume"));
        };
        let second = lines.next().ok_or_else(|| bad("the heads are missing"))?;
        let unit = match second.get(10..15) {
            Some(" [eV]") => Unit::Ev,
            Some(" [Ry]") => Unit::Ry,
            _ => return Err(bad("no valid unit of the energy: it was not made with switch 4")),
        };
        let heads: Vec<String> = (0..count)
            .map(|i| second.get(20 + 19 * i..29 + 19 * i).unwrap_or("").to_string())
            .collect();
        if heads
            .iter()
            .any(|h| !(h.starts_with("Im_eps_") || h.starts_with("Re_eps_")))
        {
            return Err(bad("the heads of the columns cannot be read"));
        }
        lines.next();
        let (mut energies, mut columns) = (Vec::new(), vec![Vec::new(); count]);
        for line in lines {
            let values: Vec<f64> = line
                .split_whitespace()
                .map_while(wienx_core::fortran::read_real)
                .collect();
            if values.len() < count + 1 {
                if line.trim().is_empty() {
                    continue;
                }
                return Err(bad(&format!("the line '{line}' cannot be read")));
            }
            energies.push(values[0]);
            for (column, value) in columns.iter_mut().zip(&values[1..]) {
                column.push(*value);
            }
        }
        if energies.len() < 5 {
            return Err(bad("fewer than five energies"));
        }
        Ok(Self {
            heads,
            volume,
            unit,
            energies,
            columns,
            bands: (0, 0, 0),
            weight_sum: 0.0,
        })
    }
}

/// What `case.inkram` says.
#[derive(Debug, Clone, PartialEq)]
pub struct KramInput {
    /// Lorentzian broadening in the unit of `case.joint`; zero for none.
    pub broadening: f64,
    /// Shift of the imaginary part to higher energies (scissors operator), same unit.
    pub shift: f64,
    /// The Drude term of a metal, if it is added.
    pub intraband: Option<Drude>,
}

/// The Drude term that `kram` adds: `ε(ω) = 1 − ω_p² / (ω² + iωγ)` without the one.
#[derive(Debug, Clone, PartialEq)]
pub struct Drude {
    /// Plasma frequency of every column, in the unit of `case.joint`.
    pub plasma: Vec<f64>,
    /// Damping of every column, same unit.
    pub damping: Vec<f64>,
    /// As `kram` of WIEN2k 24.1: with broadening its absorption coefficient is that of the transitions between
    /// the bands alone, although every other curve has the Drude term. For comparisons.
    pub as_original: bool,
}

impl KramInput {
    /// Reads `case.inkram`.
    ///
    /// # Errors
    /// If a line cannot be read.
    pub fn read(text: &str) -> Result<Self> {
        let bad = |what: &str| Error::Invalid(format!("case.inkram: {what}"));
        let mut lines = text.lines();
        let mut number = |what: &str| -> Result<f64> {
            lines
                .next()
                .and_then(|l| l.split_whitespace().next())
                .and_then(|w| w.replace(['d', 'D'], "e").parse::<f64>().ok())
                .ok_or_else(|| bad(&format!("{what} cannot be read")))
        };
        let broadening = number("the broadening")?;
        let shift = number("the energy shift")?;
        let add = number("the switch of the intraband contributions")? as i64 == 1;
        if broadening < 0.0 {
            return Err(bad("the broadening is not negative"));
        }
        let intraband = if add {
            let mut row = |what: &str| -> Result<Vec<f64>> {
                let values: Vec<f64> = lines
                    .next()
                    .map(|l| {
                        l.split_whitespace()
                            .map_while(|w| w.replace(['d', 'D'], "e").parse::<f64>().ok())
                            .collect()
                    })
                    .unwrap_or_default();
                if values.is_empty() || values.iter().any(|v| *v < 0.0) {
                    return Err(bad(&format!(
                        "{what} cannot be read: one number that is not negative per column"
                    )));
                }
                Ok(values)
            };
            let plasma = row("the plasma frequencies (line 4)")?;
            let damping = row("the damping of the Drude terms (line 5)")?;
            Some(Drude {
                plasma,
                damping,
                as_original: false,
            })
        } else {
            None
        };
        Ok(Self {
            broadening,
            shift,
            intraband,
        })
    }
}

/// `green`: the principal value of `Σ de(e') / (e - e')` with the singularity at mesh point `ising` (from one).
fn green(de: &[f64], xe: &[f64], grid: f64, ising: usize) -> f64 {
    let ngrid = de.len() as i64;
    let gridb3 = grid / 3.0;
    let ising = ising as i64;
    let es = xe[(ising - 1) as usize];
    // the original reads the element before the column for the second point of the mesh: nothing is there
    let at = |i: i64| if i < 1 { 0.0 } else { de[(i - 1) as usize] };
    let x = |i: i64| xe[(i - 1) as usize];
    let mut fer = 0.0;
    let (il, ir) = (ising - 1, ngrid - ising);
    let imax = il.max(ir);
    let mut inc = 2;
    while inc <= imax {
        let (mut add1, mut add2, mut add3) = (0.0, 0.0, 0.0);
        let (incl, incr) = (ising - inc, ising + inc);
        if inc <= 2 {
            // across the singularity: -4h d'(e) from a quadratic expansion
            let (dl1, dl2, dr1, dr2) = (at(incl), at(incl + 1), at(incr), at(incr - 1));
            add1 = -(dl1 - dr1 + 8.0 * (dr2 - dl2)) / 3.0;
        } else {
            if incl >= 1 {
                let dl1 = at(incl) / (es - x(incl));
                let dl2 = at(incl + 1) / (es - x(incl + 1));
                let dl3 = at(incl + 2) / (es - x(incl + 2));
                add2 = gridb3 * (dl1 + 4.0 * dl2 + dl3);
            }
            if incr <= ngrid {
                let dr1 = at(incr) / (es - x(incr));
                let dr2 = at(incr - 1) / (es - x(incr - 1));
                let dr3 = at(incr - 2) / (es - x(incr - 2));
                add3 = gridb3 * (dr1 + 4.0 * dr2 + dr3);
            }
        }
        fer += add1 + add2 + add3;
        inc += 2;
    }
    fer
}

/// `green_reg`: the same sum with the singularity `es` outside the mesh.
fn green_regular(de: &[f64], xe: &[f64], grid: f64, es: f64) -> f64 {
    let gridb3 = grid / 3.0;
    let mut fer = 0.0;
    let mut incl = 0;
    while incl + 2 < de.len() {
        let dl1 = de[incl] / (es - xe[incl]);
        let dl2 = de[incl + 1] / (es - xe[incl + 1]);
        let dl3 = de[incl + 2] / (es - xe[incl + 2]);
        fer += gridb3 * (dl1 + 4.0 * dl2 + dl3);
        incl += 2;
    }
    fer
}

/// The complex dielectric function and what follows from it, on every second point of the mesh of `case.joint`.
#[derive(Debug, Clone, PartialEq)]
pub struct Spectra {
    /// The two letters of every column: `xx` and so on.
    pub components: Vec<String>,
    /// Unit of the energies.
    pub unit: Unit,
    /// Broadening that was used (it is raised to the step of the mesh if it is smaller and not zero).
    pub broadening: f64,
    /// The shift that was applied.
    pub shift: f64,
    /// The energies.
    pub energies: Vec<f64>,
    /// Per column the dielectric function.
    pub epsilon: Vec<Vec<Complex64>>,
    /// Per column and energy the three sum rules of `kram` up to that energy: `∫ σ dω`, `∫ L ω dω` (both as
    /// numbers of electrons) and `∫ L / ω dω` (which tends to π/2).
    pub sum_rules: Vec<Vec<[f64; 3]>>,
    /// Volume of the cell, bohr³.
    pub volume: f64,
    /// The Drude term that is part of `epsilon` and of the sum rules, if one was added.
    pub intraband: Option<Drude>,
    /// Only with `Drude::as_original` and broadening: the dielectric function without the Drude term, which
    /// the absorption coefficient of the original is made from.
    between_bands: Option<Vec<Vec<Complex64>>>,
}

// constants of kram.f
// kram's own value of pi, which its files are made with
#[allow(clippy::approx_constant)]
const KRAM_PI: f64 = 3.141_592_654;
const PLANCK: f64 = 6.6262e-34;
const EPS0: f64 = 8.854e-12;
const LIGHT: f64 = 2.997_925e8;
const EV_J: f64 = 1.602_177e-19;

/// `kram`: the Kramers-Kronig transform of the columns of `case.joint`.
///
/// # Errors
/// If the mesh is too short, or a Drude term does not have a plasma frequency and a damping for every column.
pub fn kram(input: KramInput, joint: &Joint) -> Result<Spectra> {
    if let Some(drude) = &input.intraband {
        let columns = joint.heads.len();
        if drude.plasma.len() < columns || drude.damping.len() < columns {
            return Err(Error::Invalid(format!(
                "case.inkram: the Drude term needs a plasma frequency and a damping for each of the {columns} \
                 columns of case.joint (zero for a column without one)"
            )));
        }
    }
    let negrid = joint.energies.len();
    if negrid < 6 {
        return Err(Error::Invalid("case.joint: fewer than six energies".into()));
    }
    let xe = &joint.energies;
    let mut gamma = input.broadening;
    let real_columns = joint.heads.iter().any(|h| h.starts_with("Re"));
    if real_columns && gamma < 1.0e-15 {
        // the transform from a real to an imaginary part exists only with broadening
        gamma = 0.01;
    }
    let mut egrid = xe[1] - xe[0];
    if gamma < egrid && gamma > 1.0e-10 {
        gamma = egrid;
    }
    // the scissors operator: the columns are moved to higher energies by whole steps of the mesh
    let mut ffx = joint.columns.clone();
    if input.shift.abs() > 0.0 {
        let start = xe.iter().position(|e| *e >= input.shift).unwrap_or(negrid);
        for column in &mut ffx {
            for i in (start..negrid).rev() {
                column[i] = column[i - start];
            }
            for value in column.iter_mut().take(start) {
                *value = 0.0;
            }
        }
    }
    egrid = xe[1] - xe[0];
    let ec = match joint.unit {
        Unit::Ev => RYDBERG_EV,
        Unit::Ry => 1.0,
    };
    let sumfac = 8.0 * KRAM_PI * KRAM_PI / joint.volume * ec * ec;
    // every second point, from the second to the last but two (i = 2, 4, ... negrid - 2 counted from one)
    let chosen: Vec<usize> = (2..=negrid - 2).step_by(2).map(|i| i - 1).collect();
    let mut epsilon = Vec::new();
    let mut sum_rules = Vec::new();
    let mut between_bands = Vec::new();
    for (number, (head, column)) in joint.heads.iter().zip(&ffx).enumerate() {
        let name = head.get(7..9).unwrap_or("");
        let diagonal = if matches!(name, "xx" | "yy" | "zz") { 1.0 } else { 0.0 };
        let mut values = Vec::with_capacity(chosen.len());
        if gamma < 1.0e-15 {
            for &i in &chosen {
                let fer1 = green(column, xe, egrid, i + 1);
                let fer2 = green_regular(column, xe, egrid, -xe[i]);
                values.push(Complex64::new(diagonal - 1.0 / KRAM_PI * (fer1 + fer2), column[i]));
            }
        } else {
            let dx = (xe[2] - xe[0]).abs();
            let ab6 = dx / 6.0;
            let gamma2 = gamma * gamma;
            let real = head.starts_with("Re");
            for &i in &chosen {
                let x = xe[i];
                let (mut transformed, mut smoothed) = (0.0, 0.0);
                let mut j = 0;
                while j + 2 < negrid {
                    let (mut y, mut z) = ([0.0; 3], [0.0; 3]);
                    for l in 0..3 {
                        let (xm, xp) = (xe[j + l] - x, xe[j + l] + x);
                        let kernel = if real {
                            xm / (gamma2 + xm * xm) - xp / (gamma2 + xp * xp)
                        } else {
                            xm / (gamma2 + xm * xm) + xp / (gamma2 + xp * xp)
                        };
                        y[l] = column[j + l] * kernel;
                        z[l] = column[j + l] * (1.0 / (gamma2 + (x - xe[j + l]).powi(2)));
                    }
                    transformed += ab6 * (y[0] + 4.0 * y[1] + y[2]);
                    smoothed += z[0] + 4.0 * z[1] + z[2];
                    j += 2;
                }
                let smoothed = gamma * ab6 * smoothed / KRAM_PI;
                values.push(if real {
                    // LOSMO2 and LOSMO: the column is a real part
                    Complex64::new(smoothed, -transformed / KRAM_PI)
                } else {
                    // LOSMO1 and LOSMO: the column is an imaginary part
                    Complex64::new(diagonal + transformed / KRAM_PI, smoothed)
                });
            }
        }
        if let Some(drude) = &input.intraband {
            if drude.as_original && gamma >= 1.0e-15 {
                between_bands.push(values.clone());
            }
            let (plasma2, damping) = (drude.plasma[number].powi(2), drude.damping[number]);
            for (&i, e) in chosen.iter().zip(values.iter_mut()) {
                let real = drude_real(plasma2, damping, xe[i]) - 1.0;
                let imaginary = drude_imaginary(plasma2, damping, xe[i]);
                *e = Complex64::new(e.re + real, e.im + imaginary);
            }
        }
        let mut sums = [0.0; 3];
        let mut running = Vec::with_capacity(values.len());
        for (&i, e) in chosen.iter().zip(&values) {
            let loss = e.im / e.norm_sqr();
            sums[0] += e.im * xe[i] * 2.0 * egrid / sumfac;
            sums[1] += loss * xe[i] * 2.0 * egrid / sumfac;
            sums[2] += loss / xe[i] * 2.0 * egrid;
            running.push(sums);
        }
        epsilon.push(values);
        sum_rules.push(running);
    }
    Ok(Spectra {
        components: joint
            .heads
            .iter()
            .map(|h| h.get(7..9).unwrap_or("").to_string())
            .collect(),
        unit: joint.unit,
        broadening: gamma,
        shift: input.shift,
        energies: chosen.iter().map(|&i| xe[i]).collect(),
        epsilon,
        sum_rules,
        volume: joint.volume,
        between_bands: (!between_bands.is_empty()).then_some(between_bands),
        intraband: input.intraband,
    })
}

/// The static dielectric constant of the electrons from a column of `case.joint` that is the imaginary part of
/// a diagonal element: one more than `static_part`.
///
/// # Errors
/// If the mesh does not start at zero.
pub fn static_limit(joint: &Joint, column: usize) -> Result<f64> {
    Ok(1.0 + static_part(joint, column)?)
}

/// What the transitions of a column of `case.joint` that is an imaginary part add to the real part at zero
/// frequency: `(2/π) ∫ Im ε(ω) / ω dω` by Simpson's rule on the mesh, the Kramers-Kronig relation without
/// broadening. The first point of the mesh must be the energy zero, where the integrand vanishes.
///
/// # Errors
/// If the mesh does not start at zero.
pub fn static_part(joint: &Joint, column: usize) -> Result<f64> {
    let xe = &joint.energies;
    if xe[0].abs() > 1e-12 {
        return Err(Error::Invalid(
            "case.joint: the energy mesh does not start at zero".into(),
        ));
    }
    let values = &joint.columns[column];
    let h = xe[1] - xe[0];
    let integrand = |i: usize| if i == 0 { 0.0 } else { values[i] / xe[i] };
    let mut sum = 0.0;
    let mut j = 0;
    while j + 2 < xe.len() {
        sum += h / 3.0 * (integrand(j) + 4.0 * integrand(j + 1) + integrand(j + 2));
        j += 2;
    }
    Ok(2.0 / PI * sum)
}

/// The number of electrons that the transitions of a column of `case.joint` (an imaginary part of a diagonal
/// element) account for: `Ω / (8π²) ∫ ω Im ε(ω) dω` with energies in Ry, the sum rule that tends to the
/// number of valence electrons as the transitions to all empty bands are taken.
pub fn electrons_of_sum_rule(joint: &Joint, column: usize) -> f64 {
    let xe = &joint.energies;
    let to_rydberg = 1.0 / joint.unit.from_rydberg();
    let values = &joint.columns[column];
    let h = (xe[1] - xe[0]) * to_rydberg;
    let integrand = |i: usize| values[i] * xe[i] * to_rydberg;
    let mut sum = 0.0;
    let mut j = 0;
    while j + 2 < xe.len() {
        sum += h / 3.0 * (integrand(j) + 4.0 * integrand(j + 1) + integrand(j + 2));
        j += 2;
    }
    joint.volume / (8.0 * PI * PI) * sum
}

impl Spectra {
    fn head(&self) -> String {
        let unit = &self.unit.label()[1..];
        let mut out = format!(
            "#{:80}\n# Lorentzian broadening with gamma= {:8.6} {unit}\n# Im(epsilon) shifted by {:8.4} {unit:>6}\n",
            "", self.broadening, self.shift
        );
        match &self.intraband {
            None => out.push_str("# No intraband contributions added\n#\n"),
            Some(drude) => {
                let row = |values: &[f64]| -> String {
                    values[..self.components.len()]
                        .iter()
                        .map(|v| format!("{v:8.3}"))
                        .collect()
                };
                let _ = writeln!(out, "# Intraband contributions added: w_p={}", row(&drude.plasma));
                let _ = writeln!(out, "#                              Gamma={}", row(&drude.damping));
            }
        }
        out
    }

    fn rows(&self, values: impl Fn(usize, usize) -> Vec<f64>) -> String {
        let mut out = String::new();
        for (i, e) in self.energies.iter().enumerate() {
            let _ = write!(out, "{e:11.6}");
            for v in values(i, self.components.len()) {
                out.push_str(&exponential(v, 14, 6, 'E'));
            }
            out.push('\n');
        }
        out
    }

    /// The text of `case.epsilon`.
    pub fn epsilon_file(&self) -> String {
        let unit = &self.unit.label()[1..];
        let mut out = self.head();
        let _ = write!(out, "# Energy{unit} ");
        for c in &self.components {
            let _ = write!(out, "Re_eps_{c}     Im_eps_{c}     ");
        }
        out.truncate(out.trim_end().len());
        out.push_str("\n#\n");
        out + &self.rows(|i, n| {
            (0..n)
                .flat_map(|j| [self.epsilon[j][i].re, self.epsilon[j][i].im])
                .collect()
        })
    }

    /// The optical conductivity in 10¹⁵/s (`case.sigmak`).
    pub fn sigma_file(&self) -> String {
        let unit = &self.unit.label()[1..];
        let mut out = self.head();
        out.push_str("# optical conductivity sigma in [10^15 / sec]\n#\n");
        let _ = write!(out, "# Energy{unit} ");
        for c in &self.components {
            let _ = write!(out, "Re_sigma_{c}   Im_sigma_{c}   ");
        }
        out.truncate(out.trim_end().len());
        out.push_str("\n#\n");
        out + &self.rows(|i, n| {
            (0..n)
                .flat_map(|j| {
                    let s = self.sigma(j, i);
                    [s.re, s.im]
                })
                .collect()
        })
    }

    fn to_ev(&self) -> f64 {
        match self.unit {
            Unit::Ev => 1.0,
            Unit::Ry => RYDBERG_EV,
        }
    }

    fn sigma(&self, column: usize, i: usize) -> Complex64 {
        let sigf = EV_J / PLANCK / 2.0 * 1.0e-15;
        Complex64::new(0.0, -1.0) * (self.to_ev() * sigf) * self.epsilon[column][i] * self.energies[i]
    }

    /// The real part of the optical conductivity of a column at an energy of the list, in 1/(Ω cm).
    pub fn conductivity(&self, column: usize, i: usize) -> f64 {
        let hbar = PLANCK / 2.0 / KRAM_PI;
        let sigf = EV_J / PLANCK / 2.0 * 1.0e-15;
        let sigf1 = EV_J / hbar * EPS0 * 1.0e-2;
        self.sigma(column, i).re * sigf1 / sigf
    }

    /// The absorption coefficient, in 10⁴/cm.
    pub fn absorption(&self, column: usize, i: usize) -> f64 {
        let hbar = PLANCK / 2.0 / KRAM_PI;
        let absf = 1.0e-6 * 2.0f64.sqrt() * EV_J / hbar / LIGHT * self.to_ev();
        let e = match &self.between_bands {
            Some(without) => without[column][i],
            None => self.epsilon[column][i],
        };
        absf * self.energies[i] * (-e.re + e.norm()).sqrt()
    }

    /// The loss function `-Im(1/ε)`.
    pub fn loss(&self, column: usize, i: usize) -> f64 {
        let e = self.epsilon[column][i];
        e.im / e.norm_sqr()
    }

    /// Refractive index and extinction coefficient.
    pub fn refraction(&self, column: usize, i: usize) -> (f64, f64) {
        refraction(self.epsilon[column][i])
    }

    /// The reflectivity at normal incidence.
    pub fn reflectivity(&self, column: usize, i: usize) -> f64 {
        let (n, k) = refraction(self.epsilon[column][i]);
        ((n - 1.0).powi(2) + k * k) / ((n + 1.0).powi(2) + k * k)
    }

    /// The optical conductivity in 1/(Ω cm) and the absorption coefficient in 10⁴/cm (`case.absorp`).
    pub fn absorption_file(&self) -> String {
        let unit = &self.unit.label()[1..];
        let mut out = self.head();
        out.push_str("# optical conductivity sigma in [1 / (Ohm cm)]       absorption in [10^4 / cm)]\n#\n");
        let _ = write!(out, "# Energy{unit} ");
        for c in &self.components {
            let _ = write!(out, "Re_sigma_{c}   ");
        }
        for c in &self.components {
            let _ = write!(out, "  absorp_{c}   ");
        }
        out.truncate(out.trim_end().len());
        out.push_str("\n#\n");
        out + &self.rows(|i, n| {
            let mut row: Vec<f64> = (0..n).map(|j| self.conductivity(j, i)).collect();
            row.extend((0..n).map(|j| self.absorption(j, i)));
            row
        })
    }

    fn one_per_column(&self, name: &str, value: impl Fn(Complex64) -> f64) -> String {
        let unit = &self.unit.label()[1..];
        let mut out = self.head();
        let _ = write!(out, "# Energy{unit} ");
        for c in &self.components {
            let _ = write!(out, "{name:>9}{c}   ");
        }
        out.truncate(out.trim_end().len());
        out.push_str("\n#\n");
        out + &self.rows(|i, n| (0..n).map(|j| value(self.epsilon[j][i])).collect())
    }

    /// The sum rules up to every energy (`case.sumrules`).
    pub fn sum_rules_file(&self) -> String {
        let mut out = String::new();
        for (i, e) in self.energies.iter().enumerate() {
            let _ = write!(out, "{e:13.6}  ");
            for column in &self.sum_rules {
                let _ = write!(out, "{:9.4}{:9.4}{:9.4}  ", column[i][0], column[i][1], column[i][2]);
            }
            // the format of the original ends in blanks, which it does not write
            out.truncate(out.trim_end().len());
            out.push('\n');
        }
        out
    }

    /// The loss function `-Im(1/ε)` (`case.eloss`).
    pub fn loss_file(&self) -> String {
        self.one_per_column("eloss_", |e| e.im / e.norm_sqr())
    }

    /// The reflectivity at normal incidence (`case.reflectivity`).
    pub fn reflectivity_file(&self) -> String {
        self.one_per_column("reflect_", |e| {
            let (n, k) = refraction(e);
            ((n - 1.0).powi(2) + k * k) / ((n + 1.0).powi(2) + k * k)
        })
    }

    /// The refractive index and the extinction coefficient (`case.refraction`).
    pub fn refraction_file(&self) -> String {
        let unit = &self.unit.label()[1..];
        let mut out = self.head();
        let _ = write!(out, "# Energy{unit} ");
        for c in &self.components {
            let _ = write!(out, " ref_ind_{c}   ");
        }
        for c in &self.components {
            let _ = write!(out, " extinct_{c}   ");
        }
        out.truncate(out.trim_end().len());
        out.push_str("\n#\n");
        out + &self.rows(|i, n| {
            let mut row: Vec<f64> = (0..n).map(|j| refraction(self.epsilon[j][i]).0).collect();
            row.extend((0..n).map(|j| refraction(self.epsilon[j][i]).1));
            row
        })
    }
}

/// Refractive index and extinction coefficient of a dielectric function.
fn refraction(e: Complex64) -> (f64, f64) {
    let size = e.norm();
    ((0.5 * (size + e.re)).sqrt(), (0.5 * (size - e.re)).sqrt())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_derivative_of_a_tensor_by_the_position_of_an_atom() {
        // a site with the rotations of the group 3m about z: one displacement and its images span all directions
        let (c, s) = (-0.5, 0.75f64.sqrt());
        let third = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
        let twice = [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]];
        let mirror = [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let times = |a: &M3, b: &M3| -> M3 {
            std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
        };
        let one = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let group = [
            one,
            third,
            twice,
            mirror,
            times(&mirror, &third),
            times(&mirror, &twice),
        ];
        // a tensor of the third rank with that symmetry: the average of an arbitrary one over the group
        let arbitrary =
            |a: usize, b: usize, c: usize| ((a + 1) * (b + 1)) as f64 + 0.3 * c as f64 - 0.7 * (a * b * c) as f64;
        let mut t = [[[0.0; 3]; 3]; 3];
        for r in &group {
            for (i, j, k) in (0..27).map(|n| (n / 9, n / 3 % 3, n % 3)) {
                for (a, b, c) in (0..27).map(|n| (n / 9, n / 3 % 3, n % 3)) {
                    t[i][j][k] += r[i][a] * r[j][b] * r[k][c] * arbitrary(a.min(b), a.max(b), c) / 6.0;
                }
            }
        }
        let u = [0.011, 0.004, -0.007];
        let d: M3 = std::array::from_fn(|a| std::array::from_fn(|b| (0..3).map(|c| t[a][b][c] * u[c]).sum()));
        let found = derivative_by_position(&[(u, d)], &group).unwrap();
        for (i, j, k) in (0..27).map(|n| (n / 9, n / 3 % 3, n % 3)) {
            assert!((found[i][j][k] - t[i][j][k]).abs() < 1e-12, "{i}{j}{k}");
        }
        // one direction alone does not give the tensor
        assert!(derivative_by_position(&[(u, d)], &[]).is_err());
    }

    const INJOINT: &str = "    1  9999 9999              : LOWER,UPPER and (optional) UPPER-VAL BANDINDEX\n   0.0000    0.00100   1.0000 : EMIN DE EMAX FOR ENERGYGRID IN ryd\neV                            : output units  eV / ryd  / cm-1\n     4                        : SWITCH\n     2                        : NUMBER OF COLUMNS\n   0.1  0.1  0.3              : BROADENING\n";

    #[test]
    fn the_input_of_the_template_is_read() {
        let input = JointInput::read(INJOINT).unwrap();
        assert_eq!((input.first, input.last, input.lower_last), (1, 9999, 9999));
        assert_eq!(input.points(), 1001);
        assert_eq!(input.unit, Unit::Ev);
        assert_eq!(input.columns, 2);
        let without = JointInput::read(&INJOINT.replace("9999 9999 ", "9999 :    ")).unwrap();
        assert_eq!(without.lower_last, 9998);
        assert!(JointInput::read(&INJOINT.replace("     4   ", "     5   ")).is_err());
        assert_eq!(input.intraband, None);
        // the plasma frequency: the damping of every column on the line after, and the bands one by one with 7
        let drude = JointInput::read(&INJOINT.replace("     4   ", "     6   ")).unwrap();
        assert_eq!(drude.intraband, Some((vec![0.1, 0.1], false)));
        let by_band = JointInput::read(&INJOINT.replace("     4   ", "     7   ")).unwrap();
        assert_eq!(by_band.intraband, Some((vec![0.1, 0.1], true)));
        assert!(JointInput::read(
            &INJOINT
                .replace("     4   ", "     6   ")
                .replace("0.1  0.1  0.3", "0.1          ")
        )
        .is_err());
        assert!(JointInput::read(&INJOINT.replace("eV  ", "cm-1")).is_err());
        assert_eq!(JointInput::read(&INJOINT.replace("eV ", "ryd")).unwrap().unit, Unit::Ry);
        let kram = KramInput::read("  0.1    Gamma\n  0.0    energy shift\n  0      add intraband\n").unwrap();
        assert_eq!((kram.broadening, kram.shift), (0.1, 0.0));
        assert_eq!(kram.intraband, None);
        let with = KramInput::read("0.1\n0.0\n1\n12.6 12.0\n0.2 0.1\n")
            .unwrap()
            .intraband
            .unwrap();
        assert_eq!(
            (with.plasma, with.damping, with.as_original),
            (vec![12.6, 12.0], vec![0.2, 0.1], false)
        );
        assert!(KramInput::read("0.1\n0.0\n1\n12.6\n").is_err());
    }

    /// A tetrahedron with constant matrix element integrates to its volume times the element: the density of
    /// transitions of one tetrahedron holds as many states as its share of the zone.
    #[test]
    fn a_full_tetrahedron_keeps_its_weight() {
        let mesh = Mesh {
            emin: 0.0,
            emax: 1.0,
            step: 0.0005,
            points: 2001,
        };
        for d in [
            [0.2, 0.35, 0.5, 0.8],
            [0.8, 0.2, 0.5, 0.35],
            [0.3, 0.3, 0.6, 0.7],
            [0.25, 0.4, 0.4, 0.4],
        ] {
            let mut density = vec![vec![0.0; mesh.points]; 2];
            noculc(mesh, d, &[[1.0; 4], [2.0, 2.0, 2.0, 2.0]], 0.01, &mut density);
            let sum: f64 = density[0].iter().sum::<f64>() * mesh.step;
            // a step of the density costs half a step of the mesh times its height
            assert!((sum - 0.01).abs() < 1e-4, "{d:?}: {sum}");
            let twice: f64 = density[1].iter().sum::<f64>() * mesh.step;
            assert!((twice - 0.02).abs() < 2e-4);
        }
        // linear matrix elements: the integral is the volume times their mean over the corners
        let mut density = vec![vec![0.0; mesh.points]];
        noculc(mesh, [0.2, 0.35, 0.5, 0.8], &[[1.0, 2.0, 4.0, 7.0]], 0.01, &mut density);
        let sum: f64 = density[0].iter().sum::<f64>() * mesh.step;
        assert!((sum - 0.01 * 3.5).abs() < 1e-4, "{sum}");
    }

    /// Where the Fermi energy lies above the lower and below the upper band at all corners, the formulas for
    /// a cut tetrahedron give what those for a full one give.
    #[test]
    fn a_cut_tetrahedron_tends_to_a_full_one() {
        let mesh = Mesh {
            emin: 0.0,
            emax: 1.0,
            step: 0.0005,
            points: 2001,
        };
        let (low, high) = ([-0.3, -0.25, -0.2, -0.1], [0.1, 0.2, 0.35, 0.5]);
        let p = [1.0, 2.0, 4.0, 7.0];
        let mut cut = vec![0.0; mesh.points];
        opt0(mesh, low, high, p, 0.01, 0.0, &mut cut);
        let mut full = vec![vec![0.0; mesh.points]];
        let d: [f64; 4] = std::array::from_fn(|i| high[i] - low[i]);
        noculc(mesh, d, &[p], 0.01, &mut full);
        let (a, b): (f64, f64) = (
            cut.iter().sum::<f64>() * mesh.step,
            full[0].iter().sum::<f64>() * mesh.step,
        );
        assert!((a - b).abs() < 2e-4 * b, "{a} {b}");
        // a Fermi energy below both bands: no transitions
        let mut none = vec![0.0; mesh.points];
        opt0(mesh, low, high, p, -1.0, 0.0, &mut none);
        opt0(mesh, low, high, p, 0.01, -1.0, &mut none);
        assert!(none.iter().all(|v| v.abs() < 1e-12));
    }

    fn lorentz_oscillator(points: usize, step: f64) -> Joint {
        // Im ε of an oscillator at 4 with strength 30 and damping 0.5
        let energies: Vec<f64> = (0..points).map(|i| i as f64 * step).collect();
        let column = energies
            .iter()
            .map(|w| 30.0 * 0.5 * w / ((16.0 - w * w).powi(2) + 0.25 * w * w))
            .collect();
        Joint {
            heads: vec!["Im_eps_xx".into()],
            volume: 300.0,
            unit: Unit::Ev,
            energies,
            columns: vec![column],
            bands: (1, 2, 1),
            weight_sum: 2.0,
        }
    }

    /// The Drude term of `kram` is the one of the formula, in the dielectric function and in what follows from it.
    #[test]
    fn the_drude_term_is_added_to_every_curve() {
        let joint = lorentz_oscillator(4001, 0.005);
        let input = |intraband: Option<Drude>| KramInput {
            broadening: 0.05,
            shift: 0.0,
            intraband,
        };
        let drude = |as_original: bool| Drude {
            plasma: vec![7.0],
            damping: vec![0.1],
            as_original,
        };
        let between = kram(input(None), &joint).unwrap();
        let all = kram(input(Some(drude(false))), &joint).unwrap();
        let as_original = kram(input(Some(drude(true))), &joint).unwrap();
        for (i, w) in all.energies.iter().enumerate().step_by(31) {
            // eps = 1 - wp² / (w² + i w g): real part 1 - wp²/(w² + g²), imaginary wp² g / (w (w² + g²))
            let (re, im) = (-49.0 / (w * w + 0.01), 49.0 * 0.1 / (w * (w * w + 0.01)));
            let (e, plain) = (all.epsilon[0][i], between.epsilon[0][i]);
            assert!((e.re - plain.re - re).abs() < 1e-9 * re.abs().max(1.0), "{w}");
            assert!((e.im - plain.im - im).abs() < 1e-9 * im.abs().max(1.0), "{w}");
            // the conductivity of the term alone tends to 134.5 wp² / g 1/(Ohm cm) at low energy
            assert_eq!(as_original.epsilon[0][i], e);
            // the absorption coefficient of the original is that of the transitions between the bands
            assert_eq!(as_original.absorption(0, i), between.absorption(0, i));
            assert!(all.absorption(0, i) > between.absorption(0, i));
            assert_eq!(as_original.reflectivity(0, i), all.reflectivity(0, i));
        }
        let low = all.conductivity(0, 0) - between.conductivity(0, 0);
        let w = all.energies[0];
        let exact = 134.5 * 49.0 * 0.1 / (w * w + 0.01);
        assert!((low / exact - 1.0).abs() < 2e-3, "{low} {exact}");
        // a metal reflects at low energy
        assert!(all.reflectivity(0, 0) > 0.95 && between.reflectivity(0, 0) < 0.5);
        assert!(all.epsilon_file().contains(
            "# Intraband contributions added: w_p=   7.000\n#                              Gamma=   0.100\n"
        ));
        // one plasma frequency for every column
        let short = Drude {
            plasma: vec![],
            damping: vec![],
            as_original: false,
        };
        assert!(kram(input(Some(short)), &joint).is_err());
        // where the original has no value it writes 999.999
        assert_eq!(drude_imaginary(1.0, 0.0, 0.0), f64::from(999.999_f32));
        assert_eq!(drude_real(4.0, 0.0, 2.0), 0.0);
    }

    /// The transform of the imaginary part of a damped oscillator is its real part.
    #[test]
    fn the_real_part_of_an_oscillator_is_found() {
        let joint = lorentz_oscillator(40001, 0.005);
        let spectra = kram(
            KramInput {
                broadening: 0.0,
                shift: 0.0,
                intraband: None,
            },
            &joint,
        )
        .unwrap();
        for (w, e) in spectra.energies.iter().zip(&spectra.epsilon[0]).step_by(97) {
            if *w > 20.0 {
                break;
            }
            let exact = 1.0 + 30.0 * (16.0 - w * w) / ((16.0 - w * w).powi(2) + 0.25 * w * w);
            assert!((e.re - exact).abs() < 2e-3, "{w}: {} {exact}", e.re);
        }
        let limit = static_limit(&joint, 0).unwrap();
        assert!((limit - (1.0 + 30.0 / 16.0)).abs() < 1e-3, "{limit}");
        // ∫ ω Im ε dω of the oscillator is π/2 times its strength: Ω/(8π²) of that, in Ry²
        let electrons = electrons_of_sum_rule(&joint, 0);
        let exact = 300.0 / (8.0 * PI * PI) * PI / 2.0 * 30.0 / rydberg_of_joint().powi(2);
        assert!((electrons - exact).abs() < 2e-3 * exact, "{electrons} {exact}");
        assert!((spectra.epsilon[0][0].re - limit).abs() < 1e-3);
        // with a broadening far below the width of the line nearly the same comes out
        let broadened = kram(
            KramInput {
                broadening: 0.01,
                shift: 0.0,
                intraband: None,
            },
            &joint,
        )
        .unwrap();
        assert!((broadened.epsilon[0][0].re - limit).abs() < 5e-3);
        assert!((broadened.epsilon[0][399].re - spectra.epsilon[0][399].re).abs() < 0.05);
    }

    #[test]
    fn full_and_empty_bands_make_an_insulator() {
        let point = |weights: [f64; 4]| -> Vec<(f64, f64)> { [-0.5, 0.1, 0.4, 0.9].into_iter().zip(weights).collect() };
        let insulator = Occupation {
            fermi: 0.2,
            states: vec![point([0.5, 0.5, 0.0, 0.0]), point([1.5, 1.5, 0.0, 0.0])],
        };
        let (bands, gap) = insulator.insulating().unwrap();
        assert_eq!(bands, 2);
        assert!((gap - 0.3).abs() < 1e-12);
        let metal = Occupation {
            fermi: 0.2,
            states: vec![point([0.5, 0.5, 0.0, 0.0]), point([1.5, 1.2, 0.3, 0.0])],
        };
        assert!(metal.insulating().is_none());
        let uneven = Occupation {
            fermi: 0.2,
            states: vec![point([0.5, 0.5, 0.0, 0.0]), point([1.5, 1.5, 1.5, 0.0])],
        };
        assert!(uneven.insulating().is_none());
    }

    #[test]
    fn the_file_of_joint_is_read_back() {
        let joint = lorentz_oscillator(11, 0.5);
        let text = joint.file();
        assert!(text.starts_with("#1                              Vol =     300.0000000000\n#  Energy  [eV]     Im_eps_xx\n#\n      0.00000     0.00000000E+00\n"));
        let back = Joint::read(&text).unwrap();
        assert_eq!(back.heads, joint.heads);
        assert_eq!(back.unit, Unit::Ev);
        assert_eq!(back.energies.len(), 11);
        assert!((back.columns[0][8] - joint.columns[0][8]).abs() < 1e-8 * joint.columns[0][8]);
    }

    #[test]
    fn the_scissors_operator_moves_the_column() {
        let joint = lorentz_oscillator(4001, 0.005);
        let plain = kram(
            KramInput {
                broadening: 0.0,
                shift: 0.0,
                intraband: None,
            },
            &joint,
        )
        .unwrap();
        let moved = kram(
            KramInput {
                broadening: 0.0,
                shift: 1.0,
                intraband: None,
            },
            &joint,
        )
        .unwrap();
        // 1.0 is 200 steps: the imaginary part at 5.005 is that at 4.005 before
        let at = |s: &Spectra, w: f64| s.epsilon[0][s.energies.iter().position(|e| (e - w).abs() < 1e-9).unwrap()].im;
        assert!((at(&moved, 5.005) - at(&plain, 4.005)).abs() < 1e-12);
        assert!(at(&moved, 0.505).abs() < 1e-15);
    }
}
