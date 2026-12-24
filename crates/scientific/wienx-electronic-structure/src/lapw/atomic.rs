//! The part of `lapw1` that depends on the atoms only (`ATPAR`, `ABC`, `CBCOMB`): linearization energies, radial
//! functions at the sphere boundaries, local-orbital coefficients, and the radial integrals and Gaunt
//! coefficients of the non-spherical potential.

use super::gaunt::atom_gaunt;
use super::input::{local_orbital_slots, Input};
use super::radial::{integral, outwin, Radial, Weights};
use super::select::{select, Sphere};
use super::{LMAX, LOMAX};
use num_complex::Complex64;
use std::fmt::Write as _;
use wienx_core::fortran::{exponential, fixed_or_stars};
use wienx_core::radial_file::Component;
use wienx_core::{Error, Result};
use wienx_potential::System;

/// Half of the energy difference of the numerical energy derivative, Hartree (`DELE`).
const DELE: f64 = 2.0e-3;

/// A radial function added to the basis for one angular momentum: a local orbital, or the `lo` of APW+lo.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Local {
    /// Its energy, Ry.
    pub energy: f64,
    /// True if it is the second energy derivative at the energy of the first function (`HDLO`).
    pub second_derivative: bool,
    /// Value at the sphere boundary (`PLO`); zero for the `lo` of APW+lo, which uses the energy derivative.
    pub value: f64,
    /// Radial derivative there (`DPLO`).
    pub slope: f64,
    /// Overlap with the first radial function of this `l` (`PI12LO`).
    pub with_u: f64,
    /// Overlap with its energy derivative (`PE12LO`).
    pub with_udot: f64,
    /// Coefficients of `u`, its energy derivative and this function in the orbital (`ALO`, `BLO`, `CLO`).
    pub coefficients: [f64; 3],
}

/// One non-vanishing combination of angular momenta in the non-spherical Hamiltonian (`LQNS`, `GFAC`).
#[derive(Debug, Clone, PartialEq)]
pub struct Term {
    /// Angular momentum of the left function.
    pub l0: usize,
    /// Angular momentum of the harmonic of the potential.
    pub ll: usize,
    /// Angular momentum of the right function.
    pub lp: usize,
    /// Index of the harmonic in [`Nonspherical::lm`].
    pub lm: usize,
    /// Magnetic quantum number of the left function.
    pub m: i32,
    /// Magnetic quantum number of the right function.
    pub mp: i32,
    /// Gaunt coefficient with the factor of the lattice harmonic.
    pub gaunt: Complex64,
}

impl Basis {
    /// Leaves the linearization energies as the original has them after it wrote the headers of `case.vector` and
    /// `case.energy` (`INILPW`): there the energies of APW+lo are marked by adding 200 Ry, and the original adds
    /// and subtracts the 200 in place, which changes their last digits (about 1e-14 Ry). The matrices are set up
    /// with the changed values, so this must be called once before them.
    pub fn round_apw_energies(&mut self) {
        for atom in &mut self.atoms {
            for (e, &lapw) in atom.energy.iter_mut().zip(&atom.lapw) {
                if !lapw {
                    *e += 200.0;
                    *e -= 200.0;
                }
            }
        }
    }
}

/// Radial integrals of the non-spherical potential of one atom.
#[derive(Debug, Clone, PartialEq)]
pub struct Nonspherical {
    /// Number of harmonics in the file (`LMMAX`), before those with `l > 2 LNSMAX` are dropped.
    pub in_file: usize,
    /// The harmonics kept.
    pub lm: Vec<(i32, i32)>,
    /// Combinations with a non-zero Gaunt coefficient.
    pub terms: Vec<Term>,
    /// Number of sets of radial integrals computed (`ICOUNT`).
    pub count: usize,
    size: usize,
    slots: usize,
    /// `<u|V|u>`, `<udot|V|udot>`, `<u|V|udot>`.
    vns: [Vec<f64>; 3],
    /// `<lo|V|u>`, `<lo|V|udot>`.
    lo: [Vec<f64>; 2],
    /// `<lo|V|lo'>`.
    lolo: Vec<f64>,
}

impl Nonspherical {
    fn at(&self, l0: usize, lm: usize, lp: usize) -> usize {
        (l0 * self.lm.len() + lm) * self.size + lp
    }

    /// `<u_l0|V_lm|u_lp>` for `kind` 0, `<udot|V|udot>` for 1, `<u|V|udot>` for 2 (`VNS1`, `VNS2`, `VNS3`).
    pub fn integral(&self, kind: usize, l0: usize, lm: usize, lp: usize) -> f64 {
        self.vns[kind][self.at(l0, lm, lp)]
    }

    /// `<lo|V_lm|u_lp>` for `kind` 0 and `<lo|V|udot>` for 1, with the local function `jlo` of `l0`
    /// (`VNS1LO`, `VNS2LO`).
    pub fn local(&self, kind: usize, l0: usize, lm: usize, lp: usize, jlo: usize) -> f64 {
        self.lo[kind][self.at(l0, lm, lp) * self.slots + jlo]
    }

    /// `<lo|V_lm|lo'>` with the local functions `jlo` of `l0` and `klo` of `lp` (`VNS3LO`).
    pub fn local_local(&self, l0: usize, lm: usize, lp: usize, jlo: usize, klo: usize) -> f64 {
        self.lolo[(self.at(l0, lm, lp) * self.slots + jlo) * self.slots + klo]
    }
}

/// Everything `lapw1` needs to know about the inside of one sphere.
#[derive(Debug, Clone, PartialEq)]
pub struct AtomBasis {
    /// Linearization energy for each `l` below [`LMAX`], Ry (`E`).
    pub energy: Vec<f64>,
    /// For each `l`: true for LAPW, false for APW+lo.
    pub lapw: Vec<bool>,
    /// For each `l` up to [`LOMAX`]: true if there is a local orbital besides the `lo` of APW+lo (`LOOR`).
    pub local_orbital: Vec<bool>,
    /// Value of `u_l` at the sphere boundary for each `l` of the wave functions (`P`).
    pub u: Vec<f64>,
    /// Its radial derivative (`DP`).
    pub du: Vec<f64>,
    /// Value of the energy derivative (`PE`).
    pub udot: Vec<f64>,
    /// Radial derivative of the energy derivative (`DPE`).
    pub dudot: Vec<f64>,
    /// Norm of the energy derivative (`PEI`).
    pub norm: Vec<f64>,
    /// Number of nodes of the functions at the energy below, at and above the linearization energy.
    pub nodes: Vec<[i32; 3]>,
    /// The additional radial functions of each `l` up to [`LOMAX`] (`ilo` of them).
    pub local: Vec<Vec<Local>>,
    /// Energies of the additional functions as the vector file lists them, `[l][slot]`, with the markers 999 for
    /// an unused LAPW slot and 997 for an unused APW slot (`ELO`).
    pub local_energy: Vec<Vec<f64>>,
    /// Overlaps between the additional functions of each `l`, `[l][j][k]` (`PILOLO`).
    pub local_overlap: Vec<Vec<Vec<f64>>>,
    /// Radial integrals of the non-spherical potential, if there is one.
    pub nonspherical: Option<Nonspherical>,
}

/// Result for all atoms.
#[derive(Debug, Clone, PartialEq)]
pub struct Basis {
    /// Number of angular momenta of the wave functions inside the spheres (`NT`).
    pub angular: usize,
    /// Largest angular momentum in the non-spherical matrix elements (`LNSMAX`).
    pub lnsmax: usize,
    /// Number of slots for additional radial functions per `l` (`nloat`).
    pub slots: usize,
    /// Atoms.
    pub atoms: Vec<AtomBasis>,
    /// Number of local orbitals in the cell (`NLO`).
    pub local_orbitals: usize,
    /// What the original prints to `case.output1` in this part.
    pub output: String,
    /// What it prints to `case.scf1`.
    pub scf: String,
    /// Width of the column blocks as given in `case.in1` ([`super::input::Input::block`]).
    pub block: i32,
}

/// Large and small component of a radial function.
type Pair = (Vec<f64>, Vec<f64>);

struct Functions {
    a: Vec<f64>,
    b: Vec<f64>,
    ae: Vec<f64>,
    be: Vec<f64>,
}

fn e14(v: f64) -> String {
    exponential(v, 14, 6, 'E')
}

fn scaled(x: &[f64], f: f64) -> Vec<f64> {
    x.iter().map(|v| f * v).collect()
}

/// Combines the radial functions of the harmonics of a cubic site into those of the cubic harmonics (`CBCOMB`).
fn cubic_combination(lm: &[(i32, i32)], v: &mut [Vec<f64>]) -> Result<()> {
    let c = |l: i32, m: i32| -> Result<f64> {
        let f = |x: f64| x.sqrt();
        Ok(match (l, m) {
            (4, 0) => 0.5 * f(7.0 / 3.0),
            (4, 4) => 0.5 * f(5.0 / 3.0),
            (6, 0) => 0.5 * f(0.5),
            (6, 2) => 0.25 * f(11.0),
            (6, 4) => -0.5 * f(7.0 / 2.0),
            (6, 6) => -0.25 * f(5.0),
            (7, 2) => 0.5 * f(13.0 / 6.0),
            (7, 6) => 0.5 * f(11.0 / 6.0),
            (8, 0) => 0.125 * f(33.0),
            (8, 4) => 0.25 * f(7.0 / 3.0),
            (8, 8) => 0.125 * f(65.0 / 3.0),
            (9, 2) => 0.25 * f(3.0),
            (9, 4) => 0.5 * f(17.0 / 6.0),
            (9, 6) => -0.25 * f(13.0),
            (9, 8) => -0.5 * f(7.0 / 6.0),
            (10, 0) => 0.125 * f(65.0 / 6.0),
            (10, 2) => 0.125 * f(247.0 / 6.0),
            (10, 4) => -0.25 * f(11.0 / 2.0),
            (10, 6) => 0.0625 * f(19.0 / 3.0),
            (10, 8) => -0.125 * f(187.0 / 6.0),
            (10, 10) => -0.0625 * f(85.0),
            _ => return Err(wrong()),
        })
    };
    fn wrong() -> Error {
        Error::Invalid("the LM list of the non-spherical potential is not that of a cubic site".into())
    }
    let sqrt2 = 2f64.sqrt();
    let mut i = 0;
    while i < lm.len() {
        let (l, m) = lm[i];
        let sq1 = if m == 0 { 1.0 } else { sqrt2 };
        if (l, m) == (0, 0) {
            i += 1;
        } else if (l, m) == (-3, 2) {
            for x in &mut v[i] {
                *x /= sqrt2;
            }
            i += 1;
        } else if matches!(l, 4 | 6 | -7 | -9) {
            if i + 1 >= lm.len() {
                return Err(wrong());
            }
            let (c1, c2) = (c(l.abs(), m)?, c(l.abs(), m + 4)?);
            for j in 0..v[i].len() {
                v[i][j] = v[i][j] * c1 + v[i + 1][j] * c2;
                v[i + 1][j] = v[i][j] * c2 / sqrt2;
                v[i][j] = v[i][j] * c1 / sq1;
            }
            i += 2;
        } else if matches!(l, 8 | 10) {
            if i + 2 >= lm.len() {
                return Err(wrong());
            }
            let (c1, c2, c3) = (c(l, m)?, c(l, m + 4)?, c(l, m + 8)?);
            for j in 0..v[i].len() {
                v[i][j] = v[i][j] * c1 + v[i + 1][j] * c2 + v[i + 2][j] * c3;
                v[i + 1][j] = v[i][j] * c2 / sqrt2;
                v[i + 2][j] = v[i][j] * c3 / sqrt2;
                v[i][j] = v[i][j] * c1 / sq1;
            }
            i += 3;
        } else {
            return Err(wrong());
        }
    }
    Ok(())
}

/// Computes the atomic part of the basis.
///
/// `spherical` holds `r V` in Ry for each atom (`case.vsp`), `nonspherical` the other harmonics of the potential
/// (`case.vns`) or `None` if that file is empty. `relativistic` is the `RELA` switch of the struct file.
///
/// # Errors
/// If the input does not fit the atoms, an energy search fails, or a limit of the original is exceeded.
pub fn atomic(
    system: &System,
    input: &Input,
    relativistic: bool,
    spherical: &[Vec<f64>],
    nonspherical: Option<&[Vec<Component>]>,
) -> Result<Basis> {
    let nat = system.atoms.len();
    if input.atoms.len() != nat || spherical.len() != nat || nonspherical.is_some_and(|v| v.len() != nat) {
        return Err(Error::Invalid(
            "input and potential do not belong to the atoms of the struct file".into(),
        ));
    }
    if input.lnsmax <= 0 {
        return Err(Error::Invalid("LNSMAX set to 0".into()));
    }
    let lnsmax = input.lnsmax as usize;
    let nslmax = lnsmax + 1;
    let mut nt = LMAX;
    if input.lmax > 0 {
        nt = input.lmax as usize + 1;
    }
    nt = nt.min(LMAX);
    let slots = local_orbital_slots(input);
    let (unused_apw, unused_lapw) = if slots > 3 { (99997.0, 99999.0) } else { (997.0, 999.0) };
    let w = Weights::new(relativistic);
    let fermi = input.fermi;
    let (mut output, mut scf) = (String::new(), String::new());
    let both = |output: &mut String, scf: &mut String, text: &str| {
        output.push_str(text);
        scf.push_str(text);
    };
    let mut atoms = Vec::new();
    let mut local_orbitals = 0;
    // The original keeps these between angular momenta and atoms.
    // The node counts of the last three integrations are printed with every function, also where only one of
    // them is new.
    #[allow(unused_assignments)]
    let (mut nodel, mut nodes, mut nodeu) = (0, 0, 0);
    for (jatom, (atom, given)) in system.atoms.iter().zip(&input.atoms).enumerate() {
        let number = jatom + 1;
        let jri = atom.points;
        let r = atom.mesh();
        let dx = atom.dx;
        if spherical[jatom].len() < jri {
            return Err(Error::Invalid(format!(
                "the spherical potential of atom {number} is shorter than its mesh"
            )));
        }
        let vr: Vec<f64> = spherical[jatom][..jri].iter().map(|v| v / 2.0).collect();
        let sphere = Sphere {
            relativistic,
            v: &vr,
            r: &r,
            dx,
            z: atom.z,
        };
        let mut lapw = vec![true; LMAX];
        let mut ei = given.energy;
        let mut iapw = 0;
        if let Some(kind) = given.kind {
            iapw = kind;
            if (ei - 0.3).abs() < 1e-6 {
                ei = fermi - 0.2;
            }
            if iapw == 1 {
                lapw = vec![false; LMAX];
            }
        }
        let _ = write!(output, "\n   NOT EQUIV ATOM {number:4}   {:<10}\n", atom.name);
        let _ = write!(
            scf,
            "\n          ATOMIC SPHERE DEPENDENT PARAMETERS FOR ATOM  {:<10}\n:e__{number:04}: OVERALL ENERGY PARAMETER IS{}\n          OVERALL BASIS SET ON ATOM IS{}\n",
            atom.name,
            fixed_or_stars(ei, 10, 4),
            if iapw == 1 { "  APW" } else { " LAPW" }
        );
        let mut ilo = [0usize; LOMAX + 1];
        let mut loor = [false; LOMAX + 1];
        let mut elo: Vec<Vec<f64>> = (0..=LOMAX)
            .map(|l| vec![if lapw[l] { unused_lapw } else { unused_apw }; slots])
            .collect();
        let mut second = vec![vec![false; slots]; LOMAX + 1];
        let mut e = vec![ei; LMAX];
        let mut previous: Option<usize> = None;
        for (j, line) in given.lines.iter().enumerate() {
            let l = line.l;
            let (mut ei, mut de, iapw) = (line.energy, line.step, line.kind);
            if de < -1.0e-8 {
                de = -de / 10000.0;
            }
            // The line that follows, if any.
            let (l_next, ei_next, iapw_next) = match given.lines.get(j + 1) {
                Some(next) => (next.l as i64, next.energy, next.kind),
                None => (-1, f64::from(999f32), 3),
            };
            let same_next = l as i64 == l_next;
            let is_default = |x: f64| (x - 0.3).abs() < 1e-6;
            if is_default(ei) && same_next && ei_next < -2.0 {
                ei = fermi - 0.2;
            }
            if is_default(ei) && same_next && ei_next > -2.0 && ei_next < fermi && iapw_next != 2 {
                ei = fermi + 0.2;
            }
            if is_default(ei) && same_next && ei_next > -2.0 && ei_next > fermi && iapw_next != 2 {
                ei = fermi - 0.2;
            }
            if is_default(ei) && previous != Some(l) {
                ei = fermi - 0.2;
            }
            if is_default(ei) && previous == Some(l) {
                ei = fermi + 0.2;
            }
            if iapw == 2 {
                ei = if ilo[l] >= 1 { elo[l][0] } else { e[l] };
            }
            if de > 1.0e-9 && iapw != 2 {
                let found = select(&sphere, l, ei, de, line.search == "STOP", fermi, number)?;
                ei = found.energy;
                let text = format!(
                    ":E{l:1}_{number:04}: E({l:2})={}   E(BOTTOM)={}   E(TOP)={}{:3}{:3}{:6}\n",
                    fixed_or_stars(ei, 10, 4),
                    fixed_or_stars(found.bottom, 9, 3),
                    fixed_or_stars(found.top, 9, 3),
                    found.nodes[0],
                    found.nodes[1],
                    found.calls
                );
                both(&mut output, &mut scf, &text);
            } else {
                let text = format!(":E{l:1}_{number:04}: E({l:2})={}\n", fixed_or_stars(ei, 10, 4));
                both(&mut output, &mut scf, &text);
            }
            if previous == Some(l) {
                ilo[l] += 1;
                if ilo[l] > slots {
                    return Err(Error::Invalid(format!(
                        "too many local orbitals for L = {l} of atom {number}"
                    )));
                }
                elo[l][ilo[l] - 1] = ei;
                local_orbitals += (2 * l + 1) * atom.multiplicity;
                if iapw == 2 {
                    second[l][ilo[l] - 1] = true;
                    both(&mut output, &mut scf, "             LOCAL ORBITAL(SECDER)\n");
                    if lapw[l] {
                        return Err(Error::Invalid(
                            "case.in1: second derivative LO only with APW, not LAPW".into(),
                        ));
                    }
                } else {
                    if ilo[l] > 1 && second[l][ilo[l] - 2] {
                        return Err(Error::Invalid("case.in1: second derivative LO must be last".into()));
                    }
                    both(&mut output, &mut scf, "             LOCAL ORBITAL\n");
                }
                loor[l] = true;
            } else {
                if iapw == 1 {
                    lapw[l] = false;
                    local_orbitals += (2 * l + 1) * atom.multiplicity;
                    both(&mut output, &mut scf, "             APW+lo\n");
                    ilo[l] = 1;
                    elo[l][0] = ei;
                    elo[l][1] = unused_apw;
                } else {
                    both(&mut output, &mut scf, "             LAPW\n");
                    lapw[l] = true;
                }
                e[l] = ei;
            }
            previous = Some(l);
        }
        output.push_str(
            "\n          POTENTIAL PARAMETERS \n           L     U(R)          U'(R)         DU/DE        DU'/DE      NORM-DU/DE\n",
        );
        let delei = 0.25 / DELE;
        let solve = |energy: f64, l: usize| -> (Radial, f64) {
            let u = outwin(relativistic, &vr, &r, dx, energy, l, atom.z);
            let overlap = integral(w, &u.a, &u.b, &u.a, &u.b, &r, dx);
            (u, overlap)
        };
        let (mut p, mut dp, mut pe, mut dpe, mut pei) = (
            vec![0.0; nt],
            vec![0.0; nt],
            vec![0.0; nt],
            vec![0.0; nt],
            vec![0.0; nt],
        );
        let mut node_list = vec![[0; 3]; nt];
        let mut stored: Vec<Functions> = Vec::new();
        for j in 0..nt {
            let l = j;
            let mut trap = true;
            loop {
                let ei = e[j] / 2.0;
                // Energy derivative by finite difference.
                let (low, overlap) = solve(ei - DELE, l);
                let trx = 1.0 / overlap.sqrt();
                let mut ae = scaled(&low.a, trx);
                let mut be = scaled(&low.b, trx);
                let uvb = trx * low.value;
                let duvb = trx * low.slope;
                nodel = low.nodes;
                let (high, overlap) = solve(ei + DELE, l);
                let trx = 1.0 / overlap.sqrt();
                let uve = delei * (trx * high.value - uvb);
                let duve = delei * (trx * high.slope - duvb);
                for m in 0..jri {
                    ae[m] = delei * (trx * high.a[m] - ae[m]);
                    be[m] = delei * (trx * high.b[m] - be[m]);
                }
                nodeu = high.nodes;
                // The function at the energy itself.
                let (mid, overlap) = solve(ei, l);
                let trx = 1.0 / overlap.sqrt();
                nodes = mid.nodes;
                p[j] = trx * mid.value;
                dp[j] = trx * mid.slope;
                let a = scaled(&mid.a, trx);
                let b = scaled(&mid.b, trx);
                // Orthogonalize the energy derivative.
                let cross = integral(w, &a, &b, &ae, &be, &r, dx);
                let tr = -cross;
                if tr < -0.05 {
                    let _ = writeln!(
                        output,
                        "          FOR L={l:2} CORRECTION={} OVERLAP={}",
                        exponential(tr, 14, 5, 'E'),
                        exponential(overlap, 14, 5, 'E')
                    );
                }
                for m in 0..jri {
                    ae[m] += tr * a[m];
                    be[m] += tr * b[m];
                }
                pe[j] = uve + tr * p[j];
                dpe[j] = duve + tr * dp[j];
                pei[j] = integral(w, &ae, &be, &ae, &be, &r, dx);
                if j < nslmax {
                    let f = Functions { a, b, ae, be };
                    if stored.len() > j {
                        stored[j] = f;
                    } else {
                        stored.push(f);
                    }
                }
                if p[j].abs() < 1e-4 && trap {
                    trap = false;
                    // The original subtracts the single-precision constant 0.01.
                    e[j] -= f64::from(0.01f32);
                    let text = format!(
                        ":INFO  : P(J,JATOM) almost zero ({}). Shifted Energy by -0.01 down to {}\n",
                        exponential(p[j], 15, 3, 'E'),
                        fixed_or_stars(e[j], 10, 4)
                    );
                    both(&mut output, &mut scf, &text);
                    continue;
                }
                break;
            }
            node_list[j] = [nodel, nodes, nodeu];
            let _ = writeln!(
                output,
                "          {l:2}{}{}{}{}{}     {nodel:2}{nodes:2}{nodeu:2}",
                e14(p[j]),
                e14(dp[j]),
                e14(pe[j]),
                e14(dpe[j]),
                e14(pei[j])
            );
        }
        // Local orbitals.
        output.push_str(
            "\n          LOCAL ORBITAL POTENTIAL PARAMETERS\n           L     U(R)          U'(R)     NORM U1U2        NORM UE1U2\n",
        );
        let mut local: Vec<Vec<Local>> = (0..=LOMAX).map(|l| vec![Local::default(); ilo[l]]).collect();
        let mut local_functions: Vec<Vec<Option<Pair>>> = (0..=LOMAX).map(|l| vec![None; ilo[l]]).collect();
        let mut overlap_lo: Vec<Vec<Vec<f64>>> = (0..=LOMAX).map(|l| vec![vec![0.0; ilo[l]]; ilo[l]]).collect();
        for l in 0..=LOMAX {
            for (jlo, entry) in local[l].iter_mut().enumerate() {
                entry.energy = elo[l][jlo];
                entry.second_derivative = second[l][jlo];
            }
            if !loor[l] {
                continue;
            }
            for jlo in 0..ilo[l] {
                if !lapw[l] && jlo == 0 {
                    continue;
                }
                let ei = elo[l][jlo] / 2.0;
                let (a, b);
                if second[l][jlo] {
                    // Second energy derivative from five energies.
                    let deles = DELE * 2.0;
                    let (mid, overlap) = solve(ei, l);
                    nodes = mid.nodes;
                    let trx = 1.0 / overlap.sqrt();
                    let mut uv = -30.0 * trx * mid.value;
                    let mut duv = -30.0 * trx * mid.slope;
                    let mut ae = scaled(&mid.a, -30.0 * trx);
                    let mut be = scaled(&mid.b, -30.0 * trx);
                    for (energy, factor, upper) in [
                        (ei - 2.0 * deles, -1.0, false),
                        (ei - deles, 16.0, false),
                        (ei + 2.0 * deles, -1.0, true),
                    ] {
                        let (u, overlap) = solve(energy, l);
                        if !upper {
                            nodel = u.nodes;
                        }
                        let trx = 1.0 / overlap.sqrt();
                        if factor < 0.0 {
                            uv -= trx * u.value;
                            duv -= trx * u.slope;
                            for m in 0..jri {
                                ae[m] -= trx * u.a[m];
                                be[m] -= trx * u.b[m];
                            }
                        } else {
                            uv += 16.0 * trx * u.value;
                            duv += 16.0 * trx * u.slope;
                            for m in 0..jri {
                                ae[m] += 16.0 * trx * u.a[m];
                                be[m] += 16.0 * trx * u.b[m];
                            }
                        }
                    }
                    let (u, overlap) = solve(ei + deles, l);
                    nodeu = u.nodes;
                    let trx = 1.0 / overlap.sqrt();
                    let divisor = 12.0 * 4.0 * deles * deles;
                    local[l][jlo].value = (uv + 16.0 * trx * u.value) / divisor;
                    local[l][jlo].slope = (duv + 16.0 * trx * u.slope) / divisor;
                    a = (0..jri)
                        .map(|m| (ae[m] + 16.0 * trx * u.a[m]) / divisor)
                        .collect::<Vec<f64>>();
                    b = (0..jri)
                        .map(|m| (be[m] + 16.0 * trx * u.b[m]) / divisor)
                        .collect::<Vec<f64>>();
                } else {
                    let (u, overlap) = solve(ei, l);
                    nodes = u.nodes;
                    let trx = 1.0 / overlap.sqrt();
                    local[l][jlo].value = trx * u.value;
                    local[l][jlo].slope = trx * u.slope;
                    a = scaled(&u.a, trx);
                    b = scaled(&u.b, trx);
                }
                if l >= nslmax {
                    return Err(Error::Invalid(format!(
                        "NSLMAX too small: a local orbital with L = {l} of atom {number} needs LNSMAX of at least {l}"
                    )));
                }
                local[l][jlo].with_u = integral(w, &stored[l].a, &stored[l].b, &a, &b, &r, dx);
                local[l][jlo].with_udot = integral(w, &stored[l].ae, &stored[l].be, &a, &b, &r, dx);
                let _ = writeln!(
                    output,
                    "          {l:2}{}{}{}{}     {nodel:2}{nodes:2}{nodeu:2}",
                    e14(local[l][jlo].value),
                    e14(local[l][jlo].slope),
                    e14(local[l][jlo].with_u),
                    e14(local[l][jlo].with_udot)
                );
                local_functions[l][jlo] = Some((a, b));
            }
            for jlo in 0..ilo[l] {
                if !lapw[l] && jlo == 0 {
                    continue;
                }
                for klo in 0..ilo[l] {
                    if !lapw[l] && klo == 0 {
                        continue;
                    }
                    let (Some(f), Some(g)) = (&local_functions[l][jlo], &local_functions[l][klo]) else {
                        continue;
                    };
                    overlap_lo[l][jlo][klo] = integral(w, &f.0, &f.1, &g.0, &g.1, &r, dx);
                    let _ = writeln!(
                        output,
                        "{:5}{:5}{}{}{}",
                        jlo + 1,
                        klo + 1,
                        fixed_or_stars(overlap_lo[l][jlo][klo], 15, 6),
                        fixed_or_stars(elo[l][jlo], 15, 6),
                        fixed_or_stars(elo[l][klo], 15, 6)
                    );
                }
            }
        }
        // Coefficients of the local orbitals (ABC).
        for l in 0..=LOMAX {
            for jlo in 0..ilo[l] {
                if l + 1 > nt {
                    return Err(Error::Invalid(format!(
                        "a local orbital with L = {l} needs wave functions up to that L"
                    )));
                }
                let lo = &local[l][jlo];
                let rmt = atom.rmt;
                let abc = if lapw[l] {
                    let mut xac = lo.value * dpe[l] - lo.slope * pe[l];
                    xac = xac * rmt * rmt;
                    let mut xbc = lo.value * dp[l] - lo.slope * p[l];
                    xbc = -xbc * rmt * rmt;
                    let mut c = xac * (xac + 2.0 * lo.with_u)
                        + xbc * (xbc * pei[l] + 2.0 * lo.with_udot)
                        + overlap_lo[l][jlo][jlo];
                    c = 1.0 / c.sqrt();
                    c = c.min(200.0);
                    [c * xac, c * xbc, c]
                } else if jlo == 0 {
                    let ratio = p[l] / pe[l];
                    let norm = (1.0 + ratio * ratio * pei[l]).sqrt();
                    [1.0 / norm, -p[l] / pe[l] / norm, 0.0]
                } else {
                    let xbc = -p[l] / lo.value;
                    let xac = (1.0 + overlap_lo[l][jlo][jlo] * (xbc * xbc) + 2.0 * xbc * lo.with_u).sqrt();
                    [1.0 / xac, 0.0, xbc / xac]
                };
                local[l][jlo].coefficients = abc;
                let _ = writeln!(
                    output,
                    "LO COEFFICIENT: l,A,B,C  {l:2}     {}{}{}",
                    fixed_or_stars(abc[0], 12, 5),
                    fixed_or_stars(abc[1], 12, 5),
                    fixed_or_stars(abc[2], 12, 5)
                );
            }
        }
        // The non-spherical potential.
        let mut ns = None;
        if let Some(all) = nonspherical {
            let (mut lm, mut vlm): (Vec<(i32, i32)>, Vec<Vec<f64>>) = (Vec::new(), Vec::new());
            for c in &all[jatom] {
                if c.l.unsigned_abs() as usize > lnsmax * 2 {
                    continue;
                }
                if c.values.len() < jri {
                    return Err(Error::Invalid(format!(
                        "a harmonic of the potential of atom {number} is shorter than its mesh"
                    )));
                }
                lm.push((c.l, c.m));
                vlm.push(c.values[..jri].to_vec());
            }
            let mut terms = Vec::new();
            for l0 in 0..=lnsmax as i32 {
                for lp in 0..=lnsmax as i32 {
                    for (lmx, &(lll, m_file)) in lm.iter().enumerate() {
                        let ll = lll.abs();
                        if (l0 + lp + ll) % 2 == 1 || l0 + lp - ll < 0 || l0 - lp + ll < 0 || lp - l0 + ll < 0 {
                            continue;
                        }
                        let mut mm = m_file;
                        loop {
                            for m in -l0..=l0 {
                                for mp in -lp..=lp {
                                    if -m + mm + mp != 0 {
                                        continue;
                                    }
                                    terms.push(Term {
                                        l0: l0 as usize,
                                        ll: ll as usize,
                                        lp: lp as usize,
                                        lm: lmx,
                                        m,
                                        mp,
                                        gaunt: atom_gaunt(l0, lll, lp, m, mm, mp, atom.cubic),
                                    });
                                }
                            }
                            if mm > 0 {
                                mm = -mm;
                            } else {
                                break;
                            }
                        }
                    }
                }
            }
            let _ = writeln!(output, " {:11}  POSSIBLE NONSPHERICAL CONTRIBUTIONS TO H", terms.len());
            if atom.cubic && all[jatom].len() > 1 {
                cubic_combination(&lm, &mut vlm)?;
            }
            let size = nslmax;
            let cells = size * lm.len() * size;
            let mut n = Nonspherical {
                in_file: all[jatom].len(),
                lm,
                terms,
                count: 0,
                size,
                slots,
                vns: [vec![0.0; cells], vec![0.0; cells], vec![0.0; cells]],
                lo: [vec![0.0; cells * slots], vec![0.0; cells * slots]],
                lolo: vec![0.0; cells * slots * slots],
            };
            let mut before = None;
            for q in 0..n.terms.len() {
                let (l0, lp, lm1) = (n.terms[q].l0, n.terms[q].lp, n.terms[q].lm);
                if before == Some((l0, n.terms[q].ll, lp, lm1)) {
                    continue;
                }
                before = Some((l0, n.terms[q].ll, lp, lm1));
                let v = &vlm[lm1];
                let product = |f: &[f64]| -> Vec<f64> { (0..jri).map(|j| f[j] * v[j]).collect() };
                let (a, b) = (product(&stored[l0].a), product(&stored[l0].b));
                let (ae, be) = (product(&stored[l0].ae), product(&stored[l0].be));
                n.count += 1;
                let at = n.at(l0, lm1, lp);
                let right = &stored[lp];
                n.vns[0][at] = integral(w, &a, &b, &right.a, &right.b, &r, dx);
                n.vns[1][at] = integral(w, &ae, &be, &right.ae, &right.be, &r, dx);
                n.vns[2][at] = integral(w, &a, &b, &right.ae, &right.be, &r, dx);
                if l0 <= LOMAX {
                    for jlo in 0..ilo[l0] {
                        if (!lapw[l0] && jlo == 0) || !loor[l0] {
                            continue;
                        }
                        let Some(f) = &local_functions[l0][jlo] else { continue };
                        let (a, b) = (product(&f.0), product(&f.1));
                        n.lo[0][at * slots + jlo] = integral(w, &a, &b, &right.a, &right.b, &r, dx);
                        n.lo[1][at * slots + jlo] = integral(w, &a, &b, &right.ae, &right.be, &r, dx);
                        if lp <= LOMAX {
                            for klo in 0..ilo[lp] {
                                if !lapw[lp] && klo == 0 {
                                    continue;
                                }
                                let Some(g) = &local_functions[lp][klo] else { continue };
                                n.lolo[(at * slots + jlo) * slots + klo] = integral(w, &a, &b, &g.0, &g.1, &r, dx);
                            }
                        }
                    }
                }
            }
            let _ = writeln!(
                output,
                "    NUMBER OF RADIAL INTEGRALS FOR ATOM {number:11}  =  {:11}",
                n.count
            );
            ns = Some(n);
        }
        atoms.push(AtomBasis {
            energy: e,
            lapw,
            local_orbital: loor.to_vec(),
            u: p,
            du: dp,
            udot: pe,
            dudot: dpe,
            norm: pei,
            nodes: node_list,
            local,
            local_energy: elo,
            local_overlap: overlap_lo,
            nonspherical: ns,
        });
    }
    Ok(Basis {
        angular: nt,
        lnsmax,
        slots,
        atoms,
        local_orbitals,
        output,
        scf,
        block: input.block,
    })
}

/// Lists every number of the basis with 17 digits, in the layout of the dump that `validation/compare_atpar.py`
/// adds to the original program.
pub fn dump(basis: &Basis) -> String {
    let mut out = String::new();
    for (i, atom) in basis.atoms.iter().enumerate() {
        let _ = writeln!(out, "ATOM {} {} {}", i + 1, basis.angular, basis.slots);
        for e in &atom.energy {
            let _ = writeln!(out, "{e:e}");
        }
        let flags: String = atom.lapw.iter().map(|&b| if b { "1 " } else { "0 " }).collect();
        let _ = writeln!(out, "LAPW {flags}");
        for l in 0..basis.angular {
            let _ = writeln!(
                out,
                "U {l} {:e} {:e} {:e} {:e} {:e}",
                atom.u[l], atom.du[l], atom.udot[l], atom.dudot[l], atom.norm[l]
            );
        }
        for l in 0..=LOMAX {
            let _ = writeln!(out, "ILO {l} {}", atom.local[l].len());
            for e in &atom.local_energy[l] {
                let _ = writeln!(out, "{e:e}");
            }
            for (j, lo) in atom.local[l].iter().enumerate() {
                let c = lo.coefficients;
                let _ = writeln!(
                    out,
                    "LO {l} {} {:e} {:e} {:e} {:e} {:e} {:e} {:e}",
                    j + 1,
                    lo.value,
                    lo.slope,
                    lo.with_u,
                    lo.with_udot,
                    c[0],
                    c[1],
                    c[2]
                );
                for o in &atom.local_overlap[l][j] {
                    let _ = writeln!(out, "{o:e}");
                }
            }
        }
        let Some(n) = &atom.nonspherical else { continue };
        let _ = writeln!(out, "NS {} {}", n.in_file, n.terms.len());
        for t in &n.terms {
            let _ = writeln!(
                out,
                "T {} {} {} {} {} {} {:e} {:e} {:e} {:e} {:e}",
                t.l0 + 1,
                t.ll,
                t.lp + 1,
                t.lm + 1,
                t.m,
                t.mp,
                t.gaunt.re,
                t.gaunt.im,
                n.integral(0, t.l0, t.lm, t.lp),
                n.integral(1, t.l0, t.lm, t.lp),
                n.integral(2, t.l0, t.lm, t.lp)
            );
            if t.l0 > LOMAX {
                continue;
            }
            for j in 0..atom.local[t.l0].len() {
                let _ = writeln!(
                    out,
                    "TL {:e} {:e}",
                    n.local(0, t.l0, t.lm, t.lp, j),
                    n.local(1, t.l0, t.lm, t.lp, j)
                );
                if t.lp <= LOMAX {
                    for k in 0..atom.local[t.lp].len() {
                        let _ = writeln!(out, "{:e}", n.local_local(t.l0, t.lm, t.lp, j, k));
                    }
                }
            }
        }
    }
    out
}
