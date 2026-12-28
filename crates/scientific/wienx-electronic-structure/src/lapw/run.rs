//! `lapw1` as a whole: eigenvalues and eigenvectors of every k-point and the files the original writes
//! (`inilpw.f`, `calkpt.F`, `seclr4.F`, `prtkpt.F`, `tapewf.F`, `prtres.F`, `forfhs.f`).
//!
//! The matrices are set up as in the original ([`super::hamiltonian`]). The eigenproblem is solved by the same
//! method (Cholesky factorization, tridiagonal form, bisection, inverse iteration) but by code of its own, so
//! eigenvalues agree with the original to rounding, and eigenvectors up to their sign or phase and, for degenerate
//! eigenvalues, up to the choice of the basis of the eigenspace.

use super::atomic::{self, Basis};
use super::element::Element;
use super::hamiltonian::{add_nonspherical, spherical};
use super::input::{self, KPoint};
use super::lattice::Geometry;
use super::orbital::{add_orbital, Potential};
use super::warp::{read_coefficients, Warp};
use super::waves::{self, Carry};
use super::{LMAX, LOMAX};
use std::fmt::Write as _;
use wienx_core::fortran::{fixed_or_stars, list_real, scientific};
use wienx_core::radial_file::{read_nonspherical, read_spherical};
use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_faer::interval::Field;
use wienx_potential::System;

/// Largest number of eigenvalues per k-point (`NUME`).
pub const NUME: usize = 6000;

/// The input files of `lapw1` as texts.
#[derive(Debug, Clone, Copy)]
pub struct Request<'a> {
    /// `case.struct`.
    pub structure: &'a Structure,
    /// `case.in1` or `case.in1c`.
    pub in1: &'a str,
    /// `case.vsp`.
    pub vsp: &'a str,
    /// `case.vns`; empty if there is none.
    pub vns: &'a str,
    /// `case.klist`.
    pub klist: &'a str,
    /// Leave out the non-spherical matrix elements inside the spheres (the option `-nohns`).
    pub nohns: bool,
    /// The upper limit of the eigenvalues in Ry above the Fermi energy of `case.in1`, in place of the one in
    /// its last line (as a user of WIEN2k changes it there, for densities of states of empty bands).
    pub above: Option<f64>,
    /// How many k-points are worked on at the same time.
    pub at_once: AtOnce,
    /// With the option `-orb`: `case.vorbup` or `case.vorbdn`, the orbital potential that is added to the
    /// Hamiltonian; empty if there is none yet (the first iteration of a cycle).
    pub vorb: Option<&'a str>,
}

/// How many k-points `lapw1` works on at the same time, each on a thread of its own. The k-points do not
/// depend on each other and the files are written in their order, so the result does not depend on this.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AtOnce {
    /// Largest number of k-points at the same time; 0 counts as 1.
    pub threads: usize,
    /// Bytes that the matrices of these k-points may take together ([`AtOnce::bytes`] each). One k-point is
    /// worked on whatever it takes.
    pub matrix_bytes: u64,
}

impl AtOnce {
    /// One k-point after the other.
    pub const ONE: AtOnce = AtOnce {
        threads: 1,
        matrix_bytes: 0,
    };

    /// What the matrices of one k-point take while its eigenproblem is solved: three arrays of the order of
    /// the matrix (the two matrices in one array, and two more inside the solver).
    #[must_use]
    pub fn bytes(order: usize, complex: bool) -> u64 {
        3 * if complex { 16 } else { 8 } * (order as u64).pow(2)
    }
}

/// Matrices and eigenproblem of one k-point: the part of `lapw1` that takes its time, and that needs nothing
/// from the other k-points.
fn solve<T: Element + Field>(
    request: &Request,
    geometry: &Geometry,
    basis: &Basis,
    warp: &Warp<T>,
    w: &waves::Waves,
    window: (f64, f64),
    orbital: Option<&Potential>,
) -> Result<std::result::Result<wienx_faer::interval::Eigen<T>, wienx_faer::interval::Failure>> {
    let n = w.plane_waves + basis.local_orbitals;
    let mut m = spherical(geometry, basis, w, warp)?;
    if !request.nohns {
        add_nonspherical(&mut m, geometry, basis, w)?;
    }
    if let Some(potential) = orbital {
        add_orbital(&mut m, geometry, basis, w, potential)?;
    }
    // SECLR4: the eigenvalues in (EL, EU], at most NUME of them.
    let (mut el, mut eu) = window;
    if el >= eu {
        (el, eu) = (-1.0e70, 1.0e70);
    }
    // The matrices hold the element of row j and column i (j <= i) of both H and S: S above the diagonal,
    // H mirrored below it without conjugation. The complex original conjugates everything, factorizes the
    // overlap from the upper triangle and takes the plain transpose of the factor as the lower one, solves,
    // and conjugates the vectors when it writes them. The vectors written are therefore those of the
    // Hermitian matrix whose lower triangle is the stored one and the conjugate of the stored overlap
    // (confirmed with the vectors of the original for GaAs, which has no inversion symmetry).
    // The solver takes the array as it is and gives it up when it has copied it: no more than three
    // matrices of this order exist at any time for a k-point.
    let (hs, overlap_diagonal) = m.into_parts();
    Ok(wienx_faer::interval::generalized_packed(
        n,
        hs,
        &overlap_diagonal,
        el,
        eu,
        wienx_faer::Par::Seq,
    ))
}

/// What `lapw1` writes.
#[derive(Debug, Clone, PartialEq)]
pub struct Output {
    /// `case.energy`.
    pub energy: String,
    /// `case.vector`.
    pub vector: Vec<u8>,
    /// `case.scf1`.
    pub scf: String,
    /// `case.output1`, without the lines on memory and timing.
    pub output: String,
    /// `case.nsh`: matrix elements of the non-spherical potential for the forces.
    pub nsh: Vec<u8>,
    /// Number of k-points.
    pub k_points: usize,
    /// Number of eigenvalues of each k-point.
    pub eigenvalues: Vec<usize>,
}

fn record(out: &mut Vec<u8>, payload: &[u8]) {
    let n = (payload.len() as u32).to_le_bytes();
    out.extend_from_slice(&n);
    out.extend_from_slice(payload);
    out.extend_from_slice(&n);
}

/// A record of `case.vector`, written where the caller wants the file.
fn put(out: &mut dyn std::io::Write, payload: &[u8]) -> Result<()> {
    let n = (payload.len() as u32).to_le_bytes();
    let written = out
        .write_all(&n)
        .and_then(|()| out.write_all(payload))
        .and_then(|()| out.write_all(&n));
    written.map_err(|e| {
        Error::Io(std::io::Error::new(
            e.kind(),
            format!("case.vector: cannot be written: {e}"),
        ))
    })
}

fn reals(values: impl IntoIterator<Item = f64>) -> Vec<u8> {
    values.into_iter().flat_map(f64::to_le_bytes).collect()
}

/// `FORFHS` and the records `ATPAR` puts around it.
fn force_file(basis: &Basis) -> Vec<u8> {
    let mut out = Vec::new();
    if basis.atoms.iter().all(|a| a.nonspherical.is_none()) {
        return out;
    }
    let header = format!(
        "{:<60}{:<30}{:<30}",
        " non-spherical Matrixelements x Gaunt-Coefficient (d=du/dE):",
        " l0 ll lp m0 mm mp     uVu dVd",
        "                       uVd dVu"
    );
    record(&mut out, header.as_bytes());
    let nloat = basis.slots;
    for (jatom, atom) in basis.atoms.iter().enumerate() {
        let Some(ns) = &atom.nonspherical else { continue };
        record(&mut out, &(jatom as i32 + 1).to_le_bytes());
        let ilo = |l: usize| if l <= LOMAX { atom.local[l].len() } else { 0 };
        // The `lo` of APW+lo is not a local orbital here.
        let skip = |l: usize, j: usize| !atom.lapw[l] && j == 0;
        for t in &ns.terms {
            if t.ll == 0 {
                continue;
            }
            let (l0, lp, lm) = (t.l0, t.lp, t.lm);
            let mut bytes: Vec<u8> = [t.l0 as i32, t.ll as i32, t.lp as i32, t.m, ns.lm[lm].1, t.mp]
                .into_iter()
                .flat_map(i32::to_le_bytes)
                .collect();
            // Complex times real as compiled: the real number is promoted to a complex one first, which
            // decides the signs of zeros in the file.
            let times = |v: f64| [t.gaunt.re * v - t.gaunt.im * 0.0, t.gaunt.re * 0.0 + t.gaunt.im * v];
            for v in [
                ns.integral(0, l0, lm, lp),
                ns.integral(1, l0, lm, lp),
                ns.integral(2, l0, lm, lp),
                ns.integral(2, lp, lm, l0),
            ] {
                bytes.extend(reals(times(v)));
            }
            record(&mut out, &bytes);
            if l0 > LOMAX && lp > LOMAX {
                continue;
            }
            let mut tuu21 = vec![[0.0; 2]; nloat];
            let mut tuu12 = vec![[0.0; 2]; nloat];
            let mut tud21 = vec![[0.0; 2]; nloat];
            let mut tdu12 = vec![[0.0; 2]; nloat];
            let mut tuu22 = vec![vec![[0.0; 2]; nloat]; nloat];
            if l0 <= LOMAX && atom.local_orbital[l0] {
                for jlo in (0..ilo(l0)).filter(|&j| !skip(l0, j)) {
                    tuu21[jlo] = times(ns.local(0, l0, lm, lp, jlo));
                    tud21[jlo] = times(ns.local(1, l0, lm, lp, jlo));
                    if lp <= LOMAX && atom.local_orbital[lp] {
                        for klo in (0..ilo(lp)).filter(|&k| !skip(lp, k)) {
                            tuu22[jlo][klo] = times(ns.local_local(l0, lm, lp, jlo, klo));
                        }
                    }
                }
            }
            if lp <= LOMAX {
                for klo in (0..ilo(lp)).filter(|&k| !skip(lp, k)) {
                    tuu12[klo] = times(ns.local(0, lp, lm, l0, klo));
                    tdu12[klo] = times(ns.local(1, lp, lm, l0, klo));
                }
            }
            for list in [&tuu21, &tuu12, &tud21, &tdu12] {
                record(&mut out, &reals(list.iter().flatten().copied()));
            }
            let mut bytes = Vec::new();
            for klo in 0..nloat {
                for row in &tuu22 {
                    bytes.extend(reals(row[klo]));
                }
            }
            record(&mut out, &bytes);
        }
        let mut bytes = vec![0u8; 24];
        bytes.extend(reals([0.0; 8]));
        record(&mut out, &bytes);
    }
    out
}

/// The headers of `case.vector` and `case.energy`: linearization energies of every atom, those of APW+lo marked
/// by 200 Ry added.
fn headers(basis: &Basis, marker: f64, vector: &mut dyn std::io::Write, energy: &mut String) -> Result<()> {
    let (width, decimals) = if basis.slots > 3 { (12, 5) } else { (9, 5) };
    for atom in &basis.atoms {
        let e: Vec<f64> = (0..LMAX)
            .map(|l| {
                if atom.lapw[l] {
                    atom.energy[l]
                } else {
                    atom.energy[l] + 200.0
                }
            })
            .collect();
        let elo: Vec<f64> = (0..basis.slots)
            .flat_map(|k| (0..=LOMAX).map(move |l| (l, k)))
            .map(|(l, k)| atom.local_energy[l][k])
            .collect();
        put(vector, &reals(e.iter().copied()))?;
        put(vector, &reals(elo.iter().copied()))?;
        for v in e.iter().chain(&[marker]) {
            energy.push_str(&fixed_or_stars(*v, width, decimals));
        }
        energy.push('\n');
        for v in &elo {
            energy.push_str(&fixed_or_stars(*v, width, decimals));
        }
        energy.push('\n');
    }
    Ok(())
}

/// Everything that depends on the number type.
#[allow(clippy::too_many_arguments)]
fn k_points<T: Element + Field + Send + Sync>(
    request: &Request,
    geometry: &Geometry,
    basis: &Basis,
    rkm: f64,
    window: (f64, f64),
    points: &[KPoint],
    write_vectors: bool,
    out: &mut Output,
    vector: &mut dyn std::io::Write,
) -> Result<()> {
    let warp = Warp::<T>::new(request.structure, &read_coefficients(request.vns)?);
    out.output.push_str(&warp.output);
    let orbital = match request.vorb {
        Some(text) => Potential::read(text, basis.atoms.len())?,
        None => None,
    };
    let nlo = basis.local_orbitals;
    let cxz = !geometry.ortho && geometry.lattice.get(0..3) == Some("CXZ");
    let mut carry = Carry::default();
    let mut below = 0usize;
    let mut limited = false;
    // The plane waves of a k-point are found in the order of the list (the original carries two numbers from
    // one k-point to the next). Matrices and eigenproblems of the next few k-points are then worked on at
    // the same time, and what is written follows in the order of the list again.
    let threads = request.at_once.threads.max(1);
    let mut held: Option<Result<waves::Waves>> = None;
    let mut index = 0;
    while index < points.len() {
        let mut batch: Vec<waves::Waves> = Vec::new();
        let mut refused = None;
        let mut bytes = 0;
        while index + batch.len() < points.len() && batch.len() < threads && refused.is_none() {
            let point = &points[index + batch.len()];
            let next = held
                .take()
                .unwrap_or_else(|| waves::waves(geometry, basis, rkm, point.k, T::COMPLEX, &mut carry));
            match next {
                Ok(w) => {
                    let more = AtOnce::bytes(w.plane_waves + nlo, T::COMPLEX);
                    if !batch.is_empty() && bytes + more > request.at_once.matrix_bytes {
                        held = Some(Ok(w));
                        break;
                    }
                    bytes += more;
                    batch.push(w);
                }
                Err(e) => refused = Some(e),
            }
        }
        let one = |w: &waves::Waves| solve(request, geometry, basis, &warp, w, window, orbital.as_ref());
        let solved: Vec<_> = if batch.len() < 2 {
            batch.iter().map(one).collect()
        } else {
            std::thread::scope(|scope| {
                let handles: Vec<_> = batch.iter().map(|w| scope.spawn(|| one(w))).collect();
                handles
                    .into_iter()
                    .map(|h| h.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic)))
                    .collect()
            })
        };
        for (w, found) in batch.iter().zip(solved) {
            let point = &points[index];
            out.output.push_str(&w.output);
            out.scf.push_str(&w.scf);
            let n = w.plane_waves + nlo;
            let _ = writeln!(out.output, " Matrix size {:12}", n);
            let mut eigen =
                found?.map_err(|e| Error::Invalid(format!("k-point {} ({}): {e}", index + 1, point.name.trim())))?;
            if window.1 < 9.0e9 {
                below = eigen.below;
            }
            let ne = eigen.values.len().min(NUME).min(n);
            limited = ne == NUME;
            eigen.values.truncate(ne);
            let _ = writeln!(out.output, "{:12}  Eigenvalues computed ", ne);
            out.eigenvalues.push(ne);

            // PRTKPT
            let k = if cxz {
                [point.k[0] + point.k[2], point.k[1], -point.k[0] + point.k[2]]
            } else {
                point.k
            };
            let _ = write!(
                out.output,
                "\n     K={}{}{}   {:<10}\n      MATRIX SIZE{:6}  WEIGHT={}  PGR: {:<3}\n     EIGENVALUES ARE:",
                fixed_or_stars(k[0], 10, 6),
                fixed_or_stars(k[1], 10, 6),
                fixed_or_stars(k[2], 10, 6),
                point.name,
                n,
                fixed_or_stars(point.weight, 5, 2),
                point.group
            );
            for (j, e) in eigen.values.iter().enumerate() {
                // The format ends after eight lines of five and starts again with a new record.
                if j % 40 == 0 && j > 0 {
                    out.output.push('\n');
                }
                if j % 5 == 0 {
                    out.output.push_str("\n  ");
                }
                out.output.push_str(&fixed_or_stars(*e, 13, 7));
            }
            let _ = write!(
                out.output,
                "\n{:13} EIGENVALUES BELOW THE ENERGY {}\n       {}\n\n",
                below,
                fixed_or_stars(window.0, 10, 5),
                "****".repeat(14)
            );
            if index == 0 {
                let _ = write!(
                out.scf,
                "\n       K={}{}{}   {:<10}\n:RKM  : MATRIX SIZE{:6}LOs:{:4}  RKM={}  WEIGHT={}  PGR: {:<3}\n       EIGENVALUES ARE:\n",
                fixed_or_stars(point.k[0], 10, 6),
                fixed_or_stars(point.k[1], 10, 6),
                fixed_or_stars(point.k[2], 10, 6),
                point.name,
                n,
                nlo,
                fixed_or_stars(w.rkmt, 5, 2),
                fixed_or_stars(point.weight, 5, 2),
                point.group
            );
                for (j, chunk) in eigen.values.chunks(5).enumerate() {
                    let _ = write!(out.scf, ":EIG{:05}:   ", 5 * j + 1);
                    for e in chunk {
                        out.scf.push_str(&fixed_or_stars(*e, 13, 7));
                    }
                    out.scf.push('\n');
                    if (5 * j + 1) % 50 == 46 {
                        out.scf.push('\n');
                    }
                }
            }
            if below > 0 {
                let _ = writeln!(
                    out.scf,
                    ":WAR   : {:13} EIGENVALUES BELOW THE ENERGY {}",
                    below,
                    fixed_or_stars(window.0, 10, 5)
                );
            }
            if index == 0 {
                let _ = write!(out.scf, "       {}\n\n", "****".repeat(14));
            }

            // TAPEWF
            if write_vectors {
                let mut bytes = reals(k);
                bytes.extend(format!("{:<10.10}", point.name).as_bytes());
                bytes.extend((n as i32).to_le_bytes());
                bytes.extend((ne as i32).to_le_bytes());
                bytes.extend(point.weight.to_le_bytes());
                put(vector, &bytes)?;
                let _ = writeln!(
                    out.energy,
                    "{}{}{}{:<10.10}{:6}{:6}{}{:<3.3}",
                    scientific(k[0], 19, 12),
                    scientific(k[1], 19, 12),
                    scientific(k[2], 19, 12),
                    point.name,
                    n,
                    ne,
                    fixed_or_stars(point.weight, 5, 1),
                    point.group
                );
                let indices: Vec<u8> = w.indices.iter().flatten().flat_map(|i| i.to_le_bytes()).collect();
                put(vector, &indices)?;
                if ne < 1 {
                    return Err(Error::Invalid(format!(
                        "no eigenvalues found at k-point {}: increase emax in case.in1",
                        index + 1
                    )));
                }
                for (i, e) in eigen.values.iter().enumerate() {
                    let mut bytes = (i as i32 + 1).to_le_bytes().to_vec();
                    bytes.extend(e.to_le_bytes());
                    put(vector, &bytes)?;
                    let _ = writeln!(out.energy, "{:12}{}", i + 1, list_real(*e));
                    let z = &eigen.vectors[i * n..(i + 1) * n];
                    let mut bytes = Vec::with_capacity(16 * n);
                    for x in z {
                        bytes.extend(Element::re(*x).to_le_bytes());
                        if T::COMPLEX {
                            bytes.extend(Element::im(*x).to_le_bytes());
                        }
                    }
                    put(vector, &bytes)?;
                }
            }
            index += 1;
        }
        if let Some(e) = refused {
            return Err(e);
        }
    }
    // PRTRES
    let _ = writeln!(out.scf, ":KPT   :      NUMBER OF K-POINTS:{:6}", points.len());
    let _ = writeln!(out.output, "       NUMBER OF K-POINTS:{:12}", points.len());
    if carry.cut {
        out.scf.push_str(":WARN :      WARNING: RKmax reduced due to NMATMAX\n");
        out.output.push_str("       WARNING: RKmax reduced due to NMATMAX\n");
    }
    if limited {
        out.scf
            .push_str(":WARN :      WARNING: NE limited by NUME in param.inc\n");
        out.output.push_str("       WARNING: NE limited by NUME in param.inc\n");
    }
    Ok(())
}

/// Runs `lapw1`: the complex version if `complex` (as `lapw1c`), which is needed when the structure has no
/// inversion symmetry.
///
/// # Errors
/// If an input file cannot be used, the spheres overlap, an energy search fails, the overlap matrix of a k-point
/// is not positive definite, or the input asks for something that is not migrated (see the module documentation
/// of [`super`]).
pub fn run(request: &Request, complex: bool) -> Result<Output> {
    let mut vector = Vec::new();
    let mut out = run_into(request, complex, &mut vector)?;
    out.vector = vector;
    Ok(out)
}

/// The same, with `case.vector` written to `vector` k-point by k-point as the eigenvectors are found, so that
/// only those of one k-point are in memory; `vector` of the result stays empty.
///
/// # Errors
/// As [`run`], and if `vector` cannot be written.
pub fn run_into(request: &Request, complex: bool, vector: &mut dyn std::io::Write) -> Result<Output> {
    let structure = request.structure;
    let geometry = Geometry::new(structure)?;
    geometry.check_spheres()?;
    let system = System::new(structure)?;
    let mesh: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
    let given = input::read(request.in1, mesh.len())?;
    if given.unit != 4 {
        return Err(Error::Invalid(format!(
            "case.in1 reads the k-points from unit {}; only unit 4 (case.klist) is available",
            given.unit
        )));
    }
    let (_, vsp) = read_spherical(request.vsp, &mesh)?;
    let vns = read_nonspherical(request.vns, &mesh)?;
    let mut out = Output {
        energy: String::new(),
        vector: Vec::new(),
        scf: String::new(),
        output: String::new(),
        nsh: Vec::new(),
        k_points: 0,
        eigenvalues: Vec::new(),
    };
    out.output.push_str(&geometry.output);
    let mut basis = atomic::atomic(
        &system,
        &given,
        !structure.mode.starts_with("NREL"),
        &vsp,
        vns.as_deref(),
    )?;
    out.output.push_str(&basis.output);
    let _ = writeln!(
        out.scf,
        ":LMAX-WF: {:4}   Non-Spherical LMAX:{:4}",
        basis.angular - 1,
        basis.lnsmax
    );
    let orbital = match request.vorb {
        Some(text) => Potential::read(text, mesh.len())?,
        None => None,
    };
    if let Some(potential) = &orbital {
        potential.check(&basis)?;
        out.scf.push_str(&potential.record());
    }
    out.scf.push_str(&basis.scf);
    out.nsh = force_file(&basis);
    let points = input::read_klist(request.klist)?;
    if points.is_empty() {
        return Err(Error::Invalid("case.klist has no k-points".into()));
    }
    // The window of case.in1 has precedence over that of the first k-point.
    let mut window = (0.0, 0.0);
    if points[0].window[0] != points[0].window[1] {
        window = (points[0].window[0], points[0].window[1]);
    }
    let upper = request.above.unwrap_or(given.emax) + given.fermi;
    if given.emin != upper {
        window = (given.emin, upper);
    }
    let write_vectors = matches!(given.mode.as_str(), "WFFIL" | "WFPRI");
    if given.mode == "WFPRI" {
        return Err(Error::Invalid(
            "case.in1: printing the wave functions (WFPRI) is not available; use WFFIL".into(),
        ));
    }
    // with -orb the header of case.energy says so, also while there is no potential yet (lapw2 looks for it)
    headers(
        &basis,
        if request.vorb.is_some() { -99.0 } else { 0.0 },
        vector,
        &mut out.energy,
    )?;
    basis.round_apw_energies();
    let rnn = geometry.rmt.iter().copied().fold(f64::INFINITY, f64::min);
    let rkm = given.rkmax / rnn;
    out.k_points = points.len();
    if complex {
        k_points::<num_complex::Complex64>(
            request,
            &geometry,
            &basis,
            rkm,
            window,
            &points,
            write_vectors,
            &mut out,
            vector,
        )?;
    } else {
        if !structure.has_inversion() {
            return Err(Error::Invalid(
                "the structure has no inversion symmetry: the complex version is needed (lapw1 -c)".into(),
            ));
        }
        k_points::<f64>(
            request,
            &geometry,
            &basis,
            rkm,
            window,
            &points,
            write_vectors,
            &mut out,
            vector,
        )?;
    }
    Ok(out)
}
