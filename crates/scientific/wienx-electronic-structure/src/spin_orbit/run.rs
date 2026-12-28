//! `lapwso` from its input files to its output files.

use super::hamiltonian::{Hamiltonian, Solution};
use super::input::{self, Input};
use super::matching::{self, Site};
use super::radial::{self, Functions, Integrals, Layout};
use super::rotation;
use super::{LMAX, LOMAX};
use crate::lapw;
use crate::valence::lattice::Geometry;
use crate::valence::vector::{KPoint, Reader, Source};
use num_complex::Complex64;
use std::fmt::Write as _;
use wienx_core::fortran::{exponential, fixed_or_stars, list_real, scientific};
use wienx_core::radial_file::read_spherical;
use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_linear_algebra::Backend;
use wienx_potential::System;

/// The contents of the input files of `lapwso`. Where there are two entries the first one is for spin down,
/// the second one for spin up, as the original numbers the spins.
#[derive(Debug, Clone)]
pub struct Files<'a> {
    /// `case.in1` or `case.in1c`.
    pub in1: &'a str,
    /// `case.inso`.
    pub inso: &'a str,
    /// `case.vsp`, or `case.vspdn` and `case.vspup`.
    pub vsp: Vec<&'a str>,
    /// `case.energy`, or `case.energydn` and `case.energyup`.
    pub energy: Vec<&'a str>,
    /// `case.vector`, or `case.vectordn` and `case.vectorup`.
    pub vector: Vec<Source<'a>>,
    /// True if `lapw1c` wrote the vectors.
    pub complex: bool,
    /// Threads; the result does not depend on them. 0 counts as 1.
    pub threads: usize,
}

/// What `lapwso` writes beside the eigenvectors.
#[derive(Debug, Clone, Default)]
pub struct Output {
    /// `case.outputso`.
    pub output: String,
    /// `case.scfso`.
    pub scf: String,
    /// `case.energysodn` and `case.energyso` (with spin polarization `case.energysoup`).
    pub energy: [String; 2],
    /// `case.energydum`.
    pub energy_dummy: String,
    /// `case.normsodn` and `case.normsoup`: the share of each spin in every state.
    pub norms: [String; 2],
    /// Number of eigenvalues at every k-point.
    pub eigenvalues: Vec<usize>,
}

fn put(out: &mut dyn std::io::Write, payload: &[u8]) -> Result<()> {
    let n = (payload.len() as u32).to_le_bytes();
    out.write_all(&n)
        .and_then(|()| out.write_all(payload))
        .and_then(|()| out.write_all(&n))
        .map_err(|e| {
            Error::Io(std::io::Error::new(
                e.kind(),
                format!("case.vectorso: cannot be written: {e}"),
            ))
        })
}

/// A list of eigenvalues in lines of five, as the formats `8(nX,5F13.7/)` of the original leave it.
fn eigenvalue_lines(values: &[f64], indent: &str) -> String {
    let mut s = String::new();
    for (j, e) in values.iter().enumerate() {
        if j > 0 && j % 40 == 0 {
            s.push('\n');
        }
        if j % 5 == 0 {
            s.push_str(indent);
        }
        s.push_str(&fixed_or_stars(*e, 13, 7));
        if j % 5 == 4 {
            s.push('\n');
        }
    }
    s.push('\n');
    s
}

/// The largest matrix size and number of eigenvalues in `case.energy` (`nmat`, `nume`).
fn sizes(energy: &str, atoms: usize) -> (usize, usize) {
    let mut lines = energy.lines().skip(2 * atoms);
    let (mut nmat, mut nume) = (0, 0);
    while let Some(line) = lines.next() {
        let field = |a: usize, b: usize| line.get(a..b).and_then(|t| t.trim().parse::<usize>().ok());
        let (Some(n), Some(ne)) = (field(67, 73), field(73, 79)) else {
            break;
        };
        nmat = nmat.max(n);
        nume = nume.max(ne);
        for _ in 0..ne {
            lines.next();
        }
    }
    (nmat, nume)
}

/// What the basis of `case.in1` says about the local orbitals: the places for their energies in `case.vector`
/// (`nloat1`), and per atom and angular momentum which of them is made from the second energy derivative.
fn orbitals_of(in1: &lapw::input::Input) -> Result<(usize, Vec<Vec<Vec<bool>>>)> {
    let mut most = 0;
    let mut counts = Vec::new();
    for atom in &in1.atoms {
        let mut count = [0usize; LOMAX + 1];
        let mut second = [None; LOMAX + 1];
        for line in &atom.lines {
            if line.l > LOMAX {
                return Err(Error::Invalid(format!(
                    "case.in1 has an energy line for l={}: lapwso knows local orbitals up to l={LOMAX}",
                    line.l
                )));
            }
            count[line.l] += 1;
            most = most.max(count[line.l]);
            if line.kind == 2 {
                second[line.l] = Some(count[line.l]);
            }
        }
        counts.push(second);
    }
    let slots = (most + 1).max(3);
    let hdlo = counts
        .iter()
        .map(|second| {
            (0..=LOMAX)
                .map(|l| (1..=slots + 1).map(|k| second[l] == Some(k)).collect())
                .collect()
        })
        .collect();
    Ok((slots, hdlo))
}

/// The head of a k-point in the output and in `case.scfso` (format 534).
fn head(point: &KPoint, size: usize) -> String {
    format!(
        "     K={}{}{}   {:<10.10}\n      MATRIX SIZE={size:5}   WEIGHT={}\n     EIGENVALUES ARE:\n",
        fixed_or_stars(point.k[0], 10, 6),
        fixed_or_stars(point.k[1], 10, 6),
        fixed_or_stars(point.k[2], 10, 6),
        point.name,
        fixed_or_stars(point.weight, 5, 2)
    )
}

/// Runs `lapwso`. The eigenvectors go to `vectors`: `case.vectorsodn` and `case.vectorso` (with spin
/// polarization `case.vectorsoup`), k-point by k-point.
///
/// # Errors
/// If a file cannot be read, the files do not fit together, the input asks for something that is not
/// available, or no eigenvalue of a k-point lies in the energy window.
pub fn run(structure: &Structure, files: &Files<'_>, vectors: [&mut dyn std::io::Write; 2]) -> Result<Output> {
    run_with(structure, files, &wienx_faer::Faer, vectors)
}

/// As [`run`], with the library that solves the eigenvalue problem given.
///
/// # Errors
/// See [`run`].
pub fn run_with(
    structure: &Structure,
    files: &Files<'_>,
    backend: &dyn Backend,
    vectors: [&mut dyn std::io::Write; 2],
) -> Result<Output> {
    let system = System::new(structure)?;
    let atoms = system.atoms.len();
    let spins = files.vsp.len();
    if !(1..=2).contains(&spins) || files.vector.len() != spins || files.energy.len() != spins {
        return Err(Error::Invalid(
            "lapwso needs the potential, the eigenvalues and the eigenvectors of one spin or of both".into(),
        ));
    }
    let input: Input = input::read(files.inso, atoms)?;
    if !input.relativistic.is_empty() {
        return Err(Error::Invalid(
            "case.inso asks for relativistic local orbitals (p1/2): they are not available in lapwso yet".into(),
        ));
    }
    let lmax = input.lmax;
    let (slots, hdlo) = orbitals_of(&lapw::input::read(files.in1, atoms)?)?;
    let width = slots + 1;
    let threads = files.threads.max(1);
    let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
    let mut potentials = Vec::new();
    for text in &files.vsp {
        potentials.push(read_spherical(text, &points)?.1);
    }
    let mut readers = Vec::new();
    let mut energies = Vec::new();
    for source in &files.vector {
        let (reader, head) = Reader::new(*source, atoms, files.complex)?;
        if head.slots != slots || head.e.iter().any(|e| e.len() <= LMAX) {
            return Err(Error::Invalid(
                "case.vector does not fit case.in1: different numbers of energies".into(),
            ));
        }
        readers.push(reader);
        energies.push(head);
    }
    let geometry = Geometry::new(structure, &system)?;
    let (rotij, tauij) = rotation::operations(structure, &system)?;
    // The local rotations as the struct file prints them, seven digits: other programs of WIEN2k set entries
    // such as 0.7071068 to their exact values (`SymmRot`), `lapwso` does not, and its eigenvalues follow that
    // in the tenth digit.
    let rotloc: Vec<[[f64; 3]; 3]> = structure
        .sites
        .iter()
        .map(|site| {
            let mut r = [[0.0; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    r[i][j] = site.local_rotation[j][i];
                }
            }
            r
        })
        .collect();

    let mut out = Output::default();
    let [low, high] = vectors;
    let mut vector_files: [&mut dyn std::io::Write; 2] = [low, high];

    // what the original prints at its start
    out.output
        .push_str(" *********** spin-orbit calculation **************\n");
    out.output.push_str(if spins == 1 {
        "  non-spin polarized case\n"
    } else {
        "  spin polarized case\n"
    });
    if spins == 2 {
        let line = if input.kpot == 1 {
            "  Averaged potential used when calculating dV/dr\n"
        } else {
            "  Potential not averaged when calculating dV/dr\n"
        };
        out.scf.push_str(line);
        out.output.push_str(line);
    }
    let _ = writeln!(
        out.output,
        " LMAX={lmax:12} {}",
        if input.vectors {
            " S-O eigenvectors and eigenvalues"
        } else {
            " S-O eigenvalues only"
        }
    );
    let _ = writeln!(
        out.output,
        " Emin={} Emax={}",
        fixed_or_stars(input.emin, 19, 4),
        fixed_or_stars(input.emax, 19, 4)
    );
    if input.max_states > 0 {
        let _ = writeln!(
            out.output,
            " Maximum number of eigenvalues (nume_max) set to:{:12}",
            input.max_states
        );
    } else {
        out.output
            .push_str(" No value set for maximum number of eigenvalues (nume_max)\n");
    }
    let mut coupled = vec![true; atoms];
    for &atom in &input.off {
        coupled[atom - 1] = false;
        let _ = writeln!(out.output, " SOC on atom {atom:12} SWITCHED OFF !!!");
    }

    // the direction of the magnetization and the coupling matrices of every atom of the cell
    let (theta, phi, untested) = rotation::angles(structure, geometry.ortho, input.direction);
    if untested {
        out.output.push_str("  Triclinic implemented, but never tested\n");
    }
    let mut couplings = Vec::new();
    for (ity, atom) in system.atoms.iter().enumerate() {
        for indj in atom.first..atom.first + atom.multiplicity {
            let (coupling, det) = rotation::coupling(lmax, theta, phi, &geometry.br1, &rotij[indj], &rotloc[ity]);
            if (1.0 - det.abs()).abs() > 1.0e-2 {
                let _ = writeln!(
                    out.output,
                    " WRONG SYMMETRY in spin pol. case\n atom{:3} det{}",
                    indj + 1,
                    fixed_or_stars(det, 10, 5)
                );
            }
            couplings.push(coupling);
        }
    }
    let pi = std::f64::consts::PI;
    let line = format!(
        "{}{} angle (M,z), angle (M,x) deg\n",
        fixed_or_stars(theta * 180.0 / pi, 6, 1),
        fixed_or_stars(phi * 180.0 / pi, 6, 1)
    );
    out.scf.push_str(&line);
    out.output.push_str(&line);

    // the basis of every atom and its energies; the original keeps the layout of the spin it reads last
    let mut layouts = Vec::new();
    let mut e = vec![Vec::new(); spins];
    for ity in 0..atoms {
        for s in 0..spins {
            let (layout, plain) = Layout::new(
                &energies[s].e[ity],
                &energies[s].elo[ity],
                system.atoms[ity].multiplicity,
                slots,
            );
            e[s].push(plain);
            if s == spins - 1 {
                layouts.push(layout);
            }
        }
    }
    let orbitals: usize = layouts.iter().map(|l| l.orbitals).sum();
    let before: Vec<usize> = (0..atoms)
        .map(|ity| layouts[..ity].iter().map(|l| l.orbitals).sum())
        .collect();

    let (mut nmat, mut nume) = (0, 0);
    for text in &files.energy {
        let (n, ne) = sizes(text, atoms);
        nmat = nmat.max(n);
        nume = nume.max(ne);
    }
    let _ = writeln!(out.output, "{nmat:12}{:12}", 0);
    if input.max_states > 0 && input.max_states < nume {
        let _ = writeln!(out.scf, ":WAR   :  NUME reduced by NUME_MAX to{:5}", input.max_states);
    }

    // radial functions and the radial integrals of the spin-orbit operator
    let averaged = spins == 2 && input.kpot == 1;
    let mut radials: Vec<Vec<Functions>> = Vec::new();
    let mut integrals = Vec::new();
    for (ity, atom) in system.atoms.iter().enumerate() {
        let mut of_spin = Vec::new();
        for s in 0..spins {
            if potentials[s][ity].len() < atom.points {
                return Err(Error::Invalid(format!(
                    "the spherical potential of atom {} is shorter than its mesh",
                    ity + 1
                )));
            }
            of_spin.push(radial::functions(
                atom,
                ity + 1,
                s,
                lmax,
                &layouts[ity],
                &e[s][ity],
                &energies[s].elo[ity],
                &hdlo[ity],
                slots,
                &potentials[s][ity],
                &mut out.output,
            )?);
        }
        let e_of: Vec<Vec<f64>> = (0..spins).map(|s| e[s][ity].clone()).collect();
        let elo_of: Vec<&[Vec<f64>]> = (0..spins).map(|s| energies[s].elo[ity].as_slice()).collect();
        let v_of: Vec<&[f64]> = (0..spins).map(|s| potentials[s][ity].as_slice()).collect();
        integrals.push(Integrals::new(
            atom,
            lmax,
            &layouts[ity],
            &of_spin,
            &e_of,
            &elo_of,
            &v_of,
            averaged,
        ));
        radials.push(of_spin);
    }

    // the heads of the files: the energies of case.vector again
    let (w, d) = if slots > 3 { (12, 5) } else { (9, 5) };
    for s in 0..spins {
        for ity in 0..atoms {
            let e_raw = &energies[s].e[ity][..=LMAX];
            let elo: Vec<f64> = (0..slots)
                .flat_map(|k| (0..=LOMAX).map(move |l| (l, k)))
                .map(|(l, k)| energies[s].elo[ity][l][k])
                .collect();
            let mut text = String::new();
            for v in e_raw.iter().chain(&[0.0]) {
                text.push_str(&fixed_or_stars(*v, w, d));
            }
            text.push('\n');
            for v in &elo {
                text.push_str(&fixed_or_stars(*v, w, d));
            }
            text.push('\n');
            let targets: &[usize] = if spins == 1 { &[0, 1] } else { &[s] };
            for &t in targets {
                let bytes: Vec<u8> = e_raw.iter().flat_map(|v| v.to_le_bytes()).collect();
                put(vector_files[t], &bytes)?;
                let bytes: Vec<u8> = elo.iter().flat_map(|v| v.to_le_bytes()).collect();
                put(vector_files[t], &bytes)?;
                out.energy[t].push_str(&text);
            }
            if s == 0 {
                for v in e_raw {
                    out.energy_dummy.push_str(&fixed_or_stars(*v, 12, 5));
                }
                out.energy_dummy.push('\n');
                for v in &elo {
                    out.energy_dummy.push_str(&fixed_or_stars(*v, 12, 5));
                }
                out.energy_dummy.push('\n');
            }
        }
    }

    // the k-points
    loop {
        let mut of_spin: Vec<KPoint> = Vec::new();
        for reader in &mut readers {
            match reader.next_point()? {
                Some(point) => of_spin.push(point),
                None => break,
            }
        }
        if of_spin.len() < spins {
            break;
        }
        for point in &mut of_spin {
            if input.max_states > 0 && point.energies.len() > input.max_states {
                point.energies.truncate(input.max_states);
                point.vectors.truncate(input.max_states);
            }
            if point.indices.len() < orbitals {
                return Err(Error::Invalid(
                    "case.vector does not fit case.in1: fewer basis functions than local orbitals".into(),
                ));
            }
        }
        let spin = |s: usize| if spins == 2 { s } else { 0 };
        let ne = [of_spin[0].energies.len(), of_spin[spin(1)].energies.len()];
        let mut h = Hamiltonian::new(&of_spin[0].energies, &of_spin[spin(1)].energies);
        for (ity, atom) in system.atoms.iter().enumerate() {
            if !coupled[ity] {
                continue;
            }
            for indj in atom.first..atom.first + atom.multiplicity {
                let site = Site {
                    br1: &geometry.br1,
                    volume: geometry.volume,
                    rotij: &rotij[indj],
                    tauij: tauij[indj],
                    rotloc: &rotloc[ity],
                    first: system.positions[atom.first],
                    rmt: atom.rmt,
                    multiplicity: atom.multiplicity,
                    orbitals: (orbitals, before[ity]),
                };
                let mut coefficients = Vec::new();
                for s in 0..spins {
                    coefficients.push(matching::coefficients(
                        &site,
                        lmax,
                        &layouts[ity],
                        &radials[ity][s],
                        &of_spin[s],
                        ne[s],
                        width,
                        threads,
                    )?);
                }
                let counts: Vec<usize> = radials[ity][0].functions.iter().map(Vec::len).collect();
                h.add(lmax, &counts, &coefficients, &integrals[ity], &couplings[indj], threads);
            }
        }
        let solution = h.solve(backend, input.emin, input.emax)?;
        let neig = solution.energies.len();
        if neig == 0 {
            return Err(Error::Invalid(format!(
                "k-point {} ({}): no eigenvalue between emin and emax of case.inso",
                out.eigenvalues.len() + 1,
                of_spin[0].name.trim()
            )));
        }
        write_point(
            &mut out,
            &mut vector_files,
            &of_spin,
            ne,
            &solution,
            input.vectors,
            threads,
        )?;
    }
    let _ = writeln!(out.output, " TOTAL NUMBER OF K-POINTS:{:12}", out.eigenvalues.len());
    Ok(out)
}

/// `KPTOUT`: the eigenvalues and eigenvectors of one k-point. The eigenvectors are turned into the basis of
/// `lapw1` here, a few at a time, so that they need not all be held.
fn write_point(
    out: &mut Output,
    files: &mut [&mut dyn std::io::Write; 2],
    of_spin: &[KPoint],
    ne: [usize; 2],
    solution: &Solution,
    with_vectors: bool,
    threads: usize,
) -> Result<()> {
    let spins = of_spin.len();
    let spin = |s: usize| if spins == 2 { s } else { 0 };
    let last = &of_spin[spins - 1];
    let neig = solution.energies.len();
    let first_point = out.eigenvalues.is_empty();
    let head = head(last, ne[0] + ne[1]);
    out.output.push_str(&head);
    out.output.push_str(&eigenvalue_lines(&solution.energies, "  "));
    let stars = format!("       {}\n", "****".repeat(14));
    let _ = write!(out.output, "{:13} EIGENVALUES BELOW THE ENERGY \n{stars}", 0);
    if first_point {
        out.scf.push_str("\n        SPIN-ORBIT EIGENVALUES:\n");
        out.scf.push_str(&head);
        out.scf.push_str(&eigenvalue_lines(&solution.energies, "       "));
        out.scf.push_str(&stars);
    }
    let k_text = format!(
        "{}{}{}{:<10.10}",
        scientific(last.k[0], 19, 12),
        scientific(last.k[1], 19, 12),
        scientific(last.k[2], 19, 12),
        last.name
    );
    let weight_text = fixed_or_stars(last.weight, 5, 1);
    let size = |s: usize| {
        if with_vectors {
            of_spin[spin(s)].indices.len()
        } else {
            0
        }
    };
    for s in 0..2 {
        let point = &of_spin[spin(s)];
        let n = size(s);
        let mut bytes: Vec<u8> = last.k.iter().flat_map(|v| v.to_le_bytes()).collect();
        bytes.extend(format!("{:<10.10}", last.name).as_bytes());
        bytes.extend((n as i32).to_le_bytes());
        bytes.extend((neig as i32).to_le_bytes());
        bytes.extend(last.weight.to_le_bytes());
        put(files[s], &bytes)?;
        let _ = writeln!(out.energy[s], "{k_text}{n:6}{neig:6}{weight_text}");
        let indices: Vec<u8> = point.indices[..n]
            .iter()
            .flatten()
            .flat_map(|i| i.to_le_bytes())
            .collect();
        put(files[s], &indices)?;
    }
    let _ = writeln!(out.energy_dummy, "{k_text}{:6}{neig:6}{weight_text}", 1);

    // the eigenvectors in the basis of lapw1: for each spin the states of that spin times their coefficients
    let zero = Complex64::new(0.0, 0.0);
    let turn = |j: usize, s: usize| {
        let point = &of_spin[spin(s)];
        let n = size(s);
        let mut v = vec![zero; n];
        if n > 0 {
            let coefficients = &solution.vectors[j][ne[0] * s..ne[0] * s + ne[s]];
            for (state, c) in point.vectors.iter().zip(coefficients) {
                for (x, a) in v.iter_mut().zip(state) {
                    *x += a * c;
                }
            }
        }
        v
    };
    let batch = (4 * threads).max(1);
    let mut j = 0;
    while j < neig {
        let end = (j + batch).min(neig);
        let turned: Vec<[Vec<Complex64>; 2]> = if threads <= 1 || !with_vectors {
            (j..end).map(|j| [turn(j, 0), turn(j, 1)]).collect()
        } else {
            let per = (end - j).div_ceil(threads);
            std::thread::scope(|scope| {
                let handles: Vec<_> = (j..end)
                    .step_by(per)
                    .map(|first| {
                        let turn = &turn;
                        scope.spawn(move || {
                            (first..(first + per).min(end))
                                .map(|j| [turn(j, 0), turn(j, 1)])
                                .collect::<Vec<_>>()
                        })
                    })
                    .collect();
                handles
                    .into_iter()
                    .flat_map(|h| h.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic)))
                    .collect()
            })
        };
        for (offset, pair) in turned.iter().enumerate() {
            let state = j + offset;
            for s in 0..2 {
                let mut bytes = (state as i32 + 1).to_le_bytes().to_vec();
                bytes.extend(solution.energies[state].to_le_bytes());
                put(files[s], &bytes)?;
                let _ = writeln!(out.energy[s], "{:12}{}", state + 1, list_real(solution.energies[state]));
                let mut bytes = Vec::with_capacity(16 * pair[s].len());
                for x in &pair[s] {
                    bytes.extend(x.re.to_le_bytes());
                    bytes.extend(x.im.to_le_bytes());
                }
                put(files[s], &bytes)?;
            }
        }
        j = end;
    }

    // the share of each spin in every state
    for s in 0..2 {
        for (j, vector) in solution.vectors.iter().enumerate() {
            let norm: f64 = vector[ne[0] * s..ne[0] * s + ne[s]]
                .iter()
                .map(Complex64::norm_sqr)
                .sum();
            out.norms[s].push_str(&exponential(norm, 20, 12, 'E'));
            if j % 4 == 3 || j + 1 == neig {
                out.norms[s].push('\n');
            }
        }
    }
    // eigenvalues far above everything, as the original writes them for programs that want a second file
    let mut ene = 1000.0 + solution.energies[neig - 1];
    for j in 0..neig {
        let _ = writeln!(out.energy_dummy, "{:12}{}", j + 1, list_real(ene));
        ene += f64::from(0.001f32);
    }
    out.eigenvalues.push(neig);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn eigenvalue_lists_end_as_the_formats_of_the_original_end_them() {
        let values: Vec<f64> = (0..41).map(f64::from).collect();
        assert_eq!(eigenvalue_lines(&values[..2], "  "), "      0.0000000    1.0000000\n");
        // a full line is followed by an empty one
        assert!(eigenvalue_lines(&values[..5], "  ").ends_with("4.0000000\n\n"));
        // after eight lines the format starts again with a new line
        let text = eigenvalue_lines(&values, " ");
        assert!(text.contains("39.0000000\n\n    40.0000000\n"));
        assert_eq!(eigenvalue_lines(&[], "  "), "\n");
    }

    #[test]
    fn sizes_come_from_the_heads_of_the_k_points() {
        let head = |n: usize, ne: usize| format!("{:57}{:10}{n:6}{ne:6}  1.0\n", "", "");
        let text = format!("e\nelo\n{}  1  0.1\n  2  0.2\n{}  1  0.3\n", head(40, 2), head(52, 1));
        assert_eq!(sizes(&text, 1), (52, 2));
    }
}
