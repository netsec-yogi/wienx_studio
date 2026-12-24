//! Input files of `dstart` and the layout of the density file it writes.

use crate::angular::LMAX2;
use crate::lattice::Cell;
use crate::stars::Operation;
use crate::superposition::{Atom, Input, NPT};
use wienx_core::fortran::{read_columns, read_real, scientific};
use wienx_core::radial_file::format_values;
use wienx_core::{Error, Result};
use wienx_crystal::Structure;

/// Lattice harmonics of one atom as `(L, M)`.
pub type LmList = Vec<(i32, i32)>;

fn parse(line: usize, message: impl Into<String>) -> Error {
    Error::Parse {
        line,
        message: message.into(),
    }
}

/// First list-directed number of a line.
fn first_number(text: &str, line: usize, what: &str) -> Result<f64> {
    text.lines()
        .nth(line - 1)
        .and_then(|l| l.split(|c: char| c.is_whitespace() || c == ',').find(|t| !t.is_empty()))
        .and_then(read_real)
        .ok_or_else(|| parse(line, format!("{what} expected")))
}

/// `RKMAX` from the second line of `case.in1`.
///
/// # Errors
/// If the line does not start with a number.
pub fn read_rkmax(in1: &str) -> Result<f64> {
    first_number(in1, 2, "R-MT*K-MAX")
}

/// LM lists of all atoms and `GMAX` from `case.in2`. `GMAX` is 12 unless the file gives a value
/// above 6.
///
/// # Errors
/// If the file is too short or a list cannot be read.
pub fn read_in2(in2: &str, atoms: usize) -> Result<(Vec<LmList>, f64)> {
    const NCOM: usize = 121;
    let lines: Vec<&str> = in2.lines().collect();
    let mut lists = Vec::with_capacity(atoms);
    for ia in 0..atoms {
        let number = 4 + ia;
        let line = lines.get(number - 1).ok_or_else(|| parse(number, "LM list expected"))?;
        let field = |from: usize, width: usize| -> Result<i32> {
            let text = line.get(from..(from + width).min(line.len())).unwrap_or("").trim();
            if text.is_empty() {
                Ok(0)
            } else {
                text.parse()
                    .map_err(|_| parse(number, format!("\"{text}\" is not an integer")))
            }
        };
        let mut lm = Vec::new();
        for n in 0..NCOM {
            let (l, m) = (field(5 * n, 3)?, field(5 * n + 3, 2)?);
            if n > 0 && l == 0 {
                break;
            }
            if l.unsigned_abs() as usize > LMAX2 || m.unsigned_abs() > l.unsigned_abs() {
                return Err(parse(
                    number,
                    format!("L = {l}, M = {m} is outside the range of dstart (L up to {LMAX2})"),
                ));
            }
            lm.push((l, m));
        }
        lists.push(lm);
    }
    // A list-directed read skips blank lines.
    let mut gmax = 12.0;
    if let Some(offset) = lines.iter().skip(3 + atoms).position(|l| !l.trim().is_empty()) {
        let given = first_number(in2, 4 + atoms + offset, "GMAX")?;
        if given > 6.0 {
            gmax = given;
        }
    }
    Ok((lists, gmax))
}

/// Order of the angular rule: 7 unless the second line of `case.in0` gives a number after `IFFT`.
pub fn read_luse(in0: &str) -> usize {
    let mut luse = 7;
    let Some(line) = in0.lines().nth(1) else { return luse };
    let line: String = line.chars().take(95).collect();
    for (i, _) in line.match_indices("IFFT").filter(|(i, _)| *i < 80) {
        let rest: String = line[i + 4..].chars().take(11).collect();
        match rest
            .split(|c: char| c.is_whitespace() || c == ',')
            .find(|t| !t.is_empty())
            .map(str::parse::<i32>)
        {
            Some(Ok(n)) => luse = n.max(0) as usize,
            _ => break,
        }
    }
    luse
}

/// Smoothing mode from `case.indstart`; 0 if the file is empty.
///
/// # Errors
/// If the file does not start with an integer.
pub fn read_smoothing(indstart: &str) -> Result<i32> {
    match indstart
        .split(|c: char| c.is_whitespace() || c == ',')
        .find(|t| !t.is_empty())
    {
        None => Ok(0),
        Some(t) => t
            .parse()
            .map_err(|_| parse(1, format!("\"{t}\" is not a smoothing mode"))),
    }
}

/// Atomic densities `4π r² ρ(r)` from `case.rsp`, on the mesh of each atom continued beyond the
/// sphere. Values below 1e-15 are raised to that.
///
/// # Errors
/// If the file is malformed or an atom has more than 1000 points.
pub fn read_rsp(rsp: &str, atoms: usize) -> Result<Vec<Vec<f64>>> {
    let mut lines = rsp.lines().enumerate();
    let mut next = |what: &str| {
        lines
            .next()
            .map(|(n, l)| (n + 1, l))
            .ok_or_else(|| parse(0, format!("file ends before {what}")))
    };
    let mut densities = Vec::with_capacity(atoms);
    for ia in 0..atoms {
        let (number, head) = next("the header of an atom")?;
        let points: usize = head
            .get(43..48.min(head.len()))
            .and_then(|t| t.trim().parse().ok())
            .ok_or_else(|| parse(number, "number of mesh points expected in columns 44 to 48"))?;
        if points > NPT {
            return Err(parse(
                number,
                format!("atom {} has {points} mesh points, more than {NPT}", ia + 1),
            ));
        }
        for _ in 0..5 {
            next("the density")?;
        }
        let mut values = Vec::with_capacity(points);
        while values.len() < points {
            let (number, line) = next("the end of the density")?;
            let row = read_columns(line, 3, 19).ok_or_else(|| parse(number, "density values expected"))?;
            if row.is_empty() {
                return Err(parse(number, "density values expected"));
            }
            values.extend(row);
        }
        values.truncate(points);
        for _ in 0..6 {
            next("the end of the atom")?;
        }
        for v in &mut values {
            if *v < 1e-15 {
                *v = 1e-15;
            }
        }
        densities.push(values);
    }
    Ok(densities)
}

/// `SymmRot`: entries of a local rotation matrix that are within 1e-6 of a common irrational
/// value are set to it.
pub fn snap(rotation: &mut [[f64; 3]; 3]) {
    let targets = (2..=6)
        .map(|n| 1.0 / f64::from(n).sqrt())
        .chain([0.75f64.sqrt(), (2.0f64 / 3.0).sqrt()]);
    for t in targets {
        for x in rotation.iter_mut().flatten() {
            if (x.abs() - t).abs() < 1e-6 {
                *x = t.copysign(*x);
            }
        }
    }
}

/// Everything `dstart` needs, from the contents of its input files.
///
/// # Errors
/// If a file cannot be read or the files do not fit together.
pub fn input(structure: &Structure, in0: &str, in1: &str, in2: &str, rsp: &str, indstart: &str) -> Result<Input> {
    let cell = Cell::new(&structure.lattice, structure.lengths, structure.angles)?;
    let (lists, gmax) = read_in2(in2, structure.sites.len())?;
    let densities = read_rsp(rsp, structure.sites.len())?;
    let mut atoms = Vec::new();
    let mut positions = Vec::new();
    for ((site, lm), density) in structure.sites.iter().zip(lists).zip(densities) {
        let points = site.mesh_points;
        if points < 3 || points + 1 > NPT || !(site.r0 > 0.0 && site.rmt > site.r0) {
            return Err(Error::Invalid(format!(
                "atom {}: radial mesh with {points} points from {} to {} cannot be used",
                site.name, site.r0, site.rmt
            )));
        }
        if density.len() <= points {
            return Err(Error::Invalid(format!(
                "atom {}: the density in case.rsp ends inside the atomic sphere",
                site.name
            )));
        }
        let dx = (site.rmt / site.r0).ln() / (points - 1) as f64;
        let mut rotation = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                rotation[i][j] = site.local_rotation[j][i];
            }
        }
        snap(&mut rotation);
        let mut rho = density.clone();
        rho.resize(NPT, 0.0);
        atoms.push(Atom {
            name: site.name.clone(),
            cubic: site.index > 0,
            first: positions.len(),
            multiplicity: site.positions.len(),
            points,
            r0: site.r0,
            dx,
            rmt: site.r0 * (dx * (points - 1) as f64).exp(),
            z: site.z,
            rotation,
            lm,
            density_points: density.len(),
            density: rho,
        });
        positions.extend(site.positions.iter().copied());
    }
    let operations: Vec<Operation> = structure
        .operations
        .iter()
        .map(|op| {
            let mut rotation = [[0; 3]; 3];
            for j in 0..3 {
                for l in 0..3 {
                    rotation[j][l] = op.rotation[l][j];
                }
            }
            Operation {
                rotation,
                translation: op.translation,
            }
        })
        .collect();
    if operations.is_empty() {
        return Err(Error::Invalid("the struct file lists no symmetry operations".into()));
    }
    let inversion = operations
        .iter()
        .any(|op| op.rotation == [[-1, 0, 0], [0, -1, 0], [0, 0, -1]] && op.translation.iter().all(|t| t.abs() < 1e-5));
    Ok(Input {
        title: structure.title.clone(),
        cell,
        atoms,
        positions,
        operations,
        inversion,
        rkmax: read_rkmax(in1)?,
        gmax,
        angular_order: read_luse(in0),
        in0_first_line: in0.lines().next().unwrap_or("").to_string(),
        smoothing: read_smoothing(indstart)?,
    })
}

/// Head of a density file (`atom_write`, first atom).
pub fn density_head(input: &Input) -> String {
    let [a, b, c] = input.cell.lengths;
    format!(
        "                TOTAL CHARGE DENSITY GENERATED BY  0. ITERATION (NORM: CLM=CLM*R*R)\n {:<20.20}{:<4.4}{a:10.6}{b:10.6}{c:10.6}{:5}\n\n",
        input.title, input.cell.lattice, input.atoms[0].points
    )
}

/// Section of one atom: `clm[k]` holds the radial function of entry `k` of the LM list.
pub fn density_atom(number: usize, lm: &[(i32, i32)], clm: &[Vec<f64>]) -> String {
    let mut s = format!("   ATOMNUMBER ={number:3}\n   NUMBER OF LM{:3}\n\n\n", lm.len());
    for (&(l, m), values) in lm.iter().zip(clm) {
        s.push_str(&format!("   CLM(R) FOR L{l:3}   M={m:2}\n\n"));
        s.push_str(&format_values(values));
        s.push_str("\n\n");
    }
    s.push_str("\n\n\n\n");
    s
}

/// Plane-wave section. Stars beyond `coefficients.len()` get zero.
pub fn density_waves(vectors: &[[i32; 3]], coefficients: &[wienx_math::Complex64]) -> String {
    let mut s = format!(
        "   MIXED TOTAL CHARGE DENSITY IN INTERSTITIAL   NEW TOTAL CHARGE DENSITY\n\n         {:10} NUMBER OF PW\n",
        vectors.len()
    );
    for (j, k) in vectors.iter().enumerate() {
        let c = coefficients.get(j).copied().unwrap_or_default();
        s.push_str(&format!(
            "   {:5}{:5}{:5}{}{}\n",
            k[0],
            k[1],
            k[2],
            scientific(c.re, 19, 12),
            scientific(c.im, 19, 12)
        ));
    }
    s
}

/// `case.in0_std`: the first line of `case.in0` and the smallest FFT mesh for `lapw0`.
pub fn in0_std(first_line: &str, fft: [i32; 3]) -> String {
    format!(
        "{first_line:<80.80}\nNR2V      IFFT      (R2V)\n{:5}{:5}{:5}{:8.2}{:3} NCON 9  # min IFFT-parameters, enhancement factor, iprint, NCON n\n",
        fft[0], fft[1], fft[2], 2.0, 1
    )
}
