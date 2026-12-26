//! The density of spin down of an antiferromagnet from that of spin up (`clmcopy` of WIEN2k), and the test of
//! the positions that goes with it (`struct_afm_check`).
//!
//! In an antiferromagnet a symmetry operation of the lattice that is not one of the magnetic structure turns
//! the atoms with spin up into those with spin down. `case.inclmcopy` ([`Rules`], written by `afminput`) names
//! the atoms that change places, the lattice harmonics that change their sign on the way, and the operation
//! itself. With it the density of spin down follows from that of spin up: in the spheres the atoms of a pair
//! take each other's expansion, and every Fourier coefficient is that of the rotated vector with the phase of
//! the translation. A calculation then needs `lapw1` and `lapw2` for one spin only (`runafm_lapw`).
//!
//! The same exchange is made in the record of `lapw2` ([`record`]): `case.scf2dn` is `case.scf2up` with the
//! lines of the atoms of a pair exchanged. The original builds these lines from columns of the lines it reads;
//! this is repeated column by column, also where it shortens a line, because the mixer and everything that
//! reads `case.scf` afterwards take the charges of spin down from there.
//!
//! One difference from the original, on purpose: the phases are kept in double precision. The original forms
//! them with `CMPLX(cos, sin)` without a kind, which is a single-precision number in Fortran, so that a phase
//! that is not 1, -1 or ±i is right to eight digits only (`docs/NUMERICAL_ALGORITHMS.md`).

use std::collections::HashMap;
use std::fmt::Write as _;
use wienx_core::fortran::{fixed_or_stars, read_columns, read_real, scientific};
use wienx_core::{Error, Result};
use wienx_crystal::Structure;

/// A lattice harmonic that becomes another one, with a factor.
#[derive(Clone, Debug, PartialEq)]
pub struct Change {
    /// `L` and `M` in the density of spin up (`L` negative for the sine combination).
    pub from: (i32, i32),
    /// `L` and `M` it is taken from.
    pub to: (i32, i32),
    /// The factor, usually -1.
    pub factor: f64,
}

/// Two atoms that change places (or one that stays, named twice).
#[derive(Clone, Debug, PartialEq)]
pub struct Pair {
    /// Number of the first atom, counted from one over the inequivalent atoms.
    pub first: usize,
    /// Number of the second atom.
    pub second: usize,
    /// The operation in Cartesian coordinates, for density matrices.
    pub matrix: [[f64; 3]; 3],
    /// The operation in lattice coordinates and its translation, where the file gives them (`afminput` of
    /// WIEN2k 24.1 does): what `struct_afm_check` tests the positions with.
    pub lattice: Option<([[i32; 3]; 3], [f64; 3])>,
    /// The lattice harmonics that change.
    pub changes: Vec<Change>,
}

/// The contents of `case.inclmcopy`.
#[derive(Clone, Debug, PartialEq)]
pub struct Rules {
    /// The atoms that change places.
    pub pairs: Vec<Pair>,
    /// The operation that turns spin up into spin down, one inner array for each line of the file.
    pub rotation: [[i32; 3]; 3],
    /// Its translation, one number from each line.
    pub translation: [f64; 3],
}

/// The lines of a file read as Fortran reads lists of numbers: as many as are asked for, from as many lines as
/// it takes; what follows them in the last line is left out.
struct Lists<'a> {
    lines: std::iter::Enumerate<std::str::Lines<'a>>,
}

impl Lists<'_> {
    /// `count` numbers, and the numbers that follow them in the same line.
    fn take(&mut self, count: usize, what: &str) -> Result<(Vec<f64>, Vec<f64>)> {
        let mut values = Vec::new();
        loop {
            let Some((number, line)) = self.lines.next() else {
                return Err(Error::Invalid(format!("the file ends where {what} should be")));
            };
            let mut words = line.split([' ', ',', '\t']).filter(|w| !w.is_empty());
            while values.len() < count {
                let Some(word) = words.next() else { break };
                let value = read_real(word).ok_or_else(|| Error::Parse {
                    line: number + 1,
                    message: format!("'{word}' where {what} should be"),
                })?;
                values.push(value);
            }
            if values.len() == count {
                let rest = words.map_while(read_real).collect();
                return Ok((values, rest));
            }
        }
    }

    fn whole(&mut self, count: usize, what: &str) -> Result<Vec<i32>> {
        let (values, _) = self.take(count, what)?;
        values
            .iter()
            .map(|v| {
                if v.fract() == 0.0 && v.abs() < 1.0e6 {
                    Ok(*v as i32)
                } else {
                    Err(Error::Invalid(format!(
                        "{v} where {what} should be: not a whole number"
                    )))
                }
            })
            .collect()
    }
}

impl std::str::FromStr for Rules {
    type Err = Error;

    fn from_str(text: &str) -> Result<Self> {
        let mut lists = Lists {
            lines: text.lines().enumerate(),
        };
        let count = lists.whole(1, "the number of atoms to change")?[0];
        if !(0..=10_000).contains(&count) {
            return Err(Error::Invalid(format!("{count} atoms to change")));
        }
        let mut pairs = Vec::new();
        for _ in 0..count {
            let atoms = lists.whole(2, "the two atoms that change places")?;
            if atoms.iter().any(|a| *a < 1) {
                return Err(Error::Invalid(format!(
                    "the atoms {} and {} to change: numbers count from one",
                    atoms[0], atoms[1]
                )));
            }
            let mut matrix = [[0.0; 3]; 3];
            let mut rows = Vec::new();
            for row in &mut matrix {
                let (values, rest) = lists.take(3, "a line of the symmetry operation")?;
                row.copy_from_slice(&values);
                rows.push(rest);
            }
            // the operation in lattice coordinates: three whole numbers and the translation after each line
            let lattice = rows
                .iter()
                .all(|r| r.len() >= 4 && r[..3].iter().all(|v| v.fract() == 0.0))
                .then(|| {
                    let mut rotation = [[0; 3]; 3];
                    let mut shift = [0.0; 3];
                    for (i, r) in rows.iter().enumerate() {
                        for j in 0..3 {
                            rotation[i][j] = r[j] as i32;
                        }
                        shift[i] = r[3];
                    }
                    (rotation, shift)
                });
            let number = lists.whole(1, "the number of LM to change")?[0];
            let mut changes = Vec::new();
            for _ in 0..number.max(0) {
                let (v, _) = lists.take(5, "L, M, the new L and M and the factor")?;
                changes.push(Change {
                    from: (v[0] as i32, v[1] as i32),
                    to: (v[2] as i32, v[3] as i32),
                    factor: v[4],
                });
            }
            pairs.push(Pair {
                first: atoms[0] as usize,
                second: atoms[1] as usize,
                matrix,
                lattice,
                changes,
            });
        }
        let mut rotation = [[0; 3]; 3];
        let mut translation = [0.0; 3];
        for (row, shift) in rotation.iter_mut().zip(&mut translation) {
            let (v, _) = lists.take(4, "a line of the operation between the spins")?;
            for j in 0..3 {
                if v[j].fract() != 0.0 {
                    return Err(Error::Invalid(format!(
                        "{} in the operation between the spins: not a whole number",
                        v[j]
                    )));
                }
                row[j] = v[j] as i32;
            }
            *shift = v[3];
        }
        Ok(Rules {
            pairs,
            rotation,
            translation,
        })
    }
}

impl Rules {
    /// The atom whose expansion `atom` takes: the other one of the last pair that names it, or itself.
    fn source(&self, atom: usize) -> usize {
        let mut from = atom;
        for pair in &self.pairs {
            if pair.first == atom {
                from = pair.second;
            } else if pair.second == atom {
                from = pair.first;
            }
        }
        from
    }

    fn check(&self, atoms: usize) -> Result<()> {
        match self.pairs.iter().find(|p| p.first > atoms || p.second > atoms) {
            Some(p) => Err(Error::Invalid(format!(
                "case.inclmcopy changes the atoms {} and {}, and the structure has {atoms}",
                p.first, p.second
            ))),
            None => Ok(()),
        }
    }
}

/// The whole number in the columns `from..to` (counted from zero) of a line; blank is zero, as in Fortran.
fn whole(line: &str, from: usize, to: usize, what: &str) -> Result<i32> {
    let end = line.len().min(to);
    let field = if from < end {
        line.get(from..end).unwrap_or("")
    } else {
        ""
    };
    let field = field.trim();
    if field.is_empty() {
        return Ok(0);
    }
    field
        .parse()
        .map_err(|_| Error::Invalid(format!("'{field}' where {what} should be")))
}

/// The harmonics and the radial functions of one sphere.
struct Sphere {
    lm: Vec<(i32, i32)>,
    values: Vec<Vec<f64>>,
}

type Complex = (f64, f64);

fn times(a: Complex, b: Complex) -> Complex {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

/// The vectors that the operations of the structure make of `g`, and for each the mean of the phases of the
/// operations that lead to it (`STERN`).
fn star(structure: &Structure, g: [i32; 3]) -> (Vec<[i32; 3]>, Vec<Complex>) {
    let two_pi = 2.0 * (-1.0f64).acos();
    let mut members: Vec<[i32; 3]> = Vec::new();
    let mut phases: Vec<Complex> = Vec::new();
    let mut counts: Vec<u32> = Vec::new();
    for op in &structure.operations {
        let mut angle = 0.0;
        let mut k = [0; 3];
        for j in 0..3 {
            angle += op.translation[j] * f64::from(g[j]) * two_pi;
            for l in 0..3 {
                k[j] += op.rotation[l][j] * g[l];
            }
        }
        let phase = (angle.cos(), angle.sin());
        if let Some(m) = members.iter().position(|member| *member == k) {
            phases[m].0 += phase.0;
            phases[m].1 += phase.1;
            counts[m] += 1;
        } else {
            members.push(k);
            phases.push(phase);
            counts.push(1);
        }
    }
    for (phase, count) in phases.iter_mut().zip(&counts) {
        phase.0 /= f64::from(*count);
        phase.1 /= f64::from(*count);
    }
    (members, phases)
}

/// A density file of spin down (`case.clmvaldn`, `case.clmdn`) from the text of the file of spin up.
///
/// The three lines at the head come out empty and the plane waves without the columns that the mixer adds,
/// as from the original.
///
/// # Errors
/// If the file is not a density of this structure, or if the rotated vector of a plane wave is not in the file.
pub fn density(rules: &Rules, structure: &Structure, text: &str) -> Result<String> {
    let atoms = structure.sites.len();
    rules.check(atoms)?;
    let mut lines = text.lines();
    let mut next = |what: &str| {
        lines
            .next()
            .ok_or_else(|| Error::Invalid(format!("the density file ends where {what} should be")))
    };
    for _ in 0..3 {
        next("its head")?;
    }
    let mut spheres = Vec::with_capacity(atoms);
    for site in &structure.sites {
        next("the line of an atom")?;
        let count = whole(next("the number of LM")?, 15, 18, "the number of LM")?;
        next("an empty line")?;
        next("an empty line")?;
        let mut sphere = Sphere {
            lm: Vec::new(),
            values: Vec::new(),
        };
        for _ in 0..count.max(0) {
            let line = next("L and M")?;
            sphere.lm.push((whole(line, 15, 18, "L")?, whole(line, 23, 25, "M")?));
            next("an empty line")?;
            let mut values = Vec::with_capacity(site.mesh_points);
            while values.len() < site.mesh_points {
                let line = next("the values of a radial function")?;
                let row = read_columns(line, 3, 19)
                    .filter(|r| !r.is_empty())
                    .ok_or_else(|| Error::Invalid(format!("no numbers in the line '{line}' of the density file")))?;
                values.extend(row);
            }
            values.truncate(site.mesh_points);
            sphere.values.push(values);
            next("an empty line")?;
            next("an empty line")?;
        }
        for _ in 0..4 {
            next("the end of an atom")?;
        }
        spheres.push(sphere);
    }

    let mut out = String::from("\n\n\n");
    for atom in 1..=atoms {
        let from = rules.source(atom);
        let sphere = &spheres[from - 1];
        let _ = writeln!(out, "   ATOM NUMBER={atom:3}");
        let _ = write!(out, "   NUMBER OF LM{:3}\n\n\n", sphere.lm.len());
        for (first, lm) in sphere.lm.iter().enumerate() {
            let _ = write!(out, "   CLM(R) FOR L{:3}   M={:2}\n\n", lm.0, lm.1);
            // the first rule of a pair with this atom that names this harmonic, on either side
            let mut found = (first, 1.0);
            'pairs: for pair in rules.pairs.iter().filter(|p| p.first == from || p.second == from) {
                for change in &pair.changes {
                    let other = if *lm == change.from {
                        change.to
                    } else if *lm == change.to {
                        change.from
                    } else {
                        continue;
                    };
                    if let Some(second) = sphere.lm.iter().position(|x| *x == other) {
                        found = (second, change.factor);
                        break 'pairs;
                    }
                }
            }
            let (second, factor) = found;
            for row in sphere.values[second].chunks(4) {
                out.push_str("   ");
                for value in row {
                    let value = if (factor - 1.0).abs() < 1.0e-7 {
                        *value
                    } else if (factor + 1.0).abs() < 1.0e-7 {
                        -*value
                    } else {
                        factor * *value
                    };
                    out.push_str(&scientific(value, 19, 12));
                }
                out.push('\n');
            }
            out.push_str("\n\n");
        }
        out.push_str("\n\n\n\n");
    }

    // a file without plane waves ends here
    if lines.next().is_none() {
        return Ok(out);
    }
    let mut next = |what: &str| {
        lines
            .next()
            .ok_or_else(|| Error::Invalid(format!("the density file ends where {what} should be")))
    };
    next("an empty line")?;
    let line = next("the number of plane waves")?;
    let field = |from: usize, to: usize| line.get(from..line.len().min(to)).unwrap_or("").trim().parse::<usize>();
    let count = field(9, 19)
        .or_else(|_| field(13, 19))
        .map_err(|_| Error::Invalid(format!("no number of plane waves in the line '{line}'")))?;
    let _ = write!(out, "\n\n         {count:10} NUMBER OF PW\n");
    let mut vectors: Vec<[i32; 3]> = Vec::with_capacity(count);
    let mut coefficients: Vec<Complex> = Vec::with_capacity(count);
    for _ in 0..count {
        let line = next("a plane wave")?;
        vectors.push([
            whole(line, 3, 8, "a plane wave")?,
            whole(line, 8, 13, "a plane wave")?,
            whole(line, 13, 18, "a plane wave")?,
        ]);
        let number = |from: usize| {
            line.get(from..line.len().min(from + 19))
                .and_then(read_real)
                .ok_or_else(|| Error::Invalid(format!("no coefficient in the line '{line}' of the density file")))
        };
        coefficients.push((number(18)?, number(37)?));
    }
    let mut place: HashMap<[i32; 3], Vec<usize>> = HashMap::new();
    for (i, k) in vectors.iter().enumerate() {
        place.entry(*k).or_default().push(i);
    }
    let two_pi = 2.0 * (-1.0f64).acos();
    for (j, k) in vectors.iter().enumerate() {
        let mut angle = 0.0;
        let mut rotated = [0; 3];
        for a in 0..3 {
            angle += rules.translation[a] * f64::from(k[a]);
            for l in 0..3 {
                rotated[a] += rules.rotation[l][a] * k[l];
            }
        }
        let angle = -angle * two_pi;
        let shift = (angle.cos(), angle.sin());
        let (members, phases) = star(structure, rotated);
        // the vector of the file that stands for the star; the original looks near this vector first
        let mut found: Vec<usize> = members.iter().filter_map(|m| place.get(m)).flatten().copied().collect();
        found.sort_unstable();
        let near = |width: usize| found.iter().copied().find(|i| i.abs_diff(j) <= width);
        let Some(i) = near(40).or_else(|| near(200)).or_else(|| found.first().copied()) else {
            return Err(Error::Invalid(format!(
                "the plane wave {} {} {} turns into {} {} {}, which is not in the density file: the operation \
                 of case.inclmcopy does not fit the symmetry of the structure",
                k[0], k[1], k[2], rotated[0], rotated[1], rotated[2]
            )));
        };
        let member = members
            .iter()
            .position(|m| *m == vectors[i])
            .ok_or_else(|| Error::Invalid("a plane wave is not in its own star".into()))?;
        let value = times(times(coefficients[i], shift), phases[member]);
        let _ = writeln!(
            out,
            "   {:5}{:5}{:5}{}{}",
            k[0],
            k[1],
            k[2],
            scientific(value.0, 19, 12),
            scientific(value.1, 19, 12)
        );
    }
    Ok(out)
}

/// A line as the original holds it: 120 columns.
fn held(line: &str) -> String {
    let mut text: String = line.chars().take(120).collect();
    let length = text.chars().count();
    text.extend(std::iter::repeat_n(' ', 120 - length));
    text
}

/// The columns `from..=to` of a line, counted from one.
fn columns(line: &str, from: usize, to: usize) -> String {
    line.chars().skip(from - 1).take(to + 1 - from).collect()
}

fn label(line: &str) -> String {
    columns(line, 2, 4)
}

/// The number of the atom in a line of the record (`:POS001:`).
fn atom_of(line: &str) -> usize {
    columns(line, 5, 7).trim().parse().unwrap_or(0)
}

/// The record of `lapw2` for spin down (`case.scf2dn`) from that of spin up: the lines of the atoms of a pair
/// change places and take the number of the other atom; the forces of the valence states are exchanged and
/// turned with the operation. `atoms` is the number of inequivalent atoms.
///
/// The text is that of the original, with its lines of 120, 92, 79 and 78 columns. What the original leaves out is
/// left out here too: the lines of an atom that no pair names, and the lines after the atoms (`:CHA  :`,
/// `:SUM  :`) if the last atom takes the lines of the atom that stands last in the file.
#[must_use]
pub fn record(rules: &Rules, atoms: usize, text: &str) -> String {
    let lines: Vec<String> = text.lines().map(held).collect();
    let mut out = String::new();
    let mut put = |line: &str| {
        out.push_str(line);
        out.push('\n');
    };
    // the head, up to the first atom
    let mut at = 0;
    loop {
        let Some(line) = lines.get(at) else { return out };
        at += 1;
        if label(line) == "POS" {
            break;
        }
        put(line);
    }
    for atom in 1..=atoms {
        for pair in rules.pairs.iter().filter(|p| p.first == atom || p.second == atom) {
            // the line of the position is that of the atom itself
            let Some(own) = lines.iter().find(|l| label(l) == "POS" && atom_of(l) == atom) else {
                return out;
            };
            put(&format!(
                "{}{atom:03}{}{atom:3}{}",
                columns(own, 1, 4),
                columns(own, 8, 15),
                columns(own, 19, 79)
            ));
            let other = if atom == pair.second { pair.first } else { pair.second };
            // the rest is that of the other atom
            let Some(start) = lines.iter().position(|l| label(l) == "POS" && atom_of(l) == other) else {
                return out;
            };
            at = start + 1;
            let mut read = || {
                let line = lines.get(at);
                at += 1;
                line
            };
            let charge = loop {
                let Some(line) = read() else { return out };
                if line.starts_with(':') {
                    break line;
                }
                put(line);
            };
            put(&format!(
                "{}{atom:03}{}{atom:3}{}",
                columns(charge, 1, 4),
                columns(charge, 8, 44),
                columns(charge, 48, 78)
            ));
            let Some(line) = read() else { return out };
            put(&format!(
                "{}{atom:03}{}{atom:4}{}",
                columns(line, 1, 4),
                columns(line, 8, 32),
                columns(line, 37, 79)
            ));
            let Some(line) = read() else { return out };
            put(&format!("{}{atom:03}{}", columns(line, 1, 4), columns(line, 8, 92)));
            for _ in 0..2 {
                let Some(line) = read() else { return out };
                put(line);
                let Some(line) = read() else { return out };
                put(&format!("{}{atom:03}{}", columns(line, 1, 4), columns(line, 8, 79)));
            }
            loop {
                let Some(line) = read() else { return out };
                match label(line).as_str() {
                    "POS" | "CHA" => break,
                    "VZZ" => {
                        put(&format!(
                            "{}{atom:03}{}{atom:4}{}",
                            columns(line, 1, 4),
                            columns(line, 8, 26),
                            columns(line, 31, 76)
                        ));
                        break;
                    }
                    _ => put(line),
                }
            }
        }
    }
    // the sums of the cell, from where the reading stopped
    loop {
        let Some(line) = lines.get(at) else { return out };
        at += 1;
        if columns(line, 1, 7) == ":CHA  :" {
            put(line);
            break;
        }
    }
    loop {
        let Some(line) = lines.get(at) else { return out };
        at += 1;
        put(line);
        if columns(line, 1, 7) == ":SUM  :" {
            break;
        }
    }
    // forces: kept, to be written for the other atom of a pair
    let mut valence = vec![[0.0; 4]; atoms];
    let mut total = vec![[0.0; 4]; atoms];
    let mut forces = false;
    for line in &lines[at.min(lines.len())..] {
        let kind = label(line);
        if kind == "FVA" || kind == "FSU" {
            forces = true;
            let numbers: Vec<f64> = columns(line, 18, 120)
                .split([' ', ','])
                .filter(|w| !w.is_empty())
                .map_while(read_real)
                .collect();
            let atom = atom_of(line);
            if (1..=atoms).contains(&atom) && numbers.len() >= 4 {
                let kept = if kind == "FVA" { &mut valence } else { &mut total };
                kept[atom - 1].copy_from_slice(&numbers[..4]);
            }
        } else if columns(line, 8, 10) != "VAL" {
            put(line);
        }
    }
    if !forces {
        return out;
    }
    for (name, kept, head) in [("FVA", &valence, true), ("FSU", &total, false)] {
        for atom in 1..=atoms {
            let mut from = atom;
            for pair in &rules.pairs {
                if pair.first == atom {
                    from = pair.second;
                }
                if pair.second == atom {
                    from = pair.first;
                }
            }
            // a harmonic of L = 1 that changes its sign turns the component of the force with it
            let mut sign = [1.0; 3];
            for pair in rules.pairs.iter().filter(|p| p.first == from || p.second == from) {
                for change in &pair.changes {
                    match change.from {
                        (1, 1) => sign[0] = -1.0,
                        (-1, 1) => sign[1] = -1.0,
                        (1, 0) => sign[2] = -1.0,
                        _ => {}
                    }
                }
            }
            if head {
                put("       VALENCE-FORCE IN mRy/a.u. = |F|    Fx             Fy             Fz");
            }
            let f = kept[from - 1];
            put(&format!(
                ":{name}{atom:03}: {atom:3}.ATOM{}{}{}{}",
                fixed_or_stars(f[0], 20, 12),
                fixed_or_stars(f[1] * sign[0], 20, 12),
                fixed_or_stars(f[2] * sign[1], 20, 12),
                fixed_or_stars(f[3] * sign[2], 20, 12)
            ));
        }
    }
    out
}

/// What the test of the positions found.
#[derive(Clone, Debug, PartialEq)]
pub struct Positions {
    /// The text of `case.outputstruct_afm_check`.
    pub report: String,
    /// The struct file with the positions that the operation gives, if one of them was not where the operation
    /// puts it (within 1e-7 of a lattice constant); `None` if the structure can stay as it is.
    pub adapted: Option<String>,
}

/// Tests that the operation of `case.inclmcopy` turns every atom of a pair into its partner
/// (`struct_afm_check`), and gives the struct file with the positions of the second atoms made so if it does
/// not. `text` is the struct file that `structure` was read from.
///
/// The original writes the adapted file anew from all it has read; here the positions are replaced in the
/// text and the block of precise positions is written after it as the original writes it, so that everything
/// else stays as it is in the file.
///
/// One difference from the original, on purpose: it reads the rows of the operation between the spins into
/// the columns of its matrix (which is what `clmcopy` needs for the plane waves) and multiplies the positions
/// with that, the transposed rotation. For a rotation whose matrix is not symmetric (a threefold, fourfold or
/// sixfold axis) the image is then a wrong one, positions of the second atom are "adapted" that were right,
/// and the struct file no longer fits its local rotation matrices and the rules. Here the operation acts on
/// positions as `afminput` takes it and as the struct file writes its own
/// (`docs/NUMERICAL_ALGORITHMS.md`, D-35). And a position that is the image shifted by a centring translation
/// of the lattice is the image: the original knows no centring and writes the shifted copy into the file.
///
/// # Errors
/// If the rules name atoms that the structure does not have, or give no operation in lattice coordinates for a
/// pair of two different atoms.
pub fn check_positions(rules: &Rules, structure: &Structure, text: &str) -> Result<Positions> {
    rules.check(structure.sites.len())?;
    let wrap = |x: f64| {
        if x > 0.999_999_999_999_99 {
            x - 1.0
        } else if x < -0.000_000_000_000_1 {
            x + 1.0
        } else {
            x
        }
    };
    let centrings: &[[f64; 3]] = match structure.lattice.trim() {
        "F" => &[[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]],
        "B" => &[[0.5, 0.5, 0.5]],
        "CXY" => &[[0.5, 0.5, 0.0]],
        "CXZ" => &[[0.5, 0.0, 0.5]],
        "CYZ" => &[[0.0, 0.5, 0.5]],
        _ => &[],
    };
    let first_of = |atom: usize| -> usize { structure.sites[..atom - 1].iter().map(|s| s.positions.len()).sum() };
    let mut positions: Vec<[f64; 3]> = structure.sites.iter().flat_map(|s| s.positions.clone()).collect();
    let mut report = String::new();
    let mut changed = false;
    for (number, pair) in rules.pairs.iter().enumerate() {
        let _ = writeln!(
            report,
            "Case {:3}: atom {:3}   interchanged with {:3}",
            number + 1,
            pair.first,
            pair.second
        );
        if pair.first == pair.second {
            continue;
        }
        let Some((rotation, shift)) = &pair.lattice else {
            return Err(Error::Invalid(format!(
                "case.inclmcopy gives no operation in lattice coordinates for the atoms {} and {}; it is from \
                 an older afminput and has to be made anew",
                pair.first, pair.second
            )));
        };
        let (one, two) = (first_of(pair.first), first_of(pair.second));
        let count = structure.sites[pair.first - 1].positions.len();
        if structure.sites[pair.second - 1].positions.len() < count {
            return Err(Error::Invalid(format!(
                "the atoms {} and {} of case.inclmcopy have different numbers of positions",
                pair.first, pair.second
            )));
        }
        for i in 0..count {
            let p = positions[one + i];
            let mut turned = [0.0; 3];
            for a in 0..3 {
                // the operation as afminput takes it and as the struct file writes its own: each row of the
                // file gives one coordinate of the image (the original multiplies by the columns, D-35)
                turned[a] = wrap(
                    f64::from(rules.rotation[a][0]) * p[0]
                        + f64::from(rules.rotation[a][1]) * p[1]
                        + f64::from(rules.rotation[a][2]) * p[2]
                        + rules.translation[a],
                );
            }
            let mut new = [0.0; 3];
            for a in 0..3 {
                new[a] = wrap(
                    f64::from(rotation[a][0]) * turned[0]
                        + f64::from(rotation[a][1]) * turned[1]
                        + f64::from(rotation[a][2]) * turned[2]
                        + shift[a],
                );
            }
            let apart = |centring: &[f64; 3]| {
                (0..3).any(|a| {
                    let mut delta = new[a] + centring[a] - positions[two + i][a];
                    delta -= delta.round();
                    delta.abs() >= 0.000_000_1
                })
            };
            let off = apart(&[0.0; 3]);
            // the same atom, written in the copy of the cell that the centring of the lattice gives: it stays
            if off && centrings.iter().any(|c| !apart(c)) {
                continue;
            }
            if off {
                changed = true;
                let old = positions[two + i];
                let _ = writeln!(
                    report,
                    " Position not stricktly AFM by symmetry. Symmetry enforced and positions changed"
                );
                let f = |x: f64| fixed_or_stars(x, 11, 8);
                let _ = writeln!(
                    report,
                    " from{}{}{} to{}{}{}",
                    f(old[0]),
                    f(old[1]),
                    f(old[2]),
                    f(new[0]),
                    f(new[1]),
                    f(new[2])
                );
            }
            positions[two + i] = new;
        }
    }
    if !changed {
        return Ok(Positions { report, adapted: None });
    }
    // The positions in the text: the lines `ATOM   1: X=0.12345678 Y=... Z=...` in their order, with eight
    // decimals inside the cell, and after the file the block of precise positions, as the original writes it.
    let before: Vec<[f64; 3]> = structure.sites.iter().flat_map(|s| s.positions.clone()).collect();
    let mut adapted = String::with_capacity(text.len() + 64 * positions.len());
    let mut index = 0;
    for line in text.lines() {
        if line.starts_with("Precise positions") {
            break;
        }
        if line.get(8..12) == Some(": X=") && line.len() >= 48 && index < positions.len() {
            let inside = |x: f64| {
                let x = x % 1.0;
                fixed_or_stars(if x < 0.0 { x + 1.0 } else { x }, 10, 8)
            };
            let p = positions[index];
            let _ = writeln!(
                adapted,
                "{}{} Y={} Z={}{}",
                &line[..12],
                inside(p[0]),
                inside(p[1]),
                inside(p[2]),
                &line[48..]
            );
            index += 1;
            continue;
        }
        adapted.push_str(line);
        adapted.push('\n');
    }
    adapted.push_str("Precise positions\n");
    for (p, old) in positions.iter().zip(&before) {
        for a in 0..3 {
            // a position that was outside the cell stays there
            let x = if p[a] - old[a] > 0.9999 {
                p[a] - 1.0
            } else if p[a] - old[a] < -0.9999 {
                p[a] + 1.0
            } else {
                p[a]
            };
            adapted.push_str(&fixed_or_stars(x, 20, 15));
        }
        adapted.push('\n');
    }
    Ok(Positions {
        report,
        adapted: Some(adapted),
    })
}
