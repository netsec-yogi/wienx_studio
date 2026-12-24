//! Reader and writer for `case.struct`.
//!
//! The format is fixed-column Fortran. Reading follows `SRC_lapw0/readstruct.f`, writing follows
//! `SRC_symmetry` (`strwri.f`).

use crate::structure::{Site, Structure, SymmetryOperation};
use std::fmt::Write as _;
use std::str::FromStr;
use wien2k_core::{Error, Result};

const PRECISE: &str = "Precise positions";

struct Lines<'a> {
    lines: std::str::Lines<'a>,
    number: usize,
}

impl<'a> Lines<'a> {
    fn next(&mut self, what: &str) -> Result<Line<'a>> {
        self.number += 1;
        match self.lines.next() {
            Some(text) => Ok(Line {
                text,
                number: self.number,
            }),
            None => Err(Error::Parse {
                line: self.number,
                message: format!("file ends where {what} was expected"),
            }),
        }
    }
}

#[derive(Clone, Copy)]
struct Line<'a> {
    text: &'a str,
    number: usize,
}

impl<'a> Line<'a> {
    /// Columns `start..start+width` (zero-based), clipped to the line.
    fn field(&self, start: usize, width: usize) -> &'a str {
        let end = (start + width).min(self.text.len());
        self.text.get(start.min(end)..end).unwrap_or("")
    }

    fn error(&self, message: String) -> Error {
        Error::Parse {
            line: self.number,
            message,
        }
    }

    /// Fortran `Iw`: blank reads as zero.
    fn int(&self, start: usize, width: usize, what: &str) -> Result<i32> {
        let t = self.field(start, width).trim();
        if t.is_empty() {
            return Ok(0);
        }
        t.parse()
            .map_err(|_| self.error(format!("{what}: '{t}' is not an integer")))
    }

    /// Fortran `Fw.d`: blank reads as zero; without a decimal point the last `d` digits are decimals.
    fn real(&self, start: usize, width: usize, decimals: i32, what: &str) -> Result<f64> {
        let t = self.field(start, width).trim();
        if t.is_empty() {
            return Ok(0.0);
        }
        let value = f64::from_str(&t.replace(['d', 'D'], "e"))
            .ok()
            .filter(|v| v.is_finite())
            .ok_or_else(|| self.error(format!("{what}: '{t}' is not a number")))?;
        Ok(if t.contains('.') {
            value
        } else {
            value / 10f64.powi(decimals)
        })
    }

    fn position(&self) -> Result<[f64; 3]> {
        Ok([
            self.real(12, 10, 8, "X")?,
            self.real(25, 10, 8, "Y")?,
            self.real(38, 10, 8, "Z")?,
        ])
    }
}

impl FromStr for Structure {
    type Err = Error;

    fn from_str(text: &str) -> Result<Self> {
        if !text.is_ascii() {
            let line = text.lines().position(|l| !l.is_ascii()).unwrap_or(0) + 1;
            return Err(Error::Parse {
                line,
                message: "non-ASCII character in a fixed-column file".into(),
            });
        }
        let mut lines = Lines {
            lines: text.lines(),
            number: 0,
        };
        let title = lines.next("the title")?.text.trim_end().to_string();
        let head = lines.next("the lattice line")?;
        let lattice = head.field(0, 4).trim().to_string();
        let count = head.int(27, 3, "number of atoms")?;
        if count < 1 {
            return Err(head.error(format!("number of inequivalent atoms is {count}")));
        }
        let space_group = head.field(30, usize::MAX - 30).trim().to_string();
        let mode = lines
            .next("the calculation mode")?
            .field(13, usize::MAX - 13)
            .trim_end()
            .to_string();
        let cell = lines.next("the lattice constants")?;
        let mut c = [0.0; 6];
        for (i, v) in c.iter_mut().enumerate() {
            *v = cell.real(10 * i, 10, 6, "lattice constant")?;
        }
        for v in &mut c[3..] {
            if v.abs() < 1e-5 {
                *v = 90.0; // blank angles mean 90 degrees
            }
        }

        let sites = (0..count).map(|_| read_site(&mut lines)).collect::<Result<Vec<_>>>()?;
        let mut structure = Structure {
            title,
            lattice,
            space_group,
            mode,
            lengths: [c[0], c[1], c[2]],
            angles: [c[3], c[4], c[5]],
            sites,
            operations: Vec::new(),
        };
        if let Ok(line) = lines.next("the number of symmetry operations") {
            for _ in 0..line.int(0, 4, "number of symmetry operations")? {
                structure.operations.push(read_operation(&mut lines)?);
            }
            read_precise_positions(&mut lines, &mut structure);
        }
        Ok(structure)
    }
}

fn read_site(lines: &mut Lines) -> Result<Site> {
    let first = lines.next("an atom")?;
    let index = first.int(4, 4, "atom number")?;
    let mut positions = vec![first.position()?];
    let line = lines.next("the multiplicity")?;
    let (mult, isplit) = (line.int(15, 2, "multiplicity")?, line.int(34, 2, "ISPLIT")?);
    if mult < 1 {
        return Err(line.error(format!("multiplicity is {mult}")));
    }
    for _ in 1..mult {
        positions.push(lines.next("an equivalent atom")?.position()?);
    }
    let line = lines.next("the atom name and mesh")?;
    let points = line.int(15, 5, "NPT")?;
    let mut local_rotation = [[0.0; 3]; 3];
    let site = Site {
        index,
        positions,
        isplit,
        name: line.field(0, 10).trim_end().to_string(),
        mesh_points: usize::try_from(points).map_err(|_| line.error(format!("NPT is {points}")))?,
        r0: line.real(25, 10, 9, "R0")?,
        rmt: line.real(40, 10, 5, "RMT")?,
        z: line.real(55, 10, 5, "Z")?,
        local_rotation,
    };
    for row in &mut local_rotation {
        let line = lines.next("the local rotation matrix")?;
        for (j, v) in row.iter_mut().enumerate() {
            *v = line.real(20 + 10 * j, 10, 8, "local rotation")?;
        }
    }
    Ok(Site { local_rotation, ..site })
}

fn read_operation(lines: &mut Lines) -> Result<SymmetryOperation> {
    let mut op = SymmetryOperation {
        rotation: [[0; 3]; 3],
        translation: [0.0; 3],
    };
    for i in 0..3 {
        let line = lines.next("a symmetry operation")?;
        for (j, v) in op.rotation[i].iter_mut().enumerate() {
            *v = line.int(2 * j, 2, "rotation")?;
        }
        op.translation[i] = line.real(6, 11, 8, "translation")?;
    }
    lines.next("the operation number")?;
    Ok(op)
}

/// Optional full-precision positions. As in WIEN2k, reading stops at the first one that disagrees
/// with the rounded position, because the block is then out of date.
fn read_precise_positions(lines: &mut Lines, structure: &mut Structure) {
    if !lines.next("").is_ok_and(|l| l.text.starts_with(PRECISE)) {
        return;
    }
    for p in structure.sites.iter_mut().flat_map(|s| &mut s.positions) {
        let Ok(line) = lines.next("") else { return };
        let v: Vec<f64> = line
            .text
            .split_whitespace()
            .filter_map(|t| t.replace(['d', 'D'], "e").parse().ok())
            .collect();
        let [x, y, z] = v[..] else { return };
        let new = [x, y, z];
        if new
            .iter()
            .zip(&*p)
            .any(|(a, b)| (a.rem_euclid(1.0) - b.rem_euclid(1.0)).abs() > 1e-8)
        {
            return;
        }
        *p = new;
    }
}

impl Structure {
    /// Text in `case.struct` format.
    ///
    /// Positions are rounded to 8 decimals. If that loses digits, a `Precise positions` block that
    /// WIEN2k understands is added, so writing and reading back preserves them.
    ///
    /// # Errors
    /// If a value does not fit its fixed-width column.
    pub fn to_struct_file(&self) -> Result<String> {
        let mut o = String::new();
        let w = &mut o;
        // Writing to a String cannot fail.
        let _ = writeln!(w, "{:<80}", self.title);
        let _ = writeln!(
            w,
            "{:<4}LATTICE,NONEQUIV.ATOMS:{:3} {}",
            self.lattice,
            self.sites.len(),
            self.space_group
        );
        let _ = writeln!(w, "MODE OF CALC={}", self.mode);
        for v in self.lengths.iter().chain(&self.angles) {
            w.push_str(&fixed(*v, 10, 6)?);
        }
        w.push('\n');
        let place = |p: &[f64; 3]| -> Result<String> {
            Ok(format!(
                "X={} Y={} Z={}",
                fixed(p[0], 10, 8)?,
                fixed(p[1], 10, 8)?,
                fixed(p[2], 10, 8)?
            ))
        };
        for s in &self.sites {
            if s.positions.len() > 99 || s.name.len() > 10 {
                return Err(Error::Invalid(format!(
                    "atom {}: name or multiplicity too long for the format",
                    s.name
                )));
            }
            for (i, p) in s.positions.iter().enumerate() {
                let _ = writeln!(
                    w,
                    "{}{:4}: {}",
                    if i == 0 { "ATOM" } else { "    " },
                    s.index,
                    place(p)?
                );
                if i == 0 {
                    let _ = writeln!(
                        w,
                        "          MULT={:2}          ISPLIT={:2}",
                        s.positions.len(),
                        s.isplit
                    );
                }
            }
            let decimals = shortest(s.z, 1, 5);
            let charge = fixed(s.z, decimals + 4, decimals)?;
            let _ = writeln!(
                w,
                "{:<10} NPT={:5}  R0={} RMT={}   Z:{}",
                s.name,
                s.mesh_points,
                fixed(s.r0, 10, 8)?,
                fixed(s.rmt, 10, shortest(s.rmt, 4, 5))?,
                charge
            );
            for (i, row) in s.local_rotation.iter().enumerate() {
                let _ = write!(w, "{:<20}", if i == 0 { "LOCAL ROT MATRIX:" } else { "" });
                for v in row {
                    w.push_str(&fixed(*v, 10, 7)?);
                }
                w.push('\n');
            }
        }
        let _ = writeln!(w, "{:4}      NUMBER OF SYMMETRY OPERATIONS", self.operations.len());
        for (n, op) in self.operations.iter().enumerate() {
            for (row, t) in op.rotation.iter().zip(op.translation) {
                let _ = writeln!(w, "{:2}{:2}{:2}{}", row[0], row[1], row[2], fixed(t, 11, 8)?);
            }
            let _ = writeln!(w, "{:8}", n + 1);
        }
        let all = || self.sites.iter().flat_map(|s| &s.positions);
        if all().flatten().any(|x| format!("{x:.8}").parse() != Ok(*x)) {
            let _ = writeln!(w, "{PRECISE}");
            for p in all() {
                let _ = writeln!(w, "{:24.17} {:24.17} {:24.17}", p[0], p[1], p[2]);
            }
        }
        Ok(o)
    }
}

/// Fewest decimals from `min` to `max` that preserve `v`, so output looks like WIEN2k's own.
fn shortest(v: f64, min: usize, max: usize) -> usize {
    (min..max).find(|&d| format!("{v:.d$}").parse() == Ok(v)).unwrap_or(max)
}

/// Fortran `Fw.d`, failing instead of printing asterisks.
fn fixed(v: f64, width: usize, decimals: usize) -> Result<String> {
    let s = format!("{v:width$.decimals$}");
    if s.len() > width || !v.is_finite() {
        return Err(Error::Invalid(format!(
            "{v} does not fit a field of width {width} with {decimals} decimals"
        )));
    }
    Ok(s)
}
