//! Files with functions on the radial meshes of all atoms: potentials (`vsp`, `vns`) and densities.
//!
//! Each function is written as `(3X,4ES19.12)`; headers have a fixed number of lines.

use crate::fortran::{read_columns, scientific};
use crate::{Error, Result};
use std::fmt::Write as _;

/// A radial function belonging to one lattice harmonic.
#[derive(Debug, Clone, PartialEq)]
pub struct Component {
    /// Angular momentum; negative for the harmonics with `sin(m phi)`.
    pub l: i32,
    /// Azimuthal quantum number.
    pub m: i32,
    /// Values on the mesh.
    pub values: Vec<f64>,
}

/// Values in the layout `(3X,4ES19.12)`.
pub fn format_values(values: &[f64]) -> String {
    let mut s = String::with_capacity(values.len() * 20);
    for row in values.chunks(4) {
        s.push_str("   ");
        for &v in row {
            s.push_str(&scientific(v, 19, 12));
        }
        s.push('\n');
    }
    s
}

struct Reader<'a> {
    lines: std::str::Lines<'a>,
    number: usize,
}

impl<'a> Reader<'a> {
    fn new(text: &'a str) -> Self {
        Self {
            lines: text.lines(),
            number: 0,
        }
    }

    fn error(&self, message: impl Into<String>) -> Error {
        Error::Parse {
            line: self.number,
            message: message.into(),
        }
    }

    fn line(&mut self) -> Result<&'a str> {
        self.number += 1;
        self.lines.next().ok_or_else(|| self.error("file ends too early"))
    }

    fn skip(&mut self, n: usize) -> Result<()> {
        (0..n).try_for_each(|_| self.line().map(|_| ()))
    }

    /// Skip up to `n` empty lines; the last atom may lack some of them.
    fn skip_blank(&mut self, n: usize) -> Result<()> {
        for line in self.lines.by_ref().take(n) {
            self.number += 1;
            if !line.trim().is_empty() {
                return Err(self.error(format!("expected an empty line, got '{line}'")));
            }
        }
        Ok(())
    }

    fn int(&self, line: &str, start: usize, width: usize) -> Result<i32> {
        let field = line.get(start..line.len().min(start + width)).unwrap_or("").trim();
        field
            .parse()
            .map_err(|_| self.error(format!("expected an integer in '{line}'")))
    }

    fn values(&mut self, n: usize) -> Result<Vec<f64>> {
        let mut values = Vec::with_capacity(n);
        while values.len() < n {
            let line = self.line()?;
            let row = read_columns(line, 3, 19).filter(|row| !row.is_empty());
            values.extend(row.ok_or_else(|| self.error(format!("expected numbers, got '{line}'")))?);
        }
        if values.len() > n {
            return Err(self.error(format!("{} values where the mesh has {n}", values.len())));
        }
        if let Some(v) = values.iter().find(|v| !v.is_finite()) {
            return Err(self.error(format!("value {v} in a radial function")));
        }
        Ok(values)
    }

    fn finish(&mut self) -> Result<()> {
        while let Some(line) = self.lines.next() {
            self.number += 1;
            if !line.trim().is_empty() {
                return Err(self.error(format!("expected the end of the file, got '{line}'")));
            }
        }
        Ok(())
    }
}

/// Spherical potential `case.vsp`: number of the SCF iteration, and `r V` in Ry for atoms with `points` points.
///
/// # Errors
/// If the file does not have this layout.
pub fn read_spherical(text: &str, points: &[usize]) -> Result<(i32, Vec<Vec<f64>>)> {
    let mut f = Reader::new(text);
    let title = f.line()?;
    let iteration = match title.get(50..title.len().min(52)).unwrap_or("").trim() {
        "" => 0,
        t => t.parse().map_err(|_| f.error("no iteration number in columns 51-52"))?,
    };
    f.skip(2)?;
    let mut atoms = Vec::new();
    for &n in points {
        f.skip(6)?;
        atoms.push(f.values(n)?);
        f.skip_blank(6)?;
    }
    f.finish()?;
    Ok((iteration, atoms))
}

/// Components with `l > 0` of the potential, `case.vns`, in Ry. `None` if the file has no contents.
///
/// # Errors
/// If the file does not have this layout.
pub fn read_nonspherical(text: &str, points: &[usize]) -> Result<Option<Vec<Vec<Component>>>> {
    let mut f = Reader::new(text);
    if f.skip(3).is_err() {
        return Ok(None);
    }
    let mut atoms = Vec::new();
    for &n in points {
        f.skip(1)?;
        let line = f.line()?;
        let count = f.int(line, 15, 3)?;
        f.skip(2)?;
        let mut components = Vec::new();
        for _ in 0..count {
            let line = f.line()?;
            let (l, m) = (f.int(line, 15, 3)?, f.int(line, 23, 2)?);
            f.skip(1)?;
            components.push(Component {
                l,
                m,
                values: f.values(n)?,
            });
            f.skip_blank(2)?;
        }
        atoms.push(components);
        f.skip_blank(4)?;
    }
    Ok(Some(atoms))
}

/// Section of one atom with a single spherical function, as in `case.rsp`.
///
/// `caption` names the function, e.g. `RLM(R) FOR L=`.
pub fn atom_section(atom: usize, z: f64, caption: &str, values: &[f64]) -> String {
    let mut s = String::new();
    let _ = write!(
        s,
        "   ATOMNUMBER ={atom:3}     RADIAL MESH POINTS: {:5}{z:9.3}\n   NUMBER OF LM  1\n\n\n   {caption} 0   M= 0\n\n",
        values.len()
    );
    s.push_str(&format_values(values));
    s.push_str("\n\n\n\n\n\n");
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_what_is_written() {
        let v = [1.0, -2.5e-3, 0.0, 7e10, 5.0];
        let text = format!("{:50} 7\n\n\n{}", "title", atom_section(1, 14.0, "VLM(R) FOR L=", &v));
        assert_eq!(read_spherical(&text, &[5]).unwrap(), (7, vec![v.to_vec()]));
        assert!(read_spherical(&text, &[4]).is_err());
        assert!(read_spherical(&text, &[6]).is_err());
        assert!(read_spherical(&text, &[5, 5]).is_err());
        assert_eq!(read_nonspherical("", &[5]).unwrap(), None);
    }
}
