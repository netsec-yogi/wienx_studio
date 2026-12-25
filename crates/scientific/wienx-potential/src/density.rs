//! The electron density as `lapw0` reads it from `case.clmsum`.

use wienx_core::fortran::read_real;
use wienx_core::{Error, Result};
use wienx_math::Complex64;

/// Largest number of lattice harmonics per atom (`NCOM`).
pub const NCOM: usize = 261;

/// A density: lattice harmonics in the spheres, plane waves between them.
#[derive(Debug, Clone, PartialEq)]
pub struct Density {
    /// Iteration number written in the head of the file.
    pub iteration: i32,
    /// `(L, M)` of the lattice harmonics of each atom; a negative `L` marks the sine combination.
    pub lm: Vec<Vec<(i32, i32)>>,
    /// `r² ρ_LM(r)` on the radial mesh, `[atom][lm][point]`; for `L = 0` that is `4π r²` times the
    /// spherical average of the density.
    pub clm: Vec<Vec<Vec<f64>>>,
    /// Representative of each star of reciprocal lattice vectors.
    pub vectors: Vec<[i32; 3]>,
    /// Coefficient of each star.
    pub coefficients: Vec<Complex64>,
}

impl Density {
    /// The harmonics of one spin of a density without spin polarization: half of each value.
    #[must_use]
    pub fn half_in_spheres(&self) -> Vec<Vec<Vec<f64>>> {
        self.clm
            .iter()
            .map(|atom| atom.iter().map(|f| f.iter().map(|c| c * 0.5).collect()).collect())
            .collect()
    }

    /// The star coefficients of one spin of a density without spin polarization.
    #[must_use]
    pub fn half_between(&self) -> Vec<Complex64> {
        self.coefficients.iter().map(|c| c * 0.5).collect()
    }
}

struct Lines<'a> {
    lines: Vec<&'a str>,
    next: usize,
}

impl<'a> Lines<'a> {
    fn take(&mut self) -> Result<(usize, &'a str)> {
        let line = self.lines.get(self.next).copied().ok_or_else(|| Error::Parse {
            line: self.next + 1,
            message: "the density file ends too early".into(),
        })?;
        self.next += 1;
        Ok((self.next, line))
    }

    fn skip(&mut self, count: usize) -> Result<()> {
        for _ in 0..count {
            self.take()?;
        }
        Ok(())
    }
}

fn integer(line: &str, from: usize, to: usize, number: usize, what: &str) -> Result<i32> {
    let field = line.get(from..to.min(line.len())).unwrap_or("").trim();
    if field.is_empty() {
        return Ok(0);
    }
    field.parse().map_err(|_| Error::Parse {
        line: number,
        message: format!("cannot read {what} from '{field}'"),
    })
}

fn real(line: &str, from: usize, number: usize) -> Result<f64> {
    let field = line.get(from..(from + 19).min(line.len())).unwrap_or("");
    if field.trim().is_empty() {
        return Ok(0.0);
    }
    read_real(field).ok_or_else(|| Error::Parse {
        line: number,
        message: format!("cannot read a number from '{field}'"),
    })
}

/// Reads a density file for atoms with the given numbers of radial mesh points.
///
/// # Errors
/// If the file does not have the layout of `case.clmsum` or has more harmonics than `lapw0` holds.
pub fn read(text: &str, points: &[usize]) -> Result<Density> {
    let mut f = Lines {
        lines: text.lines().collect(),
        next: 0,
    };
    let (n, head) = f.take()?;
    let iteration = integer(head, 49, 52, n, "the iteration number")?;
    f.skip(3)?;
    let (mut lm, mut clm) = (Vec::new(), Vec::new());
    for &count in points {
        let (n, line) = f.take()?;
        let harmonics = integer(line, 15, 18, n, "the number of LM")?;
        if harmonics < 1 || harmonics as usize > NCOM {
            return Err(Error::Parse {
                line: n,
                message: format!("{harmonics} lattice harmonics for one atom cannot be used"),
            });
        }
        f.skip(2)?;
        let (mut list, mut functions) = (Vec::new(), Vec::new());
        for _ in 0..harmonics {
            let (n, line) = f.take()?;
            let l = integer(line, 15, 18, n, "L")?;
            let m = integer(line, 23, 25, n, "M")?;
            f.skip(1)?;
            let mut values = Vec::with_capacity(count);
            while values.len() < count {
                let (n, line) = f.take()?;
                for column in 0..4.min(count - values.len()) {
                    values.push(real(line, 3 + 19 * column, n)?);
                }
            }
            f.skip(2)?;
            list.push((l, m));
            functions.push(values);
        }
        f.skip(5)?;
        lm.push(list);
        clm.push(functions);
    }
    f.skip(1)?;
    let (n, line) = f.take()?;
    let field: String = line.chars().take(19).collect();
    let waves = integer(&field, 9, 19, n, "the number of plane waves")
        .or_else(|_| integer(&field, 13, 19, n, "the number of plane waves"))?;
    if waves < 1 {
        return Err(Error::Parse {
            line: n,
            message: "the density file lists no plane waves".into(),
        });
    }
    let (mut vectors, mut coefficients) = (Vec::new(), Vec::new());
    for _ in 0..waves {
        let (n, line) = f.take()?;
        let mut k = [0; 3];
        for (i, v) in k.iter_mut().enumerate() {
            *v = integer(line, 3 + 5 * i, 8 + 5 * i, n, "a plane wave index")?;
        }
        vectors.push(k);
        coefficients.push(Complex64::new(real(line, 18, n)?, real(line, 37, n)?));
    }
    Ok(Density {
        iteration,
        lm,
        clm,
        vectors,
        coefficients,
    })
}
