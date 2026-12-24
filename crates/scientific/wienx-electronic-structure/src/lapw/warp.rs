//! Plane-wave matrix elements of the interstitial potential (`rdswar.f`, `setwar.f`, `stern.F`, `warpin.f`).
//!
//! `case.vns` ends with the Fourier coefficients of the potential times the step function, one for each star of
//! reciprocal lattice vectors. They are spread over the members of the stars, so that the matrix element between
//! two plane waves is a look-up at the difference of their indices.

use super::element::Element;
use num_complex::Complex64;
use std::fmt::Write as _;
use wienx_core::fortran::fixed_or_stars;
use wienx_core::{Error, Result};
use wienx_crystal::Structure;

/// Fourier coefficients of the interstitial potential as `case.vns` lists them (`RDSWAR`): indices of the
/// representative of each star and the coefficient in Ry.
///
/// A file without this section gives an empty list, as in the original.
///
/// # Errors
/// If the number of coefficients or one of the lines cannot be read.
pub fn read_coefficients(vns: &str) -> Result<Vec<([i32; 3], Complex64)>> {
    let mut lines = vns.lines();
    let Some(header) = lines.by_ref().find(|l| l.contains("NUMBER OF PW")) else {
        return Ok(Vec::new());
    };
    let field =
        |line: &str, from: usize, to: usize| line.get(from..to.min(line.len())).unwrap_or("").trim().to_string();
    let count: usize = field(header, 9, 19)
        .parse()
        .or_else(|_| field(header, 13, 19).parse())
        .map_err(|_| Error::Invalid(format!("number of plane waves of the potential: '{header}'")))?;
    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        let line = lines
            .next()
            .ok_or_else(|| Error::Invalid("the list of Fourier coefficients of the potential ends early".into()))?;
        let bad = || Error::Invalid(format!("Fourier coefficient of the potential: '{line}'"));
        let mut k = [0i32; 3];
        for (i, v) in k.iter_mut().enumerate() {
            *v = field(line, 3 + 5 * i, 8 + 5 * i).parse().map_err(|_| bad())?;
        }
        let re: f64 = field(line, 18, 37).parse().map_err(|_| bad())?;
        let im = field(line, 37, 56);
        let im: f64 = if im.is_empty() {
            0.0
        } else {
            im.parse().map_err(|_| bad())?
        };
        out.push((k, Complex64::new(re, im)));
    }
    Ok(out)
}

/// `STERN`: the distinct images of `g` under the symmetry operations, each with the average of the phase factors
/// of the operations that lead to it.
pub fn star<T: Element>(structure: &Structure, g: [i32; 3]) -> Vec<([i32; 3], T)> {
    let tpi = 8.0 * 1.0f64.atan();
    let mut members: Vec<([i32; 3], T, i32)> = Vec::new();
    for op in &structure.operations {
        let mut tk = 0.0;
        let mut k = [0i32; 3];
        for j in 0..3 {
            tk += op.translation[j] * f64::from(g[j]) * tpi;
            // IMAT(J,L) is the element in line L, column J of the struct file.
            let mut sum = 0;
            for l in 0..3 {
                sum += op.rotation[l][j] * g[l];
            }
            k[j] = sum;
        }
        match members.iter_mut().find(|m| m.0 == k) {
            Some(m) => {
                m.1 += T::phase(tk);
                m.2 += 1;
            }
            None => members.push((k, T::phase(tk), 1)),
        }
    }
    members
        .into_iter()
        .map(|(k, t, n)| (k, T::parts(t.re() / f64::from(n), t.im() / f64::from(n))))
        .collect()
}

/// The table of plane-wave matrix elements of the interstitial potential (`WARP`).
#[derive(Debug, Clone, PartialEq)]
pub struct Warp<T> {
    /// Largest index in each direction (`WARP1`, `WARP2`, `WARP3`).
    pub extent: [i32; 3],
    values: Vec<T>,
    /// What the original prints to `case.output1` while it fills the table.
    pub output: String,
}

impl<T: Element> Warp<T> {
    /// `SETWAR`: spreads the coefficients over the stars. The real version uses the real parts.
    pub fn new(structure: &Structure, coefficients: &[([i32; 3], Complex64)]) -> Self {
        let mut extent = [1i32; 3];
        let stars: Vec<Vec<([i32; 3], T)>> = coefficients.iter().map(|(g, _)| star(structure, *g)).collect();
        for s in &stars {
            for (k, _) in s {
                for i in 0..3 {
                    extent[i] = extent[i].max(k[i].abs());
                }
            }
        }
        let size = |i: usize| (2 * extent[i] + 1) as usize;
        let mut warp = Warp {
            extent,
            values: vec![T::default(); size(0) * size(1) * size(2)],
            output: String::new(),
        };
        let number = |x: T| {
            let mut s = fixed_or_stars(x.re(), 10, 5);
            if T::COMPLEX {
                s += &fixed_or_stars(x.im(), 10, 5);
            }
            s
        };
        for (jk, ((g, potk), members)) in coefficients.iter().zip(&stars).enumerate() {
            if jk < 8 {
                let _ = writeln!(
                    warp.output,
                    "   K={:5}{:5}{:5}  IND={:2}",
                    g[0],
                    g[1],
                    g[2],
                    members.len()
                );
            }
            let potk = T::parts(potk.re, potk.im);
            for (js, (k, taup)) in members.iter().enumerate() {
                let value = potk * taup.conj();
                let at = warp.at(*k);
                warp.values[at] = value;
                if jk < 8 {
                    let _ = writeln!(
                        warp.output,
                        "{:20}{:2}. WAVE={:5}{:5}{:5}    TAUP={}\n{:48}WARPING={}",
                        "",
                        js + 1,
                        k[0],
                        k[1],
                        k[2],
                        number(*taup),
                        "",
                        number(value)
                    );
                }
            }
        }
        warp
    }

    fn at(&self, k: [i32; 3]) -> usize {
        let e = self.extent;
        let size = |i: usize| (2 * e[i] + 1) as usize;
        (((k[2] + e[2]) as usize) * size(1) + (k[1] + e[1]) as usize) * size(0) + (k[0] + e[0]) as usize
    }

    /// `WARPIN`: the matrix element for the difference `k` of two plane waves; zero outside the table.
    pub fn get(&self, k: [i32; 3]) -> T {
        if (0..3).all(|i| k[i].abs() <= self.extent[i]) {
            self.values[self.at(k)]
        } else {
            T::default()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coefficients_in_both_header_layouts() {
        let text = "\n\n     TOTAL POTENTIAL IN INTERSTITIAL\n\n                  2 NUMBER OF PW\n       0    0    0-5.115405733578E-02-0.000000000000E+00\n      -1   -1   -1-2.952279548578E-02 3.142584795266E-02\n";
        let c = read_coefficients(text).unwrap();
        assert_eq!(c.len(), 2);
        assert_eq!(c[1].0, [-1, -1, -1]);
        assert_eq!(c[1].1, Complex64::new(-2.952279548578e-2, 3.142584795266e-2));
        let old = "                  1 NUMBER OF PW\n       2    0   -2 1.500000000000E-03\n";
        assert_eq!(read_coefficients(old).unwrap()[0].1, Complex64::new(1.5e-3, 0.0));
        assert!(read_coefficients("").unwrap().is_empty());
        assert!(read_coefficients("                  3 NUMBER OF PW\n").is_err());
    }
}
