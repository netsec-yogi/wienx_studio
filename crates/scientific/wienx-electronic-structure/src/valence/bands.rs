//! The eigenvalues of every k-point, as `lapw1` writes them to `case.energy`.

use wienx_core::fortran::read_real;
use wienx_core::{Error, Result};

/// The value the original gives to a band that a k-point does not have.
pub const ABSENT: f64 = 3000.0;

/// Eigenvalues of all k-points.
#[derive(Debug, Clone, PartialEq)]
pub struct Bands {
    /// Number of eigenvalues of each k-point.
    pub counts: Vec<usize>,
    /// Weight of each k-point, as the file has it (one decimal).
    pub weights: Vec<f64>,
    /// Largest number of eigenvalues of a k-point.
    pub width: usize,
    /// `width` values per k-point; [`ABSENT`] where a k-point has fewer eigenvalues.
    pub energies: Vec<f64>,
    /// Lowest energy of every band, 999 for a band without any value.
    pub lowest: Vec<f64>,
    /// Highest energy of every band, -999 for a band without any value.
    pub highest: Vec<f64>,
}

impl Bands {
    /// Number of k-points.
    pub fn points(&self) -> usize {
        self.counts.len()
    }

    /// Energy of `band` at k-point `k`, both counted from zero.
    pub fn energy(&self, k: usize, band: usize) -> f64 {
        self.energies[k * self.width + band]
    }
}

/// Reads `case.energy` of a structure with `atoms` inequivalent atoms.
///
/// # Errors
/// If the file is cut off inside a k-point or a line cannot be read.
pub fn read(text: &str, atoms: usize) -> Result<Bands> {
    let bad = |what: String| Error::Invalid(format!("case.energy: {what}"));
    let mut lines = text.lines().skip(2 * atoms);
    let mut points: Vec<Vec<(usize, f64)>> = Vec::new();
    let mut weights = Vec::new();
    // header of a k-point: (3E19.12, A10, 2I6, F5.1)
    while let Some(header) = lines.next() {
        let integer = |from: usize| header.get(from..from + 6).and_then(|t| t.trim().parse::<usize>().ok());
        let (Some(size), Some(count)) = (integer(67), integer(73)) else {
            break;
        };
        if size == 0 && count == 0 {
            break;
        }
        // F5.1 behind the two numbers; a file without it counts every k-point the same
        weights.push(header.get(79..84).and_then(read_real).unwrap_or(1.0));
        let mut values = Vec::with_capacity(count);
        loop {
            let line = lines
                .next()
                .ok_or_else(|| bad(format!("k-point {} is cut off", points.len() + 1)))?;
            let mut tokens = line.split([' ', ',']).filter(|t| !t.is_empty());
            let number = tokens.next().and_then(|t| t.parse::<usize>().ok());
            let energy = tokens.next().and_then(read_real);
            let (Some(number), Some(energy)) = (number, energy) else {
                return Err(bad(format!("cannot read the line {line:?}")));
            };
            if number == 0 || number > count {
                return Err(bad(format!("band {number} at a k-point with {count} bands")));
            }
            values.push((number, energy));
            if number == count {
                break;
            }
        }
        points.push(values);
    }
    let counts: Vec<usize> = points
        .iter()
        .map(|p| p.iter().map(|v| v.0).max().unwrap_or(0))
        .collect();
    let width = counts.iter().copied().max().unwrap_or(0);
    let mut energies = vec![ABSENT; width * points.len()];
    let (mut lowest, mut highest) = (vec![999.0; width], vec![-999.0; width]);
    for (k, values) in points.iter().enumerate() {
        for &(number, energy) in values {
            energies[k * width + number - 1] = energy;
            if energy > highest[number - 1] {
                highest[number - 1] = energy;
            }
            if energy < lowest[number - 1] {
                lowest[number - 1] = energy;
            }
        }
    }
    Ok(Bands {
        counts,
        weights,
        width,
        energies,
        lowest,
        highest,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_k_points_with_different_numbers_of_bands() {
        let header = |n: usize| {
            format!(
                " 0.000000000000E+00 0.000000000000E+00 0.000000000000E+00{:<10}{:6}{n:6}  1.0\n",
                "1", 30
            )
        };
        let text = format!(
            "atom\natom\n{}           1 -0.5\n           2  0.25\n{}           1 -0.75\n",
            header(2),
            header(1)
        );
        let bands = read(&text, 1).expect("bands");
        assert_eq!(bands.counts, [2, 1]);
        assert_eq!(bands.energies, [-0.5, 0.25, -0.75, ABSENT]);
        assert_eq!(
            (bands.lowest.as_slice(), bands.highest.as_slice()),
            ([-0.75, 0.25].as_slice(), [-0.5, 0.25].as_slice())
        );
        assert!(read(&text[..text.len() - 20], 1).is_err());
    }
}
