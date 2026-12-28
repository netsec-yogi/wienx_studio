//! `case.vector`: the eigenvectors that `lapw1` writes, read one k-point at a time. From a file only the
//! k-point that is worked on is in memory.

use num_complex::Complex64;
use wienx_core::{Error, Result};

/// The linearization energies at the head of the file, as `lapw1` used them.
#[derive(Debug, Clone, PartialEq)]
pub struct Energies {
    /// Per atom, the energy of every angular momentum; 200 Ry are added where the basis is APW+lo.
    pub e: Vec<Vec<f64>>,
    /// Per atom and angular momentum (0 to 3), the energies of the local orbitals; values of 995 and above mark
    /// unused places.
    pub elo: Vec<Vec<Vec<f64>>>,
    /// Places for local orbitals per angular momentum (`nloat` of `lapw1`).
    pub slots: usize,
}

/// One k-point of the file.
#[derive(Debug, Clone, PartialEq)]
pub struct KPoint {
    /// The k-vector in the units of `case.klist`.
    pub k: [f64; 3],
    /// Its name.
    pub name: String,
    /// The reciprocal lattice vector of every basis function: plane waves first, then those of the local orbitals.
    pub indices: Vec<[i32; 3]>,
    /// Eigenvalues in Ry.
    pub energies: Vec<f64>,
    /// Coefficients of every eigenvector, `indices.len()` each. Real vectors have zero imaginary parts.
    pub vectors: Vec<Vec<Complex64>>,
    /// Weight of the k-point as `case.klist` gives it; 0 if the record does not hold it.
    pub weight: f64,
}

/// Where the contents of `case.vector` are.
#[derive(Debug, Clone, Copy)]
pub enum Source<'a> {
    /// In memory.
    Bytes(&'a [u8]),
    /// In a file, which is read as far as the k-point that is asked for.
    File(&'a std::path::Path),
}

impl<'a> From<&'a [u8]> for Source<'a> {
    fn from(bytes: &'a [u8]) -> Self {
        Source::Bytes(bytes)
    }
}

impl<'a> From<&'a Vec<u8>> for Source<'a> {
    fn from(bytes: &'a Vec<u8>) -> Self {
        Source::Bytes(bytes)
    }
}

/// Reads the records of a file that holds `atoms` inequivalent atoms.
pub struct Reader<'a> {
    input: Box<dyn std::io::Read + 'a>,
    complex: bool,
}

fn bad(what: &str) -> Error {
    Error::Invalid(format!("case.vector: {what}"))
}

fn reals(bytes: &[u8]) -> Vec<f64> {
    bytes
        .as_chunks::<8>()
        .0
        .iter()
        .map(|b| f64::from_le_bytes(*b))
        .collect()
}

fn integer(bytes: &[u8], at: usize) -> Result<i32> {
    bytes
        .get(at..at + 4)
        .and_then(|b| b.try_into().ok())
        .map(i32::from_le_bytes)
        .ok_or_else(|| bad("a record is too short"))
}

impl<'a> Reader<'a> {
    /// Starts reading and returns the linearization energies. `complex` tells whether `lapw1c` wrote the file.
    ///
    /// # Errors
    /// If the head of the file does not have the expected records.
    pub fn new(source: impl Into<Source<'a>>, atoms: usize, complex: bool) -> Result<(Self, Energies)> {
        let input: Box<dyn std::io::Read + 'a> = match source.into() {
            Source::Bytes(bytes) => Box::new(bytes),
            Source::File(path) => {
                let file = std::fs::File::open(path).map_err(|e| bad(&format!("{}: {e}", path.display())))?;
                Box::new(std::io::BufReader::with_capacity(1 << 20, file))
            }
        };
        let mut reader = Self { input, complex };
        let (mut e, mut elo, mut slots) = (Vec::new(), Vec::new(), 0);
        for _ in 0..atoms {
            let first = reader.record()?.ok_or_else(|| bad("the file is cut off in its head"))?;
            e.push(reals(&first));
            let second = reals(&reader.record()?.ok_or_else(|| bad("the file is cut off in its head"))?);
            if second.is_empty() || !second.len().is_multiple_of(4) {
                return Err(bad("the record of the local-orbital energies has an unexpected length"));
            }
            slots = second.len() / 4;
            elo.push(
                (0..4)
                    .map(|l| (0..slots).map(|k| second[k * 4 + l]).collect())
                    .collect(),
            );
        }
        Ok((reader, Energies { e, elo, slots }))
    }

    /// The payload of the next unformatted record, `None` at the end of the file.
    fn record(&mut self) -> Result<Option<Vec<u8>>> {
        use std::io::Read;
        let failed = |e: std::io::Error| bad(&e.to_string());
        let mut length = Vec::with_capacity(4);
        self.input.by_ref().take(4).read_to_end(&mut length).map_err(failed)?;
        if length.is_empty() {
            return Ok(None);
        }
        let n = integer(&length, 0)? as usize;
        // read as far as the file goes: a length that is not one must not be believed before it is read
        let mut payload = Vec::new();
        self.input
            .by_ref()
            .take(n as u64)
            .read_to_end(&mut payload)
            .map_err(failed)?;
        if payload.len() < n {
            return Err(bad("a record is cut off"));
        }
        // the length once more, behind the record
        self.input.by_ref().take(4).read_to_end(&mut length).map_err(failed)?;
        Ok(Some(payload))
    }

    /// The next k-point, `None` at the end of the file.
    ///
    /// # Errors
    /// If the file is cut off inside a k-point.
    pub fn next_point(&mut self) -> Result<Option<KPoint>> {
        let Some(head) = self.record()? else { return Ok(None) };
        if head.len() < 42 {
            return Err(bad("the record of a k-point is too short"));
        }
        let (head, k) = (head.as_slice(), reals(&head[..24]));
        let name = String::from_utf8_lossy(&head[24..34]).into_owned();
        let (n, ne) = (integer(head, 34)? as usize, integer(head, 38)? as usize);
        let cut = || bad("the file is cut off inside a k-point");
        let list = self.record()?.ok_or_else(cut)?;
        let list = list.as_slice();
        if list.len() < 12 * n {
            return Err(bad("the list of plane waves is too short"));
        }
        let indices = (0..n)
            .map(|i| {
                Ok([
                    integer(list, 12 * i)?,
                    integer(list, 12 * i + 4)?,
                    integer(list, 12 * i + 8)?,
                ])
            })
            .collect::<Result<Vec<_>>>()?;
        let mut energies = vec![0.0; ne];
        let mut vectors = vec![Vec::new(); ne];
        let width = if self.complex { 16 } else { 8 };
        loop {
            let label = self.record()?.ok_or_else(cut)?;
            let num = integer(&label, 0)? as usize;
            if num == 0 || num > ne || label.len() < 12 {
                return Err(bad("an eigenvalue has a number outside the range of its k-point"));
            }
            energies[num - 1] = reals(&label[4..12])[0];
            let values = self.record()?.ok_or_else(cut)?;
            if values.len() < width * n {
                return Err(bad(
                    "an eigenvector is too short: was the file written by the other version of lapw1?",
                ));
            }
            let v = reals(&values[..width * n]);
            vectors[num - 1] = if self.complex {
                v.as_chunks::<2>()
                    .0
                    .iter()
                    .map(|c| Complex64::new(c[0], c[1]))
                    .collect()
            } else {
                v.into_iter().map(|x| Complex64::new(x, 0.0)).collect()
            };
            if num == ne {
                break;
            }
        }
        Ok(Some(KPoint {
            k: [k[0], k[1], k[2]],
            name,
            indices,
            energies,
            vectors,
            weight: head.get(42..50).map_or(0.0, |b| reals(b)[0]),
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn record(payload: &[u8]) -> Vec<u8> {
        let n = (payload.len() as u32).to_le_bytes();
        [&n[..], payload, &n[..]].concat()
    }

    #[test]
    fn head_gives_the_linearization_energies() {
        let e: Vec<u8> = (0..3).flat_map(|i| (0.1 * f64::from(i)).to_le_bytes()).collect();
        let elo: Vec<u8> = (0..8).flat_map(|i| f64::from(i).to_le_bytes()).collect();
        let data = [record(&e), record(&elo)].concat();
        let (mut reader, energies) = Reader::new(&data, 1, false).expect("head");
        assert_eq!(energies.e, vec![vec![0.0, 0.1, 0.2]]);
        assert_eq!(energies.slots, 2);
        // ELO(l, k) is stored with l running first.
        assert_eq!(energies.elo[0][1], vec![1.0, 5.0]);
        assert!(reader.next_point().expect("end").is_none());
    }

    #[test]
    fn cut_files_are_refused() {
        let e: Vec<u8> = (0..3).flat_map(|i| f64::from(i).to_le_bytes()).collect();
        let data = record(&e);
        assert!(Reader::new(&data, 1, false).is_err());
        assert!(Reader::new(&data[..10], 1, false).is_err());
        let odd = [record(&e), record(&e)].concat();
        assert!(Reader::new(&odd, 1, false).is_err());
    }
}
