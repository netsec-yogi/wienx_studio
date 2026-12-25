//! What the multisecant schemes keep between iterations, in the files of the original (`case.broyd1`,
//! `case.broyd2`, `case.broyd2NNN`): Fortran sequential unformatted records as gfortran writes them, a length
//! of four bytes before and after each record, numbers in the byte order of the machine (little endian here).
//! With the same layout a step can be taken from the history that the original left, and the other way round.

use wienx_core::{Error, Result};

/// The records of an unformatted file.
///
/// # Errors
/// If the lengths before and after a record do not agree or the file ends inside a record.
pub fn records(bytes: &[u8]) -> Result<Vec<&[u8]>> {
    let bad = || Error::Invalid("not a Fortran unformatted file of this compiler".into());
    let (mut at, mut out) = (0, Vec::new());
    while at < bytes.len() {
        let head: [u8; 4] = bytes.get(at..at + 4).ok_or_else(bad)?.try_into().map_err(|_| bad())?;
        let n = u32::from_le_bytes(head) as usize;
        let body = bytes.get(at + 4..at + 4 + n).ok_or_else(bad)?;
        let tail = bytes.get(at + 4 + n..at + 8 + n).ok_or_else(bad)?;
        if tail != head {
            return Err(bad());
        }
        out.push(body);
        at += 8 + n;
    }
    Ok(out)
}

/// Adds a record to a file image.
pub fn push_record(file: &mut Vec<u8>, body: &[u8]) {
    let n = (body.len() as u32).to_le_bytes();
    file.extend_from_slice(&n);
    file.extend_from_slice(body);
    file.extend_from_slice(&n);
}

/// The bytes of a list of reals.
#[must_use]
pub fn reals_to_bytes(values: &[f64]) -> Vec<u8> {
    values.iter().flat_map(|v| v.to_le_bytes()).collect()
}

/// A record that holds reals only.
///
/// # Errors
/// If its length is not a multiple of eight.
pub fn reals(record: &[u8]) -> Result<Vec<f64>> {
    if !record.len().is_multiple_of(8) {
        return Err(Error::Invalid(
            "a record of reals has a length that is not a multiple of 8".into(),
        ));
    }
    let (chunks, _) = record.as_chunks::<8>();
    Ok(chunks.iter().map(|c| f64::from_le_bytes(*c)).collect())
}

/// The name of the file of one iteration, `case.broyd2` with three digits (`open_broydfile`).
#[must_use]
pub fn step_file(base: &str, number: usize) -> String {
    format!("{base}{:03}", number % 1000)
}

/// The scalars of `case.broyd1`, in the order of its records.
#[derive(Clone, Debug, PartialEq)]
pub struct Scalars {
    /// The greed of the last step (`DMIX`).
    pub greed: f64,
    /// Number of the last iteration of this history (`NITER`).
    pub iteration: i32,
    /// Number of plane waves (`nq3`).
    pub waves: i32,
    /// Four letters that name the layout of the vector (`MUL9` without atoms and density matrices).
    pub version: [u8; 4],
    /// `BetaS`.
    pub beta: f64,
    /// `XTrust`.
    pub trust_factor: f64,
    /// The reduction of the residual that the last step predicted (`RedPred`).
    pub predicted: f64,
    /// `QTLB`, `Reject`, `WasBack`, `DidPC`.
    pub flags: [bool; 4],
    /// `Chg, CTO, PW, CTO_ave, PW_ave, DM_ave, Chg_ave, scl_constr, scl_con2`, as written.
    pub bounds: [f64; 9],
    /// `Dmix_Pred, Beta_Pred, BLim_Pred, Atom_Pred, CTO_Pred, Chg_Pred, PW_Pred`.
    pub predictions: [f64; 7],
    /// The norm of the residual of the last iteration (`RawPratt`).
    pub residual: f64,
    /// Number of memories last used (`NLast`).
    pub memories: i32,
}

/// `case.broyd1`: the scalars and the two vectors `YUnPred` and `SPred`.
#[derive(Clone, Debug, PartialEq)]
pub struct Main {
    /// The scalars.
    pub scalars: Scalars,
    /// `YUnPred`.
    pub unpredicted: Vec<f64>,
    /// `SPred`.
    pub predicted_step: Vec<f64>,
}

fn real_at(r: &[u8], at: usize) -> f64 {
    f64::from_le_bytes(r[at..at + 8].try_into().expect("eight bytes"))
}

fn int_at(r: &[u8], at: usize) -> i32 {
    i32::from_le_bytes(r[at..at + 4].try_into().expect("four bytes"))
}

impl Main {
    /// Reads the file; `None` if it is empty or was left incomplete, which the original treats as no history.
    #[must_use]
    pub fn read(bytes: &[u8]) -> Option<Self> {
        let r = records(bytes).ok()?;
        let [r1, r2, r3, r4, r5, r6, r7, ..] = r[..] else {
            return None;
        };
        if r1.len() != 36 || r2.len() != 24 || r3.len() != 72 || r4.len() != 56 || r5.len() != 12 {
            return None;
        }
        let flag = |k: usize| int_at(r2, 8 + 4 * k) != 0;
        let scalars = Scalars {
            greed: real_at(r1, 0),
            iteration: int_at(r1, 8),
            waves: int_at(r1, 12),
            version: r1[16..20].try_into().ok()?,
            beta: real_at(r1, 20),
            trust_factor: real_at(r1, 28),
            predicted: real_at(r2, 0),
            flags: [flag(0), flag(1), flag(2), flag(3)],
            bounds: std::array::from_fn(|k| real_at(r3, 8 * k)),
            predictions: std::array::from_fn(|k| real_at(r4, 8 * k)),
            residual: real_at(r5, 0),
            memories: int_at(r5, 8),
        };
        Some(Main {
            scalars,
            unpredicted: reals(r6).ok()?,
            predicted_step: reals(r7).ok()?,
        })
    }

    /// The file.
    #[must_use]
    pub fn write(&self) -> Vec<u8> {
        let s = &self.scalars;
        let mut file = Vec::new();
        let mut r = s.greed.to_le_bytes().to_vec();
        r.extend_from_slice(&s.iteration.to_le_bytes());
        r.extend_from_slice(&s.waves.to_le_bytes());
        r.extend_from_slice(&s.version);
        r.extend_from_slice(&s.beta.to_le_bytes());
        r.extend_from_slice(&s.trust_factor.to_le_bytes());
        push_record(&mut file, &r);
        let mut r = s.predicted.to_le_bytes().to_vec();
        for f in s.flags {
            r.extend_from_slice(&i32::from(f).to_le_bytes());
        }
        push_record(&mut file, &r);
        push_record(&mut file, &reals_to_bytes(&s.bounds));
        push_record(&mut file, &reals_to_bytes(&s.predictions));
        let mut r = s.residual.to_le_bytes().to_vec();
        r.extend_from_slice(&s.memories.to_le_bytes());
        push_record(&mut file, &r);
        push_record(&mut file, &reals_to_bytes(&self.unpredicted));
        push_record(&mut file, &reals_to_bytes(&self.predicted_step));
        file
    }
}

/// `case.broyd2`: one list per quantity, one entry per iteration (`HistDMIX`, `HistDMIXT`, `HistRed`,
/// `HistPred`, `HistBLim`, `HistSL`, `HistMag`, `HistBetaS`, without the lists for moving atoms).
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Histories(pub [Vec<f64>; 8]);

impl Histories {
    /// Reads as many lists as the file holds completely; the others stay empty.
    #[must_use]
    pub fn read(bytes: &[u8]) -> Self {
        let mut h = Histories::default();
        if let Ok(r) = records(bytes) {
            for (list, record) in h.0.iter_mut().zip(r) {
                match reals(record) {
                    Ok(v) => *list = v,
                    Err(_) => break,
                }
            }
        }
        h
    }

    /// The file.
    #[must_use]
    pub fn write(&self) -> Vec<u8> {
        let mut file = Vec::new();
        for list in &self.0 {
            push_record(&mut file, &reals_to_bytes(list));
        }
        file
    }
}

/// A file of one iteration: the position `P` and the negative residual `-F`.
///
/// # Errors
/// If the file does not hold two records of reals of equal length.
pub fn read_step(bytes: &[u8]) -> Result<(Vec<f64>, Vec<f64>)> {
    let r = records(bytes)?;
    let [p, y] = r[..] else {
        return Err(Error::Invalid(
            "a broyd2 file of one iteration must hold two records".into(),
        ));
    };
    let (p, y) = (reals(p)?, reals(y)?);
    if p.len() != y.len() {
        return Err(Error::Invalid(
            "the two records of a broyd2 file differ in length".into(),
        ));
    }
    Ok((p, y))
}

/// The file of one iteration from the position and the residual (stored with the opposite sign).
#[must_use]
pub fn write_step(position: &[f64], residual: &[f64]) -> Vec<u8> {
    let mut file = Vec::new();
    push_record(&mut file, &reals_to_bytes(position));
    let negative: Vec<f64> = residual.iter().map(|v| -v).collect();
    push_record(&mut file, &reals_to_bytes(&negative));
    file
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn files_are_read_back_as_written() {
        let main = Main {
            scalars: Scalars {
                greed: 0.21,
                iteration: 3,
                waves: 913,
                version: *b"MUL9",
                beta: 1.0,
                trust_factor: 0.29,
                predicted: 0.72,
                flags: [false, false, true, false],
                bounds: [0.016, 0.06, 0.19, 0.05, 0.2, -1.0, 0.01, 1.0, 1.0],
                predictions: [0.937, 1.0, 0.959, 0.025, 0.534, 0.267, 0.413],
                residual: 0.5077,
                memories: 3,
            },
            unpredicted: vec![1.0, -2.0, 3.5],
            predicted_step: vec![0.0, 0.25, -0.125],
        };
        let bytes = main.write();
        assert_eq!(bytes.len(), (36 + 24 + 72 + 56 + 12 + 24 + 24) + 7 * 8);
        assert_eq!(Main::read(&bytes), Some(main));
        assert_eq!(Main::read(&bytes[..100]), None);
        assert_eq!(Main::read(&[]), None);

        let h = Histories([
            vec![0.105, 0.105],
            vec![0.35, 0.035],
            vec![1.0, 0.514],
            vec![1.0; 2],
            vec![0.125; 2],
            vec![1.0; 2],
            vec![0.0374; 2],
            vec![1.0; 2],
        ]);
        assert_eq!(Histories::read(&h.write()), h);
        assert_eq!(h.write().len(), 8 * (16 + 8));
        assert_eq!(Histories::read(&[]), Histories::default());

        let step = write_step(&[1.0, 2.0], &[0.5, -0.25]);
        assert_eq!(read_step(&step).unwrap(), (vec![1.0, 2.0], vec![-0.5, 0.25]));
        assert!(read_step(&step[..step.len() - 1]).is_err());
        assert_eq!(step_file("si.broyd2", 7), "si.broyd2007");
    }
}
