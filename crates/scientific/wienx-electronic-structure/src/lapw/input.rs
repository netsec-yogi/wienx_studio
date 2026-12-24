//! The input file `case.in1`.

use super::LOMAX;
use wienx_core::fortran::read_real;
use wienx_core::{Error, Result};

/// One line with a linearization energy for one angular momentum.
#[derive(Debug, Clone, PartialEq)]
pub struct Line {
    /// Angular momentum.
    pub l: usize,
    /// Energy in Ry; 0.30 stands for an energy relative to the Fermi energy.
    pub energy: f64,
    /// Step of the energy search in Ry; no search if it is not positive.
    pub step: f64,
    /// `CONT` or `STOP`: what to do if the search finds no energy.
    pub search: String,
    /// 0 for LAPW, 1 for APW+lo, 2 for a local orbital with the second energy derivative.
    pub kind: i32,
}

/// The energies of one atom.
#[derive(Debug, Clone, PartialEq)]
pub struct Atom {
    /// Energy for all angular momenta that have no line of their own, Ry.
    pub energy: f64,
    /// Global basis: 0 for LAPW, 1 for APW. `None` if the file does not give it; the original then also leaves
    /// the energy as written, without the replacement of 0.30.
    pub kind: Option<i32>,
    /// The lines, in the order of the file.
    pub lines: Vec<Line>,
}

/// Contents of `case.in1`.
#[derive(Debug, Clone, PartialEq)]
pub struct Input {
    /// `WFFIL`, `WFPRI`, `ENFIL` or `SUPWF`.
    pub mode: String,
    /// Fermi energy of the previous iteration (`EF=`), 0.5 if the file does not give it.
    pub fermi: f64,
    /// Plane-wave cutoff times the smallest sphere radius.
    pub rkmax: f64,
    /// Largest angular momentum of the wave functions inside the spheres, as written (0 for the default).
    pub lmax: i32,
    /// Largest angular momentum in the non-spherical matrix elements.
    pub lnsmax: i32,
    /// Atoms.
    pub atoms: Vec<Atom>,
    /// Unit the k-points are read from.
    pub unit: i32,
    /// Lower limit of the eigenvalues, Ry.
    pub emin: f64,
    /// Upper limit of the eigenvalues relative to the Fermi energy, Ry.
    pub emax: f64,
    /// Number of eigenvalues for the iterative diagonalization, if given.
    pub bands: Option<i64>,
    /// The rest of the file after the k-point line.
    pub tail: Vec<String>,
    /// Width of the column blocks in which the matrices are set up, as given with `BL` in the second line
    /// (`BLOCKIN`): 0 if absent, 999 for the automatic choice.
    pub block: i32,
}

/// `BLOCKIN` of the original: the three characters after `BL` or `bl` in columns 10 to 80 of the second line,
/// before an opening bracket, limited to 16..384 (999 is kept and asks for the automatic choice).
fn block_input(line: &str) -> i32 {
    let mut bytes = line.as_bytes().to_vec();
    bytes.resize(bytes.len().max(84), b' ');
    let mut block = 0;
    for i in 9..80 {
        if bytes[i] == b'(' {
            break;
        }
        if &bytes[i..i + 2] == b"bl" || &bytes[i..i + 2] == b"BL" {
            let digits: String = bytes[i + 2..i + 5]
                .iter()
                .filter(|&&c| c != b' ')
                .map(|&c| c as char)
                .collect();
            let value = if digits.is_empty() {
                Some(0)
            } else {
                digits.parse::<i32>().ok()
            };
            if let Some(v) = value {
                block = if v == 999 { v } else { v.clamp(16, 384) };
            }
        }
    }
    block
}

/// Width of the column blocks of `HAMILT` for a matrix of `size` basis functions (`BLOCKSIZE` of the serial
/// program): 192 for the real and 96 for the complex version unless `case.in1` gives it.
///
/// With 999 the original searches the width between 128 and 256 (complex: 64 and 128) that wastes least; where
/// its search finds none (small matrices) it leaves the width undefined, and the default is used here.
#[must_use]
pub fn block_size(block: i32, complex: bool, size: usize) -> usize {
    let default = if complex { 96 } else { 192 };
    match block {
        0 => default,
        999 => {
            let (from, to) = if complex { (64, 128) } else { (128, 256) };
            let mut excess = size * size;
            let mut best = default;
            for width in (from..=to).step_by(2) {
                let side = size.div_ceil(width) * width;
                let waste = side * side - size * size;
                if waste < excess {
                    best = width;
                    excess = waste;
                }
            }
            best
        }
        other => other as usize,
    }
}

fn error(line: usize, message: impl Into<String>) -> Error {
    Error::Parse {
        line,
        message: message.into(),
    }
}

/// The items of a list-directed record up to a slash.
fn items(text: &str) -> Vec<&str> {
    let text = text.split('/').next().unwrap_or("");
    text.split([' ', ',', '\t']).filter(|t| !t.is_empty()).collect()
}

fn integer(token: Option<&&str>) -> Option<i64> {
    token.and_then(|t| t.parse().ok())
}

fn real(token: Option<&&str>) -> Option<f64> {
    let t = token?;
    if !t.starts_with(|c: char| c.is_ascii_digit() || matches!(c, '+' | '-' | '.')) {
        return None;
    }
    read_real(t)
}

/// A field read with `Fw.d`: without a decimal point the last `d` digits are decimals.
fn fixed_real(line: &str, from: usize, width: usize, decimals: i32) -> Option<f64> {
    let field = line
        .get(from.min(line.len())..(from + width).min(line.len()))
        .unwrap_or("");
    if field.trim().is_empty() {
        return Some(0.0);
    }
    let v = read_real(field)?;
    Some(if field.contains('.') {
        v
    } else {
        v / 10f64.powi(decimals)
    })
}

fn fixed_integer(line: &str, from: usize, width: usize) -> Option<i64> {
    let field = line
        .get(from.min(line.len())..(from + width).min(line.len()))
        .unwrap_or("");
    let t: String = field.chars().filter(|c| *c != ' ').collect();
    if t.is_empty() {
        Some(0)
    } else {
        t.parse().ok()
    }
}

/// Largest number of radial functions of one angular momentum that an atom has besides the first (`find_nloat`):
/// one more than the longest run of lines with the same `l`, at least 3.
pub fn local_orbital_slots(input: &Input) -> usize {
    let mut longest = 0;
    for atom in &input.atoms {
        let (mut run, mut previous) = (0, usize::MAX);
        for line in &atom.lines {
            if line.l == previous {
                run += 1;
            } else {
                longest = longest.max(run);
                run = 1;
                previous = line.l;
            }
        }
        longest = longest.max(run);
    }
    (longest + 1).max(3)
}

/// Reads `case.in1` for `atoms` inequivalent atoms.
///
/// # Errors
/// If the file does not have the layout that `lapw1` reads.
pub fn read(text: &str, atoms: usize) -> Result<Input> {
    let lines: Vec<&str> = text.lines().collect();
    let take = |i: usize| lines.get(i).copied().ok_or_else(|| error(i + 1, "the file ends here"));
    let head = take(0)?;
    let mode: String = head.chars().take(5).collect();
    let mut fermi = 0.5;
    let bytes = head.as_bytes();
    for i in 5..70.min(bytes.len().saturating_sub(1)) {
        if &bytes[i..i + 2] == b"EF" {
            match head.get(i + 3..).map(items).and_then(|t| real(t.first())) {
                Some(v) => fermi = v,
                None => break,
            }
        }
    }
    let basis = items(take(1)?);
    let (Some(rkmax), Some(lmax), Some(lnsmax)) = (real(basis.first()), integer(basis.get(1)), integer(basis.get(2)))
    else {
        return Err(error(
            2,
            "expected R-MT*K-MAX, the largest L and the largest L of the non-spherical terms",
        ));
    };
    let mut at = 2;
    let mut list = Vec::new();
    for _ in 0..atoms {
        let t = items(take(at)?);
        let (Some(energy), Some(count)) = (real(t.first()), integer(t.get(1))) else {
            return Err(error(
                at + 1,
                "expected the global energy parameter and the number of exceptions",
            ));
        };
        let kind = integer(t.get(2)).map(|k| k as i32);
        at += 1;
        let mut exceptions = Vec::new();
        for _ in 0..count {
            let line = take(at)?;
            // FORMAT (1X,I1,2F10.5,A4,I2)
            let (Some(l), Some(e), Some(step), Some(kind)) = (
                fixed_integer(line, 1, 1),
                fixed_real(line, 2, 10, 5),
                fixed_real(line, 12, 10, 5),
                fixed_integer(line, 26, 2),
            ) else {
                return Err(error(
                    at + 1,
                    "expected L, energy, step, CONT or STOP and the kind of basis function",
                ));
            };
            if l as usize > LOMAX {
                return Err(error(at + 1, format!("energy lines exist only up to L = {LOMAX}")));
            }
            let search: String = format!("{:<4}", line.get(22.min(line.len())..26.min(line.len())).unwrap_or(""));
            exceptions.push(Line {
                l: l as usize,
                energy: e,
                step,
                search,
                kind: kind as i32,
            });
            at += 1;
        }
        list.push(Atom {
            energy,
            kind,
            lines: exceptions,
        });
    }
    let line = take(at)?;
    let t = items(line.get(20..).unwrap_or(""));
    let (Some(unit), Some(emin), Some(emax)) = (integer(t.first()), real(t.get(1)), real(t.get(2))) else {
        return Err(error(
            at + 1,
            "expected the unit of the k-points and the energy window from column 21",
        ));
    };
    Ok(Input {
        mode,
        fermi,
        rkmax,
        lmax: lmax as i32,
        lnsmax: lnsmax as i32,
        atoms: list,
        unit: unit as i32,
        emin,
        emax,
        block: block_input(take(1)?),
        bands: integer(t.get(3)),
        tail: lines[at + 1..].iter().map(|l| (*l).to_string()).collect(),
    })
}

/// One k-point of `case.klist`.
#[derive(Debug, Clone, PartialEq)]
pub struct KPoint {
    /// Name, ten characters.
    pub name: String,
    /// Coordinates: the integers of the file over their divisor.
    pub k: [f64; 3],
    /// Weight.
    pub weight: f64,
    /// Energy window of the line; only that of the first k-point is used, and only if its limits differ.
    pub window: [f64; 2],
    /// Three characters after the window (`IPGR`).
    pub group: String,
}

/// Reads the k-points up to the line `END`.
///
/// The layout with ten columns per integer is tried first, as in the original, then the old one with five.
/// Points whose name starts with ` kp ` are left out.
///
/// # Errors
/// If a line has neither layout or the list does not end with `END`.
pub fn read_klist(text: &str) -> Result<Vec<KPoint>> {
    fn parse(line: &str, width: usize) -> Option<KPoint> {
        let name = format!("{:<10}", line.get(..10.min(line.len())).unwrap_or(""));
        let mut n = [0i64; 4];
        for (i, v) in n.iter_mut().enumerate() {
            *v = fixed_integer(line, 10 + i * width, width)?;
        }
        let at = 10 + 4 * width;
        let weight = fixed_real(line, at, 5, 2)?;
        let window = [fixed_real(line, at + 5, 5, 2)?, fixed_real(line, at + 10, 5, 2)?];
        let group = format!(
            "{:<3}",
            line.get((at + 15).min(line.len())..(at + 18).min(line.len()))
                .unwrap_or("")
        );
        let d = n[3] as f64;
        Some(KPoint {
            name,
            k: [n[0] as f64 / d, n[1] as f64 / d, n[2] as f64 / d],
            weight,
            window,
            group,
        })
    }
    let mut lines = text.lines().enumerate();
    let Some((_, first)) = lines.next() else {
        return Err(error(1, "the list of k-points is empty"));
    };
    let width = if parse(first, 10).is_some() { 10 } else { 5 };
    let mut points = Vec::new();
    let mut line = Some((0, first));
    while let Some((i, text)) = line {
        if text.starts_with("END") {
            return Ok(points);
        }
        let point = parse(text, width).ok_or_else(|| error(i + 1, "not a k-point line"))?;
        if !point.name.starts_with(" kp ") {
            points.push(point);
        }
        line = lines.next();
    }
    Err(error(
        text.lines().count(),
        "the list of k-points does not end with END",
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn block_width_is_read_as_the_original_does() {
        assert_eq!(
            block_input(" 7.00     10   6   ELPA pxq BL 64 (R-MT*K-MAX,MAX L IN WF,V-NMT,LIB)"),
            64
        );
        assert_eq!(
            block_input("  7.00    10    4 (R-MT*K-MAX; MAX L IN WF, V-NMT, BL 32"),
            0
        );
        assert_eq!(block_input("  7.00    10    4   bl  8"), 16);
        assert_eq!(block_input("  7.00    10    4   BL999"), 999);
        assert_eq!(block_input("  7.00    10    4   BL500"), 384);
        assert_eq!(block_input("  7.00    10    4"), 0);
        assert_eq!(
            (
                block_size(0, false, 500),
                block_size(0, true, 500),
                block_size(64, true, 500)
            ),
            (192, 96, 64)
        );
        // 500 functions: two blocks of 250 waste nothing.
        assert_eq!(block_size(999, false, 500), 250);
        assert_eq!(block_size(999, false, 35), 192);
    }

    const SI: &str = "WFFIL  EF=  0.390805718888767 Old      0.390736925066300
 7.00     10   6   ELPA pxq BL 64 (R-MT*K-MAX,MAX L IN WF,V-NMT,LIB)
  0.30    3  0      (GLOBAL E-PARAMETER WITH n OTHER CHOICES, global APW/LAPW)
 0    0.30     0.0000 CONT 1
 0   -5.72     0.0010 STOP 0
 1    0.30      0.000 CONT 1
K-VECTORS FROM UNIT:4   -9.0       1.5    10   emin / de (emax=Ef+de) / nband
";

    #[test]
    fn reads_the_layout_of_lstart() {
        let input = read(SI, 1).expect("valid");
        assert_eq!(input.mode, "WFFIL");
        assert_eq!(input.fermi, 0.390805718888767);
        assert_eq!((input.rkmax, input.lmax, input.lnsmax), (7.0, 10, 6));
        assert_eq!(input.atoms[0].energy, 0.3);
        assert_eq!(input.atoms[0].kind, Some(0));
        assert_eq!(input.atoms[0].lines.len(), 3);
        let second = &input.atoms[0].lines[1];
        assert_eq!(
            (second.l, second.energy, second.step, second.kind),
            (0, -5.72, 0.001, 0)
        );
        assert_eq!(second.search, "STOP");
        assert_eq!(
            (input.unit, input.emin, input.emax, input.bands),
            (4, -9.0, 1.5, Some(10))
        );
        assert_eq!(local_orbital_slots(&input), 3);
    }

    #[test]
    fn k_points_in_both_layouts() {
        let new = "         1         0         0         0        10  1.0 -7.0  1.5      1000 k, div: ( 10 10 10)\n         2         1         1        -1        10  8.0\nEND\n";
        let points = read_klist(new).expect("valid");
        assert_eq!(points.len(), 2);
        assert_eq!((points[0].weight, points[0].window), (1.0, [-7.0, 1.5]));
        assert_eq!(points[1].k, [0.1, 0.1, -0.1]);
        let old = "GAMMA         0    0    0    4  1.0 -7.0  1.5\n kp           1    0    0    4  1.0\nX             2    0    0    4  3.0\nEND\n";
        let points = read_klist(old).expect("valid");
        assert_eq!(points.len(), 2);
        assert_eq!((points[1].k, points[1].weight), ([0.5, 0.0, 0.0], 3.0));
        assert!(read_klist("GAMMA 0 0 0 1 1.0\n").is_err());
    }

    #[test]
    fn fermi_energy_defaults_and_fixed_fields() {
        let text = SI.replace("EF=  0.390805718888767 Old      0.390736925066300", "");
        assert_eq!(read(&text, 1).expect("valid").fermi, 0.5);
        // Without a decimal point the last five digits of an F10.5 field are decimals.
        assert_eq!(fixed_real(" 0     30000", 2, 10, 5), Some(0.3));
        assert_eq!(fixed_real(" 0", 2, 10, 5), Some(0.0));
        assert!(read(SI, 2).is_err());
        assert!(read(&SI.replace(" 1    0.30 ", " 4    0.30 "), 1).is_err());
    }
}
