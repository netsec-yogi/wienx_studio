//! Band structure along a path of k-points: the data that `spaghetti` of WIEN2k writes.
//!
//! The eigenvalues are read from `case.output1` of a run of `lapw1` over the k-points of a path (`-band`), the
//! k-points are brought to Cartesian coordinates, the path is cut into its straight lines, and the bands are
//! written as `case.spaghetti_ene` (k-point, distance along the path, energy) and as the xmgrace file
//! `case.bands.agr`. The PostScript drawing of the original is not made, nor is its report `case.outputsp`.
//! With atoms in the last lines of `case.insp` the points of the bands get a size from the partial charges of
//! `case.qtl` ("fat bands"); the charges of `case.qtlmstar` (a negative atom) are not available.
//!
//! The steps follow `SRC_spaghetti` (`spag.f`, `get_k.f`, `get_ei.f`, `cartco.f`, `bz_lin.f`, `inview.f`,
//! `con_ev.f`) operation for operation, so that the two files are those of the original byte for byte.

use std::f64::consts::PI;
use std::fmt::Write;
use wienx_core::fortran::{fixed_or_stars, int_or_stars, read_columns, read_real};
use wienx_core::{Error, Result};

/// Rydberg in eV as `con_ev.f` has it.
const RYDBERG_EV: f64 = 13.605698;
/// The size of a point without partial charge (`char0`).
const PLAIN_POINT: f64 = 0.0051;

/// What `case.insp` asks for, as far as the data files depend on it.
#[derive(Clone, Debug, PartialEq)]
pub struct Settings {
    /// Lower and upper end of the energy axis.
    pub window: (f64, f64),
    /// Energies in eV relative to the Fermi energy (energy switch 2) or in Ry as they are (switch 1).
    pub in_ev: bool,
    /// The Fermi energy in Ry.
    pub fermi: f64,
    /// First and last band that is written, counted from one.
    pub bands: (usize, usize),
    /// Whether a title is written (header switch).
    pub header: bool,
    /// The atoms whose partial charges weight the bands; the first one is 0 for none.
    pub atoms: Vec<i32>,
    /// The column of `case.qtl` that weights the bands, counted from one (1 is the whole charge of the atom),
    /// the factor that makes the size of a point from the charge, and the power the product is raised to.
    pub column: usize,
    /// See `column`.
    pub size: f64,
    /// See `column`.
    pub power: f64,
    /// A step between two k-points longer than this many steps of the line before is a break of the path.
    pub break_factor: f64,
}

/// The values of a list-directed read of `count` numbers that starts at line `at`: a read takes as many
/// lines as it needs and ends with the line of its last number. `None` if something else than a number comes
/// first, or the file ends.
fn list(lines: &[&str], at: &mut usize, count: usize) -> Option<Vec<f64>> {
    let mut values = Vec::with_capacity(count);
    while values.len() < count {
        let line = lines.get(*at)?;
        *at += 1;
        for word in line
            .split(|c: char| c.is_whitespace() || c == ',')
            .filter(|w| !w.is_empty())
        {
            if values.len() == count {
                break;
            }
            values.push(read_real(word)?);
        }
    }
    Some(values)
}

/// The numbers at the beginning of one line, at most `count`.
fn of_line(line: &str, count: usize) -> Vec<f64> {
    line.split(|c: char| c.is_whitespace() || c == ',')
        .filter(|w| !w.is_empty())
        .take(count)
        .map_while(read_real)
        .collect()
}

/// `INVIEW`: reads `case.insp`.
///
/// # Errors
/// If the file is not built as the template of WIEN2k, or holds a switch out of its range.
pub fn settings(insp: &str) -> Result<Settings> {
    let lines: Vec<&str> = insp.lines().collect();
    let bad = |what: &str| Error::Invalid(format!("case.insp: {what}"));
    let marked = |at: usize| lines.get(at).is_some_and(|l| l.starts_with("###"));
    if !marked(0) {
        return Err(bad("the first line should start with ###"));
    }
    // the main program reads the third number of the third line before anything else; without one the factor is 3
    let break_factor = list(&lines, &mut 2, 3).map_or(3.0, |v| v[2]);
    let mut at = 1;
    list(&lines, &mut at, 2).ok_or_else(|| bad("no paper offset"))?;
    list(&lines, &mut at, 2).ok_or_else(|| bad("no size of the plot"))?;
    list(&lines, &mut at, 2).ok_or_else(|| bad("no ticks"))?;
    let text = of_line(lines.get(at).copied().unwrap_or(""), 3);
    if text.len() < 2 {
        return Err(bad("no character height and font switch"));
    }
    let header = text.get(2).is_none_or(|h| *h as i64 == 1);
    at += 1;
    let switches = list(&lines, &mut at, 3).ok_or_else(|| bad("no line width, line switch and color switch"))?;
    if !marked(at) {
        return Err(bad("the line before the energy range should start with ###"));
    }
    at += 1;
    let range = list(&lines, &mut at, 3).ok_or_else(|| bad("no energy range and energy switch"))?;
    let fermi = list(&lines, &mut at, 2).ok_or_else(|| bad("no Fermi switch and Fermi energy"))?;
    let bands = list(&lines, &mut at, 2).ok_or_else(|| bad("no band numbers"))?;
    // the lines of atoms, as long as they can be read
    let mut atoms = Vec::new();
    let (mut column, mut size, mut power) = (0.0, 0.2, 1.0);
    while let Some(line) = lines.get(at) {
        let values = of_line(line, 4);
        if values.len() < 3 {
            break;
        }
        atoms.push(values[0] as i32);
        (column, size) = (values[1], values[2]);
        if let Some(p) = values.get(3) {
            power = *p;
        }
        at += 1;
    }
    if atoms.first().is_some_and(|a| *a != 0) && !(1.0..=13.0).contains(&column) {
        return Err(bad("the column of the partial charges is between 1 and 13"));
    }
    if switches[1] as i64 > 3 {
        return Err(bad("line switch > 3"));
    }
    if switches[2] as i64 > 5 {
        return Err(bad("color switch > 5"));
    }
    if fermi[0] as i64 > 3 {
        return Err(bad("fermi switch > 3"));
    }
    let in_ev = match range[2] as i64 {
        1 => false,
        2 => true,
        _ => return Err(bad("the energy switch is 1 (Ry) or 2 (eV)")),
    };
    if bands[0] < 1.0 {
        return Err(bad("the first band is counted from one"));
    }
    Ok(Settings {
        window: (range[0], range[1]),
        in_ev,
        fermi: fermi[1],
        bands: (bands[0] as usize, bands[1] as usize),
        header,
        atoms,
        column: column as usize,
        size,
        power,
        break_factor,
    })
}

/// The k-points of `case.output1` with their names and eigenvalues (`readenk_0`, `GET_K`, `GET_EI`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Eigenvalues {
    /// Coordinates as `lapw1` prints them, in units of the reciprocal lattice of the conventional cell.
    pub points: Vec<[f64; 3]>,
    /// The names of the k-points, twelve characters each.
    pub names: Vec<String>,
    /// The eigenvalues of every k-point in Ry.
    pub energies: Vec<Vec<f64>>,
}

/// Columns `from..from + width` of a line, counted from zero, padded with blanks.
fn columns(line: &str, from: usize, width: usize) -> String {
    let mut part: String = line.chars().skip(from).take(width).collect();
    while part.chars().count() < width {
        part.push(' ');
    }
    part
}

/// Reads the eigenvalue sections of `case.output1`.
///
/// # Errors
/// If a section ends before its closing line.
pub fn eigenvalues(output1: &str) -> Result<Eigenvalues> {
    let mut all = Eigenvalues::default();
    let mut lines = output1.lines();
    while let Some(line) = lines.next() {
        if !line.starts_with("     K=") {
            continue;
        }
        let k = read_columns(&columns(line, 0, 37), 7, 10).unwrap_or_default();
        let at = |i: usize| k.get(i).copied().unwrap_or(0.0);
        all.points.push([at(0), at(1), at(2)]);
        all.names.push(columns(line, 40, 12));
        lines.next();
        lines.next();
        let mut energies: Vec<f64> = Vec::new();
        loop {
            let line = lines.next().ok_or_else(|| {
                Error::Invalid(format!(
                    "case.output1 ends within the eigenvalues of k-point {}",
                    all.points.len()
                ))
            })?;
            if columns(line, 14, 28) == "EIGENVALUES BELOW THE ENERGY" {
                break;
            }
            // five numbers in columns of thirteen; the first one that is zero ends the line, as in the original
            let row = read_columns(&columns(line, 0, 67), 2, 13).unwrap_or_default();
            energies.extend(row.iter().take(5).take_while(|e| **e != 0.0));
        }
        all.energies.push(energies);
    }
    Ok(all)
}

/// `CARTCO`: the k-points in Cartesian coordinates, for the lattice of the struct file.
fn cartesian(points: &mut [[f64; 3]], lattice: &str, lengths: [f64; 3], angles: [f64; 3]) {
    let pi = (-1.0f64).acos();
    let [a, b, c] = lengths;
    let [alpha, beta, gamma] = angles;
    if lattice.starts_with('H') {
        for v in points.iter_mut() {
            v[0] = 2.0 / 3.0f64.sqrt() * 2.0 * pi / a * v[0] + v[1] / 3.0f64.sqrt() * 2.0 * pi / b;
            v[1] *= 2.0 * pi / b;
            v[2] *= 2.0 * pi / c;
        }
    } else if lattice.starts_with('R') {
        for v in points.iter_mut() {
            let t = *v;
            v[0] = t[0] * 1.0 / 3.0f64.sqrt() + t[1] * 1.0 / 3.0f64.sqrt() - 2.0 / 3.0f64.sqrt() * t[2];
            v[1] = -t[0] + t[1];
            v[2] = t[0] + t[1] + t[2];
            v[0] *= 2.0 * pi / a;
            v[1] *= 2.0 * pi / b;
            v[2] *= 2.0 * pi / c;
        }
    } else {
        let sinbc = (alpha * pi / 180.0).sin();
        let cosab = (gamma * pi / 180.0).cos();
        let cosac = (beta * pi / 180.0).cos();
        let cosbc = (alpha * pi / 180.0).cos();
        let root = (sinbc * sinbc - cosac * cosac - cosab * cosab + 2.0 * cosbc * cosac * cosab).sqrt();
        let mut br2 = [
            [
                sinbc / root * (2.0 * pi / a),
                (-cosab + cosbc * cosac) / (sinbc * root) * (2.0 * pi / b),
                (cosbc * cosab - cosac) / (sinbc * root) * (2.0 * pi / c),
            ],
            [0.0, (2.0 * pi / b) / sinbc, -(2.0 * pi / c) * cosbc / sinbc],
            [0.0, 0.0, 2.0 * pi / c],
        ];
        if lattice.starts_with("CXZ") && (gamma - 90.0).abs() > 1e-5 {
            let sinab = (gamma * pi / 180.0).sin();
            br2 = [
                [(2.0 * pi / a) / sinab, (-2.0 * pi / b) / sinab * cosab, 0.0],
                [0.0, (2.0 * pi / b) / sinbc, 0.0],
                [0.0, 0.0, 2.0 * pi / c],
            ];
        }
        for v in points.iter_mut() {
            let t = *v;
            for (i, row) in br2.iter().enumerate() {
                v[i] = row[0] * t[0] + row[1] * t[1] + row[2] * t[2];
            }
        }
    }
    debug_assert!((pi - PI).abs() < 1e-15);
}

/// The path of the k-points: where its straight lines end and how far along it every k-point lies.
#[derive(Clone, Debug, PartialEq)]
pub struct Path {
    /// Indices (from zero) of the k-points at which a line begins or ends, the last k-point at the end.
    pub corners: Vec<usize>,
    /// Distance of every k-point from the first one along the path.
    pub distance: Vec<f64>,
    /// Indices (from zero) of the k-points after which the path jumps to another one far away.
    pub jumps: Vec<usize>,
}

fn length(v: [f64; 3]) -> f64 {
    (v[0].powi(2) + v[1].powi(2) + v[2].powi(2)).sqrt()
}

fn difference(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// `BZ_LIN`: a new line begins where the direction changes; a step more than twice as long as the first step
/// of the line is a break and counts as `break_factor` first steps of the path.
fn path(v: &[[f64; 3]], break_factor: f64) -> Path {
    const TOLERANCE: f64 = 1e-5;
    let n = v.len();
    let mut corners = vec![0];
    let mut direction = difference(v[1], v[0]);
    let mut sum = length(direction);
    let mut distance = vec![0.0, sum];
    let mut jumps = Vec::new();
    let longest = break_factor * sum;
    let mut limit = 2.0 * sum;
    for k in 2..n {
        let step = difference(v[k], v[k - 1]);
        let mut d = (step[0].powi(2) + step[1].powi(2) + step[2].powi(2)).sqrt();
        if d > limit {
            d = longest;
            sum += d;
            distance.push(sum);
            jumps.push(k - 1);
            corners.push(k - 1);
            corners.push(k);
            // the direction of the line that begins here; the original looks one k-point ahead also at the end
            direction = difference(v.get(k + 1).copied().unwrap_or([0.0; 3]), v[k]);
            limit = 2.0 * length(direction);
            continue;
        }
        sum += d;
        distance.push(sum);
        let cosine = (direction[0] * step[0] + direction[1] * step[1] + direction[2] * step[2])
            / length(direction)
            / length(step)
            - 1.0;
        // a k-point that repeats the one before gives no number here, and no corner, as in the original
        if cosine.abs() > TOLERANCE {
            corners.push(k - 1);
            direction = step;
            limit = 2.0 * length(direction);
        }
    }
    corners.push(n - 1);
    Path {
        corners,
        distance,
        jumps,
    }
}

/// The two files of a band structure.
#[derive(Clone, Debug, PartialEq)]
pub struct Files {
    /// `case.spaghetti_ene`: for every band its index and a line for each k-point (Cartesian coordinates,
    /// distance along the path, energy).
    pub energies: String,
    /// `case.bands.agr`: the same bands for xmgrace, with the corners of the path as ticks.
    pub xmgrace: String,
    /// Distance of every k-point along the path, in bohr^-1 (a break counts as a few steps).
    pub distance: Vec<f64>,
    /// Where the lines of the path begin and end: distance and name of the k-point there (blank if unnamed).
    pub ticks: Vec<(f64, String)>,
    /// Number of the first band in `bands`, counted from one.
    pub first_band: usize,
    /// The energy of every band at every k-point, in the unit of the files.
    pub bands: Vec<Vec<f64>>,
    /// Whether the energies are in eV relative to the Fermi energy (else in Ry as they are).
    pub in_ev: bool,
    /// The Fermi energy of `case.insp` in Ry.
    pub fermi: f64,
    /// Indices (from zero) of the k-points after which the path jumps.
    pub jumps: Vec<usize>,
    /// With atoms in `case.insp`: for every band in `bands` and every k-point the partial charge that weights
    /// it (the column asked for, summed over the atoms given, the mean over degenerate states), as a share
    /// of the state between 0 and 1.
    pub weights: Option<Vec<Vec<f64>>>,
    /// What the weights are: the heading of the column in `case.qtl` (`tot`, `s`, `p`, `PX`, ...).
    pub weight_label: String,
    /// If `case.qtl` ended or could not be read before all bands were through: band and k-point (from one)
    /// where that happened. As in the original the bands read until then keep their weights.
    pub weights_cut: Option<(usize, usize)>,
}

/// Assigns to the characters `from..=to` (counted from one) of a Fortran string, padding with blanks.
fn put(text: &mut [u8; 51], from: usize, to: usize, new: &[u8]) {
    for (n, i) in (from..=to.min(50)).enumerate() {
        text[i] = new.get(n).copied().unwrap_or(b' ');
    }
}

/// The heading of a column for the title of the xmgrace file: `PX`, `DZ2`, `DX2Y2` and so on become letters
/// with subscripts and superscripts, by the string operations of the original.
fn xmgrace_label(label: &[u8; 12]) -> String {
    let mut x = [b' '; 51];
    x[1..=12].copy_from_slice(label);
    let part = |x: &[u8; 51], from: usize, to: usize| {
        if to < from {
            Vec::new()
        } else {
            x[from..=to.min(50)].to_vec()
        }
    };
    let is = |x: &[u8; 51], at: usize, word: &[u8]| at + word.len() <= 51 && &x[at..at + word.len()] == word;
    // what is found, what replaces it, by how much the rest moves, and how many characters are replaced
    let first: [(&[u8], &[u8], usize, usize); 3] = [
        (b"PX", b"p\\sx\\N", 4, 6),
        (b"PY", b"p\\sy\\N", 4, 6),
        (b"PZ", b"p\\sz\\N", 4, 6),
    ];
    let second: [(&[u8], &[u8], usize, usize); 4] = [
        (b"DZ2", b"d\\sz\\S2\\N", 6, 9),
        (b"DXY", b"d\\sxy\\N\\N", 4, 7),
        (b"DXZ", b"d\\sxz\\N\\N", 4, 7),
        (b"DYZ", b"d\\syz\\N\\N", 4, 7),
    ];
    let third: [(&[u8], &[u8], usize, usize); 1] = [(b"DX2Y2", b"d\\sx\\S2\\N\\s-y\\S2\\N", 13, 18)];
    let mut shift = 0;
    for _ in 0..3 {
        for group in [&first[..], &second[..], &third[..]] {
            for i in 1..=39 {
                for (word, new, by, length) in group {
                    if is(&x, i, word) {
                        shift += by;
                        let moved = part(&x, i + word.len(), 12 + shift - by);
                        put(&mut x, i + length, 12 + shift, &moved);
                        put(&mut x, i, i + length - 1, new);
                    }
                }
            }
        }
    }
    String::from_utf8_lossy(&x[1..]).into_owned()
}

/// The partial charges of `case.qtl` as sizes of the points of the bands.
struct Characters {
    /// For every k-point and every state the size (`charr`).
    sizes: Vec<Vec<f64>>,
    /// The heading of the column (`label1`) and what the title of the xmgrace file shows for it.
    label: String,
    title: String,
    cut: Option<(usize, usize)>,
}

/// Reads `case.qtl` as the main program of `spaghetti` does and averages over degenerate states.
/// `energies` are those of the plot (after the change to eV), `fewest` the smallest number of states at a
/// k-point; a state without charge has the size `base`.
fn characters(
    qtl: &str,
    asked: &Settings,
    (size, power, base): (f64, f64, f64),
    atoms: usize,
    energies: &[Vec<f64>],
    fewest: usize,
) -> Characters {
    let mut found = Characters {
        sizes: energies.iter().map(|e| vec![base; e.len()]).collect(),
        label: String::new(),
        title: " ".repeat(50),
        cut: None,
    };
    let mut lines = qtl.lines();
    // the head: the list of columns of the first atom asked for, up to the first band
    loop {
        let Some(line) = lines.next() else {
            return found;
        };
        let line = format!("{line:<120}");
        let bytes = line.as_bytes();
        if &bytes[1..5] == b"JATO" && columns(&line, 7, 2).trim().parse::<i32>().ok() == asked.atoms.first().copied() {
            // the commas of the list, which begins in column 32; the last entry is one character long
            let mut commas = vec![31];
            commas.extend((32..=120).filter(|i| bytes[i - 1] == b','));
            commas.push(commas[commas.len() - 1] + 2);
            if let (Some(from), Some(to)) = (commas.get(asked.column - 1), commas.get(asked.column)) {
                let mut label = [b' '; 12];
                for (n, i) in (from + 1..*to).take(12).enumerate() {
                    label[n] = bytes[i - 1];
                }
                label[0] = match label[0] {
                    b'0' => b's',
                    b'1' => b'p',
                    b'2' => b'd',
                    b'3' => b'f',
                    other => other,
                };
                found.label = String::from_utf8_lossy(&label).trim().to_string();
                found.title = xmgrace_label(&label);
            }
        }
        if &bytes[1..5] == b"BAND" {
            break;
        }
    }
    // (13X,F8.5,3X,12F8.5): the charge of the atom and its parts
    let value = |line: &str| -> Option<f64> {
        let at = if asked.column == 1 {
            13
        } else {
            24 + 8 * (asked.column - 2)
        };
        let field = columns(line, at, 8);
        if field.trim().is_empty() {
            Some(0.0)
        } else {
            read_real(field.trim())
        }
    };
    let mut band = 0;
    'bands: loop {
        band += 1;
        let wanted = band >= asked.bands.0 && band <= asked.bands.1;
        for k in 0..energies.len() {
            for atom in 1..=atoms + 1 {
                let read = lines.next().and_then(|line| {
                    if wanted && asked.atoms.contains(&(atom as i32)) {
                        value(line)
                    } else {
                        Some(0.0)
                    }
                });
                let Some(charge) = read else {
                    found.cut = Some((band, k + 1));
                    break 'bands;
                };
                if wanted && asked.atoms.contains(&(atom as i32)) {
                    if let Some(point) = found.sizes[k].get_mut(band - 1) {
                        *point += (charge * size).powf(power);
                    }
                }
            }
        }
        if band == fewest {
            break;
        }
        if lines.next().is_none() {
            found.cut = Some((band, energies.len()));
            break;
        }
    }
    // degenerate states (up to six) share the mean of their sizes
    for (k, of_point) in energies.iter().enumerate() {
        let n = of_point.len();
        let sizes = &mut found.sizes[k];
        let mut je = 0;
        loop {
            let mut together = 1;
            while together < 6 && je + together < n && of_point[je] - of_point[je + together] > -5.0e-6 {
                together += 1;
            }
            if together > 1 {
                let mean = sizes[je..je + together].iter().fold(0.0, |sum, c| sum + c) / together as f64;
                sizes[je..je + together].fill(mean);
            }
            je += together;
            // counted from one the original goes on while je + 5 < n
            if je + 6 >= n {
                break;
            }
        }
    }
    found
}

/// Lattice type, lengths and angles of the cell from the text of a struct file.
fn cell_of(structure: &str) -> Result<(String, [f64; 3], [f64; 3])> {
    let lines: Vec<&str> = structure.lines().collect();
    let lattice = columns(lines.get(1).copied().unwrap_or(""), 0, 4);
    let cell = read_columns(&columns(lines.get(3).copied().unwrap_or(""), 0, 60), 0, 10)
        .filter(|c| c.len() >= 6)
        .ok_or_else(|| Error::Invalid("the struct file has no line of lattice parameters".into()))?;
    let right = |angle: f64| if angle == 0.0 { 90.0 } else { angle };
    Ok((
        lattice,
        [cell[0], cell[1], cell[2]],
        [right(cell[3]), right(cell[4]), right(cell[5])],
    ))
}

/// The band structure: `spaghetti` without its drawing.
///
/// `structure` is `case.struct`, `insp` is `case.insp`, `output1` the output of `lapw1` for the k-points of
/// the path, `name` the name of the case (it becomes the title), `qtl` the partial charges of `lapw2 -band`
/// for the same k-points, needed if `case.insp` names atoms.
///
/// # Errors
/// If a file cannot be read as the original reads it, fewer than two k-points are there, or `case.insp` asks
/// for bands weighted by partial charges that are not given.
pub fn spaghetti(structure: &str, insp: &str, output1: &str, name: &str, qtl: Option<&str>) -> Result<Files> {
    let asked = settings(insp)?;
    let weighted = asked.atoms.first().is_some_and(|a| *a != 0);
    let atoms = structure
        .lines()
        .nth(1)
        .and_then(|l| columns(l, 27, 3).trim().parse::<usize>().ok())
        .ok_or_else(|| Error::Invalid("the struct file has no number of atoms".into()))?;
    if weighted {
        if asked.atoms[0] < 0 {
            return Err(Error::Invalid(
                "case.insp asks for bands weighted by case.qtlmstar (a negative atom); that is not available".into(),
            ));
        }
        if asked.atoms.len() > atoms + 1 || asked.atoms.iter().any(|a| *a < 1 || *a as usize > atoms + 1) {
            return Err(Error::Invalid(format!(
                "case.insp: the atoms whose charges weight the bands are numbered 1 to {atoms}, {} is what lies \
                 between the spheres",
                atoms + 1
            )));
        }
        if qtl.is_none() {
            return Err(Error::Invalid(
                "case.insp asks for bands weighted by partial charges: case.qtl of lapw2 -band is needed".into(),
            ));
        }
    }
    let (lattice, lengths, angles) = cell_of(structure)?;
    let mut read = eigenvalues(output1)?;
    let n = read.points.len();
    if n < 2 {
        return Err(Error::Invalid(format!(
            "case.output1 holds {n} k-points; a band structure needs the k-points of a path (lapw1 -band)"
        )));
    }
    let fewest = read.energies.iter().map(Vec::len).min().unwrap_or(0);
    cartesian(&mut read.points, &lattice, lengths, angles);
    let way = path(&read.points, asked.break_factor);
    let end = way.distance[*way.corners.last().unwrap_or(&0)];
    let f = fixed_or_stars;

    let mut agr = String::new();
    for line in [
        "@ page size 595, 842",
        "@ view 0.120000, 0.150000, 0.900000, 1.280000",
        "@ default linewidth 2.0",
        "@ xaxis  label char size 1.5",
        "@ xaxis  ticklabel char size 1.25",
        "@ yaxis  label char size 1.5",
        "@ yaxis  ticklabel char size 1.25",
        "@ xaxis  tick major grid on",
        "@ xaxis  tick spec type both",
    ] {
        let _ = writeln!(agr, " {line}");
    }
    let _ = writeln!(agr, " @ xaxis  tick spec{}", int_or_stars(way.corners.len() as i64, 12));
    for (j, corner) in way.corners.iter().enumerate() {
        let _ = writeln!(
            agr,
            "@ xaxis  tick major {},{}",
            int_or_stars(j as i64, 3),
            f(way.distance[*corner], 10, 5)
        );
        let name = &read.names[*corner];
        let greek = [("GAMMA", 'G'), ("DELTA", 'D'), ("LAMBDA", 'L'), ("SIGMA", 'S')]
            .iter()
            .find(|(word, _)| {
                let lower = format!("{}{}", &word[..1], word[1..].to_ascii_lowercase());
                name.starts_with(word) || name.starts_with(&lower)
            })
            .map(|(_, letter)| *letter);
        let label = match greek {
            Some(letter) => format!("\"\\x{letter}\""),
            None => format!("\"{name}\""),
        };
        let _ = writeln!(agr, " @ xaxis  ticklabel {} ,{label}", int_or_stars(j as i64, 12));
    }
    let _ = writeln!(agr, "@ with g0");
    let _ = writeln!(
        agr,
        "@ world 0, {},{},{}",
        f(asked.window.0, 12, 5),
        f(end, 12, 5),
        f(asked.window.1, 12, 5)
    );
    let _ = writeln!(agr, " @ autoticks");
    let unit = if asked.in_ev { "Energy(eV)" } else { "Energy (Ry)" };
    let _ = writeln!(agr, " @ yaxis  label \"{unit}\"");
    let _ = writeln!(agr, " @ with line\n @ line on\n @ line loctype world");
    let level = if asked.in_ev { 0.0 } else { asked.fermi };
    let _ = writeln!(
        agr,
        "@ line {},{},{},{}",
        f(0.0, 10, 5),
        f(level, 10, 5),
        f(end, 10, 5),
        f(level, 10, 5)
    );
    let _ = writeln!(agr, " @ line linestyle 3\n @ line def");
    let _ = writeln!(agr, " @ with string\n @ string on\n @ string loctype world");
    let _ = writeln!(agr, "@ string {}, -0.1", f(end + 0.02, 10, 5));
    let _ = writeln!(agr, " @ string char size 1.500000\n @ string def \"E\\sF\"");
    if asked.in_ev {
        for e in read.energies.iter_mut().flatten() {
            *e = (*e - asked.fermi) * RYDBERG_EV;
        }
    }
    let fat = match qtl {
        Some(text) if weighted => {
            let sizes = characters(
                text,
                &asked,
                (asked.size, asked.power, PLAIN_POINT),
                atoms,
                &read.energies,
                fewest,
            );
            // the same once more for the charges themselves, which a plot of one's own scales as it likes
            let charges = characters(text, &asked, (1.0, 1.0, 0.0), atoms, &read.energies, fewest);
            Some((sizes, charges))
        }
        _ => None,
    };
    if asked.header && !asked.atoms.is_empty() {
        let title: String = name.split('.').next().unwrap_or("").chars().take(12).collect();
        match &fat {
            Some((sizes, _)) => {
                let _ = writeln!(
                    agr,
                    " @ title \"{title:<12} atom {} {}\"",
                    int_or_stars(i64::from(asked.atoms[0]), 2),
                    sizes.title
                );
            }
            None => {
                let _ = writeln!(agr, " @ title \"{title:<12}\"");
            }
        }
    }
    let _ = writeln!(agr, " #    k       ene     character");

    let mut ene = String::new();
    let last = fewest.min(asked.bands.1);
    let mut bands = Vec::new();
    for band in asked.bands.0..=last {
        let _ = writeln!(ene, "  bandindex:{}", int_or_stars(band as i64, 12));
        let number = format!("{:<10}", int_or_stars(band as i64, 4).trim_start());
        let _ = writeln!(agr, " @ autoscale onread none\n @ target g0.s{number}\n @ type xysize");
        if fat.is_some() {
            let _ = writeln!(agr, " @ s{number}symbol 1");
        }
        let _ = writeln!(agr, "\n # bandindex:{}", int_or_stars(band as i64, 4));
        bands.push(read.energies.iter().map(|at| at[band - 1]).collect());
        for k in 0..n {
            let e = read.energies[k][band - 1];
            let _ = writeln!(
                agr,
                "{}{}{}",
                f(way.distance[k], 10, 4),
                f(e, 10, 4),
                f(
                    fat.as_ref().map_or(PLAIN_POINT, |(sizes, _)| sizes.sizes[k][band - 1]) * 7.0,
                    10,
                    4
                )
            );
            let v = read.points[k];
            let _ = writeln!(
                ene,
                "{}{}{}{}{}",
                f(v[0], 10, 5),
                f(v[1], 10, 5),
                f(v[2], 10, 5),
                f(way.distance[k], 10, 5),
                f(e, 10, 5)
            );
        }
        agr.push_str("&\n");
    }
    Ok(Files {
        energies: ene,
        xmgrace: agr,
        ticks: way
            .corners
            .iter()
            .map(|c| (way.distance[*c], read.names[*c].trim().to_string()))
            .collect(),
        distance: way.distance,
        first_band: asked.bands.0,
        bands,
        in_ev: asked.in_ev,
        fermi: asked.fermi,
        jumps: way.jumps,
        weights: fat.as_ref().map(|(_, charges)| {
            (asked.bands.0..=last)
                .map(|band| charges.sizes.iter().map(|at| at[band - 1]).collect())
                .collect()
        }),
        weight_label: fat.as_ref().map(|(sizes, _)| sizes.label.clone()).unwrap_or_default(),
        weights_cut: fat.as_ref().and_then(|(sizes, _)| sizes.cut),
    })
}

/// Which eigenvalue of a k-point is joined to which of the next one by a line of the band structure.
#[derive(Clone, Debug, PartialEq)]
pub struct Links {
    /// Per k-point but the last: for every eigenvalue of the k-point (from zero, in the order of the energy) the
    /// eigenvalue of the next k-point that the line goes to; `None` where the original draws no line.
    pub to: Vec<Vec<Option<usize>>>,
    /// Whether the lines follow the irreducible representations of `case.irrep` (else the order of the energy).
    pub by_symmetry: bool,
    /// With `case.irrep`: per k-point its point group and per eigenvalue the name of its representation
    /// (`G1`, `G5+`, a sum for states that happen to have one energy; empty where `irrep` found none).
    pub names: Vec<(String, Vec<String>)>,
}

/// Point group and names of the irreducible representations of the eigenvalues of every k-point of `case.irrep`.
///
/// # Errors
/// If the file cannot be read as one that `irrep` wrote.
pub fn names(irrep: &str) -> Result<Vec<(String, Vec<String>)>> {
    Ok(crate::irreps::connect::read(irrep)?
        .iter()
        .map(|s| (s.group.trim_end().to_string(), s.names()))
        .collect())
}

/// The lines between the eigenvalues of neighbouring k-points, as `spaghetti` draws them: with `case.irrep` of
/// the program `irrep` bands of different symmetry cross and bands of the same symmetry do not, without it the
/// lowest eigenvalue is joined to the lowest, the second to the second and so on. As in the original no line is
/// drawn between two k-points that both have a name (two corners of the path next to each other).
///
/// # Errors
/// If `case.irrep` was written for other k-points or eigenvalues than `case.output1` holds, or where the
/// original stops because a compatibility relation is missing.
pub fn links(output1: &str, irrep: Option<&str>) -> Result<Links> {
    use crate::irreps::connect;
    let read = eigenvalues(output1)?;
    let symmetry = match irrep {
        Some(text) => connect::read(text)?,
        None => Vec::new(),
    };
    let n = read.points.len();
    let stale = || {
        Error::Invalid(
            "case.irrep does not fit the eigenvalues of case.output1 (another number of k-points or of \
             eigenvalues): run irrep again after lapw1 -band, or remove the file"
                .into(),
        )
    };
    if !symmetry.is_empty() && symmetry.len() < n {
        return Err(stale());
    }
    let unnamed = |k: usize| read.names[k].starts_with(' ');
    let mut to = Vec::with_capacity(n.saturating_sub(1));
    for k in 0..n.saturating_sub(1) {
        let (here, next) = (read.energies[k].len(), read.energies[k + 1].len());
        let mut line: Vec<Option<usize>> = (0..here).map(Some).collect();
        if !symmetry.is_empty() {
            if symmetry[k].parts.len() != here || symmetry[k + 1].parts.len() != next {
                return Err(stale());
            }
            if unnamed(k) || unnamed(k + 1) {
                line = connect::connect(&symmetry[k], &symmetry[k + 1])?;
            }
        }
        for (band, target) in line.iter_mut().enumerate() {
            if !(unnamed(k) || unnamed(k + 1)) || band >= next {
                *target = None;
            }
        }
        to.push(line);
    }
    Ok(Links {
        to,
        by_symmetry: !symmetry.is_empty(),
        names: symmetry
            .iter()
            .take(n)
            .map(|s| (s.group.trim_end().to_string(), s.names()))
            .collect(),
    })
}

/// A corner of a path: its name and its coordinates as fractions, in the units of `case.klist` (for the
/// lattices F, B and the centred ones the reciprocal vectors of the conventional cell).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Corner {
    /// At most ten characters.
    pub name: String,
    /// Numerator and denominator of each coordinate.
    pub k: [(i64, i64); 3],
}

fn corner(name: &str, k: [(i64, i64); 3]) -> Corner {
    Corner { name: name.into(), k }
}

/// The usual path for the lattice of a struct file, where WienX knows one: face-centred and body-centred
/// cubic and simple cubic (the corners of the templates of WIEN2k), hexagonal (the template and then the
/// upper face of the zone and the edges L - M and K - H), simple tetragonal and simple
/// orthorhombic (there the names follow the axes of the struct file: X on the first, Y on the second, Z on
/// the third reciprocal axis, whichever is the longest), and for the other lattices the paths of Setyawan and
/// Curtarolo (see the module `kpath`), whose corners follow the cell and are rounded to 1/1000. `None` for a
/// lattice that WIEN2k does not have. Each inner list is a piece without a jump.
///
/// # Errors
/// If the struct file has no line of lattice parameters.
pub fn standard(structure: &str) -> Result<Option<Vec<Vec<Corner>>>> {
    let (lattice, lengths, angles) = cell_of(structure)?;
    let same = |a: f64, b: f64| (a - b).abs() < 1e-6;
    let all_right = angles.iter().all(|a| same(*a, 90.0));
    let cubic = all_right && same(lengths[0], lengths[1]) && same(lengths[1], lengths[2]);
    let (o, h, one) = ((0, 1), (1, 2), (1, 1));
    let gamma = || corner("GAMMA", [o, o, o]);
    let at = |name: &str, x: (i64, i64), y: (i64, i64), z: (i64, i64)| corner(name, [x, y, z]);
    if lattice.trim() == "P" && all_right && !same(lengths[0], lengths[1]) {
        // all edges of the zone that carry a symmetry: the faces z = 0 and z = 1/2, then the edges between
        return Ok(Some(vec![
            vec![
                gamma(),
                at("X", h, o, o),
                at("S", h, h, o),
                at("Y", o, h, o),
                gamma(),
                at("Z", o, o, h),
                at("U", h, o, h),
                at("R", h, h, h),
                at("T", o, h, h),
                at("Z", o, o, h),
            ],
            vec![at("Y", o, h, o), at("T", o, h, h)],
            vec![at("U", h, o, h), at("X", h, o, o)],
            vec![at("S", h, h, o), at("R", h, h, h)],
        ]));
    }
    if lattice.trim() == "H" {
        // the template of WIEN2k (GAMMA M K GAMMA A) and beyond it the upper face of the zone and the two
        // edges between the faces, as most programs draw the hexagonal lattice; a trigonal crystal needs the
        // edge K - H to show where it differs from a hexagonal one
        let t = (1, 3);
        return Ok(Some(vec![
            vec![
                gamma(),
                at("M", h, o, o),
                at("K", t, t, o),
                gamma(),
                at("A", o, o, h),
                at("L", h, o, h),
                at("H", t, t, h),
                at("A", o, o, h),
            ],
            vec![at("L", h, o, h), at("M", h, o, o)],
            vec![at("K", t, t, o), at("H", t, t, h)],
        ]));
    }
    let path = match lattice.trim() {
        "F" if cubic => vec![
            corner("W", [one, h, o]),
            corner("L", [h, h, h]),
            gamma(),
            corner("X", [one, o, o]),
            corner("W", [one, h, o]),
            corner("K", [(3, 4), (3, 4), o]),
        ],
        "B" if cubic => vec![
            gamma(),
            corner("H", [one, o, o]),
            corner("N", [h, h, o]),
            gamma(),
            corner("P", [h, h, h]),
        ],
        "P" if cubic => vec![
            corner("R", [h, h, h]),
            gamma(),
            corner("X", [h, o, o]),
            corner("M", [h, h, o]),
            gamma(),
        ],
        "P" if all_right && same(lengths[0], lengths[1]) => vec![
            gamma(),
            corner("X", [o, h, o]),
            corner("M", [h, h, o]),
            gamma(),
            corner("Z", [o, o, h]),
            corner("R", [o, h, h]),
            corner("A", [h, h, h]),
            corner("Z", [o, o, h]),
        ],
        _ => return Ok(crate::kpath::usual(&lattice, lengths, angles)),
    };
    Ok(Some(vec![path]))
}

/// The usual path for the crystal of a struct file: that of its lattice ([`standard`]), and for a crystal of
/// lower symmetry than its lattice also the lines that the lattice takes for lines of the path but that are
/// other lines for this crystal (see the module `path_symmetry`). The corners of such lines bear the name of
/// the corner they are an image of, marked with `'`.
///
/// # Errors
/// If the struct file has no line of lattice parameters.
pub fn usual(structure: &str) -> Result<Option<Vec<Vec<Corner>>>> {
    let Some(path) = standard(structure)? else {
        return Ok(None);
    };
    let (lattice, lengths, angles) = cell_of(structure)?;
    // a file that holds the cell but no atoms and operations (or none yet, before the initialisation) says
    // nothing about the symmetry of the crystal: its path is that of the lattice
    let Ok(parsed) = structure.parse::<wienx_crystal::Structure>() else {
        return Ok(Some(path));
    };
    let rotations: Vec<[[i32; 3]; 3]> = parsed.operations.iter().map(|o| o.rotation).collect();
    let mut units = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    cartesian(&mut units, &lattice, lengths, angles);
    // the three vectors are the rows; the columns are wanted
    let basis = [0, 1, 2].map(|r| [0, 1, 2].map(|c| units[c][r]));
    let to_primitive = crate::irreps::to_primitive(&lattice, angles)?;
    Ok(Some(crate::path_symmetry::with_lines_of_the_crystal(
        &path,
        &basis,
        &to_primitive,
        &rotations,
    )))
}

fn gcd(a: i64, b: i64) -> i64 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}

/// A coordinate as a fraction: `1/3`, `-1/2`, `0.375` or `1`.
fn fraction(word: &str) -> Option<(i64, i64)> {
    let (n, d) = if let Some((n, d)) = word.split_once('/') {
        (n.trim().parse::<i64>().ok()?, d.trim().parse::<i64>().ok()?)
    } else if let Some((whole, decimals)) = word.split_once('.') {
        if decimals.len() > 6 || !decimals.chars().all(|c| c.is_ascii_digit()) {
            return None;
        }
        let d = 10i64.pow(decimals.len() as u32);
        let negative = whole.trim_start().starts_with('-');
        let w: i64 = if whole.is_empty() || whole == "-" || whole == "+" {
            0
        } else {
            whole.parse().ok()?
        };
        let part: i64 = if decimals.is_empty() { 0 } else { decimals.parse().ok()? };
        let n = w.abs() * d + part;
        (if negative { -n } else { n }, d)
    } else {
        (word.parse().ok()?, 1)
    };
    if d <= 0 || d > 1000 || n.abs() > 10 * d {
        return None;
    }
    let g = gcd(n, d).max(1);
    Some((n / g, d / g))
}

/// The corners of a path as a user writes them: `NAME x y z` for each corner, corners separated by commas,
/// pieces between which the path jumps by `|`. Example: `GAMMA 0 0 0, X 1/2 0 0, M 1/2 1/2 0 | R 1/2 1/2 1/2, GAMMA 0 0 0`.
///
/// # Errors
/// If a corner is not a name and three numbers, or a piece has fewer than two corners.
pub fn corners(text: &str) -> Result<Vec<Vec<Corner>>> {
    let mut pieces = Vec::new();
    for piece in text.split('|') {
        let mut line = Vec::new();
        for item in piece.split(',').filter(|i| !i.trim().is_empty()) {
            let words: Vec<&str> = item.split_whitespace().collect();
            let bad = || {
                Error::Invalid(format!(
                    "a corner of the path is a name and three coordinates such as 'X 1/2 0 0', not '{}'",
                    item.trim()
                ))
            };
            if words.len() != 4 || words[0].len() > 10 {
                return Err(bad());
            }
            let k = [
                fraction(words[1]).ok_or_else(bad)?,
                fraction(words[2]).ok_or_else(bad)?,
                fraction(words[3]).ok_or_else(bad)?,
            ];
            line.push(corner(words[0], k));
        }
        if line.len() < 2 {
            return Err(Error::Invalid(
                "every piece of the path needs at least two corners".into(),
            ));
        }
        pieces.push(line);
    }
    Ok(pieces)
}

/// The corners of a path in Cartesian coordinates (with the factor 2π, in 1/bohr), in the axes that WIEN2k
/// gives the lattice of the struct file.
///
/// # Errors
/// If the struct file has no lattice parameters.
pub fn cartesian_corners(structure: &str, corners: &[Corner]) -> Result<Vec<[f64; 3]>> {
    let (lattice, lengths, angles) = cell_of(structure)?;
    let mut points: Vec<[f64; 3]> = corners
        .iter()
        .map(|c| [0, 1, 2].map(|i| c.k[i].0 as f64 / c.k[i].1 as f64))
        .collect();
    cartesian(&mut points, &lattice, lengths, angles);
    Ok(points)
}

/// `case.klist_band` for a path: about `points` k-points, shared among the lines by their lengths, so that
/// the steps are about equally long everywhere. Only the corners carry names.
///
/// The k-points are exact fractions wherever the columns of the file can hold them (five digits, four for a
/// negative number); a k-point of a line with so many steps, or between corners in so fine fractions, that
/// they cannot is the nearest one that the columns can hold, at least four digits of it.
///
/// # Errors
/// If the struct file has no lattice parameters, the path has no line, or a corner lies too far out for the
/// columns of the file.
pub fn klist(structure: &str, pieces: &[Vec<Corner>], points: usize) -> Result<String> {
    let (lattice, lengths, angles) = cell_of(structure)?;
    let real = |c: &Corner| [0, 1, 2].map(|i| c.k[i].0 as f64 / c.k[i].1 as f64);
    let mut lines: Vec<(usize, &Corner, &Corner, f64)> = Vec::new();
    for (piece, list) in pieces.iter().enumerate() {
        for pair in list.windows(2) {
            let mut ends = [real(&pair[0]), real(&pair[1])];
            cartesian(&mut ends, &lattice, lengths, angles);
            let long = length(difference(ends[1], ends[0]));
            if long < 1e-9 {
                return Err(Error::Invalid(format!(
                    "the corners {} and {} of the path are the same point",
                    pair[0].name, pair[1].name
                )));
            }
            lines.push((piece, &pair[0], &pair[1], long));
        }
    }
    let total: f64 = lines.iter().map(|l| l.3).sum();
    if lines.is_empty() {
        return Err(Error::Invalid("the path has no line".into()));
    }
    let mut out = String::new();
    let mut before = None;
    for (piece, a, b, long) in lines {
        let steps = ((points as f64 * long / total).round() as i64).max(1);
        let common = a.k.iter().chain(b.k.iter()).fold(1i64, |m, k| m / gcd(m, k.1) * k.1);
        let divisor = common * steps;
        let first = usize::from(before == Some(piece));
        for i in first as i64..=steps {
            let mut k =
                [0, 1, 2].map(|j| a.k[j].0 * (common / a.k[j].1) * (steps - i) + b.k[j].0 * (common / b.k[j].1) * i);
            let mut divisor = divisor;
            let fits = |k: &[i64; 3], divisor: i64| divisor <= 99999 && k.iter().all(|v| (-9999..=99999).contains(v));
            if !fits(&k, divisor) {
                // the columns cannot hold this k-point as it is: the nearest one that they can hold
                let exact = k.map(|v| v as f64 / divisor as f64);
                let room = exact.iter().fold(99999.0f64, |room, x| {
                    let most = if *x < 0.0 { 9999.0 } else { 99999.0 };
                    room.min(if x.abs() > 1.0 { most / x.abs() } else { most })
                });
                divisor = room.floor() as i64;
                k = exact.map(|x| (x * divisor as f64).round() as i64);
                if divisor < 1000 || !fits(&k, divisor) {
                    return Err(Error::Invalid(
                        "a corner of the path lies too far out for the columns of case.klist_band".into(),
                    ));
                }
            }
            let name = if i == 0 {
                &a.name
            } else if i == steps {
                &b.name
            } else {
                ""
            };
            let limits = if out.is_empty() { "-8.00 8.00" } else { "" };
            let _ = writeln!(out, "{name:<10}{:5}{:5}{:5}{divisor:5}  2.0{limits}", k[0], k[1], k[2]);
        }
        before = Some(piece);
    }
    out.push_str("END\n");
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    const INSP: &str = "### Figure configuration\n 5.0   3.0                         # paper offset of plot\n\
10.0  15.0   3.0                   # xsize,ysize [cm], linebreak-parameter\n 1.0   4                           # major ticks, minor ticks\n\
 1.0   1    1                      # character height, font switch, header (0/1)\n 1.1   2    4                      # line width, line switch, color switch\n\
### Data configuration            \n-14.0  8.0  2                      # energy range, energy switch (1:Ry, 2:eV)\n\
1      0.3923                      # Fermi switch,  Fermi-level (in Ry units)\n1   999                            # number of bands for heavier plotting   1,1\n\
0      1    0.2                    # jatom, jcol, size  of heavier plotting   \n\n\nFermi switch:\n  0...no line\n";

    #[test]
    fn the_template_of_wien2k_is_read() {
        let s = settings(INSP).unwrap();
        assert_eq!(s.window, (-14.0, 8.0));
        assert!(s.in_ev && s.header);
        assert_eq!((s.fermi, s.bands, s.break_factor), (0.3923, (1, 999), 3.0));
        assert_eq!(s.atoms, vec![0]);
        // without the third number the factor stays 3; a missing mark and a wrong switch are refused
        assert_eq!(
            settings(&INSP.replace("15.0   3.0 ", "15.0       "))
                .unwrap()
                .break_factor,
            3.0
        );
        assert_eq!(
            settings(&INSP.replace("15.0   3.0 ", "15.0   1.5 "))
                .unwrap()
                .break_factor,
            1.5
        );
        assert!(settings(&INSP.replace("### Data", "Data")).is_err());
        assert!(settings(&INSP.replace("8.0  2 ", "8.0  3 ")).is_err());
    }

    #[test]
    fn eigenvalues_are_read_until_the_first_zero() {
        let text = "     K=  1.000000  0.500000  0.000000   W         \n      MATRIX SIZE   192  WEIGHT= 2.00  PGR:    \n     EIGENVALUES ARE:\n\
     -0.1704483   -0.1704483    0.1088470    0.1088470    0.7062439\n      0.7062439    0.7596673\n\n            0 EIGENVALUES BELOW THE ENERGY   -9.00000\n";
        let e = eigenvalues(text).unwrap();
        assert_eq!(e.points, vec![[1.0, 0.5, 0.0]]);
        assert_eq!(e.names, vec!["W           ".to_string()]);
        assert_eq!(e.energies[0].len(), 7);
        assert_eq!(e.energies[0][6], 0.7596673);
        assert!(eigenvalues(&text.replace("EIGENVALUES BELOW", "eigenvalues below")).is_err());
    }

    #[test]
    fn a_path_with_a_corner_and_a_break() {
        let v = [
            [0.0, 0.0, 0.0],
            [0.1, 0.0, 0.0],
            [0.2, 0.0, 0.0],
            [0.2, 0.1, 0.0],
            [0.2, 0.2, 0.0],
            [0.9, 0.9, 0.0],
            [0.9, 0.9, 0.1],
        ];
        let p = path(&v, 3.0);
        assert_eq!(p.corners, vec![0, 2, 4, 5, 6]);
        assert_eq!(p.jumps, vec![4]);
        // the break counts as three first steps
        assert!((p.distance[5] - (0.4 + 0.3)).abs() < 1e-12);
        assert!((p.distance[6] - 0.8).abs() < 1e-12);
    }

    const FCC: &str = "t\nF   LATTICE,NONEQUIV.ATOMS:  1\nMODE OF CALC=RELA unit=bohr\n 10.000000 10.000000 10.000000 90.000000 90.000000 90.000000\n";

    #[test]
    fn the_path_of_a_lattice_and_one_of_a_user() {
        let path = standard(FCC).unwrap().unwrap();
        let names: Vec<&str> = path[0].iter().map(|c| c.name.as_str()).collect();
        assert_eq!(names, ["W", "L", "GAMMA", "X", "W", "K"]);
        assert!(standard(&FCC.replace("F   ", "X   ")).unwrap().is_none());
        // a lattice whose corners follow the cell: body-centred tetragonal, c > a
        let tetragonal = FCC
            .replace("F   ", "B   ")
            .replace(" 10.000000 10.000000 10", " 10.000000 10.000000 16");
        let pieces = standard(&tetragonal).unwrap().unwrap();
        let names: Vec<&str> = pieces[0].iter().map(|c| c.name.as_str()).collect();
        assert_eq!(
            names,
            ["GAMMA", "X", "Y", "SIGMA", "GAMMA", "Z", "SIGMA1", "N", "P", "Y1", "Z"]
        );
        // 400 k-points: more steps on a line than the columns hold exactly with corners in 1/1000
        let list = klist(&tetragonal, &pieces, 400).unwrap();
        assert!(
            list.lines().all(|l| l == "END" || l.len() == 35 || l.len() == 45),
            "{list}"
        );
        let sigma: Vec<&str> = list.lines().filter(|l| l.starts_with("SIGMA ")).collect();
        assert_eq!(sigma.len(), 1);
        // a simple orthorhombic lattice: the faces of the zone, then its three edges along z, with jumps
        let orthorhombic = FCC
            .replace("F   ", "P   ")
            .replace(" 10.000000 10.000000 10", " 10.000000 11.000000 12");
        let pieces = standard(&orthorhombic).unwrap().unwrap();
        let names: Vec<String> = pieces
            .iter()
            .map(|p| p.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join(" "))
            .collect();
        assert_eq!(names, ["GAMMA X S Y GAMMA Z U R T Z", "Y T", "U X", "S R"]);
        // every corner is a point with coordinates 0 or 1/2: the centre, a face, an edge or a corner of the zone
        assert!(pieces
            .iter()
            .flatten()
            .all(|c| c.k.iter().all(|k| *k == (0, 1) || *k == (1, 2))));
        let list = klist(&orthorhombic, &pieces, 80).unwrap();
        assert_eq!(list.lines().filter(|l| l.starts_with("S ")).count(), 2);
        assert!(list.ends_with("END\n"));
        // an F lattice that is not cubic has other corners than the cubic one
        let other = standard(&FCC.replace(" 10.000000 10.000000 10", " 10.000000 11.000000 10"))
            .unwrap()
            .unwrap();
        assert!(other.iter().flatten().all(|c| c.name != "W" && c.name != "K"));
        let mine = corners("GAMMA 0 0 0, X 0.5 0 0, M 1/2 1/2 0 | R -1/2 .5 0.5, GAMMA 0 0 0").unwrap();
        assert_eq!(mine.len(), 2);
        assert_eq!(mine[0][1], corner("X", [(1, 2), (0, 1), (0, 1)]));
        assert_eq!(mine[1][0].k, [(-1, 2), (1, 2), (1, 2)]);
        assert!(corners("GAMMA 0 0 0").is_err());
        assert!(corners("GAMMA 0 0 0, X 1/0 0 0").is_err());
        assert!(corners("GAMMA 0 0 0, X a 0 0").is_err());
    }

    #[test]
    fn k_points_are_shared_among_the_lines_by_length() {
        let text = klist(
            FCC,
            &corners("GAMMA 0 0 0, X 1 0 0, W 1 1/2 0 | L 1/2 1/2 1/2, GAMMA 0 0 0").unwrap(),
            30,
        )
        .unwrap();
        let lines: Vec<&str> = text.lines().collect();
        // lengths 1, 1/2 and sqrt(3)/2 in units of 2 pi / a: 13, 6 and 11 steps; the jump repeats no point
        assert_eq!(lines.len(), 14 + 6 + 12 + 1);
        assert_eq!(lines[0], "GAMMA         0    0    0   13  2.0-8.00 8.00");
        assert_eq!(lines[1], "              1    0    0   13  2.0");
        assert_eq!(lines[13], "X            13    0    0   13  2.0");
        assert_eq!(lines[19], "W            12    6    0   12  2.0");
        assert_eq!(lines[20], "L            11   11   11   22  2.0");
        assert_eq!(lines[31], "GAMMA         0    0    0   22  2.0");
        assert_eq!(lines[32], "END");
        assert!(klist(FCC, &corners("A 0 0 0, B 0 0 0").unwrap(), 10).is_err());
    }

    #[test]
    fn hexagonal_and_cubic_axes() {
        let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 1.0]];
        cartesian(&mut v, "H   ", [2.0, 2.0, 4.0], [90.0, 90.0, 120.0]);
        let unit = PI;
        assert!((v[0][0] - 2.0 / 3.0f64.sqrt() * unit).abs() < 1e-12 && v[0][1] == 0.0);
        assert!((v[1][0] - unit / 3.0f64.sqrt()).abs() < 1e-12 && (v[1][1] - unit).abs() < 1e-12);
        assert!((v[1][2] - unit / 2.0).abs() < 1e-12);
        let mut v = [[1.0, 0.5, 0.0]];
        cartesian(&mut v, "F   ", [10.0, 10.0, 10.0], [90.0, 90.0, 90.0]);
        assert!((v[0][0] - 0.2 * PI).abs() < 1e-12 && (v[0][1] - 0.1 * PI).abs() < 1e-12 && v[0][2].abs() < 1e-12);
    }

    #[test]
    fn headings_of_columns_become_labels_for_xmgrace() {
        let label = |text: &str| {
            let mut bytes = [b' '; 12];
            bytes[..text.len()].copy_from_slice(text.as_bytes());
            xmgrace_label(&bytes).trim_end().to_string()
        };
        // as in the titles of the original's files (validation/compare_fatbands.py)
        assert_eq!(label("DXY"), "d\\sxy\\N");
        assert_eq!(label("DX2Y2+DXY"), "d\\sx\\S2\\N\\s-y\\S2\\N+d\\sxy\\N");
        assert_eq!(label("DXZ+DYZ"), "d\\sxz\\N+d\\syz\\N");
        assert_eq!(label("tot"), "tot");
        assert_eq!(label("PX"), "p\\sx\\N");
        assert_eq!(label("PX+PY"), "p\\sx\\N+p\\sy\\N");
        assert_eq!(label("DZ2"), "d\\sz\\S2\\N");
        assert_eq!(label("D-eg"), "D-eg");
    }

    #[test]
    fn partial_charges_become_sizes_shared_by_degenerate_states() {
        // one atom, two k-points, nine states each
        let line = |e: f64, atom: usize, total: f64, s: f64, p: f64| {
            if atom == 1 {
                format!("{e:10.5}{atom:3}{total:8.5}   {s:8.5}{p:8.5}{:8.5}{:8.5}\n", 0.0, 0.0)
            } else {
                format!("{e:10.5}{atom:3}{total:8.5}\n")
            }
        };
        let mut qtl = String::from("title\n\n LATTICE\n  1 < NMAT <  2   SPIN=1   NAT=  1      SO 0\n");
        qtl.push_str(" JATOM  1  MULT= 1  ISPLIT= 0  tot,0,1,2,3\n");
        let p_of = |band: usize, k: usize| 0.1 * band as f64 + 0.01 * k as f64;
        for band in 1..=9 {
            qtl.push_str(&format!(" BAND{band:5}\n"));
            for k in 0..2 {
                qtl.push_str(&line(band as f64, 1, 0.9, 0.05, p_of(band, k)));
                qtl.push_str(&line(band as f64, 2, 0.1, 0.0, 0.0));
            }
        }
        let insp = INSP.replace("\n0      1    0.2", "\n1      3    0.5");
        let asked = settings(&insp).unwrap();
        assert_eq!(
            (asked.atoms.clone(), asked.column, asked.size, asked.power),
            (vec![1], 3, 0.5, 1.0)
        );
        // at the first k-point the states 2 and 3 are degenerate, and so are 8 and 9, which the original
        // does not look at any more: it stops five states before the last
        let energies = vec![
            vec![1.0, 2.0, 2.0, 4.0, 5.0, 6.0, 7.0, 8.0, 8.0],
            vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0],
        ];
        let found = characters(&qtl, &asked, (asked.size, asked.power, PLAIN_POINT), 1, &energies, 9);
        assert_eq!(
            (found.label.as_str(), found.title.trim_end(), found.cut),
            ("p", "p", None)
        );
        let size = |band: usize, k: usize| PLAIN_POINT + p_of(band, k) * 0.5;
        assert!((found.sizes[0][0] - size(1, 0)).abs() < 1e-12);
        let mean = (size(2, 0) + size(3, 0)) / 2.0;
        assert!((found.sizes[0][1] - mean).abs() < 1e-12 && (found.sizes[0][2] - mean).abs() < 1e-12);
        assert!((found.sizes[1][1] - size(2, 1)).abs() < 1e-12 && (found.sizes[1][2] - size(3, 1)).abs() < 1e-12);
        assert!((found.sizes[0][7] - size(8, 0)).abs() < 1e-12 && (found.sizes[0][8] - size(9, 0)).abs() < 1e-12);
        // a file that ends early: the bands read until then keep their sizes, the place is reported
        let short: String = qtl.lines().take(5 + 3 * 5 + 2).map(|l| format!("{l}\n")).collect();
        let found = characters(&short, &asked, (1.0, 1.0, 0.0), 1, &energies, 9);
        assert_eq!(found.cut, Some((4, 1)));
        assert!((found.sizes[1][2] - p_of(3, 1)).abs() < 1e-12 && found.sizes[1][3] == 0.0);
        // weights without the file, and the charges of case.qtlmstar, are refused
        let structure = "t\nP   LATTICE,NONEQUIV.ATOMS:  1\nMODE OF CALC=RELA\n 10.000000 10.000000 10.000000 90.000000 90.000000 90.000000\n";
        let error = spaghetti(structure, &insp, "", "c", None).unwrap_err().to_string();
        assert!(error.contains("case.qtl of lapw2 -band is needed"), "{error}");
        let minus = INSP.replace("\n0      1    0.2", "\n-1     3    0.5");
        let error = spaghetti(structure, &minus, "", "c", None).unwrap_err().to_string();
        assert!(error.contains("qtlmstar"), "{error}");
    }
}
