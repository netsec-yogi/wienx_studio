//! Band structure along a path of k-points: the data that `spaghetti` of WIEN2k writes.
//!
//! The eigenvalues are read from `case.output1` of a run of `lapw1` over the k-points of a path (`-band`), the
//! k-points are brought to Cartesian coordinates, the path is cut into its straight lines, and the bands are
//! written as `case.spaghetti_ene` (k-point, distance along the path, energy) and as the xmgrace file
//! `case.bands.agr`. The PostScript drawing of the original is not made, nor is its report `case.outputsp`.
//! Bands weighted by partial charges ("fat bands", an atom in `case.insp`) are not available yet.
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
    while let Some(line) = lines.get(at) {
        let values = of_line(line, 4);
        if values.len() < 3 {
            break;
        }
        atoms.push(values[0] as i32);
        at += 1;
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

/// The band structure: `spaghetti` without partial charges and without its drawing.
///
/// `structure` is `case.struct`, `insp` is `case.insp`, `output1` the output of `lapw1` for the k-points of
/// the path, `name` the name of the case (it becomes the title).
///
/// # Errors
/// If a file cannot be read as the original reads it, fewer than two k-points are there, or `case.insp` asks
/// for bands weighted by partial charges.
pub fn spaghetti(structure: &str, insp: &str, output1: &str, name: &str) -> Result<Files> {
    let asked = settings(insp)?;
    if asked.atoms.first().is_some_and(|a| *a != 0) {
        return Err(Error::Invalid(
            "case.insp asks for bands weighted by the partial charges of an atom; that is not available yet \
             (set the atom in its last line to 0)"
                .into(),
        ));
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
    if asked.header && !asked.atoms.is_empty() {
        let title: String = name.split('.').next().unwrap_or("").chars().take(12).collect();
        let _ = writeln!(agr, " @ title \"{title:<12}\"");
    }
    let _ = writeln!(agr, " #    k       ene     character");

    let mut ene = String::new();
    let last = fewest.min(asked.bands.1);
    let mut bands = Vec::new();
    for band in asked.bands.0..=last {
        let _ = writeln!(ene, "  bandindex:{}", int_or_stars(band as i64, 12));
        let number = format!("{:<10}", int_or_stars(band as i64, 4).trim_start());
        let _ = writeln!(agr, " @ autoscale onread none\n @ target g0.s{number}\n @ type xysize");
        let _ = writeln!(agr, "\n # bandindex:{}", int_or_stars(band as i64, 4));
        bands.push(read.energies.iter().map(|at| at[band - 1]).collect());
        for k in 0..n {
            let e = read.energies[k][band - 1];
            let _ = writeln!(
                agr,
                "{}{}{}",
                f(way.distance[k], 10, 4),
                f(e, 10, 4),
                f(PLAIN_POINT * 7.0, 10, 4)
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
/// cubic, hexagonal, simple cubic (the corners of the templates of WIEN2k) and simple tetragonal.
/// Each inner list is a piece without a jump.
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
        "H" => vec![
            gamma(),
            corner("M", [h, o, o]),
            corner("K", [(1, 3), (1, 3), o]),
            gamma(),
            corner("A", [o, o, h]),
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
        _ => return Ok(None),
    };
    Ok(Some(vec![path]))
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

/// `case.klist_band` for a path: about `points` k-points, shared among the lines by their lengths, so that
/// the steps are about equally long everywhere. Only the corners carry names.
///
/// # Errors
/// If the struct file has no lattice parameters, the path has no line, or its numbers do not fit the columns
/// of the file.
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
            let k =
                [0, 1, 2].map(|j| a.k[j].0 * (common / a.k[j].1) * (steps - i) + b.k[j].0 * (common / b.k[j].1) * i);
            if divisor > 99999 || k.iter().any(|v| !(-9999..=99999).contains(v)) {
                return Err(Error::Invalid(
                    "the path has too many k-points on a line for the columns of case.klist_band".into(),
                ));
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
        assert!(standard(&FCC.replace("F   ", "CXY ")).unwrap().is_none());
        // an orthorhombic F lattice has other corners
        assert!(
            standard(&FCC.replace(" 10.000000 10.000000 10", " 10.000000 11.000000 10"))
                .unwrap()
                .is_none()
        );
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
}
