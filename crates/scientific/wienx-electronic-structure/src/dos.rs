//! Density of states: `tetra` of WIEN2k.
//!
//! From the partial charges of every state (`case.qtl`, written by `lapw2 -qtl`) and the tetrahedra of the
//! k-mesh (`case.kgen`) the total and the partial densities of states that `case.int` asks for, by the
//! tetrahedron method of Blöchl, Jepsen and Andersen or with a Gaussian or Lorentzian for every state, then
//! smoothed by a Gaussian; written as `case.dos1`, `case.dos1ev` (seven columns a file, then `dos2`, ...) and
//! the sums of columns as `case.dossum`, `case.dossumev`.
//!
//! The steps follow `SRC_tetra` (`tetra.f`, `arbdos.f`, `ados.f`, `noculc.f`, `broaddos.f`, `broad.f`,
//! `parsetext.f`). The original computes in single precision, with double precision in a few places; the
//! types are kept operation for operation, so that the files are those of the original byte for byte.
//! Not taken over: the report `case.outputt` (number of electrons, density at the Fermi energy, specific
//! heat), the eigenvalues from `case.energy` in place of `case.qtl` (`-enefile`), cross terms (`xdos`) and
//! the weights for resonant X-ray emission (`-rxes`, `-rxesw`).

use std::fmt::Write;
use wienx_core::fortran::{fixed_or_stars, int_or_stars, read_real};
use wienx_core::{Error, Result};

/// Most columns of density of states (`MG` of the original).
const MOST: usize = 51;
/// Rydberg in eV, as the original has it, in single precision.
const RYDBERG_EV: f32 = 13.605698;

/// Columns `from..from + width` of a line, counted from zero, padded with blanks.
fn columns(line: &str, from: usize, width: usize) -> String {
    let mut part: String = line.chars().skip(from).take(width).collect();
    while part.chars().count() < width {
        part.push(' ');
    }
    part
}

/// A real in a field of fixed width, as a formatted read of Fortran takes it into single precision: blanks
/// count as nothing, an empty field is zero, a number without point has `decimals` digits behind it.
fn real(field: &str, decimals: usize) -> Option<f32> {
    let t: String = field.chars().filter(|c| *c != ' ').collect();
    if t.is_empty() {
        return Some(0.0);
    }
    if t.contains(['.', 'E', 'e', 'D', 'd']) {
        return t.parse::<f32>().ok().or_else(|| read_real(&t).map(|v| v as f32));
    }
    let negative = t.starts_with('-');
    let digits = t.trim_start_matches(['-', '+']);
    if digits.is_empty() || !digits.chars().all(|c| c.is_ascii_digit()) {
        return None;
    }
    let padded = format!("{digits:0>width$}", width = decimals + 1);
    let (whole, part) = padded.split_at(padded.len() - decimals);
    format!("{}{whole}.{part}", if negative { "-" } else { "" })
        .parse()
        .ok()
}

/// An integer in a field of fixed width; an empty field is zero.
fn integer(field: &str) -> Option<i64> {
    let t: String = field.chars().filter(|c| *c != ' ').collect();
    if t.is_empty() {
        Some(0)
    } else {
        t.parse().ok()
    }
}

/// The words of a line as a list-directed read sees them.
fn words(line: &str) -> impl Iterator<Item = &str> {
    line.split(|c: char| c.is_whitespace() || c == ',')
        .filter(|w| !w.is_empty())
}

/// How the density of every state is spread over the energies.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Method {
    /// The tetrahedron method.
    Tetrahedra,
    /// A Gaussian of this width in Ry for every state.
    Gauss(f32),
    /// A Lorentzian of this width.
    Lorentz(f32),
    /// Both: Gaussian width, Lorentzian width.
    Both(f32, f32),
}

/// What `case.int` asks for.
#[derive(Clone, Debug, PartialEq)]
pub struct Asked {
    /// Lowest energy, step and highest energy of the mesh in Ry.
    pub mesh: (f32, f32, f32),
    /// Width in Ry of the Gaussian that smooths the result (0: none).
    pub smoothing: f32,
    /// Tetrahedra or a line shape; `None` if the file names none, which is tetrahedra for more than one k-point.
    pub method: Option<Method>,
    /// The width read from the line of the method, whatever the method (0.01 if none is there): what a mesh of
    /// one k-point is broadened with.
    pub width: f32,
    /// With a number above zero only the tetrahedra with this k-point as a corner are used (`KSEL=`).
    pub k_selected: i64,
    /// Atom (0: all states, the number of atoms plus one: interstitial) and column of `case.qtl` of every
    /// density asked for.
    pub cases: Vec<(usize, usize)>,
    /// Sums of columns of the result: their numbers, counted from one, as many as a sum may have; the first
    /// zero ends a sum.
    pub sums: Vec<Vec<usize>>,
}

/// Reads `case.int` as the main program of `tetra` does.
///
/// # Errors
/// If a line that is needed is missing or cannot be read.
pub fn asked(int: &str) -> Result<Asked> {
    let bad = |what: &str| Error::Invalid(format!("case.int: {what}"));
    let lines: Vec<&str> = int.lines().collect();
    let mut at = 1;
    // four numbers, read list-directed: over as many lines as it takes, until something is not a number
    let mut numbers: Vec<f32> = Vec::new();
    'records: while numbers.len() < 4 {
        let Some(line) = lines.get(at) else { break };
        at += 1;
        for word in words(line) {
            match read_real(word) {
                Some(_) if numbers.len() == 4 => break 'records,
                Some(v) => numbers.push(word.parse::<f32>().unwrap_or(v as f32)),
                None => break 'records,
            }
        }
    }
    if numbers.len() < 3 {
        return Err(bad("the second line holds lowest energy, step and highest energy"));
    }
    let smoothing = numbers.get(3).copied().unwrap_or(0.0);
    let line = lines
        .get(at)
        .copied()
        .ok_or_else(|| bad("no line with the number of cases"))?;
    at += 1;
    let mut items = words(line);
    let count: usize = items
        .next()
        .and_then(|w| w.parse().ok())
        .ok_or_else(|| bad("the third line begins with the number of cases"))?;
    let letter = items.next().and_then(|w| w.chars().next());
    let mut widths = items.map_while(|w| read_real(w).map(|v| w.parse::<f32>().unwrap_or(v as f32)));
    let first = widths.next();
    let br = first.unwrap_or(0.01);
    let method = match letter {
        Some('G') => Some(Method::Gauss(br)),
        Some('L') => Some(Method::Lorentz(br)),
        // the Lorentzian width is read only if the Gaussian one could be
        Some('B') => Some(Method::Both(br, first.and(widths.next()).unwrap_or(0.01))),
        _ => None,
    };
    let mut k_selected = 0;
    let text: Vec<char> = columns(line, 0, 70).chars().collect();
    for i in 0..65 {
        if text[i] == '#' {
            break;
        }
        if text[i..i + 5].iter().collect::<String>() == "KSEL=" {
            let rest: String = text[i + 5..].iter().collect();
            k_selected = words(&rest)
                .next()
                .and_then(|w| w.parse().ok())
                .ok_or_else(|| bad("KSEL= needs the number of a k-point"))?;
            break;
        }
    }
    if count > MOST {
        return Err(bad("at most 51 cases"));
    }
    let mut cases = Vec::with_capacity(count);
    for _ in 0..count {
        let line = lines
            .get(at)
            .copied()
            .ok_or_else(|| bad("fewer cases than announced"))?;
        at += 1;
        let mut two = words(line).map(str::parse::<usize>);
        match (two.next(), two.next()) {
            (Some(Ok(atom)), Some(Ok(column))) => cases.push((atom, column)),
            _ => return Err(bad("a case is the number of an atom and the number of a column")),
        }
    }
    let mut sums = Vec::new();
    if let Some(line) = lines.get(at).filter(|l| l.starts_with("SUM")) {
        at += 1;
        let mut two = words(&columns(line, 4, 66))
            .map(|w| w.parse::<usize>().ok())
            .collect::<Vec<_>>()
            .into_iter();
        if let (Some(Some(n)), Some(Some(most))) = (two.next(), two.next()) {
            for _ in 0..n.min(7) {
                let line = lines.get(at).copied().ok_or_else(|| bad("fewer sums than announced"))?;
                at += 1;
                let mut list: Vec<usize> = words(line).take(most).map_while(|w| w.parse().ok()).collect();
                list.resize(most, 0);
                if list.iter().any(|c| *c > count) {
                    return Err(bad("a sum names a case that is not there"));
                }
                sums.push(list);
            }
        }
    }
    Ok(Asked {
        mesh: (numbers[0], numbers[1], numbers[2]),
        smoothing,
        method,
        width: br,
        k_selected,
        cases,
        sums,
    })
}

/// What `case.qtl` holds.
struct Charges {
    /// The line of the last band, twenty characters: the original keeps it where the title was.
    title: String,
    /// The Fermi energy as printed in the file.
    fermi: f32,
    /// 1.0, or 0.5 for one spin of two; halved again with spin-orbit coupling of two spins in one file.
    spin: f64,
    /// 2.0 with spin-orbit coupling.
    so: f64,
    /// What the columns of each atom are (`tot,0,1,2,...`); the last entry is the interstitial, blank.
    text: Vec<String>,
    /// Energies: band, then k-point.
    energies: Vec<Vec<f32>>,
    /// Charges: band, k-point, atom (the interstitial last), column.
    charges: Vec<Vec<Vec<Vec<f32>>>>,
}

fn charges(qtl: &str, k_points: usize) -> Result<Charges> {
    let bad = |what: String| Error::Invalid(format!("case.qtl: {what}"));
    let mut lines = qtl.lines();
    let mut next = |what: &str| lines.next().ok_or_else(|| bad(format!("ends before {what}")));
    next("its title")?;
    next("its second line")?;
    let line = next("the Fermi energy")?;
    let fermi = real(&columns(line, 56, 10), 5).ok_or_else(|| bad("no Fermi energy in the third line".into()))?;
    let line = next("the number of atoms")?;
    let number = |from: usize, width: usize| {
        integer(&columns(line, from, width)).ok_or_else(|| bad("the fourth line cannot be read".into()))
    };
    let (two_spins, atoms, spin_orbit, highest) = (number(27, 1)? == 2, number(35, 3)?, number(46, 2)?, number(54, 3)?);
    let per_line = if highest == 0 { 15 } else { highest as usize + 1 };
    let mut spin = if two_spins { 0.5 } else { 1.0 };
    let mut so = 1.0;
    if spin_orbit == 2 {
        so = 2.0;
        spin /= 2.0;
    }
    if !(1..=10_000).contains(&atoms) {
        return Err(bad(format!("{atoms} atoms")));
    }
    let sorts = atoms as usize + 1;
    let mut text = Vec::with_capacity(sorts);
    for _ in 0..atoms {
        let line = next("the lines of the atoms")?;
        let columns_of = columns(line, 31, 120);
        if columns_of.get(12..20).is_some_and(|t| t.starts_with("xdos(i,")) {
            return Err(bad("cross terms (xdos, ISPLIT 88 or 99) are not available".into()));
        }
        text.push(columns_of);
    }
    text.push(" ".repeat(120));
    let (mut title, mut energies, mut all) = (String::new(), Vec::new(), Vec::new());
    while let Some(line) = lines.next() {
        title = columns(line, 0, 20);
        let band = energies.len() + 1;
        let (mut of_band, mut q_of_band) = (Vec::with_capacity(k_points), Vec::with_capacity(k_points));
        for k in 0..k_points {
            let mut of_k = Vec::with_capacity(sorts);
            let mut energy = 0.0;
            for sort in 0..sorts {
                let line = lines
                    .next()
                    .ok_or_else(|| bad(format!("ends within band {band} at k-point {}", k + 1)))?;
                let wrong = || bad(format!("band {band}, k-point {}, atom {}: {line}", k + 1, sort + 1));
                energy = real(&columns(line, 0, 10), 5).ok_or_else(wrong)?;
                integer(&columns(line, 10, 3)).ok_or_else(wrong)?;
                let mut row = Vec::with_capacity(per_line);
                row.push(real(&columns(line, 13, 8), 5).ok_or_else(wrong)?);
                for j in 1..per_line {
                    row.push(real(&columns(line, 24 + 8 * (j - 1), 8), 5).ok_or_else(wrong)?);
                }
                of_k.push(row);
            }
            of_band.push(energy);
            q_of_band.push(of_k);
        }
        energies.push(of_band);
        all.push(q_of_band);
    }
    if energies.is_empty() {
        return Err(bad("holds no band".into()));
    }
    Ok(Charges {
        title,
        fermi,
        spin,
        so,
        text,
        energies,
        charges: all,
    })
}

/// `parsetext`: the heading of a column from the list of columns of its atom.
fn heading(atom: usize, column: usize, text: &str) -> String {
    if atom == 0 {
        return "total-DOS".into();
    }
    let number = int_or_stars(atom as i64, 3);
    if !text.starts_with("tot") {
        return format!("{number}:{}", &text[..3]);
    }
    if column == 1 {
        return format!("{number}:total");
    }
    let bytes = text.as_bytes();
    let mut left = column as i64 - 1;
    for i in 3..119 {
        if bytes[i] == b',' {
            left -= 1;
            if left == 0 {
                let first = i + 1;
                let mut end = (first..120).find(|j| bytes[*j] == b',').unwrap_or(120);
                if end - first > 10 {
                    end = first + 10;
                }
                let mut name = text[first..end].to_string();
                let letter = match name.chars().next() {
                    Some('0') => Some("s"),
                    Some('1') => Some("p"),
                    Some('2') => Some("d"),
                    Some('3') => Some("f"),
                    _ => None,
                };
                if let Some(letter) = letter {
                    name.replace_range(0..1, letter);
                }
                return format!("{number}:{name}");
            }
        }
    }
    "blank".into()
}

/// The tetrahedra of `case.kgen`: common factor of the volumes, then weight and four corners of each.
fn tetrahedra(kgen: &str) -> Result<(usize, f32, Vec<[usize; 5]>)> {
    let bad = |what: &str| Error::Invalid(format!("case.kgen: {what}"));
    let mut lines = kgen.lines();
    let head = lines.next().ok_or_else(|| bad("is empty"))?;
    let whole = |from: usize| integer(&columns(head, from, 10)).filter(|v| *v > 0).map(|v| v as usize);
    let (k_points, count, block) = (
        whole(0).ok_or_else(|| bad("no number of k-points"))?,
        whole(10).ok_or_else(|| bad("no number of tetrahedra"))?,
        whole(40).ok_or_else(|| bad("no length of a block"))?,
    );
    let unit = real(&columns(head, 20, 20), 12).ok_or_else(|| bad("no volume"))?;
    let mut all = Vec::with_capacity(count);
    // every block of tetrahedra begins a new record, six numbers to a line
    while all.len() < count {
        let here = block.min(count - all.len());
        let mut numbers = Vec::with_capacity(5 * here);
        while numbers.len() < 5 * here {
            let line = lines.next().ok_or_else(|| bad("ends within the tetrahedra"))?;
            for field in 0..6 {
                if numbers.len() == 5 * here {
                    break;
                }
                let value =
                    integer(&columns(line, 10 * field, 10)).ok_or_else(|| bad("a tetrahedron cannot be read"))?;
                numbers.push(value);
            }
        }
        for t in numbers.chunks(5) {
            if t[1..].iter().any(|k| *k < 1 || *k as usize > k_points) {
                return Err(bad("a tetrahedron names a k-point that is not there"));
            }
            all.push([
                t[0] as usize,
                t[1] as usize,
                t[2] as usize,
                t[3] as usize,
                t[4] as usize,
            ]);
        }
    }
    Ok((k_points, unit, all))
}

/// The energy mesh as `NOCULC` sees it.
struct Mesh {
    emin: f32,
    emax: f32,
    efa: f32,
    det: f32,
    no: i64,
}

/// `NOCULC`: what one band in one tetrahedron adds to the density of states (`densty`), to its integral
/// (`rnumb`) and to the states below an energy (`snumb`). `d` are the energies at the corners, `f` the weights
/// of every column there, `v` the share of the tetrahedron in the Brillouin zone. All in single precision.
#[allow(clippy::too_many_arguments, clippy::many_single_char_names, clippy::similar_names)]
fn noculc(
    m: &Mesh,
    d: [f32; 4],
    f: &[[f32; 4]],
    v: f32,
    rnumb: &mut [Vec<f32>],
    densty: &mut [Vec<f32>],
    snumb: &mut [Vec<f32>],
    fac: &mut [[f32; 4]],
) {
    const TSMALL: f64 = 1.0e-7;
    const TP25: f32 = 0.25;
    const NU: i64 = 1;
    let mut x = d;
    fac.copy_from_slice(f);
    for i in 1..=3 {
        let mut mark = false;
        for k in 0..4 - i {
            if x[k] <= x[k + 1] {
                continue;
            }
            for row in fac.iter_mut() {
                row.swap(k, k + 1);
            }
            x.swap(k, k + 1);
            mark = true;
        }
        if !mark {
            break;
        }
    }
    let [e0, e1, e2, e3] = x;
    if e0 > m.emax {
        return;
    }
    let index = |e: f32| ((f64::from(e - m.emin) + TSMALL) * f64::from(m.efa) + NU as f64 + 1.0) as i64;
    let (i0, i1, i2, i3) = (index(e0), index(e1), index(e2), index(e3));
    if m.no < i0 || NU >= i3 {
        return;
    }
    let (e21, e31, e41, e32, e42, e43) = (e1 - e0, e2 - e0, e3 - e0, e2 - e1, e3 - e1, e3 - e2);
    let mut iu = i0.max(NU);
    let mut e = m.emin + (iu - NU - 1) as f32 * m.det;
    // E0 < E < E1
    if iu < i1 && i1 != i0 {
        let f1 = v / (e21 * e31 * e41);
        let j = (i1 - 1).min(m.no);
        iu = i0.max(iu);
        for i in iu..=j {
            e += m.det;
            let mut dos1 = (e - e0) * (e - e0) * f1;
            let dos2 = (e - e0) * dos1;
            dos1 *= 3.0;
            let dos3 = dos2 * (e - e0) * TP25;
            let at = (i - 1) as usize;
            for (nf, c) in fac.iter().enumerate() {
                let f2 = (c[1] - c[0]) / e21 + (c[2] - c[0]) / e31 + (c[3] - c[0]) / e41;
                rnumb[nf][at] = rnumb[nf][at] + dos2 * c[0] + dos3 * f2;
                densty[nf][at] = densty[nf][at] + dos1 * c[0] + dos2 * f2;
            }
        }
    }
    // E1 < E < E2
    if iu < i2 {
        if m.no < i1 {
            return;
        }
        if i2 != i1 {
            let f1 = v / e42;
            let f2 = f1 / e42;
            let b = f1 / e31;
            let f3 = b / e32;
            let f4 = b / e41;
            let j = (i2 - 1).min(m.no);
            iu = i1.max(iu);
            for i in iu..=j {
                e += m.det;
                let dos1 = f1 * (e - e1) * TP25;
                let dos2 = f2 * ((e - e1) * (e - e1)) * TP25;
                let dos3 = f3 * (e2 - e) * (e - e1);
                let dos4 = dos3 * (e - e1);
                let dos5 = -dos3 * (e2 - e) * TP25;
                let dos6 = dos5 * (e - e1);
                let dos7 = f4 * (e3 - e) * (e - e0);
                let dos8 = dos7 * (e - e0);
                let dos9 = dos8 * TP25;
                let dos10 = -dos9 * (e3 - e);
                let at = (i - 1) as usize;
                for (nf, c) in fac.iter().enumerate() {
                    let fac1 = (c[2] - c[0]) / e31 + (c[3] - c[1]) / e42 + (c[2] - c[1]) / e32;
                    let fac2 = (c[2] - c[0]) / e31 + (c[3] - c[1]) / e42 + (c[3] - c[0]) / e41;
                    let fac3 = c[0] + 2.0 * c[1] + (c[2] - c[0]) * e21 / e31;
                    let fac4 = 2.0 * c[0] + c[1] - (c[3] - c[1]) * e21 / e42;
                    let fac5 = 2.0 * (c[0] + c[3]) + (c[2] - c[0]) * e41 / e31;
                    rnumb[nf][at] = rnumb[nf][at]
                        + dos1 * (c[0] + 2.0 * c[1] + c[2])
                        + dos2 * (c[3] - c[1])
                        + dos5 * (fac3 + c[2])
                        + dos6 * fac1
                        + dos9 * fac5
                        + dos10 * fac2;
                    densty[nf][at] = densty[nf][at] + dos3 * fac3 + dos4 * fac1 + dos7 * fac4 + dos8 * fac2;
                }
            }
        }
    }
    // E2 < E < E3
    if m.no < i2 {
        return;
    }
    if i3 != i2 {
        let f1 = v / (e43 * e42 * e41);
        let j = (i3 - 1).min(m.no);
        iu = i2.max(iu);
        for i in iu..=j {
            e += m.det;
            let mut dos1 = (e - e3) * (e - e3) * f1;
            let dos2 = (e - e3) * dos1;
            dos1 *= 3.0;
            let dos3 = dos2 * (e - e3) * TP25;
            let at = (i - 1) as usize;
            for (nf, c) in fac.iter().enumerate() {
                let f2 = (c[3] - c[0]) / e41 + (c[3] - c[1]) / e42 + (c[3] - c[2]) / e43;
                rnumb[nf][at] = rnumb[nf][at] + dos2 * c[3] + dos3 * f2 + v * (c[0] + c[1] + c[2] + c[3]) * TP25;
                densty[nf][at] = densty[nf][at] + dos1 * c[3] + dos2 * f2;
            }
        }
    }
    if m.no < i3 {
        return;
    }
    let at = (i3 - 1) as usize;
    for (nf, c) in fac.iter().enumerate() {
        snumb[nf][at] += v * (c[0] + c[1] + c[2] + c[3]) * TP25;
    }
}

/// `Broad`: the Gaussian of width `width` over a curve on a mesh of step `step` (taken from its first two
/// energies), cut off after three widths.
fn smooth(width: f32, energies: &[f32], input: &[f32]) -> Vec<f32> {
    let n = input.len();
    if width.is_nan() || f64::from(width) <= 1e-10 {
        return input.to_vec();
    }
    let steps: i64 = if n > 1 {
        // NINT: halves away from zero
        f64::from((width / (energies[1] - energies[0])).abs()).round() as i64
    } else {
        -1
    };
    if steps <= 0 {
        return input.to_vec();
    }
    let pi = (-1.0f64).acos() as f32;
    let factor1 = 1.0 / steps as f64 / (2.0 * f64::from(pi)).sqrt();
    let factor2 = (2 * steps * steps) as f64;
    let mut output = vec![0.0f32; n];
    for j in 0..n as i64 {
        let from = (-3 * steps).max(-j);
        let to = (3 * steps).min(n as i64 - 1 - j);
        let mut sum = 0.0f32;
        for delta in from..=to {
            sum = (f64::from(sum)
                + f64::from(input[(j + delta) as usize]) * (-((delta * delta) as f64) / factor2).exp())
                as f32;
        }
        output[j as usize] = (f64::from(sum) * factor1) as f32;
    }
    output
}

/// The densities of states, as numbers and as the files of the original.
#[derive(Clone, Debug, PartialEq)]
pub struct Densities {
    /// The files: what follows `case.` in their names without the ending of the spin, such as `dos1`,
    /// `dos1ev`, `dos2`, `dossum`, and their text.
    pub files: Vec<(String, String)>,
    /// The energies of the mesh in Ry.
    pub energies: Vec<f32>,
    /// The Fermi energy of `case.qtl` in Ry.
    pub fermi: f32,
    /// Heading of every column.
    pub headings: Vec<String>,
    /// Every column: states per Ry (per spin, if the file is that of one spin) at every energy, smoothed.
    pub columns: Vec<Vec<f64>>,
    /// The states below every energy for every column, from the tetrahedra.
    pub integrals: Vec<Vec<f32>>,
}

/// `tetra`: the densities of states that `case.int` asks for.
///
/// `klist` is needed only if a line shape is used with more than one k-point (for the weights of the k-points).
///
/// # Errors
/// If a file cannot be read as the original reads it, or asks for something that is not available.
#[allow(clippy::too_many_lines)]
pub fn tetra(int: &str, kgen: &str, qtl: &str, klist: Option<&str>) -> Result<Densities> {
    let asked = asked(int)?;
    let k_points: usize = kgen
        .lines()
        .next()
        .and_then(|l| words(l).next())
        .and_then(|w| w.parse().ok())
        .ok_or_else(|| Error::Invalid("case.kgen: no number of k-points".into()))?;
    let read = charges(qtl, k_points)?;
    let sorts = read.text.len();
    let count = asked.cases.len();
    if count == 0 {
        return Err(Error::Invalid("case.int asks for no density of states".into()));
    }
    let mut headings = Vec::with_capacity(count);
    let per_line = read.charges[0][0][0].len();
    let mut cases = asked.cases.clone();
    for (atom, column) in &mut cases {
        if *atom > sorts {
            return Err(Error::Invalid(format!(
                "case.int: atom {atom} is not in case.qtl ({} atoms, then the interstitial)",
                sorts - 1
            )));
        }
        if *atom > 0 && !(1..=per_line).contains(column) {
            return Err(Error::Invalid(format!(
                "case.int: column {column} of atom {atom} is not in case.qtl"
            )));
        }
        headings.push(heading(
            *atom,
            *column,
            if *atom == 0 { "" } else { &read.text[*atom - 1] },
        ));
        // with spin-orbit coupling and two spins the states are counted by the interstitial part (its norm)
        if *atom == 0 && read.so == 2.0 && read.spin == 0.25 {
            (*atom, *column) = (sorts, 1);
        }
    }
    let (emin, de, mut emax) = asked.mesh;
    // the mesh ends where the highest band begins
    let highest = read
        .energies
        .iter()
        .map(|band| band.iter().copied().fold(10000.0f32, f32::min))
        .fold(-999.0f32, f32::max);
    if emax > highest {
        emax = highest;
    }
    let n = (1.0 + (emax - emin) / de) as i64;
    if n < 1 {
        return Err(Error::Invalid(
            "case.int: the energy mesh is empty (lowest energy, step, highest energy)".into(),
        ));
    }
    let n = n as usize;
    // weights of every column for every state
    let weight = |band: usize, k: usize, case: usize| -> f32 {
        let (atom, column) = cases[case];
        if atom == 0 {
            read.spin as f32
        } else {
            (f64::from(read.charges[band][k][atom - 1][column - 1]) * read.spin * read.so) as f32
        }
    };
    let (in_file, unit, list) = tetrahedra(kgen)?;
    if in_file != k_points {
        return Err(Error::Invalid("case.kgen: two numbers of k-points".into()));
    }
    let mesh = Mesh {
        emin,
        emax,
        efa: 1.0 / de,
        det: de,
        no: n as i64,
    };
    let mut rnumb = vec![vec![0.0f32; n]; count];
    let mut densty = vec![vec![0.0f32; n]; count];
    let mut snumb = vec![vec![0.0f32; n]; count];
    let mut f = vec![[0.0f32; 4]; count];
    let mut scratch = vec![[0.0f32; 4]; count];
    for t in &list {
        let v = t[0] as f32 * unit;
        // with a k-point selected: the bands of a tetrahedron count from the one in which it is met
        let mut doit = asked.k_selected <= 0;
        for (band, of_band) in read.energies.iter().enumerate() {
            let mut d = [0.0f32; 4];
            for corner in 0..4 {
                let k = t[corner + 1] - 1;
                if asked.k_selected > 0 && (k + 1) as i64 == asked.k_selected {
                    doit = true;
                }
                for (case, row) in f.iter_mut().enumerate() {
                    row[corner] = weight(band, k, case);
                }
                d[corner] = of_band[k];
            }
            if !doit {
                break;
            }
            noculc(&mesh, d, &f, v, &mut rnumb, &mut densty, &mut snumb, &mut scratch);
        }
    }
    for case in 0..count {
        for i in 1..n {
            snumb[case][i] += snumb[case][i - 1];
            rnumb[case][i] = (rnumb[case][i] + snumb[case][i]) * 2.0;
        }
    }
    let method = match asked.method {
        Some(m) => Some(m),
        // one k-point: a Gaussian, because there is no tetrahedron to integrate over
        None if k_points == 1 => Some(Method::Gauss(if asked.width < 1e-6 { 0.002 } else { asked.width })),
        None => None,
    };
    if let Some(method) = method {
        let (gauss, lorentz) = match method {
            Method::Gauss(g) => (Some(g), None),
            Method::Lorentz(l) => (None, Some(l)),
            Method::Both(g, l) => (Some(g), Some(l)),
            Method::Tetrahedra => (None, None),
        };
        if gauss.is_some() || lorentz.is_some() {
            let pi = (2.0 * 0.0f64.acos()) as f32;
            let mut weights = vec![1.0f64; k_points];
            let mut total = 1.0f32;
            if k_points > 1 {
                let klist = klist.ok_or_else(|| {
                    Error::Invalid("a line shape with more than one k-point needs the weights of case.klist".into())
                })?;
                total = 0.0;
                let mut lines = klist.lines();
                for w in &mut weights {
                    let line = lines
                        .next()
                        .ok_or_else(|| Error::Invalid("case.klist: fewer k-points than case.kgen".into()))?;
                    let field = columns(line, 50, 5);
                    let value = read_real(field.trim())
                        .map(|v| if field.contains('.') { v } else { v / 10.0 })
                        .ok_or_else(|| Error::Invalid("case.klist: a weight cannot be read".into()))?;
                    *w = value;
                    total = (f64::from(total) + value) as f32;
                }
            }
            for column in &mut densty {
                column.fill(0.0);
            }
            let energies: Vec<f64> = (0..n).map(|i| f64::from(emin + i as f32 * de)).collect();
            let mut second = 0.0f32;
            for (k, w) in weights.iter_mut().enumerate() {
                *w /= f64::from(total);
                for (band, of_band) in read.energies.iter().enumerate() {
                    let state = f64::from(of_band[k]);
                    for (i, energy) in energies.iter().enumerate() {
                        let mut shape = 0.0f32;
                        let distance = state - energy;
                        if let Some(l) = lorentz {
                            shape = ((1.0 / f64::from(pi)) * f64::from(l) / (distance * distance + f64::from(l * l)))
                                as f32;
                        }
                        if let Some(g) = gauss {
                            let g = f64::from(g);
                            second = ((1.0 / ((2.0 * f64::from(pi)).sqrt() * g))
                                * (-(distance * distance) / (2.0 * g * g)).exp())
                                as f32;
                        }
                        shape += second;
                        for (case, column) in densty.iter_mut().enumerate() {
                            column[i] = (f64::from(column[i]) + f64::from(weight(band, k, case) * shape) * *w) as f32;
                        }
                    }
                }
            }
        }
    }
    let energies: Vec<f32> = (0..n).map(|j| emin + j as f32 * de).collect();
    let smoothed: Vec<Vec<f32>> = densty
        .iter()
        .map(|column| smooth(asked.smoothing, &energies, column))
        .collect();
    let f = fixed_or_stars;
    let head = |fermi: f32, shown: usize, names: &[String]| {
        let mut text = format!(
            "# {}\n#EF={}     NDOS={}     NENRG={}    Gaussian bradening:{}\n# ENERGY  ",
            read.title,
            f(f64::from(fermi), 10, 5),
            int_or_stars(shown as i64, 2),
            int_or_stars(n as i64, 5),
            f(f64::from(asked.smoothing), 8, 5)
        );
        // 7(A14,1X): the blank after the last heading is not written
        let named: Vec<String> = names.iter().map(|name| format!("{name:<14.14}")).collect();
        let _ = writeln!(text, "{}", named.join(" "));
        text
    };
    let mut files = Vec::new();
    let mut shown = 0;
    for (block, first) in (0..count).step_by(7).enumerate() {
        shown = 7.min(count - first);
        let names = &headings[first..first + shown];
        let (mut ry, mut ev) = (head(read.fermi, shown, names), head(0.0, shown, names));
        for (j, energy) in energies.iter().enumerate() {
            ry.push_str(&f(f64::from(*energy), 10, 5));
            ev.push_str(&f(f64::from((energy - read.fermi) * RYDBERG_EV), 10, 5));
            for column in &smoothed[first..first + shown] {
                ry.push_str(&f(f64::from(column[j]) * 2.0, 14, 8));
                ev.push_str(&f(f64::from(column[j] / RYDBERG_EV) * 2.0, 14, 8));
            }
            ry.push('\n');
            ev.push('\n');
        }
        files.push((format!("dos{}", block + 1), ry));
        files.push((format!("dos{}ev", block + 1), ev));
    }
    if !asked.sums.is_empty() {
        let names: Vec<String> = asked
            .sums
            .iter()
            .map(|sum| sum.iter().take(7).map(|c| int_or_stars(*c as i64, 2)).collect())
            .collect();
        let (mut ry, mut ev) = (head(read.fermi, shown, &names), head(0.0, shown, &names));
        for (j, energy) in energies.iter().enumerate() {
            ry.push_str(&f(f64::from(*energy), 10, 5));
            ev.push_str(&f(f64::from((energy - read.fermi) * RYDBERG_EV), 10, 5));
            for sum in &asked.sums {
                let mut total = 0.0f32;
                for case in sum.iter().take_while(|c| **c != 0) {
                    total = (f64::from(total) + f64::from(smoothed[case - 1][j]) * 2.0) as f32;
                }
                ry.push_str(&f(f64::from(total), 14, 8));
                ev.push_str(&f(f64::from(total / RYDBERG_EV), 14, 8));
            }
            ry.push('\n');
            ev.push('\n');
        }
        files.push(("dossum".into(), ry));
        files.push(("dossumev".into(), ev));
    }
    Ok(Densities {
        files,
        energies,
        fermi: read.fermi,
        headings,
        columns: smoothed
            .iter()
            .map(|c| c.iter().map(|v| f64::from(*v) * 2.0).collect())
            .collect(),
        integrals: rnumb,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const INT: &str = include_str!("../../../../validation/golden/dos_si/si.int");
    const KGEN: &str = include_str!("../../../../validation/golden/dos_si/si.kgen");
    const QTL: &str = include_str!("../../../../validation/golden/dos_si/si.qtl");

    #[test]
    fn case_int_is_read_as_the_original_reads_it() {
        let a = asked(INT).unwrap();
        assert_eq!(a.mesh, (-0.5, 0.004, 1.2));
        assert_eq!(a.smoothing, 0.006);
        // N names no line shape: tetrahedra for a mesh of several k-points
        assert_eq!(a.method, None);
        assert_eq!(a.cases, [(0, 1), (1, 1), (1, 2), (1, 3), (2, 1)]);
        assert_eq!(a.sums, [vec![3, 4]]);
        // three numbers on the line of the mesh: the fourth is taken from the next line, as a list-directed
        // read does
        let a = asked("t\n -0.50 0.002 1.000\n  0.004\n  1    G   0.010\n    0    1   total\n").unwrap();
        assert_eq!(a.mesh, (-0.5, 0.002, 1.0));
        assert_eq!(a.smoothing, 0.004);
        assert_eq!(a.method, Some(Method::Gauss(0.01)));
        assert!(asked("t\n").is_err());
    }

    #[test]
    fn silicon_as_tetra_of_the_original() {
        // the files of x lapw2 -qtl and x tetra of WIEN2k 24.1; the original leaves three zero bytes in the
        // heading of the interstitial column (defect D-30), here they are blanks
        let found = tetra(INT, KGEN, QTL, None).unwrap();
        let golden = |name: &str| {
            let path = format!(
                "{}/../../../validation/golden/dos_si/si.{name}",
                env!("CARGO_MANIFEST_DIR")
            );
            String::from_utf8(std::fs::read(path).unwrap())
                .unwrap()
                .replace('\0', " ")
        };
        let names: Vec<&str> = found.files.iter().map(|f| f.0.as_str()).collect();
        assert_eq!(names, ["dos1", "dos1ev", "dossum", "dossumev"]);
        for (name, text) in &found.files {
            assert!(*text == golden(name), "{name} differs from the recorded file");
        }
        assert_eq!(found.headings.len(), 5);
        assert_eq!(found.headings[0].trim(), "total-DOS");
        assert_eq!(found.columns.len(), 5);
        assert_eq!(found.energies.len(), found.columns[0].len());
        assert!((found.fermi - 0.39238).abs() < 1e-6);
        // the valence bands hold eight electrons: the states below the gap from the tetrahedra
        let at = found.energies.iter().position(|e| *e > 0.42).unwrap();
        assert!(
            (found.integrals[0][at] - 8.0).abs() < 1e-3,
            "{}",
            found.integrals[0][at]
        );
        // a line shape with several k-points needs their weights
        let gauss = INT.replace("N   0.000", "G   0.010");
        assert!(tetra(&gauss, KGEN, QTL, None).is_err());
    }
}
