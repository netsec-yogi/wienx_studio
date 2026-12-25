//! Sphere radii from the distances to the nearest neighbours: the script `setrmt_lapw`.
//!
//! The script reads the output of `nn` (called with `-2 1d-4 20.`: factor 2, first neighbours only,
//! tolerance 1e-4, distances up to 20 bohr) by column positions and gives every atom a share of each bond
//! shorter than 3.3 times its radius: 49.7 % each, shifted towards the atom that needs the larger RKmax
//! (table [`rkmax_class`]), 30:70 for hydrogen. All atoms of an element get the smallest radius found for
//! it. The start is 2.5 bohr; if the radii come out too different, it is repeated from 2.2 or 2.3.
//! The text is handled as Perl handles it (numbers from the start of a field, `%.2f`), because the
//! result is compared with the file the script writes.

use wienx_core::{Error, Result};

/// The number a Perl scalar gives in arithmetic: the longest numeric start after white space, else 0.
fn number(text: &str) -> f64 {
    let t = text.trim_start();
    let bytes = t.as_bytes();
    let mut end = 0;
    let mut seen_digit = false;
    let mut i = usize::from(matches!(bytes.first(), Some(b'+' | b'-')));
    while i < bytes.len() && bytes[i].is_ascii_digit() {
        i += 1;
        seen_digit = true;
    }
    if i < bytes.len() && bytes[i] == b'.' {
        i += 1;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
            seen_digit = true;
        }
    }
    if seen_digit {
        end = i;
        if i < bytes.len() && matches!(bytes[i], b'e' | b'E') {
            let mut j = i + 1;
            if j < bytes.len() && matches!(bytes[j], b'+' | b'-') {
                j += 1;
            }
            let digits = j;
            while j < bytes.len() && bytes[j].is_ascii_digit() {
                j += 1;
            }
            if j > digits {
                end = j;
            }
        }
    }
    t[..end].parse().unwrap_or(0.0)
}

/// Bytes `from..from + width` of a line as text without trailing blanks (`unpack "A"`).
fn field(line: &str, from: usize, width: usize) -> &str {
    let end = (from + width).min(line.len());
    line.get(from.min(end)..end)
        .unwrap_or("")
        .trim_end_matches([' ', '\n', '\0', '\t', '\r'])
}

/// Ten times the RKmax that an element needs, as the script tabulates it; 60 for elements it does not list.
#[must_use]
pub fn rkmax_class(z: f64) -> i32 {
    let within = |low: f64, high: f64| z > low && z < high;
    let one_of = |list: &[f64]| list.contains(&z);
    if one_of(&[3.0]) {
        45
    } else if one_of(&[4.0, 5.0]) {
        50
    } else if one_of(&[6.0]) {
        55
    } else if one_of(&[7.0]) {
        60
    } else if one_of(&[
        8.0, 14.0, 15.0, 16.0, 17.0, 11.0, 12.0, 13.0, 19.0, 20.0, 37.0, 38.0, 55.0, 56.0,
    ]) {
        65
    } else if one_of(&[9.0]) {
        70
    } else if within(20.0, 25.0) || within(38.0, 43.0) || within(30.0, 36.0) {
        75
    } else if within(24.0, 31.0) || within(42.0, 49.0) || within(71.0, 76.0) || within(56.0, 59.0) || within(48.0, 54.0)
    {
        80
    } else if within(75.0, 87.0) || within(58.0, 72.0) || within(86.0, 104.0) {
        85
    } else {
        60
    }
}

fn d_or_f(z: f64) -> bool {
    (z > 20.0 && z < 31.0) || (z > 38.0 && z < 49.0) || (z > 56.0 && z < 81.0) || z > 88.0
}

/// What the script is asked for.
#[derive(Clone, Copy, Debug, Default)]
pub struct Wishes {
    /// Reduction of all radii in per cent (`-r`).
    pub reduction: Option<f64>,
    /// The older rule (`-orig`): 6 % more for atoms with d or f electrons next to atoms without.
    pub original_rule: bool,
}

/// The radii and what the script prints.
#[derive(Clone, Debug)]
pub struct Radii {
    /// One text per atom of the struct file, as it goes into the file (`2.21 ` or `2.50000`).
    pub radii: Vec<String>,
    /// The lines the script prints.
    pub report: String,
}

/// An element of a Perl array: negative indices count from the end, what is missing is undefined.
fn at<T: Clone>(list: &[T], index: i64) -> Option<T> {
    let i = if index < 0 { index + list.len() as i64 } else { index };
    usize::try_from(i).ok().and_then(|i| list.get(i)).cloned()
}

/// The radii from the text of `case.outputnn`.
#[must_use]
pub fn choose(output_nn: &str, wishes: &Wishes) -> Radii {
    let reduction = match wishes.reduction {
        Some(r) => 1.0 - 1.0 * r / 100.0,
        None => 1.0,
    };
    let lines: Vec<&str> = output_nn.lines().collect();
    let mut report = String::new();
    let (mut start, mut largest, mut smallest) = (2.5_f64, 0.0_f64, 2.5_f64);
    loop {
        // the echo of the struct file: charge numbers, up to the line of the Bravais matrix
        let mut numbers: Vec<String> = Vec::new();
        let mut radii: Vec<String> = Vec::new();
        let mut next = 0;
        while next < lines.len() {
            let line = lines[next];
            next += 1;
            if line.contains("RMT=") {
                numbers.push(field(line, 55, 5).to_string());
                radii.push(format!("{start:.5}"));
            } else if line.contains("Bravais") {
                break;
            }
        }
        let z = |index: i64| at(&numbers, index).map_or(0.0, |t| number(&t));
        let read = |next: &mut usize| -> Option<&str> {
            let line = lines.get(*next).copied();
            *next += 1;
            line
        };
        let mut atom: i64 = -1;
        while let Some(line) = read(&mut next) {
            // /EQUIV.  1/: the first position of every atom
            let header = line
                .as_bytes()
                .windows(9)
                .any(|w| &w[..5] == b"EQUIV" && &w[6..] == b"  1");
            if !header {
                continue;
            }
            atom += 1;
            read(&mut next);
            if read(&mut next).is_some_and(|l| l.contains("ERROR")) {
                read(&mut next);
                read(&mut next);
            }
            let mut neighbour = read(&mut next).unwrap_or("");
            loop {
                let (mark, other, distance) = (
                    field(neighbour, 0, 6),
                    number(field(neighbour, 6, 3)) as i64 - 1,
                    number(field(neighbour, 50, 9)),
                );
                let own = at(&radii, atom).map_or(0.0, |t| number(&t));
                if !(mark.contains("ATOM") && distance < 3.3 * own) {
                    break;
                }
                let (mut share, mut other_share) = (0.497 * reduction, 0.497 * reduction);
                let (z1, z2) = (z(atom), z(other));
                if z1 < 2.0 && z2 > 1.0 {
                    share *= 0.7;
                    other_share *= 1.3;
                } else if z1 > 1.0 && z2 < 2.0 {
                    share *= 1.3;
                    other_share *= 0.7;
                } else if wishes.original_rule {
                    if d_or_f(z1) && !d_or_f(z2) {
                        share *= 1.06;
                        other_share *= 0.94;
                    } else if !d_or_f(z1) && d_or_f(z2) {
                        share *= 0.94;
                        other_share *= 1.06;
                    }
                } else {
                    let difference = f64::from(rkmax_class(z1) - rkmax_class(z2));
                    share *= 1.0 + difference * 0.005;
                    other_share *= 1.0 - difference * 0.005;
                }
                let (mine, theirs) = (share * distance, other_share * distance);
                if mine < own {
                    if let Some(slot) = usize::try_from(atom).ok().and_then(|i| radii.get_mut(i)) {
                        *slot = format!("{mine:<5.2}");
                    }
                }
                if at(&radii, other).is_some_and(|t| theirs < number(&t)) {
                    let index = if other < 0 { other + radii.len() as i64 } else { other };
                    if let Some(slot) = usize::try_from(index).ok().and_then(|i| radii.get_mut(i)) {
                        *slot = format!("{theirs:<5.2}");
                    }
                }
                neighbour = read(&mut next).unwrap_or("");
            }
        }
        // every atom of an element gets the smallest radius of that element
        report.push_str("atom  Z   RMT-max   RMT \n");
        let mut by_element: std::collections::BTreeMap<i64, String> = std::collections::BTreeMap::new();
        for i in 0..=atom {
            let Some(index) = usize::try_from(i).ok().filter(|i| *i < radii.len()) else {
                continue;
            };
            let element = z(i) as i64;
            let least = by_element
                .entry(element)
                .or_insert_with(|| {
                    let mut least = radii[index].clone();
                    for j in index..=usize::try_from(atom).unwrap_or(0) {
                        if j < radii.len() && z(j as i64) == z(i) && number(&least) > number(&radii[j]) {
                            least.clone_from(&radii[j]);
                        }
                    }
                    least
                })
                .clone();
            report.push_str(&format!(
                " {} {}  {}  {} \n",
                i + 1,
                numbers[index],
                radii[index],
                least
            ));
            radii[index] = least;
            smallest = smallest.min(number(&radii[index]));
            largest = largest.max(number(&radii[index]));
        }
        if smallest < 1.2 && largest > 2.21 {
            start = 2.2;
            largest = 0.0;
            report.push_str("min and max RMT too different, redo \n");
            continue;
        }
        if smallest < 1.6 && largest > 2.31 {
            start = 2.3;
            largest = 0.0;
            report.push_str("min and max RMT too different, redo \n");
            continue;
        }
        return Radii { radii, report };
    }
}

/// The first place where `pattern` matches `line`, a dot standing for any character (the script uses the
/// old radius as a regular expression).
fn find(line: &str, pattern: &str) -> Option<usize> {
    let (l, p) = (line.as_bytes(), pattern.as_bytes());
    (0..=l.len().checked_sub(p.len())?).find(|&at| p.iter().zip(&l[at..]).all(|(a, b)| *a == b'.' || a == b))
}

/// `case.struct_setrmt`: the struct file with the new radii in the lines of the atoms.
///
/// # Errors
/// If the file has more atoms than radii were found for.
pub fn apply(struct_text: &str, radii: &[String]) -> Result<String> {
    let mut out = String::with_capacity(struct_text.len());
    let mut atom = 0;
    for (number, line) in struct_text.split_inclusive('\n').enumerate() {
        if number >= 4 && line.contains("RMT=") {
            let new = radii
                .get(atom)
                .ok_or_else(|| Error::Invalid("the output of nn lists fewer atoms than the struct file".into()))?;
            let old = line.get(40..50.min(line.len())).unwrap_or("");
            match find(line, old) {
                Some(at) if !old.is_empty() => {
                    out.push_str(&line[..at]);
                    out.push_str(&format!(" {new:<9}"));
                    out.push_str(&line[at + old.len()..]);
                }
                _ => out.push_str(line),
            }
            atom += 1;
        } else {
            out.push_str(line);
        }
    }
    Ok(out)
}

/// `setrmt_lapw -a XX:A,YY:B`: the given radii for the atoms whose names begin with these words.
///
/// # Errors
/// If the list is not of the form `name:radius,...`.
pub fn assign(struct_text: &str, list: &str) -> Result<String> {
    let mut wanted: Vec<(String, String)> = Vec::new();
    for item in list.split(',') {
        let (name, radius) = item
            .split_once(':')
            .ok_or_else(|| Error::Invalid(format!("'{item}' is not of the form name:radius")))?;
        let (name, radius) = (name.trim(), radius.trim());
        if name.is_empty() {
            return Err(Error::Invalid(format!("'{item}' names no atom")));
        }
        wanted.push((name.to_string(), format!("{:<9.5}", number(radius))));
    }
    let mut out = String::with_capacity(struct_text.len());
    for line in struct_text.split_inclusive('\n') {
        let mut done = false;
        if let Some(at) = line.find("RMT=").filter(|at| at + 14 <= line.len()) {
            for (name, radius) in &wanted {
                // a name of two characters must begin the line; a shorter one must be followed by a blank
                let begins = if name.len() >= 2 {
                    line.starts_with(name.as_str())
                } else {
                    line.starts_with(&format!("{name} "))
                };
                if begins {
                    out.push_str(&line[..at]);
                    out.push_str(&format!("RMT= {radius}"));
                    out.push_str(&line[at + 14..]);
                    done = true;
                    break;
                }
            }
        }
        if !done {
            out.push_str(line);
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_are_read_as_perl_reads_them() {
        assert_eq!(number("  4.62631"), 4.62631);
        assert_eq!(number(" 31.0"), 31.0);
        assert_eq!(number("2.21 "), 2.21);
        assert_eq!(number("AT   0.25"), 0.0);
        assert_eq!(number(""), 0.0);
        assert_eq!(number("1d-4"), 1.0);
        assert_eq!(number("-2e1x"), -20.0);
        assert_eq!(number("3."), 3.0);
        assert_eq!(number(".5e"), 0.5);
    }

    #[test]
    fn classes_follow_the_table_of_the_script() {
        let classes: Vec<i32> = [
            1.0, 3.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 14.0, 22.0, 26.0, 31.0, 33.0, 36.0, 57.0, 64.0, 79.0, 92.0, 104.0,
        ]
        .iter()
        .map(|z| rkmax_class(*z))
        .collect();
        assert_eq!(
            classes,
            [60, 45, 50, 55, 60, 65, 70, 60, 65, 75, 80, 75, 75, 60, 80, 85, 85, 85, 60]
        );
    }

    #[test]
    fn the_old_radius_is_replaced_where_it_stands() {
        let text = "t\nP   1\nRELA\n 1 1 1 90 90 90\nATOM  -1: X=0\n          MULT= 1          ISPLIT= 8\nGa         NPT=  781  R0=0.00005000 RMT=    2.2000   Z: 31.0\n";
        let new = apply(text, &["2.21 ".to_string()]).unwrap();
        assert!(
            new.ends_with("Ga         NPT=  781  R0=0.00005000 RMT= 2.21        Z: 31.0\n"),
            "{new}"
        );
        let given = assign(text, "Ga:1.9,O:1.5").unwrap();
        assert!(given.ends_with("R0=0.00005000 RMT= 1.90000     Z: 31.0\n"), "{given}");
        assert_eq!(assign(text, "G:1.9").unwrap(), text);
        assert!(assign(text, "Ga=1.9").is_err());
    }
}
