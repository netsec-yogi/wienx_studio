//! Which band of a k-point goes on as which band of the next one, from the irreducible representations of both
//! (`bndind.f`, `seppt.f`, `comprel.f` and the reading of `case.irrep` in `spag.f` of `spaghetti`).
//!
//! Bands of different representations may cross, bands of the same one do not: so a band is joined to the
//! lowest band of the next k-point that has its representation and is still free. Where the two k-points have
//! different point groups, the representations of the larger group are first split into those of the smaller
//! one by the compatibility relations of Koster et al.; which relation holds depends on which classes of the
//! two groups share an operation. All of it is done as the original does it.

use wienx_core::{Error, Result};

fn stop(message: &str) -> Error {
    Error::Invalid(format!("spaghetti: {message}"))
}

/// Which classes of rotations of the larger group hold an operation of which class of the smaller one: the
/// marks of the classes (none, `` ` ``, `"`, or the two senses) in rows for the larger and columns for the
/// smaller group.
#[derive(Debug, Default, Clone, PartialEq)]
pub(super) struct Flags {
    c2: [[bool; 3]; 3],
    c3: [[bool; 2]; 2],
    c4: [[bool; 2]; 2],
    c6: [[bool; 2]; 2],
    ic2: [[bool; 3]; 3],
    ic3: [[bool; 2]; 2],
    ic4: [[bool; 2]; 2],
    ic6: [[bool; 2]; 2],
}

/// Per irreducible representation of the larger group (numbers -14 to 14) up to four of the smaller one.
pub(super) struct Relation([[i32; 4]; 29]);

impl Relation {
    fn set(&mut self, of: &[i32], place: usize, to: &[i32]) {
        for (a, b) in of.iter().zip(to) {
            self.0[(a + 14) as usize][place] = *b;
        }
    }
}

include!("compatibility_data.rs");

/// The number of a point group in the order of `pgrpnr.f`.
fn group_number(name: &str) -> Result<usize> {
    const NAMES: [&str; 32] = [
        "C1 ", "Ci ", "C2 ", "Cs ", "C2h", "D2 ", "C2v", "D2h", "C4 ", "S4 ", "C4h", "D4 ", "C4v", "D2d", "D4h", "C3 ",
        "C3i", "D3 ", "C3v", "D3d", "C6 ", "C3h", "C6h", "D6 ", "C6v", "D3h", "D6h", "T  ", "Th ", "O  ", "Td ", "Oh ",
    ];
    NAMES
        .iter()
        .position(|n| *n == name)
        .map(|i| i + 1)
        .ok_or_else(|| stop(&format!("case.irrep names a point group that is not known: {name}")))
}

/// A k-point of `case.irrep`.
#[derive(Debug, Clone, PartialEq)]
pub struct Symmetry {
    /// The point group, three characters; `C1 ` where `irrep` gave no names.
    pub group: String,
    /// The classes: name (six characters) and operations.
    pub classes: Vec<(String, Vec<i32>)>,
    /// Per band up to four irreducible representations (numbers of Koster et al., 0 for none).
    pub parts: Vec<[i32; 4]>,
    /// Per band the dimensions of these representations.
    pub dimensions: Vec<[i32; 4]>,
}

impl Symmetry {
    /// Per band the name of its irreducible representations: `G1`, `G5+` in a group with the inversion, a sum
    /// for states that happen to have one energy, empty where there is none.
    pub fn names(&self) -> Vec<String> {
        const WITH_INVERSION: [&str; 11] = [
            "Ci ", "C2h", "D2h", "C4h", "D4h", "C3i", "D3d", "C6h", "D6h", "Th ", "Oh ",
        ];
        let parity = WITH_INVERSION.contains(&self.group.as_str());
        self.parts
            .iter()
            .map(|parts| {
                parts
                    .iter()
                    .filter(|p| **p != 0)
                    .map(|p| {
                        format!(
                            "G{}{}",
                            p.abs(),
                            if !parity {
                                ""
                            } else if *p < 0 {
                                "-"
                            } else {
                                "+"
                            }
                        )
                    })
                    .collect::<Vec<_>>()
                    .join(" + ")
            })
            .collect()
    }
}

/// Reads `case.irrep` as `spaghetti` does. An empty file gives no k-points.
///
/// # Errors
/// If the file ends within a k-point or a line cannot be read.
pub fn read(text: &str) -> Result<Vec<Symmetry>> {
    let mut lines = text.lines();
    let bad = |what: &str| stop(&format!("case.irrep: {what}"));
    if lines.next().is_none() || lines.next().is_none() {
        return Ok(Vec::new());
    }
    let int = |line: &str, from: usize, width: usize| -> Option<i32> {
        let field: String = line.chars().skip(from).take(width).collect();
        if field.trim().is_empty() {
            Some(0)
        } else {
            field.trim().parse().ok()
        }
    };
    let mut points = Vec::new();
    while let Some(_k) = lines.next() {
        let line = lines.next().ok_or_else(|| bad("the file ends after a k-vector"))?;
        let mut group: String = line.chars().skip(3).take(3).collect();
        while group.len() < 3 {
            group.push(' ');
        }
        if group == "Nop" {
            group = "C1 ".into();
        }
        let count = int(line, 9, 10).ok_or_else(|| bad("the number of classes cannot be read"))?;
        lines.next();
        let mut classes = Vec::new();
        for _ in 0..count {
            let line = lines.next().ok_or_else(|| bad("the file ends within the classes"))?;
            let mut name: String = line.chars().skip(1).take(6).collect();
            while name.len() < 6 {
                name.push(' ');
            }
            let members = name
                .chars()
                .take(5)
                .find_map(|c| match c {
                    'E' | 'I' | 'C' => Some(1),
                    '2' | '3' | '4' | '6' | '8' => c.to_digit(10),
                    _ => None,
                })
                .ok_or_else(|| bad(&format!("the class {name} has no number of operations")))?;
            let line = lines.next().ok_or_else(|| bad("the file ends within the classes"))?;
            let ops = (0..members as usize)
                .map(|i| int(line, 3 * i, 3).ok_or_else(|| bad("an operation of a class cannot be read")))
                .collect::<Result<Vec<_>>>()?;
            classes.push((name, ops));
        }
        let line = lines
            .next()
            .ok_or_else(|| bad("the file ends before the number of bands"))?;
        let bands = int(line, 0, 10)
            .ok_or_else(|| bad("the number of bands cannot be read"))?
            .max(0) as usize;
        let (mut parts, mut dimensions) = (vec![[0; 4]; bands], vec![[0; 4]; bands]);
        let mut ie = 0;
        while ie < bands {
            let line = lines.next().ok_or_else(|| bad("the file ends within the bands"))?;
            let number = int(line, 0, 10).ok_or_else(|| bad("the number of a band cannot be read"))?;
            let (mut p, mut d) = ([0; 4], [0; 4]);
            for i in 0..4 {
                p[i] = int(line, 32 + 8 * i, 3).ok_or_else(|| bad("a representation cannot be read"))?;
                d[i] = int(line, 35 + 8 * i, 3).ok_or_else(|| bad("a dimension cannot be read"))?;
            }
            let number = usize::try_from(number)
                .ok()
                .filter(|n| (ie + 1..=bands).contains(n))
                .ok_or_else(|| bad("the bands are not in order"))?;
            // bands that irrep left out (levels of more than six states) are taken as the band before them
            for skipped in ie..number - 1 {
                parts[skipped] = if ie > 0 { parts[ie - 1] } else { [0; 4] };
                dimensions[skipped] = if ie > 0 { dimensions[ie - 1] } else { [0; 4] };
            }
            parts[number - 1] = p;
            dimensions[number - 1] = d;
            ie = number;
        }
        points.push(Symmetry {
            group,
            classes,
            parts,
            dimensions,
        });
    }
    Ok(points)
}

/// The classes of rotations that the two groups share (`seppt.f`).
fn flags(large: &Symmetry, small: &Symmetry) -> Flags {
    let mut f = Flags::default();
    for (name1, ops1) in &large.classes {
        let c1 = name1.as_bytes();
        if c1[2] != b'C' {
            continue;
        }
        for (name2, ops2) in &small.classes {
            let c2 = name2.as_bytes();
            if c1[2..4] != c2[2..4] {
                continue;
            }
            for _ in ops1.iter().flat_map(|a| ops2.iter().filter(move |b| a == *b)) {
                let (order, dir1, dir2, improper) = (c1[3], c1[4], c2[4], c2[1] == b'I');
                let three = |d: u8| b" `\"".iter().position(|x| *x == d);
                let two = |d: u8| b"+-".iter().position(|x| *x == d);
                match order {
                    b'2' => {
                        if let (Some(a), Some(b)) = (three(dir1), three(dir2)) {
                            if improper {
                                f.ic2[a][b] = true
                            } else {
                                f.c2[a][b] = true
                            }
                        }
                    }
                    b'3' | b'4' | b'6' => {
                        let mut pair = two(dir1).zip(two(dir2));
                        // a rotation by 90 degrees without the inversion also counts with no mark for the sense
                        if order == b'4' && !improper && pair.is_none() {
                            pair = match (dir1, dir2) {
                                (b' ', b' ') => Some((0, 0)),
                                (b' ', b'-') => Some((0, 1)),
                                (b'-', b' ') => Some((1, 0)),
                                _ => None,
                            };
                        }
                        if let Some((a, b)) = pair {
                            let table = match (order, improper) {
                                (b'3', false) => &mut f.c3,
                                (b'4', false) => &mut f.c4,
                                (b'6', false) => &mut f.c6,
                                (b'3', true) => &mut f.ic3,
                                (b'4', true) => &mut f.ic4,
                                _ => &mut f.ic6,
                            };
                            table[a][b] = true;
                        }
                    }
                    _ => {}
                }
            }
        }
    }
    f
}

/// For every band of the first k-point the band of the second one it is joined to (both from 0), `None` where
/// the original draws no line (`bndind.f`).
///
/// # Errors
/// If the compatibility relation of the two groups is not in the tables for the classes they share, where the
/// original stops.
pub fn connect(first: &Symmetry, second: &Symmetry) -> Result<Vec<Option<usize>>> {
    let (n1, n2) = (first.parts.len(), second.parts.len());
    let mut to: Vec<Option<usize>> = vec![None; n1.max(n2)];
    // per band up to sixteen representations of the smaller group
    let direct = |s: &Symmetry| -> Vec<Vec<i32>> { s.parts.iter().map(|p| p.to_vec()).collect() };
    let (mut m1, mut m2): (Vec<Vec<i32>>, Vec<Vec<i32>>) = (vec![vec![0]; n1], vec![vec![0]; n2]);
    if first.group == second.group {
        m1 = direct(first);
        m2 = direct(second);
    } else {
        let (g1, g2) = (group_number(&first.group)?, group_number(&second.group)?);
        if g1 < g2 {
            m1 = direct(first);
        } else {
            m2 = direct(second);
        }
        if g1 == 1 || g2 == 1 {
            let n = if g1 == 1 { n2 } else { n1 };
            for (je, t) in to.iter_mut().enumerate().take(n) {
                *t = Some(je);
            }
        } else {
            let (large, small, g_large, g_small) = if g1 < g2 {
                (second, first, g2, g1)
            } else {
                (first, second, g1, g2)
            };
            let f = flags(large, small);
            let mut relation = Relation([[0; 4]; 29]);
            if !relation_of(g_large, g_small, &f, &mut relation)? {
                return Err(stop(&format!(
                    "no compatibility relation from the point group {} to {} for the classes they share (comprel: cannot find com.rel)",
                    large.group.trim_end(),
                    small.group.trim_end()
                )));
            }
            let split: Vec<Vec<i32>> = large
                .parts
                .iter()
                .map(|parts| {
                    let mut list = Vec::new();
                    for p in parts.iter().filter(|p| **p != 0) {
                        if let Some(row) = usize::try_from(p + 14).ok().and_then(|i| relation.0.get(i)) {
                            list.extend(row.iter().filter(|x| **x != 0));
                        }
                    }
                    list.truncate(16);
                    if list.is_empty() {
                        list.push(0);
                    }
                    list
                })
                .collect();
            if g1 < g2 {
                m2 = split;
            } else {
                m1 = split;
            }
        }
    }
    let mut taken = vec![false; n2];
    for je in 0..n1 {
        if m1[je][0] == 0 {
            continue;
        }
        for je2 in 0..n2 {
            if !taken[je2] && m2[je2][0] != 0 && m1[je].iter().any(|a| *a != 0 && m2[je2].contains(a)) {
                to[je] = Some(je2);
                taken[je2] = true;
                break;
            }
        }
    }
    to.truncate(n1);
    Ok(to)
}

fn relation_of(from: usize, to: usize, f: &Flags, relation: &mut Relation) -> Result<bool> {
    if to == 1 {
        return Err(stop("comprel: point group E not used here"));
    }
    Ok(self::relation(from, to, f, relation))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `case.irrep` of the original for silicon on L - GAMMA - X | K - GAMMA (32 k-points).
    const SILICON: &str = include_str!("../../../../../validation/golden/bands_si/si.irrep");

    #[test]
    fn the_file_of_irrep_is_read() {
        let all = read(SILICON).unwrap();
        assert_eq!(all.len(), 32);
        assert_eq!(all[0].group.trim_end(), "D3d");
        assert_eq!(all[9].group.trim_end(), "Oh");
        assert_eq!(all[9].classes.len(), 10);
        assert_eq!(all[9].parts.len(), 15);
        assert_eq!(all[9].names()[..6], ["G1+", "G5+", "G5+", "G5+", "G4-", "G4-"]);
        // every state of every k-point has its place
        assert!(all
            .iter()
            .all(|s| s.parts.len() == s.dimensions.len() && s.names().len() == s.parts.len()));
    }

    #[test]
    fn bands_of_different_symmetry_cross() {
        let all = read(SILICON).unwrap();
        // on the line from GAMMA to X (C4v): a single band goes below a pair between the 13th and 14th k-point
        assert_eq!(all[12].group.trim_end(), "C4v");
        let lines = connect(&all[12], &all[13]).unwrap();
        assert_eq!(lines[5..8], [Some(6), Some(7), Some(5)]);
        // every eigenvalue goes on as one of the next k-point, no two as the same
        let mut targets: Vec<usize> = lines.iter().flatten().copied().collect();
        targets.sort_unstable();
        targets.dedup();
        assert_eq!(targets.len(), lines.iter().flatten().count());
        // from the corner into the line: the threefold level at GAMMA splits by the compatibility relations
        let lines = connect(&all[9], &all[10]).unwrap();
        assert_eq!(lines[..4], [Some(0), Some(1), Some(2), Some(3)]);
    }

    #[test]
    fn a_group_that_is_not_one_of_the_32() {
        assert_eq!(group_number("Oh ").unwrap(), 32);
        assert!(group_number("XYZ").is_err());
    }
}
