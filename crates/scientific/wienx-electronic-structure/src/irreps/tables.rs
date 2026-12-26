//! The character tables of the 32 point groups as `irrep` of WIEN2k holds them (`pntgrp.f`, `dprodci.f`): the
//! irreducible representations in the numbering of Koster et al., single groups first, then the double groups.
//!
//! The tables are lines of text in the original, and the table of a group with the inversion is made from the
//! one of its subgroup without it by editing these lines. The same is done here, so that a table is printed as
//! the original prints it; the numbers are read from the text afterwards.

use num_complex::Complex64;
use wienx_core::{Error, Result};

/// A group as `pntgrp.f` writes it down; a group with `product` is the direct product of what is given here
/// with the inversion.
pub(super) struct Group {
    name: &'static str,
    koster: (i32, i32),
    altmann: (i32, i32),
    total: usize,
    single: usize,
    title: &'static str,
    rows: &'static [&'static str],
    note: &'static str,
    product: bool,
}

include!("tables_data.rs");

/// A line of 80 characters.
pub(super) type Line = [u8; 80];

fn line(text: &str) -> Line {
    let mut l = [b' '; 80];
    l[..text.len()].copy_from_slice(text.as_bytes());
    l
}

/// The character table of the point group of a k-point.
#[derive(Debug, Clone)]
pub struct Table {
    /// The Schoenflies name, three characters.
    pub name: &'static str,
    /// Number and page of the table in Koster et al.
    pub koster: (i32, i32),
    /// Number and page of the table in Altmann and Herzig.
    pub altmann: (i32, i32),
    /// Irreducible representations of the single and the double group together.
    pub total: usize,
    /// Those of the single group, which is also the number of classes of the group.
    pub single: usize,
    /// The names of the classes, six characters each from the ninth on.
    pub(super) title: Line,
    /// A line per irreducible representation: its name and its characters as text.
    pub(super) rows: Vec<Line>,
    /// Which names may be exchanged by another choice of the axes.
    pub(super) note: &'static str,
    /// The characters as numbers: per irreducible representation, per class.
    pub characters: Vec<Vec<Complex64>>,
    /// The table uses the abbreviation `d`.
    pub(super) eighth: bool,
    /// The table uses the abbreviation `e`.
    pub(super) third: bool,
}

impl Table {
    /// The table of the group with `order` operations in `classes` classes, of which `counts` tells how many
    /// are rotations by 360, 180, 120, 90 and 60 degrees, and after a blank how many of each times the inversion.
    ///
    /// # Errors
    /// If these numbers are those of no point group.
    pub(super) fn of(order: usize, classes: usize, counts: &str) -> Result<Self> {
        let name = KINDS
            .iter()
            .find(|k| k.0 == order && k.1 == classes && k.2 == counts)
            .map(|k| k.3)
            .ok_or_else(|| {
                Error::Invalid(format!(
                    "irrep: {order} operations in {classes} classes with the rotations {counts} are no point group"
                ))
            })?;
        let group = GROUPS
            .iter()
            .find(|g| g.name == name)
            .ok_or_else(|| Error::Invalid(format!("irrep: no table of the point group {name}")))?;
        let mut title = line(group.title);
        let mut rows = vec![[b' '; 80]; 48];
        for (row, text) in rows.iter_mut().zip(group.rows) {
            *row = line(text);
        }
        // The sixth row of C6 and of C3h is named G5 in the original as the fifth is, so that two different
        // representations have one name and one number in case.irrep. It is G6 (Koster et al., table 57) (D-38).
        if rows[4].starts_with(b"G5 ") && rows[5].starts_with(b"G5 ") {
            rows[5][1] = b'6';
        }
        let (mut total, mut single) = (group.total, group.single);
        if group.product {
            with_inversion(&mut rows, &mut title, &mut total, &mut single);
        }
        rows.truncate(total);
        let mut table = Self {
            name: group.name,
            koster: group.koster,
            altmann: group.altmann,
            total,
            single,
            title,
            rows,
            note: group.note,
            characters: Vec::new(),
            eighth: false,
            third: false,
        };
        table.evaluate();
        Ok(table)
    }

    /// The name of class `class` (from 0), six characters.
    pub(super) fn class(&self, class: usize) -> [u8; 6] {
        let mut name = [b' '; 6];
        name.copy_from_slice(&self.title[8 + 6 * class..14 + 6 * class]);
        name
    }

    /// The name of an irreducible representation, as far as its first blank (at most eight characters).
    pub(super) fn label(&self, row: usize) -> String {
        let text = &self.rows[row];
        let mut n = 1;
        while text[n] != b' ' && n <= 7 {
            n += 1;
        }
        String::from_utf8_lossy(&text[..n]).into_owned()
    }

    /// Reads the characters from the text (the end of `pntgrp.f`). The phases `e` and `d` are kept in single
    /// precision, as the original has them.
    fn evaluate(&mut self) {
        let single = |phase: f64, sign: f64| {
            Complex64::new(f64::from(phase.cos() as f32), f64::from((sign * phase.sin()) as f32))
        };
        self.characters = self
            .rows
            .iter()
            .map(|row| {
                (0..self.single)
                    .map(|class| {
                        // the four characters before the sixth of the field, and the one that ends it
                        let at = |i: usize| row[8 + 6 * class + i];
                        let mut z = Complex64::new(0.0, 0.0);
                        match at(3) {
                            c @ b'1'..=b'4' => z = Complex64::new(f64::from(c - b'0'), 0.0),
                            b'i' => z = Complex64::new(0.0, 1.0),
                            b'/' => z = Complex64::new(f64::from(at(4).wrapping_sub(b'0')).sqrt(), 0.0),
                            b'e' => {
                                self.third = true;
                                let phase = 2.0 * std::f64::consts::PI / 3.0;
                                z = single(phase, if at(4) == b'*' { -1.0 } else { 1.0 });
                                if at(2) == b'i' {
                                    z *= Complex64::new(0.0, 1.0);
                                }
                            }
                            b'd' => {
                                self.eighth = true;
                                let phase = 2.0 * std::f64::consts::PI / 8.0;
                                z = single(phase, if at(4) == b'*' { -1.0 } else { 1.0 });
                            }
                            _ => {}
                        }
                        if at(2) == b'-' {
                            z = -z;
                        }
                        if at(1) == b'-' {
                            z = -z;
                        }
                        z
                    })
                    .collect()
            })
            .collect();
        // the original blanks these two columns once the table is printed; the printing here comes first
    }

    /// The table as `irrep` prints it for a k-point.
    pub(super) fn print(&self, order: usize, classes: usize) -> String {
        let mut out = format!("       The point group is {}\n", self.name);
        out += &if order < 10 {
            format!("       {order:1} symmetry operations in {classes:2} classes\n")
        } else {
            format!("       {order:2} symmetry operations in {classes:2} classes\n")
        };
        out += &format!(
            "       Table {:2}   on page {:3} in Koster  et al [7]\n",
            self.koster.0, self.koster.1
        );
        out += &format!(
            "       Table {:2}.4 on page {:3} in Altmann et al [8]\n",
            self.altmann.0, self.altmann.1
        );
        out += &format!("\n        {}\n", String::from_utf8_lossy(&self.title));
        for (j, row) in self.rows.iter().enumerate() {
            if j == self.single {
                out += &format!("       {}\n", "-".repeat(8 + self.single * 6));
            }
            let text = String::from_utf8_lossy(row);
            out += &format!("       {} {}", &text[..4], &text[4..14]);
            for i in 1..self.single {
                out += &text[8 + 6 * i..14 + 6 * i];
            }
            out.push('\n');
        }
        if self.eighth {
            out += "       d=exp(2pi*i/8)\n";
        }
        if self.third {
            out += "       e=exp(2pi*i/3)\n";
        }
        if !self.note.is_empty() {
            out += &format!(
                "\n       labeling of IRs can change due to choice of \n       symmetry axes: {:<30}\n",
                self.note
            );
        }
        out
    }
}

/// The direct product of a group with the inversion (`dprodci.f`): the classes once more with an `I`, every
/// irreducible representation once even (`+`, `g`) and once odd (`-`, `u`). Columns are counted from 1 as in the
/// original.
fn with_inversion(rows: &mut [Line], title: &mut Line, total: &mut usize, single: &mut usize) {
    let (i1, i2) = (*single, *total - *single);
    let (j1, j2) = (2 * i1, 2 * i2);
    let (le1, le2) = (6 * i1, 6 * j1);
    let ie = 8;
    // title: "   I  " and the other classes once more, with an I before the C
    let put = |l: &mut Line, column: usize, c: u8| {
        if (1..=80).contains(&column) {
            l[column - 1] = c;
        }
    };
    for (k, c) in b"   I  ".iter().enumerate() {
        put(title, le1 + 1 + ie + k, *c);
    }
    let old = *title;
    for k in 0..=le1 {
        // the classes after the first; the rest of the field is blank
        let c = if k < le1 - 6 { old[7 + ie + k - 1] } else { b' ' };
        put(title, le1 + 7 + ie + k, c);
    }
    for i in 7..=le1 - 2 {
        if title[i + ie - 1] == b' ' && title[i + ie] != b' ' {
            if title[i + ie] == b'C' {
                put(title, le1 + i + ie, b'I');
            } else {
                let count = title[i + ie];
                put(title, le1 + i + ie, count);
                put(title, le1 + i + 1 + ie, b'I');
            }
        }
    }
    // a row twice, the second time with the other sign in the second half
    let doubled = |row: &Line| -> ([u8; 72], [u8; 72]) {
        let mut c1 = [b' '; 72];
        c1[2..72].copy_from_slice(&row[10..80]);
        let mut even = [b' '; 72];
        even[..le1].copy_from_slice(&c1[..le1]);
        even[le1..le2].copy_from_slice(&c1[..le1]);
        let mut odd = even;
        let mut j = le1 + 3;
        while j <= le2 - 3 {
            if odd[j] != b'0' {
                odd[j - 1] = if odd[j - 1] == b' ' { b'-' } else { b' ' };
            }
            j += 6;
        }
        (even, odd)
    };
    let name = |even: &mut Line, odd: &mut Line| {
        let at = if even[2] == b' ' { 2 } else { 3 };
        even[at] = b'+';
        odd[at] = b'-';
        let at = (5..9).find(|i| even[*i] == b' ').unwrap_or(9);
        even[at] = b'g';
        odd[at] = b'u';
    };
    // the double group
    for i in 1..=i2 {
        let source = rows[i1 + i - 1];
        let (even, odd) = doubled(&source);
        let (mut a, mut b) = ([b' '; 80], [b' '; 80]);
        a[..10].copy_from_slice(&source[..10]);
        a[10..80].copy_from_slice(&even[2..72]);
        b[..10].copy_from_slice(&source[..10]);
        b[10..80].copy_from_slice(&odd[2..72]);
        name(&mut a, &mut b);
        rows[j1 + i - 1] = a;
        rows[j1 + i + i2 - 1] = b;
    }
    // the single group
    for i in 1..=i1 {
        let source = rows[i - 1];
        let (even, odd) = doubled(&source);
        let (mut a, mut b) = ([b' '; 80], [b' '; 80]);
        // The original copies two characters less here than for the double group. With twelve classes the mark
        // of the complex conjugate in the last class is then lost (C6h: the rows with `e*` under IC6-), and the
        // states of these representations get no name. All of the row is copied here (D-38).
        a[..10].copy_from_slice(&source[..10]);
        a[10..80].copy_from_slice(&even[2..72]);
        b[..10].copy_from_slice(&source[..10]);
        b[10..80].copy_from_slice(&odd[2..72]);
        name(&mut a, &mut b);
        rows[i - 1] = a;
        rows[i + i1 - 1] = b;
    }
    *total = j1 + j2;
    *single = j1;
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The rows of a character table are orthogonal, and the sum of the squares of the dimensions is the order
    /// of the group: for the single groups of all 32 point groups, with the sizes of the classes read from
    /// the names of the classes.
    #[test]
    fn the_tables_are_character_tables() {
        for kind in &KINDS {
            let table = Table::of(kind.0, kind.1, kind.2).unwrap();
            assert_eq!(table.single, kind.1, "{}", table.name);
            let sizes: Vec<f64> = (0..table.single)
                .map(|c| {
                    let name = table.class(c);
                    name.iter()
                        .find(|b| b.is_ascii_digit() || **b == b'C' || **b == b'E' || **b == b'I')
                        .map_or(1.0, |b| if b.is_ascii_digit() { f64::from(*b - b'0') } else { 1.0 })
                })
                .collect();
            assert!(
                (sizes.iter().sum::<f64>() - kind.0 as f64).abs() < 1e-9,
                "{}: {sizes:?}",
                table.name
            );
            for a in 0..table.single {
                for b in 0..table.single {
                    let s: Complex64 = (0..table.single)
                        .map(|c| sizes[c] * table.characters[a][c] * table.characters[b][c].conj())
                        .sum();
                    let expected = if a == b { kind.0 as f64 } else { 0.0 };
                    assert!((s - expected).norm() < 1e-5, "{} rows {a} {b}: {s}", table.name);
                }
            }
        }
    }

    #[test]
    fn the_product_with_the_inversion() {
        let table = Table::of(48, 10, "19860 19860").unwrap();
        assert_eq!(table.name, "Oh ");
        assert_eq!((table.total, table.single), (16, 10));
        let title = String::from_utf8_lossy(&table.title).into_owned();
        assert_eq!(
            title.trim_end(),
            "           E   8C3   3C2   6C4   6C2`    I  8IC3  3IC2  6IC4  6IC2`"
        );
        assert_eq!(table.label(7), "G3-");
        assert_eq!(table.label(13), "G6-");
        assert_eq!(table.characters[9][8], Complex64::new(1.0, 0.0));
        assert!(Table::of(5, 5, "10000 00000").is_err());
    }
}
