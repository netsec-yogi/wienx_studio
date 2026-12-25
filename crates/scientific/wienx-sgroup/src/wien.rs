//! The struct file of WIEN2k: reading the cell from it, checking it against the
//! space group found, and writing the struct file in the standard setting.

use crate::analysis::{Analysis, Cell, Given};
use crate::lattice::Lattice::{self, *};
use crate::math::{add, deg, dist, eq, inv, mul_mv, ne, rad, reduce, M3, V3};
use crate::tables::pg;
use crate::Error;

/// Longest run of letters and digits after the two-character element name that
/// distinguishes atoms of the same element.
const MAX_DIGITS: usize = 8;

/// What is kept from the struct file besides the cell.
#[derive(Clone, Debug)]
pub struct Struct {
    /// The title line.
    pub title: String,
    /// The line with the mode of calculation.
    pub mode: String,
    /// The line with name, radial mesh, sphere radius and charge, for each sort.
    pub atom_lines: Vec<String>,
    /// ISPLIT of each sort.
    pub isplit: Vec<i32>,
    /// Nuclear charge of each sort.
    pub z: Vec<f64>,
    /// Edges and angles as given.
    pub a: [[f64; 3]; 2],
    /// The lattice type as given.
    pub lattice: Lattice,
    /// The atoms as given, each atom of the file its own sort.
    pub cell: Cell,
}

/// The number at the start of `s`, as C's `atof` reads it (0 if there is none).
pub(crate) fn atof(s: &str) -> f64 {
    let b = s.trim_start().as_bytes();
    let mut end = 0;
    if end < b.len() && (b[end] == b'+' || b[end] == b'-') {
        end += 1;
    }
    let digits_from = end;
    while end < b.len() && b[end].is_ascii_digit() {
        end += 1;
    }
    let mut digits = end - digits_from;
    if end < b.len() && b[end] == b'.' {
        let dot = end;
        end += 1;
        while end < b.len() && b[end].is_ascii_digit() {
            end += 1;
        }
        digits += end - dot - 1;
        if digits == 0 {
            end = dot;
        }
    }
    if digits == 0 {
        return 0.;
    }
    if end < b.len() && (b[end] == b'e' || b[end] == b'E') {
        let mut e = end + 1;
        if e < b.len() && (b[e] == b'+' || b[e] == b'-') {
            e += 1;
        }
        if e < b.len() && b[e].is_ascii_digit() {
            while e < b.len() && b[e].is_ascii_digit() {
                e += 1;
            }
            end = e;
        }
    }
    s.trim_start()[..end].parse().unwrap_or(0.)
}

/// The integer at the start of `s`, as C's `atoi` reads it.
fn atoi(s: &str) -> i32 {
    let t = s.trim_start();
    let b = t.as_bytes();
    let mut end = usize::from(!b.is_empty() && (b[0] == b'+' || b[0] == b'-'));
    while end < b.len() && b[end].is_ascii_digit() {
        end += 1;
    }
    t[..end].parse().unwrap_or(0)
}

/// `len` characters of `s` from `start` (less where the line ends).
fn field(s: &str, start: usize, len: usize) -> &str {
    let end = (start + len).min(s.len());
    if start >= end {
        ""
    } else {
        s.get(start..end).unwrap_or("")
    }
}

/// The numbers in `s`, as the original's `stod` separates them, at most `max`.
fn numbers(s: &str, max: usize) -> Vec<f64> {
    let b = s.as_bytes();
    let part = |c: u8| c.is_ascii_digit() || matches!(c, b'+' | b'-' | b'.' | b'e' | b'E');
    let mut out = Vec::new();
    let mut j = 0;
    while out.len() < max {
        while j < b.len() && !part(b[j]) {
            if b[j] == b'/' || b[j] == b'\n' {
                return out;
            }
            j += 1;
        }
        if j == b.len() {
            break;
        }
        let from = j;
        while j < b.len() && part(b[j]) {
            j += 1;
        }
        out.push(atof(&s[from..j]));
    }
    out
}

fn incomplete() -> Error {
    Error::Refused("error: Not completed input!".into())
}

fn position(line: &str) -> V3 {
    [
        atof(field(line, 12, 10)),
        atof(field(line, 25, 10)),
        atof(field(line, 38, 10)),
    ]
}

/// Reads a struct file.
///
/// Returns what the analysis starts from, what is kept for writing, and warnings.
/// Atoms are of the same sort if the names of their atoms agree in the element
/// and in the letters and digits that follow it.
pub fn read(text: &str, tol: f64) -> Result<(Given, Struct, Vec<String>), Error> {
    let mut lines = text.lines();
    let mut next = || lines.next().ok_or_else(incomplete);
    let mut warnings = Vec::new();
    let title = next()?.to_string();
    let header = next()?;
    let lattice = match field(header, 0, 4) {
        "P   " | " P  " | "  P " | "   P" => OrthorhombicP,
        "F   " | " F  " | "  F " | "   F" => OrthorhombicF,
        "B   " | " B  " | "  B " | "   B" => OrthorhombicI,
        "CXY " | " CXY" => OrthorhombicC,
        "CYZ " | " CYZ" => OrthorhombicA,
        "CXZ " | " CXZ" => OrthorhombicB,
        "R   " | " R  " | "  R " | "   R" => Rhombohedral,
        "H   " | " H  " | "  H " | "   H" => Hexagonal,
        _ => {
            return Err(Error::Refused(
                "error: Can't resolve the lattice type given in WIEN struct file.".into(),
            ));
        }
    };
    let sorts_in_file = usize::try_from(atoi(field(header, 27, 3))).unwrap_or(0);
    let mode = next()?.to_string();
    let s = next()?;
    let mut a = [
        [atof(field(s, 0, 10)), atof(field(s, 10, 10)), atof(field(s, 20, 10))],
        [0.; 3],
    ];
    // an angle field that does not hold exactly one number counts as empty
    for k in 0..3 {
        let found = numbers(field(s, 30 + 10 * k, 10), 3 - k);
        for (i, x) in found.iter().enumerate() {
            a[1][k + i] = *x;
        }
        if found.len() != 1 {
            a[1][k] = 0.;
        }
    }
    for angle in &mut a[1] {
        if eq(*angle, 0., tol) {
            *angle = 90.;
        }
    }
    if lattice == Rhombohedral || lattice == Hexagonal {
        a[1][2] = 120.;
    }
    let wrong = |name: &str, value: f64, right: &str| {
        Error::Refused(format!(
            "error: {name} = {value:.6}  and not equal {right}. Exiting now."
        ))
    };
    match lattice {
        OrthorhombicF | OrthorhombicI | OrthorhombicC | OrthorhombicA => {
            if ne(a[1][0], 90., tol) {
                return Err(wrong("alpha", a[1][0], "90"));
            } else if ne(a[1][1], 90., tol) {
                return Err(wrong("beta", a[1][1], "90"));
            } else if ne(a[1][2], 90., tol) {
                return Err(wrong("gamma", a[1][2], "90"));
            }
        }
        OrthorhombicB => {
            if ne(a[1][0], 90., tol) {
                return Err(wrong("alpha", a[1][0], "90"));
            } else if ne(a[1][1], 90., tol) {
                return Err(wrong("beta", a[1][1], "90"));
            }
        }
        Rhombohedral | Hexagonal => {
            if ne(a[1][0], 90., tol) {
                return Err(wrong("alpha", a[1][0], "90"));
            } else if ne(a[1][1], 90., tol) {
                return Err(wrong("beta", a[1][1], "90"));
            } else if ne(a[1][2], 120., tol) {
                return Err(wrong("gamma", a[1][2], "120"));
            }
        }
        _ => {}
    }
    let given_a = a;

    // edges and angles of the primitive cell
    let (s11, s22, s33) = (a[0][0] * a[0][0], a[0][1] * a[0][1], a[0][2] * a[0][2]);
    let s12 = a[0][0] * a[0][1] * rad(a[1][2]).cos();
    let (s13, s23) = (0., 0.);
    let mut centring = lattice;
    match lattice {
        OrthorhombicI => {
            a[0][0] = (s11 + s22 + s33 - 2. * s12 - 2. * s13 + 2. * s23).sqrt() / 2.;
            a[0][1] = (s11 + s22 + s33 - 2. * s12 + 2. * s13 - 2. * s23).sqrt() / 2.;
            a[0][2] = (s11 + s22 + s33 + 2. * s12 - 2. * s13 - 2. * s23).sqrt() / 2.;
            a[1][0] = deg(((s11 - s22 - s33 + 2. * s23) / (4. * a[0][1] * a[0][2])).acos());
            a[1][1] = deg(((-s11 + s22 - s33 + 2. * s13) / (4. * a[0][0] * a[0][2])).acos());
            a[1][2] = deg(((-s11 - s22 + s33 + 2. * s12) / (4. * a[0][0] * a[0][1])).acos());
        }
        OrthorhombicF => {
            let (x, y, z) = (s11, s22, s33);
            a[1][0] = deg((x / ((x + y) * (x + z)).sqrt()).acos());
            a[1][1] = deg((y / ((x + y) * (y + z)).sqrt()).acos());
            a[1][2] = deg((z / ((x + z) * (y + z)).sqrt()).acos());
            a[0] = [(y + z).sqrt() / 2., (x + z).sqrt() / 2., (x + y).sqrt() / 2.];
        }
        OrthorhombicC => {
            a[0][0] = (s11 + s22 - 2. * s12).sqrt() / 2.;
            a[0][1] = (s11 + s22 + 2. * s12).sqrt() / 2.;
            a[1][0] = deg(((s13 + s23) / (2. * a[0][1] * a[0][2])).acos());
            a[1][1] = deg(((s13 - s23) / (2. * a[0][0] * a[0][2])).acos());
            a[1][2] = deg(((s11 - s22) / (4. * a[0][0] * a[0][1])).acos());
        }
        OrthorhombicA => {
            a[0][1] = (s22 + s33 + 2. * s23).sqrt() / 2.;
            a[0][2] = (s22 + s33 - 2. * s23).sqrt() / 2.;
            a[1][0] = deg(((-s22 + s33) / (4. * a[0][1] * a[0][2])).acos());
            a[1][1] = deg(((-s12 + s13) / (2. * a[0][0] * a[0][2])).acos());
            a[1][2] = deg(((s12 + s13) / (2. * a[0][0] * a[0][1])).acos());
        }
        OrthorhombicB => {
            a[0][0] = (s11 + s33 - 2. * s13).sqrt() / 2.;
            a[0][2] = (s11 + s33 + 2. * s13).sqrt() / 2.;
            a[1][0] = deg(((s12 + s23) / (2. * a[0][1] * a[0][2])).acos());
            a[1][1] = deg(((s11 - s33) / (4. * a[0][0] * a[0][2])).acos());
            a[1][2] = deg(((s12 - s23) / (2. * a[0][0] * a[0][1])).acos());
        }
        Rhombohedral => {
            // a_rh^2 = a_hex^2/3 + c_hex^2/9, cos(alpha_rh) = (-a_hex^2/6 + c_hex^2/9)/a_rh^2;
            // the positions of an R file are already rhombohedral
            let d = (a[0][0] * a[0][0] / 3. + a[0][2] * a[0][2] / 9.).sqrt();
            let alpha = deg(((-a[0][0] * a[0][0] / 6. + a[0][2] * a[0][2] / 9.) / (d * d)).acos());
            a = [[d; 3], [alpha; 3]];
            centring = OrthorhombicP;
        }
        Hexagonal => {
            a[1] = [90., 90., 120.];
            centring = OrthorhombicP;
        }
        _ => {}
    }

    let mut cell = Cell::default();
    let mut file_cell = Cell {
        sorts: sorts_in_file,
        ..Cell::default()
    };
    let mut names: Vec<String> = Vec::new();
    let mut atom_lines: Vec<String> = Vec::new();
    let mut isplit: Vec<i32> = Vec::new();
    let mut z: Vec<f64> = Vec::new();
    for i in 0..sorts_in_file {
        cell.r.push(position(next()?));
        let s = next()?;
        let mult = atoi(field(s, 15, 2));
        let split = atoi(field(s, 34, 2));
        for _ in 1..mult {
            cell.r.push(position(next()?));
        }
        file_cell.per_sort.push(usize::try_from(mult).unwrap_or(0));
        file_cell.sort.resize(cell.r.len(), i);
        let s = next()?;
        let atom_line = field(s, 0, 60).to_string();
        let charge = atof(field(s, 55, 5));
        // the name of the sort: the element and the letters and digits that follow it
        let name_bytes = atom_line.as_bytes();
        let at = |k: usize| name_bytes.get(k).copied().unwrap_or(0);
        let mut name: String = (0..2)
            .map(at)
            .filter(|c| !c.is_ascii_whitespace() && *c != 0)
            .map(char::from)
            .collect();
        let literal = !name.is_empty();
        if !literal {
            warnings.push(format!(
                "warning: No literal name specified for atom {i}.\n         Using Z value as identifier."
            ));
        }
        name.extend(
            (2..2 + MAX_DIGITS)
                .map(at)
                .take_while(u8::is_ascii_alphanumeric)
                .map(char::from),
        );
        if !literal {
            name = format!("z{name}={charge:.2}");
        }
        // a new sort takes the next place; the data of a sort already known stay where they are
        let sort = match names.iter().position(|n| *n == name) {
            Some(k) => k,
            None => {
                names.push(name);
                atom_lines.push(atom_line);
                isplit.push(split);
                z.push(charge);
                names.len() - 1
            }
        };
        cell.sort.resize(cell.r.len(), sort);
        for _ in 0..3 {
            next()?;
        }
    }
    cell.sorts = names.len();
    file_cell.r = cell.r.clone();
    Ok((
        Given {
            cell,
            names,
            a,
            centring,
        },
        Struct {
            title,
            mode,
            atom_lines,
            isplit,
            z,
            a: given_a,
            lattice,
            cell: file_cell,
        },
        warnings,
    ))
}

/// Compares the struct file given with the space group found. Returns the
/// warnings the report shows and whether the file is consistent with the group.
pub fn check(given: &Struct, found: &Analysis) -> (String, bool) {
    let tol = found.tol;
    let lat = found.lattice;
    let mut cell = given.cell.clone();
    let mut given_lattice = given.lattice;
    let a = &given.a;
    let right = |angle: f64, value: f64| eq(angle, value, tol);
    // cell choices 1, 2, 3 of the monoclinic groups 7, 13, 14; then unique axis c and b
    let t_mon: [M3; 5] = [
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        [[0.0, -1.0, 0.0], [1.0, -1.0, 0.0], [0.0, 0.0, 1.0]],
        [[-1.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
    ];
    let mut first_choice = 0;
    let mut passes = 0;
    if matches!(
        (found.point_group, found.space_group),
        (pg::CS, 1) | (pg::C2H, 3) | (pg::C2H, 4)
    ) {
        passes = 2;
    }
    let tprel = inv(&lat.primitive_basis());
    let turn = |cell: &mut Cell, t: &M3| {
        for r in &mut cell.r {
            *r = reduce(&mul_mv(t, r), tol);
        }
    };
    if given_lattice == OrthorhombicB && lat == OrthorhombicA {
        turn(&mut cell, &[[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]);
        given_lattice = OrthorhombicA;
    }
    if given_lattice == OrthorhombicP && lat == MonoclinicP {
        if right(a[1][0], 90.) && !right(a[1][1], 90.) && right(a[1][2], 90.) {
            turn(&mut cell, &t_mon[4]); // unique axis b
        } else if right(a[1][0], 90.) && right(a[1][1], 90.) && right(a[1][2], 90.) {
            first_choice = 3; // either axis may be the unique one
            passes = 1;
        }
    }
    let mut message = String::new();
    if cell.sorts != found.divided.sorts {
        message.push_str(&format!(
            "warning: !!! Number of inequivalent atoms has changed.\n         !!! Old value= {}     New value= {}\n\n",
            cell.sorts, found.divided.sorts
        ));
    }
    let changed = "warning: !!! Bravais lattice has changed.\n\n";
    let same_lattice = match lat {
        CubicP | CubicI | CubicF => {
            right(a[0][0], a[0][1])
                && right(a[0][0], a[0][2])
                && right(a[1][0], 90.)
                && right(a[1][1], 90.)
                && right(a[1][2], 90.)
                && given_lattice
                    == match lat {
                        CubicP => OrthorhombicP,
                        CubicI => OrthorhombicI,
                        _ => OrthorhombicF,
                    }
        }
        Hexagonal | Rhombohedral => {
            right(a[0][0], a[0][1])
                && right(a[1][0], 90.)
                && right(a[1][1], 90.)
                && right(a[1][2], 120.)
                && given_lattice == lat
        }
        TetragonalP | TetragonalI => {
            right(a[0][0], a[0][1])
                && right(a[1][0], 90.)
                && right(a[1][1], 90.)
                && right(a[1][2], 90.)
                && given_lattice
                    == if lat == TetragonalP {
                        OrthorhombicP
                    } else {
                        OrthorhombicI
                    }
        }
        OrthorhombicP | OrthorhombicA | OrthorhombicC | OrthorhombicI | OrthorhombicF => {
            right(a[1][0], 90.) && right(a[1][1], 90.) && right(a[1][2], 90.) && given_lattice == lat
        }
        MonoclinicB => right(a[1][0], 90.) && right(a[1][1], 90.) && given_lattice == OrthorhombicB,
        MonoclinicP => {
            ((right(a[1][0], 90.) && right(a[1][2], 90.)) || (right(a[1][0], 90.) && right(a[1][1], 90.)))
                && given_lattice == OrthorhombicP
        }
        Triclinic => given_lattice == OrthorhombicP,
        MonoclinicA | OrthorhombicB => true,
    };
    if !same_lattice {
        return (message + changed, false);
    }
    if cell.r.len() != found.divided.r.len() {
        return (message + "warning: !!! Unit cell has been reduced.\n\n", false);
    }
    // every sort of the file has to be one set of equivalent atoms
    let inconsistent = "warning: !!! Struct file is not consistent with space group found.\n\n";
    'pass: for pass in (0..=passes).rev() {
        let choice = &t_mon[first_choice + pass];
        let last = pass == 0;
        let mut left = 0;
        for sort in 0..cell.sorts {
            let right_end = left + cell.per_sort[sort];
            let mut i = left;
            let from = left;
            while i < right_end {
                let mut next = i + 1;
                for o in &found.ops {
                    let r = mul_mv(&o.m, &mul_mv(choice, &cell.r[i]));
                    let r = reduce(&mul_mv(&tprel, &add(&r, &o.t)), tol);
                    let hit = (from..right_end).find(|&j| {
                        let r2 = reduce(&mul_mv(&tprel, &mul_mv(choice, &cell.r[j])), tol);
                        eq(dist(&r, &r2), 0., tol)
                    });
                    match hit {
                        Some(j) => {
                            if j >= next {
                                cell.r.swap(j, next);
                                next += 1;
                            }
                        }
                        None => {
                            if last {
                                return (message + inconsistent, false);
                            }
                            continue 'pass;
                        }
                    }
                }
                if next != right_end {
                    if last {
                        return (
                            format!(
                                "{message}warning: !!! Wrong multiplicity for atom {}\n         !!! Struct file is not consistent with space group found.\n\n",
                                sort + 1
                            ),
                            false,
                        );
                    }
                    continue 'pass;
                }
                left += cell.per_sort[sort];
                i = next;
            }
        }
        return (message, true);
    }
    (message, false)
}

/// A number in `width` columns with as many of `decimals` decimals as fit.
fn fixed(x: f64, width: usize, decimals: usize) -> String {
    let mut out = String::new();
    for d in (0..=decimals).rev() {
        out = format!("{x:width$.d$}");
        if out.len() <= width {
            break;
        }
    }
    out
}

/// The struct file in the setting of the space group found: one atom of the file
/// for each set of equivalent atoms, the operations of the space group at the end.
pub fn write(given: &Struct, found: &Analysis) -> Result<String, Error> {
    use std::fmt::Write as _;
    let mut out = String::new();
    let centring = match found.lattice {
        CubicP | TetragonalP | OrthorhombicP | MonoclinicP | Triclinic => "P   ",
        CubicF | OrthorhombicF => "F   ",
        CubicI | TetragonalI | OrthorhombicI => "B   ",
        OrthorhombicC => "CXY ",
        OrthorhombicA => "CYZ ",
        MonoclinicB => "CXZ ",
        Rhombohedral => "R   ",
        Hexagonal => "H   ",
        MonoclinicA | OrthorhombicB => {
            return Err(Error::Refused(
                "Error in write_WIEN_struct(): not supported lattice type.".into(),
            ));
        }
    };
    // "216 (F -4 3 m)" -> "216 F-43m"
    let name = found.name;
    let number_end = name.find(' ').unwrap_or(name.len()).min(3);
    let symbol: String = name[number_end..]
        .chars()
        .skip(1)
        .take_while(|&c| c != ')')
        .filter(|&c| c != ' ' && c != '(')
        .collect();
    let between = name[number_end..].chars().next().map(String::from).unwrap_or_default();
    let _ = writeln!(out, "{}", given.title);
    let _ = writeln!(
        out,
        "{centring}LATTICE,NONEQUIV.ATOMS:{:3} {}{between}{symbol}",
        found.divided.sorts,
        &name[..number_end]
    );
    let _ = writeln!(out, "{}", given.mode);
    for x in found.a.iter().flatten() {
        out.push_str(&fixed(*x, 10, 6));
    }
    out.push('\n');
    let mut counters = vec![0usize; found.cell.sorts];
    let mut i = 0;
    for set in 0..found.divided.sorts {
        let coordinates = |r: &V3| {
            format!(
                "X={} Y={} Z={}",
                fixed(r[0], 10, 8),
                fixed(r[1], 10, 8),
                fixed(r[2], 10, 8)
            )
        };
        let sort = found.cell.sort[i];
        let _ = writeln!(
            out,
            "ATOM{:4}: {}",
            found.divided.sort[i] + 1,
            coordinates(&found.divided.r[i])
        );
        let _ = writeln!(
            out,
            "          MULT={:2}          ISPLIT={:2}",
            found.divided.per_sort[set], given.isplit[sort]
        );
        for j in 1..found.divided.per_sort[set] {
            let _ = writeln!(
                out,
                "    {:4}: {}",
                found.divided.sort[i + j] + 1,
                coordinates(&found.divided.r[i + j])
            );
        }
        i += found.divided.per_sort[set];
        // the sets with the same nuclear charge are numbered in the name
        let charge = given.z[sort];
        let Some(first) = (0..found.cell.sorts).find(|&k| eq(charge, given.z[k], found.tol)) else {
            return Err(Error::Refused(format!(
                "error in get_Z_subsrt(): for Z={charge:.6} index not found"
            )));
        };
        counters[first] += 1;
        let line = &given.atom_lines[sort];
        let _ = writeln!(
            out,
            "{}{:<width$}{}",
            field(line, 0, 2),
            counters[first],
            field(line, 2 + MAX_DIGITS, line.len()),
            width = MAX_DIGITS
        );
        out.push_str(
            "LOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000\n                     0.0000000 1.0000000 0.0000000\n                     0.0000000 0.0000000 1.0000000\n",
        );
    }
    let _ = writeln!(out, "{:4}      NUMBER OF SYMMETRY OPERATIONS", found.ops.len());
    for (n, o) in found.ops.iter().enumerate() {
        for j in 0..3 {
            for x in o.m[j] {
                let _ = write!(out, "{:2}", x.round_ties_even() as i64);
            }
            let _ = writeln!(out, "{}", fixed(o.t[j], 11, 8));
        }
        let _ = writeln!(out, "{:8}", n + 1);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_are_read_as_c_reads_them() {
        assert_eq!(atof(" 10.684000 10.6"), 10.684);
        assert_eq!(atof("-0.25E+01x"), -2.5);
        assert_eq!(atof("1.e"), 1.0);
        assert_eq!(atof("abc"), 0.0);
        assert_eq!(atof(".5"), 0.5);
        assert_eq!(atoi("  12abc"), 12);
        assert_eq!(numbers(" 90.000000", 3), vec![90.0]);
        assert_eq!(numbers("", 3), Vec::<f64>::new());
    }

    #[test]
    fn numbers_keep_their_decimals_while_they_fit() {
        assert_eq!(fixed(0.25, 10, 8), "0.25000000");
        assert_eq!(fixed(-0.25, 10, 8), "-0.2500000");
        assert_eq!(fixed(10.684, 10, 6), " 10.684000");
        assert_eq!(fixed(120.0, 10, 6), "120.000000");
    }
}
