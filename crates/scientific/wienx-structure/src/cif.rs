//! Reading and writing CIF (Crystallographic Information File) structures.
//!
//! Read: the first data block that has cell lengths. Atom sites must be given in fractional
//! coordinates. The symmetry operations listed in the file are applied to the sites; a file that
//! names a space group other than P 1 without listing its operations is refused, because WienX
//! has no space-group tables to expand it and would otherwise show an incomplete cell.
//!
//! Written: a P 1 cell with every atom listed. A CIF holds cell lengths and angles only, so the
//! orientation of the lattice vectors in space is not stored.

use crate::{edit::wrap, elements, CellParameters, Error, Lattice, Result, Site, Structure};
use std::collections::HashMap;

/// A structure read from a CIF with remarks on what was done.
#[derive(Debug, Clone, PartialEq)]
pub struct Import {
    /// The structure.
    pub structure: Structure,
    /// Remarks: symmetry expansion, ignored occupancies and so on.
    pub notes: Vec<String>,
}

fn error(line: usize, message: impl Into<String>) -> Error {
    Error::Parse {
        format: "CIF",
        line,
        message: message.into(),
    }
}

#[derive(Debug, Clone, PartialEq)]
enum Token {
    Data(String),
    Loop,
    Tag(String),
    Value(String),
}

/// Split the text into tokens with their line numbers.
fn tokens(text: &str) -> Result<Vec<(usize, Token)>> {
    let mut out = Vec::new();
    let mut lines = text.lines().enumerate().map(|(i, l)| (i + 1, l));
    while let Some((number, line)) = lines.next() {
        if let Some(first) = line.strip_prefix(';') {
            let mut field = first.to_string();
            loop {
                match lines.next() {
                    Some((_, l)) if l.starts_with(';') => break,
                    Some((_, l)) => {
                        field.push('\n');
                        field.push_str(l);
                    }
                    None => return Err(error(number, "text field opened with ';' is not closed")),
                }
            }
            out.push((number, Token::Value(field.trim().to_string())));
            continue;
        }
        let chars: Vec<char> = line.chars().collect();
        let mut i = 0;
        while i < chars.len() {
            let c = chars[i];
            if c.is_whitespace() {
                i += 1;
            } else if c == '#' {
                break;
            } else if c == '\'' || c == '"' {
                // A quote closes only when followed by white space or the end of the line.
                let end =
                    (i + 1..chars.len()).find(|&j| chars[j] == c && chars.get(j + 1).is_none_or(|n| n.is_whitespace()));
                let end = end.ok_or_else(|| error(number, "quoted text is not closed"))?;
                out.push((number, Token::Value(chars[i + 1..end].iter().collect())));
                i = end + 1;
            } else {
                let end = (i..chars.len())
                    .find(|&j| chars[j].is_whitespace())
                    .unwrap_or(chars.len());
                let word: String = chars[i..end].iter().collect();
                let lower = word.to_ascii_lowercase();
                out.push((
                    number,
                    if let Some(name) = lower.strip_prefix("data_") {
                        Token::Data(name.to_string())
                    } else if lower == "loop_" {
                        Token::Loop
                    } else if word.starts_with('_') {
                        Token::Tag(lower)
                    } else {
                        Token::Value(word)
                    },
                ));
                i = end;
            }
        }
    }
    Ok(out)
}

/// One data block: single values and loop columns, both keyed by lower-case tag.
#[derive(Debug, Default)]
struct Block {
    name: String,
    values: HashMap<String, (usize, String)>,
    columns: HashMap<String, Vec<(usize, String)>>,
}

fn blocks(text: &str) -> Result<Vec<Block>> {
    let all = tokens(text)?;
    let mut out: Vec<Block> = Vec::new();
    let mut i = 0;
    while i < all.len() {
        let (line, token) = &all[i];
        i += 1;
        match token {
            Token::Data(name) => out.push(Block {
                name: name.clone(),
                ..Block::default()
            }),
            Token::Tag(tag) => {
                let block = out
                    .last_mut()
                    .ok_or_else(|| error(*line, "data item before the first data_ line"))?;
                match all.get(i) {
                    Some((l, Token::Value(v))) => {
                        block.values.insert(tag.clone(), (*l, v.clone()));
                        i += 1;
                    }
                    _ => return Err(error(*line, format!("{tag} has no value"))),
                }
            }
            Token::Loop => {
                let block = out
                    .last_mut()
                    .ok_or_else(|| error(*line, "loop_ before the first data_ line"))?;
                let mut tags = Vec::new();
                while let Some((_, Token::Tag(t))) = all.get(i) {
                    tags.push(t.clone());
                    i += 1;
                }
                if tags.is_empty() {
                    return Err(error(*line, "loop_ without data names"));
                }
                let mut count = 0;
                while let Some((l, Token::Value(v))) = all.get(i) {
                    block
                        .columns
                        .entry(tags[count % tags.len()].clone())
                        .or_default()
                        .push((*l, v.clone()));
                    count += 1;
                    i += 1;
                }
                if count % tags.len() != 0 {
                    return Err(error(
                        *line,
                        format!(
                            "the loop has {count} values, which is not a multiple of its {} data names",
                            tags.len()
                        ),
                    ));
                }
                for t in tags {
                    block.columns.entry(t).or_default();
                }
            }
            Token::Value(v) => return Err(error(*line, format!("unexpected value \"{v}\""))),
        }
    }
    Ok(out)
}

/// A CIF number: the standard uncertainty in parentheses is dropped.
fn number(line: usize, text: &str, what: &str) -> Result<f64> {
    let bare = text.split('(').next().unwrap_or(text);
    bare.parse::<f64>()
        .ok()
        .filter(|x| x.is_finite())
        .ok_or_else(|| error(line, format!("{what}: \"{text}\" is not a number")))
}

/// Rotation and translation of an operation written as `-x+1/2, y, z`.
pub fn parse_operation(text: &str) -> Option<([[i32; 3]; 3], [f64; 3])> {
    let parts: Vec<&str> = text.split(',').collect();
    if parts.len() != 3 {
        return None;
    }
    let mut rotation = [[0; 3]; 3];
    let mut translation = [0.0; 3];
    for (row, part) in parts.iter().enumerate() {
        let compact: String = part
            .chars()
            .filter(|c| !c.is_whitespace())
            .collect::<String>()
            .to_ascii_lowercase();
        if compact.is_empty() {
            return None;
        }
        // Split into signed terms.
        let mut terms: Vec<String> = Vec::new();
        for c in compact.chars() {
            if c == '+' || c == '-' || terms.is_empty() {
                terms.push(String::new());
            }
            terms.last_mut()?.push(c);
        }
        for term in terms {
            let (sign, body) = match term.strip_prefix('-') {
                Some(b) => (-1.0, b),
                None => (1.0, term.strip_prefix('+').unwrap_or(&term)),
            };
            if body.is_empty() {
                return None;
            }
            if let Some(axis) = body.chars().last().and_then(|c| "xyz".find(c)) {
                let factor = body[..body.len() - 1].trim_end_matches('*');
                let k: f64 = if factor.is_empty() { 1.0 } else { factor.parse().ok()? };
                if k.fract() != 0.0 {
                    return None;
                }
                rotation[row][axis] += (sign * k) as i32;
            } else {
                let value = match body.split_once('/') {
                    Some((n, d)) => n.parse::<f64>().ok()? / d.parse::<f64>().ok().filter(|d| *d != 0.0)?,
                    None => body.parse::<f64>().ok()?,
                };
                translation[row] += sign * value;
            }
        }
    }
    Some((rotation, translation))
}

const OPERATION_TAGS: [&str; 2] = ["_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz"];
const NAME_TAGS: [&str; 3] = [
    "_space_group_name_h-m_alt",
    "_symmetry_space_group_name_h-m",
    "_space_group_name_hall",
];
const NUMBER_TAGS: [&str; 2] = ["_space_group_it_number", "_symmetry_int_tables_number"];
/// Images closer than this (Å) to an existing atom of the same site are the same atom.
const MERGE: f64 = 1e-3;

/// Read a structure from CIF text.
///
/// # Errors
/// If the text is not a CIF, lacks cell or site data, or needs something unsupported.
pub fn read(text: &str) -> Result<Import> {
    let all = blocks(text)?;
    let block = all
        .iter()
        .find(|b| b.values.contains_key("_cell_length_a"))
        .ok_or_else(|| error(0, "no data block with _cell_length_a was found"))?;
    let mut notes = Vec::new();
    if all.len() > 1 {
        notes.push(format!(
            "The file has {} data blocks; \"{}\" was read.",
            all.len(),
            block.name
        ));
    }
    let cell_value = |tag: &str| -> Result<f64> {
        let (line, text) = block
            .values
            .get(tag)
            .ok_or_else(|| error(0, format!("{tag} is missing")))?;
        number(*line, text, tag)
    };
    let cell = CellParameters {
        a: cell_value("_cell_length_a")?,
        b: cell_value("_cell_length_b")?,
        c: cell_value("_cell_length_c")?,
        alpha: cell_value("_cell_angle_alpha")?,
        beta: cell_value("_cell_angle_beta")?,
        gamma: cell_value("_cell_angle_gamma")?,
    };
    let lattice = Lattice {
        vectors: cell.vectors().map_err(|e| error(0, e.to_string()))?,
    };

    let column = |tag: &str| block.columns.get(tag);
    let (xs, ys, zs) =
        match (
            column("_atom_site_fract_x"),
            column("_atom_site_fract_y"),
            column("_atom_site_fract_z"),
        ) {
            (Some(x), Some(y), Some(z)) => (x, y, z),
            _ if column("_atom_site_cartn_x").is_some() => return Err(Error::Unsupported(
                "the CIF gives Cartesian atom coordinates (_atom_site_Cartn_*); only fractional coordinates are read"
                    .into(),
            )),
            _ => {
                return Err(error(
                    0,
                    "no atom sites with fractional coordinates (_atom_site_fract_x, _y, _z) were found",
                ))
            }
        };
    let labels = column("_atom_site_label");
    let types = column("_atom_site_type_symbol");
    let occupancy = column("_atom_site_occupancy");

    // Symmetry operations.
    let listed = OPERATION_TAGS
        .iter()
        .find_map(|t| {
            column(t)
                .filter(|c| !c.is_empty())
                .map(|c| c.iter().map(|x| (x.0, x.1.clone())).collect::<Vec<_>>())
        })
        .or_else(|| {
            OPERATION_TAGS
                .iter()
                .find_map(|t| block.values.get(*t).map(|v| vec![v.clone()]))
        });
    let group_name = NAME_TAGS
        .iter()
        .find_map(|t| block.values.get(*t))
        .map(|v| v.1.trim().to_string())
        .filter(|n| !n.is_empty() && n != "?" && n != ".");
    let group_number = NUMBER_TAGS
        .iter()
        .find_map(|t| block.values.get(*t))
        .and_then(|v| v.1.trim().parse::<u32>().ok());
    let operations: Vec<([[i32; 3]; 3], [f64; 3])> = match listed {
        Some(list) => {
            let mut ops = Vec::with_capacity(list.len());
            for (line, text) in list {
                ops.push(parse_operation(&text).ok_or_else(|| {
                    error(
                        line,
                        format!("\"{text}\" is not a symmetry operation of the form x,y,z"),
                    )
                })?);
            }
            ops
        }
        None => {
            let is_p1 = group_number == Some(1)
                || group_name
                    .as_deref()
                    .is_some_and(|n| n.replace(' ', "").eq_ignore_ascii_case("p1"));
            let named = group_number.is_some_and(|n| n > 1) || (group_name.is_some() && !is_p1);
            if named {
                return Err(Error::Unsupported(format!(
                    "the CIF names space group {} but does not list its symmetry operations (_space_group_symop_operation_xyz). WienX has no space-group tables yet, so the cell cannot be completed. Export the file with the operations listed, or as a P 1 cell.",
                    group_name.clone().or(group_number.map(|n| format!("number {n}"))).unwrap_or_default()
                )));
            }
            notes.push(
                "No symmetry operations are listed; the sites were taken as the complete cell (P 1).".to_string(),
            );
            vec![([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0; 3])]
        }
    };

    let mut sites: Vec<Site> = Vec::new();
    let mut partial = Vec::new();
    for i in 0..xs.len() {
        let line = xs[i].0;
        let given = labels.and_then(|l| l.get(i)).map(|x| x.1.clone());
        let symbol_text = types
            .and_then(|t| t.get(i))
            .map(|x| x.1.clone())
            .or_else(|| given.clone())
            .unwrap_or_default();
        let element = elements::from_label(&symbol_text).ok_or_else(|| {
            error(
                line,
                format!(
                    "the element of atom site {} cannot be told from \"{symbol_text}\"",
                    i + 1
                ),
            )
        })?;
        let label = given.unwrap_or_else(|| format!("{}{}", element.symbol, i + 1));
        let at = [
            number(line, &xs[i].1, "_atom_site_fract_x")?,
            number(ys[i].0, &ys[i].1, "_atom_site_fract_y")?,
            number(zs[i].0, &zs[i].1, "_atom_site_fract_z")?,
        ];
        if let Some((l, text)) = occupancy.and_then(|o| o.get(i)) {
            if !matches!(text.as_str(), "?" | ".") && (number(*l, text, "_atom_site_occupancy")? - 1.0).abs() > 1e-6 {
                partial.push(label.clone());
            }
        }
        let first = sites.len();
        for (w, t) in &operations {
            let image: [f64; 3] = std::array::from_fn(|r| {
                wrap(f64::from(w[r][0]) * at[0] + f64::from(w[r][1]) * at[1] + f64::from(w[r][2]) * at[2] + t[r])
            });
            let known = sites[first..]
                .iter()
                .any(|s| lattice.shortest_image(std::array::from_fn(|d| s.fractional[d] - image[d])) < MERGE);
            if !known {
                let copy = sites.len() - first + 1;
                sites.push(Site {
                    label: if copy == 1 {
                        label.clone()
                    } else {
                        format!("{label}_{copy}")
                    },
                    element: element.symbol.to_string(),
                    fractional: image,
                });
            }
        }
    }
    if operations.len() > 1 {
        notes.push(format!(
            "{} symmetry operations listed in the file were applied: {} atom sites became {} atoms.",
            operations.len(),
            xs.len(),
            sites.len()
        ));
    }
    if let Some(name) = &group_name {
        notes.push(format!(
            "The file states space group {name}; this name was not checked against the operations."
        ));
    }
    if !partial.is_empty() {
        notes.push(format!(
            "Partial occupancy is stated for {} and was ignored: every site is treated as fully occupied.",
            partial.join(", ")
        ));
    }
    notes.push("Lattice vectors were set in the standard orientation (a along x, b in the xy plane); a CIF stores lengths and angles only.".to_string());
    let name = [
        "_chemical_formula_sum",
        "_chemical_name_common",
        "_chemical_name_systematic",
    ]
    .iter()
    .find_map(|t| block.values.get(*t))
    .map(|v| v.1.split_whitespace().collect::<Vec<_>>().join(" "))
    .filter(|n| !n.is_empty() && n != "?")
    .unwrap_or_else(|| block.name.clone());
    Ok(Import {
        structure: Structure { name, lattice, sites },
        notes,
    })
}

fn quoted(text: &str) -> String {
    let clean: String = text.chars().map(|c| if c.is_control() { ' ' } else { c }).collect();
    if clean.contains('\'') {
        format!("\"{}\"", clean.replace('"', ""))
    } else {
        format!("'{clean}'")
    }
}

/// Write a structure as a P 1 CIF. Numbers are written with the shortest text that reads back
/// to the same value, so no precision is lost.
pub fn write(s: &Structure) -> String {
    let cell = CellParameters::of(&s.lattice);
    let mut out = String::from("# written by WienX\ndata_structure\n");
    out += &format!("_chemical_name_common {}\n", quoted(&s.name));
    for (tag, v) in [
        ("length_a", cell.a),
        ("length_b", cell.b),
        ("length_c", cell.c),
        ("angle_alpha", cell.alpha),
        ("angle_beta", cell.beta),
        ("angle_gamma", cell.gamma),
    ] {
        out += &format!("_cell_{tag} {v}\n");
    }
    out += "_space_group_name_H-M_alt 'P 1'\n_space_group_IT_number 1\nloop_\n_space_group_symop_operation_xyz\n'x, y, z'\n";
    out +=
        "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n";
    for (i, site) in s.sites.iter().enumerate() {
        let label: String = site
            .label
            .chars()
            .filter(|c| !c.is_whitespace() && *c != '\'' && *c != '"')
            .collect();
        let label = if label.is_empty() || label.starts_with(['_', '#', '$', ';']) {
            format!("{}{}", site.element, i + 1)
        } else {
            label
        };
        let [x, y, z] = site.fractional;
        out += &format!("{label} {} {x} {y} {z}\n", site.element);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{symmetry, validate};

    const QUARTZ: &str = "#comment
data_quartz
_chemical_name_common 'alpha quartz'
_cell_length_a    4.9134(2)
_cell_length_b    4.9134(2)
_cell_length_c    5.4052(3)
_cell_angle_alpha 90
_cell_angle_beta  90
_cell_angle_gamma 120
_symmetry_space_group_name_H-M 'P 32 2 1'
loop_
_symmetry_equiv_pos_as_xyz
 'x, y, z'
 '-y, x-y, z+2/3'
 '-x+y, -x, z+1/3'
 'y, x, -z'
 '-x, -x+y, -z+2/3'
 'x-y, -y, -z+1/3'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Si1 Si4+ 0.4697(1) 0 0.16666667 1.0
O1  O2-  0.4135(3) 0.2669(2) 0.28576667 1.0
";

    #[test]
    fn quartz_is_expanded_to_three_formula_units() {
        let import = read(QUARTZ).unwrap();
        let s = &import.structure;
        assert_eq!(s.name, "alpha quartz");
        assert_eq!(s.sites.iter().filter(|x| x.element == "Si").count(), 3);
        assert_eq!(s.sites.iter().filter(|x| x.element == "O").count(), 6);
        let report = validate(s);
        assert!(report.valid, "{:?}", report.issues);
        let summary = report.summary.unwrap();
        // Si-O bond of quartz is about 1.61 Å; density 2.65 g/cm³.
        assert!((summary.min_distance.unwrap().value - 1.61).abs() < 0.01);
        assert!((summary.density.unwrap() - 2.65).abs() < 0.01);
        // The expanded cell must have exactly the six operations it was built from.
        let found = symmetry::analyse(s, 1e-3).unwrap();
        assert_eq!((found.operation_count, found.orbits.len()), (6, 2));
    }

    #[test]
    fn written_file_reads_back_identically() {
        let first = read(QUARTZ).unwrap().structure;
        let again = read(&write(&first)).unwrap().structure;
        assert_eq!(first.sites.len(), again.sites.len());
        for (a, b) in first.sites.iter().zip(&again.sites) {
            assert_eq!(
                (&a.label, &a.element, a.fractional),
                (&b.label, &b.element, b.fractional)
            );
        }
        for (a, b) in first
            .lattice
            .vectors
            .iter()
            .flatten()
            .zip(again.lattice.vectors.iter().flatten())
        {
            assert!((a - b).abs() < 1e-12);
        }
    }

    #[test]
    fn operations_are_parsed() {
        assert_eq!(
            parse_operation("-x+1/2, Y, z+0.25"),
            Some(([[-1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.5, 0.0, 0.25]))
        );
        assert_eq!(
            parse_operation("x-y,1/3+x,-z"),
            Some(([[1, -1, 0], [1, 0, 0], [0, 0, -1]], [0.0, 1.0 / 3.0, 0.0]))
        );
        assert_eq!(parse_operation("x,y"), None);
        assert_eq!(parse_operation("x,y,q"), None);
        assert_eq!(parse_operation("x,,z"), None);
    }

    #[test]
    fn files_that_cannot_be_completed_are_refused() {
        let named = "data_a\n_cell_length_a 4\n_cell_length_b 4\n_cell_length_c 4\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n_symmetry_space_group_name_H-M 'F m -3 m'\nloop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nCu 0 0 0\n";
        assert!(matches!(read(named), Err(Error::Unsupported(_))));
        let p1 = named.replace("F m -3 m", "P 1");
        let import = read(&p1).unwrap();
        assert_eq!(import.structure.sites.len(), 1);
        assert!(matches!(read("hello"), Err(Error::Parse { .. })));
        assert!(matches!(
            read(&p1.replace("Cu 0 0 0", "Cu 0 0")),
            Err(Error::Parse { .. })
        ));
        assert!(matches!(
            read(&p1.replace("Cu 0 0 0", "Cu 0 zero 0")),
            Err(Error::Parse { .. })
        ));
        assert!(matches!(
            read(&p1.replace("Cu 0 0 0", "Zz 0 0 0")),
            Err(Error::Parse { .. })
        ));
        assert!(matches!(
            read(&p1.replace("_cell_angle_gamma 90", "")),
            Err(Error::Parse { .. })
        ));
    }

    #[test]
    fn text_fields_and_quotes_are_tokenised() {
        let text = "data_x\n_a\n;\nline one\nline two\n;\n_b 'it's quoted' # comment\n_c \"two words\"\n";
        let b = &blocks(text).unwrap()[0];
        assert_eq!(b.values["_a"].1, "line one\nline two");
        assert_eq!(b.values["_b"].1, "it's quoted");
        assert_eq!(b.values["_c"].1, "two words");
    }
}
