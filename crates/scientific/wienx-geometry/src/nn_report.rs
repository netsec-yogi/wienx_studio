//! Text output of the neighbour search in the layout of `nn` (`case.outputnn`, `case.nnshells`).

use crate::lattice::Lattice;
use crate::neighbours::{angle, Analysis, Comparison, Options};
use std::fmt::Write as _;
use wienx_core::constants::legacy::BOHR_ANGSTROM;
use wienx_core::fortran::{fixed_or_stars as f, int_or_stars, list_real};
use wienx_core::Result;
use wienx_crystal::Structure;

const MAX_ANGLES: usize = 56;

fn int(v: usize, width: usize) -> String {
    int_or_stars(v as i64, width)
}

fn triple(p: [f64; 3], width: usize, decimals: usize) -> String {
    p.map(|x| f(x, width, decimals)).concat()
}

/// Warnings about unusual input: sphere radii too small for the element, even mesh sizes.
pub fn input_warnings(s: &Structure) -> Vec<String> {
    let mut out = Vec::new();
    for (i, t) in s.sites.iter().enumerate() {
        let least = match t.z {
            z if z < 1.1 => 0.5,
            z if z < 9.1 => 0.9,
            z if z < 17.1 => 1.2,
            _ => 1.5,
        };
        if t.rmt < least {
            out.push(format!(
                "UNPHYSICAL RMT of atom{} :{}  Correct ????",
                int(i + 1, 4),
                f(t.rmt, 10, 5)
            ));
        }
        if t.mesh_points % 2 == 0 {
            out.push(format!(
                " WARNING: JRJ of atom{:12}  is even:{:12}",
                i + 1,
                t.mesh_points
            ));
            out.push(" CHANGE it to ODD number !!!!".into());
        }
    }
    out
}

/// Contents of `case.outputnn`. With `first_only`, lists neighbours for one atom of each site.
///
/// # Errors
/// If the lattice is invalid.
pub fn output_nn(s: &Structure, a: &Analysis, o: &Options, first_only: bool) -> Result<String> {
    let lattice = Lattice::new(s)?;
    let mut w = String::new();
    // Writing to a String cannot fail.
    macro_rules! line { ($($t:tt)*) => { let _ = writeln!(w, $($t)*); } }
    line!("{}", s.title);
    line!("{:<4}{:22}{}", s.lattice, "", int(s.sites.len(), 4));
    line!("{:.4}", s.mode);
    line!("{}{}", triple(s.lengths, 10, 6), triple(s.angles, 10, 6));
    let warnings = input_warnings(s);
    for (i, t) in s.sites.iter().enumerate() {
        for (m, p) in t.positions.iter().enumerate() {
            let p = p.map(|x| f(x, 10, 8));
            line!(
                "   {}    {}   {}   {}",
                int_or_stars(t.index.into(), 5),
                p[0],
                p[1],
                p[2]
            );
            if m == 0 {
                line!("{:15}{}", "", int(t.positions.len(), 2));
            }
        }
        let mine = |w: &&String| {
            w[..w.len().min(38)].contains(&format!(
                "of atom{}",
                int(i + 1, if w.starts_with('U') { 4 } else { 12 })
            ))
        };
        for x in warnings.iter().filter(|w| w.starts_with('U')).filter(mine) {
            line!("{x}");
        }
        if a.species[i] > 1000.0 {
            line!(
                " NAMED ATOM: {:<10}Z changed to IATNR+1000 to determine equivalency",
                t.name
            );
        }
        line!(
            "{:<10} NPT={}  R0={} RMT={}   Z:{}",
            t.name,
            int(t.mesh_points, 5),
            f(t.r0, 10, 8),
            f(t.rmt, 10, 4),
            f(t.z, 5, 1)
        );
        for x in warnings.iter().filter(|w| w.contains("JRJ")).filter(mine) {
            line!("{x}\n CHANGE it to ODD number !!!!");
        }
        for r in t.local_rotation {
            line!("{:20}{}", "", triple(r, 10, 7));
        }
    }
    line!(" Bravais Matrix:");
    // Printed column by column.
    for r in crate::lattice::transpose(&lattice.bravais) {
        line!("{}", triple(r, 15, 5));
    }
    line!("\n Bond-Valence Sums are calculated for current lattice parameters");
    line!(" and rescaled ones by 1 %. (You can put scaling into  .latcalib)");

    let radius_pair = |i: usize, j: usize| {
        format!(
            " RMT({})={} AND RMT({})={}",
            int(i + 1, 3),
            f(a.radii[i], 7, 5),
            int(j + 1, 3),
            f(a.radii[j], 7, 5)
        )
    };
    for atom in &a.atoms {
        let (i, first) = (atom.site, atom.member == 0);
        let t = &s.sites[i];
        let x = t.positions[atom.member];
        if first_only && !first {
            continue;
        }
        line!(
            "\n ATOM:{}  EQUIV.{}  {:<10} AT{}",
            int(i + 1, 3),
            int(atom.member + 1, 3),
            t.name,
            triple(x, 10, 5)
        );
        let nearest = atom.neighbours[0].distance;
        let mut reported = vec![!first; s.sites.len()];
        let overlap = |n: usize, d: f64| {
            let sum = f(a.radii[i] + a.radii[n], 8, 5);
            format!(
                "\n   ERROR !!!!!!!!!!!!!!!\n{}\n SUMS TO{sum} GT NNN-DIST={}\n",
                radius_pair(i, n),
                f(d, 8, 5)
            )
        };
        if first {
            let n = atom.neighbours[0].site;
            let sum = a.radii[i] + a.radii[n];
            if sum <= nearest {
                line!(
                    "{}\n SUMS TO{}  LT.  NN-DIST={}",
                    radius_pair(i, n),
                    f(sum, 8, 5),
                    f(nearest, 8, 5)
                );
            } else {
                reported[n] = true;
                w.push_str(&overlap(n, nearest));
            }
        }
        for (k, n) in atom.neighbours.iter().enumerate() {
            if n.distance >= o.bond_factor * nearest {
                break;
            }
            let _ = write!(
                w,
                " ATOM:{}  {:<10}AT{} IS{} A.U.{} ANG",
                int(n.site + 1, 3),
                s.sites[n.site].name,
                triple(n.position, 8, 4),
                f(n.distance, 9, 5),
                f(n.distance * BOHR_ANGSTROM, 10, 5)
            );
            if n.distance < nearest * 1.2 {
                for m in atom.neighbours[..k].iter().take(MAX_ANGLES) {
                    w.push_str(&f(angle(&lattice, x, m, n), 7, 2));
                }
            }
            w.push('\n');
            if !reported[n.site] && a.radii[i] + a.radii[n.site] >= n.distance {
                reported[n.site] = true;
                w.push_str(&overlap(n.site, n.distance));
            }
        }
        if first && atom.bond_valence[0] > 0.001 {
            line!(
                "Atom {} equiv {} {:<10} Bond-Valence Sum {}{}",
                int(i + 1, 3),
                int(1, 2),
                t.name,
                f(atom.bond_valence[0], 8, 2),
                f(atom.bond_valence[1], 8, 2)
            );
        }
    }
    write_equivalence(&mut w, s, a);
    Ok(w)
}

fn write_equivalence(w: &mut String, s: &Structure, a: &Analysis) {
    macro_rules! line { ($($t:tt)*) => { let _ = writeln!(w, $($t)*); } }
    line!("\n\nSHELL STRUCTURE for all ATOMS:");
    line!("ATOM  | DISTANCE   #of NEIGHBORS   (Z or NAMED ATOM index)  |");
    for (i, atom) in a.atoms.iter().enumerate() {
        let entries: Vec<String> = (atom.shells.iter().take(4))
            .flat_map(|h| {
                h.members
                    .iter()
                    .map(|m| format!("|{}{}{}", f(h.distance, 6, 3), int(m.0, 3), f(m.1, 7, 1)))
            })
            .collect();
        let rows: Vec<String> = entries.chunks(8).map(|c| c.concat()).collect();
        let _ = write!(w, "{} {}", int(i + 1, 3), rows.join("\n"));
        line!("{}", if entries.len().is_multiple_of(8) { "" } else { "|" });
    }
    line!("\n\nLISTING of INDEX of all EQUIVALENT ATOMS:");
    let mut previous = usize::MAX;
    for (i, j, c) in &a.comparisons {
        if *i != previous {
            line!("");
            previous = *i;
        }
        let (i, j) = (int(i + 1, 4), int(j + 1, 4));
        match c {
            Comparison::Equivalent => {
                line!(" ATOM:{i} and ATOM:{j} are equivalent");
            }
            Comparison::ShellCount(m, n) => {
                line!(
                    " atom:{i} and ATOM:{j} differ in number of shells{}ne{}",
                    int(*m, 4),
                    int(*n, 4)
                );
            }
            Comparison::Distance(k, d, e) => {
                line!(
                    " atom:{i} and ATOM:{j} differ in shell{}{}{}",
                    int(k + 1, 3),
                    f(*d, 10, 5),
                    f(*e, 10, 5)
                );
            }
            Comparison::Members(k, m, n, d) => {
                line!(
                    " atom:{i} and ATOM:{j} differ in shell{}{}{}{}{}{}",
                    int(k + 1, 3),
                    int(m.0, 4),
                    int(n.0, 4),
                    f(m.1, 7, 1),
                    f(n.1, 7, 1),
                    f(*d, 10, 5)
                );
            }
        }
    }
    line!("");
    let mut index = 0;
    for (g, t) in s.sites.iter().enumerate() {
        let (old, new) = (t.positions.len(), a.groups.get(g).map_or(0, Vec::len));
        line!(
            "\n ATOM KIND:{}  OLD and NEW MULTIPLICITY:  {}{}",
            int(g + 1, 4),
            int(old, 4),
            int(new, 4)
        );
        if old != new {
            line!(" WARNING: MULT not equal. The new multiplicity is different from the old one");
        }
        for _ in 0..old {
            let group = a.groups.iter().position(|m| m.contains(&index)).unwrap_or(0);
            index += 1;
            if group != g {
                line!(
                    "     ATOM INDEX:{}  OLD and NEW ATOM KIND:{}{}",
                    int(index, 4),
                    int(g + 1, 4),
                    int(group + 1, 4)
                );
                line!(" WARNING: ITYP not equal. The new type is different from the old one");
            }
        }
    }
    let Some(new) = &a.regrouped else { return };
    line!("\n NEW LIST of EQUIVALENT POSITIONS written to case.struct_nn");
    for (t, members) in new.sites.iter().zip(&a.groups) {
        line!("");
        for (m, p) in t.positions.iter().enumerate() {
            let p = p.map(|x| f(x, 10, 8));
            let _ = write!(
                w,
                "   {}    {}   {}   {}",
                int_or_stars(t.index.into(), 5),
                p[0],
                p[1],
                p[2]
            );
            if m == 0 {
                let _ = write!(w, "     {:<10}{}", s.sites[a.atoms[members[0]].site].name, f(t.z, 5, 1));
            }
            w.push('\n');
        }
    }
}

/// Contents of `case.nnshells`: distance and composition of every shell.
pub fn shells(a: &Analysis) -> String {
    let mut w = String::new();
    for (i, atom) in a.atoms.iter().enumerate() {
        let _ = writeln!(w, " ---------------- ATOM{:12}", i + 1);
        for (k, h) in atom.shells.iter().enumerate() {
            if h.distance > a.max_distance - a.max_distance / 3.0 {
                break;
            }
            let _ = writeln!(w, "  SHELL:{:12}{}", k + 1, list_real(h.distance));
            for m in &h.members {
                let _ = writeln!(w, "{:12}{}", m.0, list_real(m.1));
            }
        }
    }
    w
}

/// `case.struct_nn` as the original writes it. The file always begins with the title of the struct file, cut
/// or filled to 79 characters, and without a new grouping of the atoms that is all of it. With one, the
/// struct file follows in the short form of `nn`: lattice type and number of atoms without their labels, the
/// four characters of the mode, positions without `ATOM` and `X=`, and names made of the first two characters
/// of the old name and the number of the atom.
#[must_use]
pub fn struct_nn(original: &[u8], regrouped: Option<&Structure>) -> Vec<u8> {
    let mut lines = original.split(|b| *b == b'\n');
    let mut field = |skip: usize, width: usize| -> Vec<u8> {
        let line = lines.next().unwrap_or(&[]);
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        (line.iter().copied().skip(skip).chain(std::iter::repeat(b' ')))
            .take(width)
            .collect()
    };
    let mut w = field(0, 79);
    w.push(b'\n');
    let Some(new) = regrouped else { return w };
    let lattice = field(0, 4);
    let mode = field(13, 4);
    w.extend(lattice);
    w.extend(format!("{}{}\n", " ".repeat(22), int_or_stars(new.sites.len() as i64, 4)).bytes());
    w.extend(mode);
    w.push(b'\n');
    let mut t = String::new();
    for v in new.lengths.iter().chain(&new.angles) {
        t.push_str(&f(*v, 10, 6));
    }
    t.push('\n');
    for (j, site) in new.sites.iter().enumerate() {
        for (m, p) in site.positions.iter().enumerate() {
            let _ = writeln!(
                t,
                "   {}    {}   {}   {}",
                int_or_stars(-(j as i64 + 1), 5),
                f(p[0], 10, 8),
                f(p[1], 10, 8),
                f(p[2], 10, 8)
            );
            if m == 0 {
                let _ = writeln!(
                    t,
                    "{}{}{} 8",
                    " ".repeat(15),
                    int_or_stars(site.positions.len() as i64, 2),
                    " ".repeat(17)
                );
            }
        }
        let element: String = format!("{:<2}", site.name).chars().take(2).collect();
        let number = (j + 1).to_string();
        let _ = writeln!(
            t,
            "{element}{number}{} NPT={}  R0={} RMT={}   Z:{}",
            " ".repeat(8usize.saturating_sub(number.len())),
            int_or_stars(site.mesh_points as i64, 5),
            f(site.r0, 10, 8),
            f(site.rmt, 10, 4),
            f(site.z, 5, 1)
        );
        for row in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] {
            let _ = writeln!(t, "{}{}", " ".repeat(20), row.map(|x| f(x, 10, 7)).concat());
        }
    }
    t.push_str("           0\n");
    w.extend(t.bytes());
    w
}
