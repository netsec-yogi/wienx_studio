//! The report of the program (`case.outputsgroup`).

use crate::analysis::{site_group, Analysis};
use crate::lattice::Lattice::{self, *};
use crate::math::{add, inv, mul_mm, mul_mv, reduce, round_m, sub, M3, V3};
use crate::space_group::Origin;
use crate::tables::POINT_GROUPS;
use crate::wien::{check, Struct};
use std::fmt::Write as _;

/// C's `% .nf`: a blank where the minus sign would be.
fn signed(x: f64, decimals: usize) -> String {
    let s = format!("{x:.decimals$}");
    if s.starts_with('-') {
        s
    } else {
        format!(" {s}")
    }
}

fn triple(r: &V3, decimals: usize, first_gap: &str, second_gap: &str) -> String {
    format!(
        "{}{first_gap}{}{second_gap}{}",
        signed(r[0], decimals),
        signed(r[1], decimals),
        signed(r[2], decimals)
    )
}

/// Writes the report on the cell found, with the check of the struct file given.
pub fn write(given: &Struct, found: &Analysis) -> String {
    let tol = found.tol;
    let lat = found.lattice;
    let mut out = String::new();
    let tab_monoclinic: M3 = [[0.0, -1.0, 0.0], [1.0, -1.0, 0.0], [0.0, 0.0, 1.0]];
    let translations: Vec<V3> = if found.primitive || found.one_primitive_cell {
        vec![[0., 0., 0.]]
    } else {
        lat.centring()
    };
    let ntr = translations.len();

    // the operations in the conventional basis the site groups are found in
    let mut ops = found.ops.clone();
    if lat == MonoclinicB {
        for o in &mut ops {
            o.t = reduce(&mul_mv(&tab_monoclinic, &o.t), tol);
        }
    }
    let telpr = if lat == MonoclinicB { MonoclinicA } else { lat }.primitive_basis();
    if found.primitive {
        let tprel = inv(&telpr);
        for o in &mut ops {
            o.m = mul_mm(&mul_mm(&telpr, &o.m), &tprel);
            o.t = reduce(&mul_mv(&telpr, &o.t), tol);
        }
    }

    let (warnings, consistent) = check(given, found);
    out.push_str(&warnings);
    if !consistent {
        out.push_str("----------------------------------------------------------------------\n\n");
    }
    if lat == Rhombohedral {
        out.push_str(
            "NOTE: atom positions and space group operations\n      are given in rhombohedral primitive basis.\n      a,b,c, alpha,beta, gamma - parameters of hexagonal cell.\n\n",
        );
    }
    let _ = writeln!(out, "Bravais lattice: {}\n", lat.name());
    out.push_str("     a             b            c\n");
    let _ = writeln!(out, "{}", triple(&found.a[0], 8, "   ", "  "));
    out.push_str("     alpha         beta         gamma\n");
    let _ = writeln!(out, "{}\n", triple(&found.a[1], 8, "   ", "  "));
    if given.lattice == Rhombohedral && lat == Rhombohedral {
        out.push_str(
            "\n===== Decomposition of new RHOMBOHEDRAL basis vectors \n===== over input RHOMBOHEDRAL (not HEXAGONAL!) basis\n",
        );
    } else {
        out.push_str("\n===== Decomposition of new basis vectors over input basis =====\n");
    }
    for k in 0..3 {
        let column = [found.axes[0][k], found.axes[1][k], found.axes[2][k]];
        let _ = writeln!(out, "{}  <--- {}", triple(&column, 6, "  ", " "), k + 1);
    }
    if found.one_primitive_cell {
        let _ = writeln!(
            out,
            "\n==== Number of atoms in cell (only atoms of primitive cell): {} ",
            found.cell.r.len() * ntr
        );
        out.push_str("==== Atom positions (only atoms of primitive cell):\n");
    } else {
        let _ = writeln!(out, "\n==== Number of atoms in cell: {}", found.cell.r.len() * ntr);
        out.push_str("==== Atom positions:\n");
    }
    let mut i = 0;
    for sort in 0..found.cell.sorts {
        out.push('\n');
        let n = found.cell.per_sort[sort];
        for tr in &translations {
            for at in 0..n {
                let r = reduce(&add(&found.cell.r[i + at], tr), tol);
                let _ = writeln!(
                    out,
                    "{}\n {}",
                    triple(&r, 8, "  ", " "),
                    found.names[found.cell.sort[i]]
                );
            }
        }
        i += n;
    }
    let _ = writeln!(out, "\n==== Number of nonequivalent sorts: {}", found.divided.sorts);
    if found.primitive {
        out.push_str("\n==== Nonequivalent atoms for each sort: ====\n");
    } else {
        out.push_str("==== Nonequivalent atoms, point group for each sort: ====\n");
    }
    let mut i = 0;
    for set in 0..found.divided.sorts {
        let _ = writeln!(out, "\nSort number: {}", set + 1);
        let mut r = found.divided.r[i];
        let mut site_lattice: Lattice = lat;
        if lat == MonoclinicB {
            r = reduce(&mul_mv(&tab_monoclinic, &r), tol);
            site_lattice = MonoclinicA;
        }
        if found.primitive {
            r = reduce(&mul_mv(&telpr, &r), tol);
        }
        let (group, mut axes) = site_group(site_lattice, found.point_group, &ops, &r, tol);
        round_m(&mut axes, tol);
        let _ = writeln!(out, "  Names of point group: {}", POINT_GROUPS[group].name);
        out.push_str("  New basis vectors for this point group:\n");
        for k in 0..3 {
            let column = [axes[0][k], axes[1][k], axes[2][k]];
            let _ = writeln!(out, "   {}  <--- {}", triple(&column, 4, "  ", " "), k + 1);
        }
        let n = found.divided.per_sort[set];
        let _ = writeln!(out, "\n  Atom positions: {}", n * ntr);
        for tr in &translations {
            for at in 0..n {
                let r = reduce(&add(&found.divided.r[i + at], tr), tol);
                let _ = writeln!(
                    out,
                    "  {}\n   {}",
                    triple(&r, 8, "  ", " "),
                    found.divided_names[found.divided.sort[i]]
                );
            }
        }
        i += n;
    }
    out.push_str("\n======================================================================\n");
    let _ = writeln!(out, "\nNumber and name of space group: {}", found.name);
    let _ = writeln!(
        out,
        "- Short - Full - Schoenflies - names of point group:\n {}",
        POINT_GROUPS[found.point_group].name
    );
    let _ = writeln!(out, "\nNumber of symmetry operations: {}", found.ops.len());
    for (n, o) in found.ops.iter().enumerate() {
        let _ = writeln!(out, "Operation: {}", n + 1);
        for j in 0..3 {
            let t = o.t[j];
            let row = triple(&o.m[j], 1, "  ", "  ");
            let fraction = [(1. / 6., "1/6"), (1. / 3., "1/3"), (2. / 3., "2/3"), (5. / 6., "5/6")]
                .into_iter()
                .find(|(value, _)| (t - value).abs() < 1.0e-5);
            match fraction {
                Some((_, text)) => {
                    let _ = writeln!(out, "{row}  {text}");
                }
                None => {
                    let _ = writeln!(out, "{row} {}", signed(t, 3));
                }
            }
        }
        out.push('\n');
    }
    out.push_str("============================================================");
    let up_to = "\nNote that shift vectors for this space group are defined\nonly up to the vector ";
    match found.origin {
        Origin::FreeZ => {
            out.push_str(up_to);
            out.push_str(if found.primitive { "{ Z, Z, Z }." } else { "{ 0, 0, Z }." });
            out.push_str("\nHere Z can take any value.");
        }
        Origin::FreeXY => {
            out.push_str(up_to);
            out.push_str(if found.primitive { "{ -Y, X, -X+Y }." } else { "{ X, Y, 0 }." });
            out.push_str("\nHere X and Y can take any values.");
        }
        Origin::Free => out.push_str(
            "\nNote that shift vector for this space group is defined\nonly up to the vector { X, Y, Z }.\nHere X, Y and Z can take any values.",
        ),
        Origin::Fixed => {}
    }
    let _ = writeln!(
        out,
        "\n\n===== Number of possible shift vectors: {} =====",
        found.shifts.len()
    );
    out.push_str("===== List of shift vectors:\n");
    for s in &found.shifts {
        let _ = writeln!(out, "{}", triple(s, 4, "  ", "  "));
    }
    if found.shifts.len() > 1 {
        out.push_str("\nList of shifted cells:\n");
        for (j, shift) in found.shifts.iter().enumerate().skip(1) {
            let _ = writeln!(out, "\nCell #{j} ");
            let _ = writeln!(out, "  Shift vector: {}", triple(shift, 4, "  ", "  "));
            out.push_str("  Nonequivalent atoms :\n");
            let mut i = 0;
            for set in 0..found.divided.sorts {
                out.push('\n');
                let n = found.divided.per_sort[set];
                for tr in &translations {
                    for at in 0..n {
                        let r = reduce(&add(&sub(&found.divided.r[i + at], shift), tr), tol);
                        let _ = writeln!(
                            out,
                            "{}\n {}",
                            triple(&r, 8, "  ", " "),
                            found.divided_names[found.divided.sort[i]]
                        );
                    }
                }
                i += n;
            }
        }
    }
    out
}
