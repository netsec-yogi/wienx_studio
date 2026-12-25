//! Text output of the symmetry analysis (`case.outputs`, `case.in2_sy`).
//!
//! `case.outputs` has the sections and key phrases of the original, which `init_lapw` searches for.
//! The list of helper positions in neighbouring cells is not written.

use crate::Analysis;
use std::fmt::Write as _;
use wienx_core::fortran::{fixed_or_stars as f, int_or_stars};
use wienx_core::Result;
use wienx_crystal::Structure;
use wienx_geometry::lattice::transpose;
use wienx_geometry::Lattice;

fn row(v: &[f64], width: usize, decimals: usize) -> String {
    v.iter().map(|x| f(*x, width, decimals)).collect()
}

/// Contents of `case.outputs` for the analysed structure `s`.
///
/// # Errors
/// If the lattice is invalid.
pub fn outputs(s: &Structure, a: &Analysis) -> Result<String> {
    let lattice = Lattice::new(s)?;
    let mut w = String::new();
    // Writing to a String cannot fail.
    macro_rules! line { ($($t:tt)*) => { let _ = writeln!(w, $($t)*); } }
    let g = &a.space_group;
    line!("{}", s.title);
    line!(" Bravais Matrix:");
    for r in transpose(&lattice.bravais) {
        line!("{}", row(&r, 15, 5));
    }
    line!("  ATOMIC POSITIONS:");
    for (i, p) in s.sites.iter().flat_map(|t| &t.positions).enumerate() {
        line!("{:5}{}", i + 1, row(&lattice.cartesian(*p), 15, 8));
    }
    line!(
        " PGLSYM: THE CRYSTAL SYSTEM IS {}",
        g.lattice_system().unwrap_or("UNKNOWN")
    );
    line!(
        " PGLSYM: ORDER OF LATTICE POINT GROUP (NO BASE) =  {:12}",
        g.lattice_order
    );
    line!(
        " PGBSYM: ORDER OF LATTICE SPACE GROUP (WITH BASE) ={:12}",
        g.operations.len()
    );
    if g.symmorphic {
        line!(" PGBSYM: SPACE GROUP IS SYMMORPHIC");
    } else {
        line!(" PGBSYM: NON-SYMMORPHIC SPACE GROUP OR NON-STANDARD ORIGIN OF COORDINATES");
    }
    match g.inversion_shift {
        None => {
            line!(" PGBSYM: SPACE GROUP DOES NOT CONTAIN INVERSION");
        }
        Some(shift) => {
            line!(" PGBSYM: SPACE GROUP CONTAINS INVERSION");
            if g.needs_shift() {
                line!("        BUT ATOMS SHOULD BE SHIFTED BY{}", row(&shift, 13, 8));
            }
        }
    }
    let given = &s.operations;
    if !given.is_empty() && given.len() != g.operations.len() {
        line!("\n\n        WARNING !!!!!!");
        line!(
            "nsym found by symmetry differs from iord read in struct{:4}{:4}",
            g.operations.len(),
            given.len()
        );
    }
    for (i, (c, o)) in g.cartesian.iter().zip(&g.operations).enumerate() {
        line!(" Symmetry operation{:12}", i + 1);
        for r in transpose(&c.rotation).iter().chain([&c.translation]) {
            line!("{}", row(r, 15, 5));
        }
        for (r, t) in o.rotation.iter().zip(o.translation) {
            line!("{}{}", row(&r.map(f64::from), 10, 4), f(t, 10, 4));
        }
        if given.is_empty() {
            continue;
        }
        match given.iter().position(|x| x.rotation == o.rotation) {
            None => {
                line!("\n\n           WARNING !!!!!");
                line!("   this symmetry operation was not found in struct!!\n");
            }
            Some(k) => {
                line!("           this is operation{:12}   in struct file", k + 1);
                let t = given[k].translation;
                if (0..3).any(|l| (t[l] - o.translation[l]).abs() > 0.01) {
                    line!("\n\n          WARNING !!!!");
                    line!(
                        "    transl. differs:{}   {}\n",
                        row(&o.translation, 10, 4),
                        row(&t, 10, 4)
                    );
                }
            }
        }
    }
    line!("\n\n\nDETERMINATION OF POINTGROUP FOR ALL POSITIONS");
    for (i, (site, new)) in a.sites.iter().zip(&a.structure.sites).enumerate() {
        let old = &s.sites[i];
        line!(
            "\n ATOM:{:12}",
            if old.index < 0 { -(i as i32) - 1 } else { i as i32 + 1 }
        );
        for o in &site.operations {
            line!(
                "{:<10} operation #{}     {}",
                old.name,
                int_or_stars(o.number as i64, 3),
                o.name
            );
        }
        let sign = if site.group.is_cubic() { "pos" } else { "neg" };
        line!("  pointgroup is {} ({sign}. iatnr!!)", site.group.symbol());
        let differs = |a: &[f64; 3], b: &[f64; 3]| a.iter().zip(b).any(|(x, y)| (x - y).abs() > 1e-4);
        if (new.local_rotation.iter().zip(&old.local_rotation)).any(|(a, b)| differs(a, b)) {
            line!("  WARNING: LOCAL ROTATION MATRIX CHANGED");
        }
        line!("LOCAL ROT MATRIX:       NEW                              OLD");
        for (x, y) in new.local_rotation.iter().zip(&old.local_rotation) {
            line!("          {}     {}", row(x, 10, 7), row(y, 10, 7));
        }
        if (new.index < 0) != (old.index < 0) {
            let kind = if new.index < 0 { "NEGATIVE" } else { "POSITIVE" };
            line!(" ****** IATNR IN STRUCT_ST CHANGED TO A {kind} NUMBER ******");
        }
        let lm: Vec<String> = site.harmonics.iter().map(|(l, m)| format!("{l:2}{m:2}")).collect();
        line!("lm:{}", lm.join(" "));
        line!(" ==============================================");
    }
    for (i, mult, order) in a.inconsistent_sites() {
        line!(" ---------- ERROR ------------------");
        line!(
            " ERROR: (multiplicity of atom{:12} )*(number of pointgroup-operations)",
            i + 1
        );
        line!(" ERROR: is NOT = (number of spacegroup-operations)");
        line!(" ERROR: MULT:{mult:12}  ISYM:{order:12}  NSYM{:12}", g.operations.len());
        line!(" ERROR: Check your struct file with    x sgroup ");
        line!(" ---------- ERROR ------------------");
    }
    Ok(w)
}

/// Contents of `case.in2_sy`: the lattice harmonics of every site, and GMAX.
pub fn in2_sy(a: &Analysis) -> String {
    let mut w = String::new();
    for site in &a.sites {
        for (l, m) in &site.harmonics {
            let _ = write!(w, "{l:3}{m:2}");
        }
        w.push('\n');
    }
    let _ = writeln!(w, "{:6.2}          GMAX", a.gmax);
    let _ = writeln!(w, "NOFILE        FILE/NOFILE  write recprlist");
    w
}

/// `case.struct_st` as the original writes it: the struct file with the site symmetries, local rotation
/// matrices and operations that were found. The original does not write the whole file anew: it copies the
/// first three lines and the line of every atom with its name, sphere and atomic number from the file it
/// read, each cut or filled with blanks to 79 characters. `original` is that file.
///
/// # Errors
/// If a number does not fit the format of the file.
pub fn struct_st(original: &[u8], a: &Analysis) -> Result<Vec<u8>> {
    let text = a.structure.to_struct_file()?;
    let old: Vec<&[u8]> = original.split(|b| *b == b'\n').collect();
    let mut w = Vec::with_capacity(text.len() + 64);
    for (n, line) in text.lines().enumerate() {
        let copied = n < 3 || line.get(10..15) == Some(" NPT=");
        match old.get(n).filter(|_| copied) {
            Some(theirs) => {
                let theirs = theirs.strip_suffix(b"\r").unwrap_or(theirs);
                w.extend(theirs.iter().copied().chain(std::iter::repeat(b' ')).take(79));
            }
            None => w.extend_from_slice(line.as_bytes()),
        }
        w.push(b'\n');
    }
    Ok(w)
}
