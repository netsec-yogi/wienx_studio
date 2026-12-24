//! Files written by `kgen`: `case.klist`, `case.kgen`, `case.outputkgen`, `case.outputkgenhf`.

use crate::kmesh::{Density, KMesh};
use std::fmt::Write as _;
use wien2k_core::fortran::{fixed_or_stars as f, int_or_stars, list_real, scientific};
use wien2k_core::Result;
use wien2k_crystal::Structure;
use wien2k_geometry::Lattice;

/// Tetrahedra per record of `case.kgen`; readers rely on it.
const RECORD: usize = 101;

/// Contents of `case.klist`.
pub fn klist(k: &KMesh, density: Density) -> String {
    let mut w = String::new();
    for (i, p) in k.points.iter().enumerate() {
        let [x, y, z] = p.listed;
        let _ = write!(w, "{:10}{x:10}{y:10}{z:10}{:10}{}", i + 1, k.divisor, f(p.weight, 5, 1));
        if i == 0 {
            // Default energy window, requested number of points and divisions: information only.
            let requested = match density {
                Density::Total(n) => i64::from(n),
                Density::Divisions(_) => 0,
                Density::Spacing(_) => -1,
            };
            let n = k.divisions.map(|n| int_or_stars(n.into(), 3)).concat();
            let _ = write!(w, " -7.0  1.5  {requested:8} k, div: ({n})");
        }
        w.push('\n');
    }
    w.push_str("END\n\n");
    w
}

/// Contents of `case.kgen`: multiplicity and corners of every irreducible tetrahedron.
pub fn tetrahedra(k: &KMesh) -> String {
    let count = k.tetrahedra.len();
    let mut w = format!(
        "{:10}{count:10}{}{RECORD:10}{:10}\n",
        k.points.len(),
        scientific(k.tetrahedron_volume(), 20, 12),
        count.div_ceil(RECORD)
    );
    for record in k.tetrahedra.chunks(RECORD) {
        let mut numbers: Vec<u32> = record
            .iter()
            .flat_map(|t| std::iter::once(t.multiplicity).chain(t.corners.map(|c| c + 1)))
            .collect();
        numbers.resize(5 * RECORD, 0);
        for line in numbers.chunks(6) {
            for n in line {
                let _ = write!(w, "{n:10}");
            }
            w.push('\n');
        }
    }
    w
}

/// Contents of `case.outputkgen`: a summary. The original also prints every mesh point.
pub fn log(k: &KMesh) -> String {
    let mut w = String::from("    G1        G2        G3\n");
    for l in 0..3 {
        let _ = writeln!(w, " {}", k.reciprocal.map(|g| f(g[l], 10, 6)).concat());
    }
    for (i, m) in k.rotations.iter().enumerate() {
        let _ = writeln!(w, " SYMMETRY MATRIX NR.{:3}  {:?}", i + 1, m);
    }
    let _ = writeln!(w, "  SUBMESH {}SHIFTED", if k.shifted { "" } else { "NOT " });
    let [a, b, c] = k.divisions;
    let mesh: u64 = k.divisions.iter().map(|n| u64::from(*n)).product();
    let _ = writeln!(w, "  NO. OF MESH POINTS IN THE BRILLOUIN ZONE={mesh:7}");
    let _ = writeln!(
        w,
        "  DIVISION OF RECIPROCAL LATTICE VECTORS (INTERVALS)={a:5}{b:5}{c:5}"
    );
    let _ = writeln!(w, "  NO. OF INEQUIVALENT K-POINTS {:5}", k.points.len());
    let _ = writeln!(w, " NUMBER OF DIFFERENT TETRAHEDRA:{:6}", k.tetrahedra.len());
    // init_lapw reads the divisions from this line. The last number is unused.
    let _ = writeln!(
        w,
        " NKP,NDIV,afact {:12}{a:12}{b:12}{c:12}{}",
        k.points.len(),
        list_real(1.0)
    );
    let _ = writeln!(w, "  internal and cartesian k-vectors, weight:");
    for p in &k.points {
        let row = |v: [f64; 3]| v.map(|x| f(x, 10, 5)).concat();
        let _ = writeln!(
            w,
            "{}          {}{}",
            row(p.internal),
            row(p.cartesian),
            f(p.weight, 10, 4)
        );
    }
    w
}

/// Contents of `case.outputkgenhf`, used by hybrid functionals: all mesh points in the range of two
/// reciprocal cells each way, with the first equivalent one.
///
/// # Errors
/// If the lattice is invalid.
pub fn hybrid(k: &KMesh, s: &Structure) -> Result<String> {
    let lattice = Lattice::new(s)?;
    let n = k.divisions.map(i64::from);
    let offset = if k.shifted { 0.5 } else { 0.0 };
    let shift = i32::from(k.shifted);
    let mut first = vec![0usize; k.points.len()];
    let (mut count, mut different) = (0, 0);
    let mut lines = String::new();
    for i in -2 * n[0]..=2 * n[0] {
        for j in -2 * n[1]..=2 * n[1] {
            for l in -2 * n[2]..=2 * n[2] {
                count += 1;
                let cell = [i.rem_euclid(n[0]), j.rem_euclid(n[1]), l.rem_euclid(n[2])];
                let point = k.map[(((cell[0] * (n[1] + 1)) + cell[1]) * (n[2] + 1) + cell[2]) as usize] as usize;
                if first[point] == 0 {
                    first[point] = count;
                    different += 1;
                }
                let internal: [f64; 3] = std::array::from_fn(|a| ([i, j, l][a] as f64 + offset) / n[a] as f64);
                let v = if lattice.orthogonal {
                    std::array::from_fn(|c| {
                        let b = &k.reciprocal;
                        let x = b[0][c] * internal[0] + b[1][c] * internal[1] + b[2][c] * internal[2];
                        x * lattice.lengths[c] / (2.0 * std::f64::consts::PI)
                    })
                } else {
                    internal
                };
                let index = [i, j, l].map(|x| int_or_stars(x, 4)).concat();
                let _ = writeln!(
                    lines,
                    "{index} {} {}",
                    v.map(|x| f(x, 15, 10)).concat(),
                    int_or_stars(first[point] as i64, 6)
                );
            }
        }
    }
    let divisions = n.map(|x| int_or_stars(x, 4)).concat();
    let mut w = format!(
        "{} {}{divisions}{shift:2}{shift:2}{shift:2} {:2}\n{lines}",
        int_or_stars(count as i64, 8),
        int_or_stars(different, 6),
        k.rotations.len()
    );
    for m in &k.rotations {
        for j in 0..3 {
            let _ = writeln!(w, "{:2}{:2}{:2}", m[0][j], m[1][j], m[2][j]);
        }
        w.push('\n');
    }
    Ok(w)
}
