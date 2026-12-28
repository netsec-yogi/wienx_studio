//! The irreducible representations of the eigenstates at every k-point of `case.vector` (`irrep` of WIEN2k,
//! by C. Persson): the operations of the crystal that leave the k-point where it is make its point group, and
//! the trace of every such operation between the states of one energy is a character of that group.
//!
//! Without spin-orbit coupling only: the eigenvectors of the two spin components that `lapwso` writes are not
//! read. The files `case.irrep` and `case.outputir` are written as the original writes them.
//!
//! As in the original, only the plane waves of an eigenvector are used (the coefficients of the local orbitals
//! are left out and the rest is normalised), real eigenvectors and all phases are rounded to single precision,
//! and a k-point on the surface of the Brillouin zone of a crystal with screw axes or glide planes gets no
//! names where the representation is not that of the point group times a phase.

mod classes;
pub mod connect;
mod operations;
mod tables;

use crate::valence::vector::{Reader, Source};
use num_complex::Complex64;
pub use operations::Operations;
use operations::{fixed, single};
pub use tables::Table;
use wienx_core::fortran::int_or_stars;
use wienx_core::{Error, Result};
use wienx_crystal::Structure;

use std::f64::consts::PI;
/// Eigenvalues closer than this (in Ry) are one level (`TOLDG`).
const SAME_ENERGY: f32 = 0.5e-5;
/// Levels of more states than this get no name (`MAXDG`).
const MOST_STATES: usize = 6;
/// A level is the sum of at most this many irreducible representations (`MAXIRDG`).
const MOST_PARTS: usize = 4;

fn stop(message: &str) -> Error {
    Error::Invalid(format!("irrep: {message}"))
}

/// A level of a k-point: states of one energy.
#[derive(Debug, Clone, PartialEq)]
pub struct Level {
    /// The number of its first band, from 1.
    pub band: usize,
    /// How many bands it holds.
    pub states: usize,
    /// The energy of its first band in Ry.
    pub energy: f64,
    /// The irreducible representations it is the sum of, as numbers of Koster et al. (negative: odd under the
    /// inversion) with their dimensions; empty where none was found.
    pub parts: Vec<(i32, usize)>,
    /// Their names (`G1`, `G5+`), in the same order.
    pub names: Vec<String>,
}

/// What was found at one k-point.
#[derive(Debug, Clone, PartialEq)]
pub struct Point {
    /// The k-vector in the units of `case.klist`.
    pub k: [f64; 3],
    /// Its name in `case.klist`.
    pub name: String,
    /// The point group of the k-point (`C4v`).
    pub group: String,
    /// The operations of the group, as numbers of `case.struct` from 1.
    pub operations: Vec<usize>,
    /// False where the representations are not those of the point group times a phase: the levels have no names.
    pub named: bool,
    /// The levels in the order of their energy. Levels of more than six states are left out.
    pub levels: Vec<Level>,
}

/// The two files of `irrep` and what they tell.
#[derive(Debug, Clone)]
pub struct Files {
    /// `case.irrep`: what `spaghetti` reads.
    pub irrep: String,
    /// `case.outputir`, without the line of the time used at its end.
    pub output: String,
    /// Per k-point what was found.
    pub points: Vec<Point>,
}

/// One k-point as the routines of the original see it.
struct State {
    /// The k-vector times `denominator`, in the units of `case.klist`.
    k: [i64; 3],
    denominator: i64,
    /// Of every plane wave `(k + K)` times `denominator`.
    waves: Vec<[i64; 3]>,
    energies: Vec<f64>,
    /// The eigenvectors, normalised over the plane waves.
    vectors: Vec<Vec<Complex64>>,
}

/// The k-vector as integers over one denominator (`kptin.f`): every component is the fraction with the smallest
/// denominator below 8000 that is nearer than 1/8000.
fn fraction(sk: [f64; 3]) -> ([i64; 3], i64) {
    const MSTP: i64 = 8000;
    let step = 1.0 / MSTP as f64;
    let (mut isk, mut id, mut den) = ([0i64; 3], [1i64; 3], 1i64);
    for i in 0..3 {
        let mut j = 1i64;
        while j < MSTP && (j as f64 * sk[i] - (j as f64 * sk[i]).round()).abs() > step {
            j += 1;
        }
        if sk[i].abs() < step {
            isk[i] = 0;
            id[i] = 1;
        } else {
            isk[i] = (j as f64 * sk[i]).round() as i64;
            id[i] = j;
        }
        den = if i == 0 { id[i] } else { den * id[i] };
    }
    for i in 0..3 {
        isk[i] = isk[i] * den / id[i];
    }
    for p in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        while isk.iter().all(|v| v % p == 0) && den % p == 0 {
            for v in &mut isk {
                *v /= p;
            }
            den /= p;
        }
    }
    (isk, den)
}

/// The translations of the symmetry operations as the original reads them: the first ten characters of a field
/// of eleven, so that the eighth decimal is lost (a translation written as `-0.00000001` is zero, one third is
/// 0.3333333).
fn translations(text: &str, structure: &Structure) -> Result<Vec<[f64; 3]>> {
    let lines: Vec<&str> = text.lines().collect();
    let first = 4 + structure.sites.iter().map(|s| s.positions.len() + 5).sum::<usize>() + 1;
    (0..structure.operations.len())
        .map(|i| {
            let mut t = [0.0; 3];
            for (row, v) in t.iter_mut().enumerate() {
                let line = lines.get(first + 4 * i + row).copied().unwrap_or("");
                let field = line.get(6..line.len().min(16)).unwrap_or("").trim();
                *v = if field.is_empty() {
                    Some(0.0)
                } else {
                    wienx_core::fortran::read_real(field)
                }
                .ok_or_else(|| {
                    stop(&format!(
                        "the translation of symmetry operation {} cannot be read",
                        i + 1
                    ))
                })?;
            }
            Ok(t)
        })
        .collect()
}

/// The matrix that turns the units of `case.klist` of a lattice into the primitive vectors of its reciprocal
/// lattice (`DB1` of the original).
pub(crate) fn to_primitive(lattice: &str, angles: [f64; 3]) -> Result<operations::M3> {
    let (br1, br2) = operations::lattice(&format!("{lattice:<4.4}"), angles)?;
    Ok(operations::product(&operations::inverse(&br2)?, &br1))
}

/// The irreducible representations of all k-points of a file of eigenvectors.
///
/// `complex` tells whether `lapw1c` wrote the file, `spin_polarized` whether it is the file of one of two spins
/// (the original prints this if one of its files is named `vectorup`, which holds for `-up` and for `-dn`), `stamp` is the date for the first line of both files.
///
/// # Errors
/// If a file cannot be read, and wherever the original stops: operations that are no group, a point group that
/// is not recognised, classes that cannot be named.
pub fn irrep(structure: &str, vector: Source<'_>, complex: bool, spin_polarized: bool, stamp: &str) -> Result<Files> {
    let text = structure;
    let structure: Structure = text.parse()?;
    let head = format!("### {stamp}\n\n");
    let (mut out5, mut out6) = (head.clone(), head);
    let rotation: Vec<[[i32; 3]; 3]> = structure.operations.iter().map(|o| o.rotation).collect();
    let translation = translations(text, &structure)?;
    if rotation.len() > 48 {
        return Err(stop("more than 48 symmetry operations"));
    }
    let shifted = translation
        .iter()
        .any(|t| t[0].abs() + t[1].abs() + t[2].abs() > single(1e-8));
    let inversion = rotation.contains(&[[-1, 0, 0], [0, -1, 0], [0, 0, -1]]);
    let lattice = format!("{:<4.4}", structure.lattice);
    let (br1, br2) = operations::lattice(&lattice, structure.angles)?;
    if lattice.starts_with("CXZ") && br1[0][1] != 0.0 {
        // the original writes this to the screen, which is the same unit
        out6 += "   gamma not equal 90\n";
    }
    let dr1 = operations::inverse(&br1)?;
    let dr2 = operations::inverse(&br2)?;
    let db1 = operations::product(&dr2, &br1);
    // the head of the file of eigenvectors: how many local orbitals close every eigenvector
    let (mut reader, energies) = Reader::new(vector, structure.sites.len(), complex)?;
    let mut local = 0;
    for (site, elo) in structure.sites.iter().zip(&energies.elo) {
        for (l, slots) in elo.iter().enumerate() {
            for e in slots.iter().take(2) {
                if *e < 995.0 {
                    local += (2 * l + 1) * site.positions.len();
                }
            }
        }
    }
    let title: String = structure.title.chars().take(40).collect();
    out6 += &format!(" {title:<40}\n {lattice} lattice\n");
    if complex == inversion {
        let what = if inversion {
            "case.in1c exists, but inversion symmetry in case.struct"
        } else {
            "case.in1 exists, but no inversion symmetry in case.struct"
        };
        out6 += &format!(
            "\n\n WARNING: {what}\n WARNING: {what}\n Although irrep does not use input from case.in1(c), the \
             program\n uses case.in1(c) to determine if complex eigenvectors or not.\n\n\n"
        );
    }
    out6 += if shifted {
        " Non-symmorphic crystal"
    } else {
        " Symmorphic crystal"
    };
    out6 += if inversion {
        " with inversion symmetry\n"
    } else {
        " without inversion symmetry\n"
    };
    out6 += if complex {
        " Complex eigenfunctions\n"
    } else {
        " Real eigenfunctions\n"
    };
    out6 += " No spin-orbit eigenfunctions\n";
    out6 += if spin_polarized {
        " Spin-polarization\n"
    } else {
        " No spin-polarization\n"
    };
    let matrix = |m: &operations::M3| {
        m.iter()
            .map(|r| format!("{}{}{}\n", fixed(r[0], 7, 4), fixed(r[1], 7, 4), fixed(r[2], 7, 4)))
            .collect::<String>()
    };
    out6 += "\n\n Transformations:\n From k-list in lapw1 to Cartesian coord. system (BR1)\n";
    out6 += &matrix(&br1);
    out6 += "\n From k-list in lapw1 to prim. reciprocal space  (DB1)\n";
    out6 += &matrix(&db1);
    out6.push('\n');
    let ops = Operations::new(rotation, translation, &br1, &dr1)?;
    out6 += &ops.print();

    let mut points = Vec::new();
    let mut number = 0;
    while let Some(point) = reader.next_point()? {
        number += 1;
        let waves = point
            .indices
            .len()
            .checked_sub(local)
            .ok_or_else(|| stop("a k-point has fewer basis functions than the crystal has local orbitals"))?;
        let (k, denominator) = fraction(point.k);
        let mut vectors = point.vectors;
        for v in &mut vectors {
            if !complex {
                for c in v.iter_mut() {
                    *c = Complex64::new(f64::from(c.re as f32), 0.0);
                }
            }
            let mut sum = 0.0;
            for c in &v[..waves] {
                sum = sum + c.norm().powi(2) + 0.0;
            }
            let root = sum.sqrt();
            for c in &mut v[..waves] {
                // a complex number over a real one, as the original divides (the divisor is made complex)
                *c = Complex64::new((c.re + c.im * 0.0) / root, (c.im - c.re * 0.0) / root);
            }
        }
        let state = State {
            k,
            denominator,
            waves: point.indices[..waves]
                .iter()
                .map(|g| [0, 1, 2].map(|j| i64::from(g[j]) * denominator + k[j]))
                .collect(),
            energies: point.energies,
            vectors,
        };
        out6 += &format!(
            "\n{}\n\n\nknum ={}    kname= {:<10.10}\nk ={}{}{}\n\n",
            "*".repeat(80),
            int_or_stars(number, 3),
            point.name,
            fixed(point.k[0], 9, 6),
            fixed(point.k[1], 9, 6),
            fixed(point.k[2], 9, 6)
        );
        points.push(one_point(
            &ops,
            &db1,
            &state,
            number,
            point.k,
            &point.name,
            &mut out5,
            &mut out6,
        )?);
    }
    Ok(Files {
        irrep: out5,
        output: out6,
        points,
    })
}

/// The levels of a k-point: where one ends and the next begins.
fn levels(energies: &[f64]) -> Vec<(usize, usize)> {
    let (mut out, mut ie) = (Vec::new(), 0);
    while ie < energies.len() {
        let mut nd = 1;
        while ie + nd < energies.len() && energies[ie + nd] - energies[ie] < f64::from(SAME_ENERGY) {
            nd += 1;
        }
        out.push((ie, nd));
        ie += nd;
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn one_point(
    ops: &Operations,
    db1: &operations::M3,
    state: &State,
    number: i64,
    sk: [f64; 3],
    name: &str,
    out5: &mut String,
    out6: &mut String,
) -> Result<Point> {
    let den = state.denominator as f64;
    // the operations that leave k where it is, but for a vector of the reciprocal lattice (kgroup.f)
    let group: Vec<usize> = (0..ops.rotation.len())
        .filter(|i| {
            let inv = &ops.inverse[*i];
            let ikr = [0, 1, 2].map(|c| {
                state.k[0] * i64::from(inv[0][c])
                    + state.k[1] * i64::from(inv[1][c])
                    + state.k[2] * i64::from(inv[2][c])
                    - state.k[c]
            });
            let test: f64 = (0..3)
                .map(|r| {
                    let d = (db1[r][0] * ikr[0] as f64 + db1[r][1] * ikr[1] as f64 + db1[r][2] * ikr[2] as f64) / den;
                    (d.round() - d).abs()
                })
                .fold(0.0, |a, b| a + b);
            test <= single(1e-6)
        })
        .collect();
    let (table, class_count) = classes::point_group(ops, &group)?;
    *out6 += &table.print(group.len(), class_count);
    // is the representation that of the point group times a phase? (crwcnd.f)
    let mut named = true;
    for (a, i) in group.iter().enumerate() {
        for j in &group[a..] {
            let (r, t) = (&ops.rotation[*i], &ops.translation[*j]);
            let mut ag = 0.0;
            for ii in 0..3 {
                let rt = f64::from(r[ii][0]) * t[0] + f64::from(r[ii][1]) * t[1] + f64::from(r[ii][2]) * t[2] - t[ii];
                ag -= 2.0 * PI * state.k[ii] as f64 * rt / den;
            }
            if (ag.cos() - 1.0).powi(2) + ag.sin().powi(2) > single(1.0e-12) {
                named = false;
            }
        }
    }
    let k_line = format!(
        "{}{}{}{} # k number, k-vector\n",
        int_or_stars(number, 6),
        fixed(sk[0], 10, 6),
        fixed(sk[1], 10, 6),
        fixed(sk[2], 10, 6)
    );
    let group_line = |name: &str, order: usize, count: usize| {
        format!(
            "   {name}{order:3}{count:10}{}{}\n",
            " ".repeat(17),
            " # pnt-grp, no symm.ops, no classes"
        )
    };
    let mut point = Point {
        k: sk,
        name: name.trim_end().to_string(),
        group: table.name.trim_end().to_string(),
        operations: group.iter().map(|i| i + 1).collect(),
        named,
        levels: Vec::new(),
    };
    let ne = state.energies.len();
    if !named {
        *out6 += "\n       Non-symmorphic crystal and k-point at the BZ surface:\n       IR of the space group for \
                  this k-point cannot simple \n       be expressed as IR of the corresponding point group  \n       \
                  times a phase factor, since exp(-i*k(Ri*tj-tj)) not 1\n       for all pair of {Ri|ti} and \
                  {Rj|tj}.\n\n\n";
        *out6 += "\n       WILL BE IMPLEMENTED\n\n";
        *out5 += &k_line;
        *out5 += &group_line("Nop", 1, 1);
        for i in &group {
            if ops.rotation[*i] == [[1, 0, 0], [0, 1, 0], [0, 0, 1]] {
                *out5 += &format!("\n   E   \n{:3}", i + 1);
            }
        }
        out5.push('\n');
        for (ie, nd) in levels(&state.energies) {
            if nd > MOST_STATES {
                continue;
            }
            if ie == 0 {
                *out5 += &format!("{ne:10}\n");
            }
            for (b, energy) in state.energies.iter().enumerate().skip(ie).take(nd) {
                *out5 += &format!("{:10}{nd:10}{}", b + 1, fixed(*energy, 10, 6));
                *out5 += "    0  0    0  0    0  0    0  0\n";
            }
            point.levels.push(Level {
                band: ie + 1,
                states: nd,
                energy: state.energies[ie],
                parts: Vec::new(),
                names: Vec::new(),
            });
        }
        return Ok(point);
    }
    let named_classes = classes::classes(ops, &group, &table)?;
    let class_of = |i: usize| named_classes.name[i];
    // pairs of representations that time reversal makes one level, and the phase of every class (trsyma.f)
    let zero = Complex64::new(0.0, 0.0);
    let mut phase = vec![zero; ops.rotation.len()];
    let (mut widest, mut pairs) = (0, 0);
    let told = single(5.0e-8) * group.len() as f64;
    for i in 0..table.single {
        for j in i + 1..table.single {
            let (mut sumt, mut sumi) = (0.0, 0.0);
            widest = 1;
            for class in 0..table.single {
                let mut members = 0;
                for g in &group {
                    if class_of(*g) == table.class(class) {
                        members += 1;
                        let t = &ops.translation[*g];
                        let arg = -2.0
                            * PI
                            * (state.k[0] as f64 * t[0] / den
                                + state.k[1] as f64 * t[1] / den
                                + state.k[2] as f64 * t[2] / den);
                        phase[*g] = Complex64::new(f64::from(arg.cos() as f32), f64::from(arg.sin() as f32));
                        sumt += ((phase[*g] * table.characters[i][class]).conj()
                            - phase[*g] * table.characters[j][class])
                            .norm();
                        sumi += (phase[*g] * table.characters[j][class]).im.abs();
                    }
                }
                widest = widest.max(members);
            }
            if sumt.abs() < told && sumi > told {
                pairs += 1;
                if pairs == 1 {
                    *out6 += "\n       Due to time-reversal symmetry, the following pairs\n       of irreducible \
                              representations are degenerate:\n       ";
                }
                *out6 += &format!("({} and {}); ", table.label(i), table.label(j));
            }
        }
    }
    *out5 += &k_line;
    *out5 += &group_line(table.name, group.len(), table.single);
    *out6 += if named_classes.axes[0].is_none() {
        "\n\nclass, symmetry ops, exp(-i*k*taui)"
    } else {
        "\n\nclass, symmetry ops, exp(-i*k*taui),  main axes"
    };
    let mut last = zero;
    for class in 0..table.single {
        let (mut members, mut axis) = (0, None);
        for g in &group {
            if class_of(*g) == table.class(class) {
                members += 1;
                if members == 1 {
                    let text = String::from_utf8_lossy(&class_of(*g)).into_owned();
                    *out5 += &format!("\n {text}\n{:3}", g + 1);
                    *out6 += &format!("\n{text} {:2}", g + 1);
                    last = phase[*g];
                } else {
                    *out5 += &format!("{:3}", g + 1);
                    *out6 += &format!("{:3}", g + 1);
                    if (phase[*g] - last).norm() > single(5.0e-8) {
                        *out6 += &format!(
                            " WARNING: PH=({}{}) PHold=({}{})\n{:12}{:12} {}\n Phase not equal for all elements in the class \n",
                            fixed(phase[*g].re, 8, 5),
                            fixed(phase[*g].im, 8, 5),
                            fixed(last.re, 8, 5),
                            fixed(last.im, 8, 5),
                            group.iter().position(|x| x == g).map_or(0, |p| p + 1),
                            g + 1,
                            text_of(&class_of(*g))
                        );
                    }
                }
                for (which, a) in named_classes.axes.iter().enumerate() {
                    if *a == Some(*g) {
                        axis = Some(which);
                    }
                }
            }
        }
        let to = 14.max(3 * widest);
        if to >= 3 * members {
            *out6 += &" ".repeat(to + 1 - 3 * members);
        }
        *out6 += &format!(" ({:+5.2}{:+5.2}i)", last.re, last.im);
        if let Some(a) = axis.and_then(|w| named_classes.axes[w]) {
            let r = &ops.axis[a];
            *out6 += &format!("  ({},{},{})", fixed(r[0], 6, 3), fixed(r[1], 6, 3), fixed(r[2], 6, 3));
        }
    }
    out5.push('\n');
    *out6 += "\n\nbnd ndg  eigval     E  ";
    for class in 1..table.single {
        let first = group
            .iter()
            .find(|g| class_of(**g) == table.class(class))
            .ok_or_else(|| {
                stop(&format!(
                    "no operation of the k-point is of the class {}",
                    text_of(&table.class(class))
                ))
            })?;
        *out6 += &format!("      {}", text_of(&class_of(*first)));
    }
    out6.push('\n');
    // where every operation takes a plane wave, and the phase it gets (rotkv.f)
    let index: std::collections::HashMap<[i64; 3], usize> =
        state.waves.iter().enumerate().rev().map(|(i, w)| (*w, i)).collect();
    let nv = state.waves.len();
    let mut target = vec![vec![0usize; nv]; group.len()];
    let mut wave_phase = vec![vec![zero; nv]; group.len()];
    for (ig, g) in group.iter().enumerate() {
        let (inv, t) = (&ops.inverse[*g], &ops.translation[*g]);
        for (n, w) in state.waves.iter().enumerate() {
            let turned = [0, 1, 2]
                .map(|j| w[0] * i64::from(inv[0][j]) + w[1] * i64::from(inv[1][j]) + w[2] * i64::from(inv[2][j]));
            let to = *index.get(&turned).ok_or_else(|| {
                stop(&format!(
                    "operation {} takes a plane wave of k-point {number} to one that is not in its basis (rotkv: cannot find (k+K)inv(Ri))",
                    g + 1
                ))
            })?;
            target[ig][n] = to;
            let mut ag = 0.0;
            for j in 0..3 {
                ag -= 2.0 * PI * (state.waves[to][j] - state.k[j]) as f64 * t[j] / den;
            }
            wave_phase[ig][n] = Complex64::new(f64::from(ag.cos() as f32), f64::from(ag.sin() as f32));
        }
    }
    // the characters (chrct.f) and the representations they are the sum of (wrtir.f)
    let tol = single(5.0e-3);
    let nir = table.single;
    for (ie, nd) in levels(&state.energies) {
        *out6 += &format!("{:3}{nd:3}{}", ie + 1, fixed(state.energies[ie], 10, 6));
        if nd > MOST_STATES {
            continue;
        }
        let mut character = vec![zero; ops.rotation.len()];
        for (ig, g) in group.iter().enumerate() {
            let mut x = zero;
            for v in &state.vectors[ie..ie + nd] {
                let mut sum = zero;
                for i in 0..nv {
                    sum = sum + v[target[ig][i]].conj() * (v[i] * wave_phase[ig][i]) + zero;
                }
                x += sum;
            }
            character[*g] = x;
        }
        let mut of_class = vec![zero; nir];
        for (class, slot) in of_class.iter_mut().enumerate() {
            let (mut members, mut old, mut before) = (0, zero, 0);
            for g in &group {
                if class_of(*g) == table.class(class) {
                    members += 1;
                    let x = character[*g];
                    if members == 1 {
                        *slot = x;
                        *out6 += &format!("{}{:+5.2}i ", fixed(x.re, 5, 2), x.im);
                    } else if (x - old).norm() > tol {
                        *out6 += &format!(
                            " STOP: X=({}{}) Xold=({}{})\n{:12}{:12}    {}\n X not equal for all elements in the class \n",
                            fixed(x.re, 8, 5),
                            fixed(x.im, 8, 5),
                            fixed(old.re, 8, 5),
                            fixed(old.im, 8, 5),
                            before,
                            g + 1,
                            text_of(&class_of(*g))
                        );
                    }
                    old = x;
                    before = g + 1;
                }
            }
        }
        // sums of one, two, three and four representations
        let mut found: Option<Vec<usize>> = None;
        'parts: for count in 1..=MOST_PARTS {
            let mut pick = [0usize; MOST_PARTS];
            for i2 in 0..nir.pow(count as u32) {
                pick[0] = i2 % nir + 1;
                for (i3, p) in pick.iter_mut().enumerate().take(count).skip(1) {
                    if i2 % nir.pow(i3 as u32) == 0 {
                        *p += 1;
                        if *p > nir {
                            *p = 1;
                        }
                    }
                }
                let mut dsum = 0.0;
                for (class, x) in of_class.iter().enumerate() {
                    let mut z = zero;
                    for p in &pick[..count] {
                        z += table.characters[p - 1][class];
                    }
                    dsum += (x - z).norm();
                }
                if dsum < tol * nir as f64 {
                    found = Some(pick[..count].iter().rev().map(|p| p - 1).collect());
                    break 'parts;
                }
            }
        }
        let mut level = Level {
            band: ie + 1,
            states: nd,
            energy: state.energies[ie],
            parts: Vec::new(),
            names: Vec::new(),
        };
        match &found {
            None => *out6 += "??\n",
            Some(rows) => {
                for (n, row) in rows.iter().enumerate() {
                    *out6 += if n == 0 { "=" } else { " + " };
                    let text = &table.rows[*row];
                    *out6 += &String::from_utf8_lossy(&text[..if text[2] == b' ' { 2 } else { 3 }]);
                    let digit = |b: u8| i32::from(b.wrapping_sub(b'0'));
                    // the number in the name; the original loses the sign of an odd one with two digits
                    let koster = match (text[2], text[3]) {
                        (b' ' | b'+', _) => digit(text[1]),
                        (b'-', _) => -digit(text[1]),
                        (_, b' ' | b'-' | b'+') => 10 * digit(text[1]) + digit(text[2]),
                        _ => return Err(stop("the name of an irreducible representation has no number")),
                    };
                    // the original looks the dimension up in the row of that number
                    let dimension = table
                        .characters
                        .get(koster.unsigned_abs() as usize - 1)
                        .map(|row| row[0])
                        .ok_or_else(|| {
                            stop("the name of an irreducible representation has a number outside the table")
                        })?;
                    let states = dimension.re.round();
                    if (states - dimension.norm()).abs() > 0.1 {
                        return Err(stop(
                            "the dimension of an irreducible representation is no whole number",
                        ));
                    }
                    level.parts.push((koster, states as usize));
                    level.names.push(table.label(*row));
                }
                out6.push('\n');
            }
        }
        if ie == 0 {
            *out5 += &format!("{ne:10}\n");
        }
        for (b, energy) in state.energies.iter().enumerate().skip(ie).take(nd) {
            *out5 += &format!("{:10}{nd:10}{}", b + 1, fixed(*energy, 10, 6));
            if level.parts.is_empty() {
                *out5 += "    0  0    0  0    0  0    0  0\n";
            } else {
                for n in 0..MOST_PARTS {
                    let (koster, states) = level.parts.get(n).copied().unwrap_or((0, 0));
                    *out5 += &format!("  {koster:3}{states:3}");
                }
                out5.push('\n');
            }
        }
        point.levels.push(level);
    }
    Ok(point)
}

fn text_of(name: &[u8; 6]) -> String {
    String::from_utf8_lossy(name).into_owned()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A simple cubic crystal of one atom with all 48 operations of the cube.
    fn cube() -> String {
        let mut text = String::from(
            "cube\nP   LATTICE,NONEQUIV.ATOMS:  1\nMODE OF CALC=RELA unit=bohr\n  5.000000  5.000000  5.000000 90.000000 90.000000 90.000000\n\
             ATOM  -1: X=0.00000000 Y=0.00000000 Z=0.00000000\n          MULT= 1          ISPLIT= 2\n\
             Al         NPT=  781  R0=0.00010000 RMT=    2.0000   Z: 13.0\n\
             LOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000\n                     0.0000000 1.0000000 0.0000000\n                     0.0000000 0.0000000 1.0000000\n\
             \x20 48      NUMBER OF SYMMETRY OPERATIONS\n",
        );
        let mut n = 0;
        for p in [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] {
            for signs in 0..8 {
                for (row, column) in p.iter().enumerate() {
                    let mut m = [0; 3];
                    m[*column] = if signs >> row & 1 == 1 { -1 } else { 1 };
                    text += &format!("{:2}{:2}{:2} 0.00000000\n", m[0], m[1], m[2]);
                }
                n += 1;
                text += &format!("{n:8}\n");
            }
        }
        text
    }

    fn record(payload: &[u8]) -> Vec<u8> {
        let n = (payload.len() as u32).to_le_bytes();
        [&n[..], payload, &n[..]].concat()
    }

    /// A file of real eigenvectors of one atom without local orbitals, with one k-point.
    fn vector(k: [f64; 3], waves: &[[i32; 3]], states: &[(f64, Vec<f64>)]) -> Vec<u8> {
        let reals = |v: &[f64]| v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>();
        let mut data = [record(&reals(&[0.3; 11])), record(&reals(&[999.0; 12]))].concat();
        let mut head = reals(&k);
        head.extend_from_slice(b"          ");
        head.extend_from_slice(&(waves.len() as i32).to_le_bytes());
        head.extend_from_slice(&(states.len() as i32).to_le_bytes());
        head.extend_from_slice(&1.0f64.to_le_bytes());
        data.extend(record(&head));
        data.extend(record(
            &waves
                .iter()
                .flatten()
                .flat_map(|i| i.to_le_bytes())
                .collect::<Vec<u8>>(),
        ));
        for (n, (energy, v)) in states.iter().enumerate() {
            let mut label = ((n + 1) as i32).to_le_bytes().to_vec();
            label.extend_from_slice(&energy.to_le_bytes());
            data.extend(record(&label));
            data.extend(record(&reals(v)));
        }
        data
    }

    const STAR: [[i32; 3]; 7] = [
        [0, 0, 0],
        [1, 0, 0],
        [-1, 0, 0],
        [0, 1, 0],
        [0, -1, 0],
        [0, 0, 1],
        [0, 0, -1],
    ];

    /// Plane waves of the first two shells at the centre of the zone of a cube: the constant and the sum of the
    /// six waves are invariant (A1g), the three differences of opposite waves are a vector (T1u), the two
    /// combinations of the kind x2-y2 and 2z2-x2-y2 are Eg. In the numbering of Koster: G1+, G4-, G3+.
    #[test]
    fn plane_waves_at_the_centre_of_a_cube() {
        let states = vec![
            (0.0, vec![1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
            (0.5, vec![0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]),
            (0.6, vec![0.0, 1.0, -1.0, 0.0, 0.0, 0.0, 0.0]),
            (0.6, vec![0.0, 0.0, 0.0, 1.0, -1.0, 0.0, 0.0]),
            (0.6, vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, -1.0]),
            (0.7, vec![0.0, 1.0, 1.0, -1.0, -1.0, 0.0, 0.0]),
            (0.7, vec![0.0, -1.0, -1.0, -1.0, -1.0, 2.0, 2.0]),
        ];
        let data = vector([0.0; 3], &STAR, &states);
        let files = irrep(&cube(), Source::Bytes(&data), false, false, "2026-12-26  00:00:00").unwrap();
        let point = &files.points[0];
        assert_eq!(
            (point.group.as_str(), point.operations.len(), point.named),
            ("Oh", 48, true)
        );
        let names: Vec<(usize, usize, &str)> = point
            .levels
            .iter()
            .map(|l| (l.band, l.states, l.names[0].as_str()))
            .collect();
        assert_eq!(names, vec![(1, 1, "G1+"), (2, 1, "G1+"), (3, 3, "G4-"), (6, 2, "G3+")]);
        assert_eq!(point.levels[2].parts, vec![(-4, 3)]);
        assert!(files
            .irrep
            .contains("         3         3  0.600000   -4  3    0  0    0  0    0  0\n"));
        assert!(files.output.contains("  6  2  0.700000 2.00+0.00i -1.00"));
    }

    /// On the line from the centre to a face of the cube the group is C4v: the wave along the line is invariant,
    /// the two differences of opposite waves across it are the two-dimensional representation, and two states
    /// that happen to have one energy are named as a sum.
    #[test]
    fn plane_waves_on_a_fourfold_axis() {
        let states = vec![
            (0.0, vec![1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
            (0.5, vec![0.0, 0.0, 0.0, 1.0, -1.0, 0.0, 0.0]),
            (0.5, vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, -1.0]),
            (0.7, vec![0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
            (0.7, vec![0.0, 0.0, 0.0, 1.0, 1.0, -1.0, -1.0]),
        ];
        let data = vector([0.25, 0.0, 0.0], &STAR, &states);
        let files = irrep(&cube(), Source::Bytes(&data), false, false, "2026-12-26  00:00:00").unwrap();
        let point = &files.points[0];
        assert_eq!((point.group.as_str(), point.operations.len()), ("C4v", 8));
        assert_eq!(point.levels[0].names, vec!["G1"]);
        assert_eq!(
            (point.levels[1].states, point.levels[1].names.clone()),
            (2, vec!["G5".to_string()])
        );
        let sum = &point.levels[2].names;
        assert_eq!(sum.len(), 2);
        assert!(
            sum.contains(&"G1".to_string()) && (sum.contains(&"G3".to_string()) || sum.contains(&"G4".to_string())),
            "{sum:?}"
        );
    }

    #[test]
    fn a_k_vector_as_integers() {
        assert_eq!(fraction([0.5, 0.25, 0.0]), ([2, 1, 0], 4));
        assert_eq!(fraction([1.0 / 3.0, 0.0, 0.123]), ([1000, 0, 369], 3000));
        // three denominators of 1000: their product times a numerator is more than the 32 bits of the original
        // hold, before the common factors are taken out
        assert_eq!(fraction([0.123, 0.457, 0.789]), ([123, 457, 789], 1000));
    }

    #[test]
    fn translations_are_read_as_the_original_reads_them() {
        let text = cube().replace(
            " 1 0 0 0.00000000\n 0 1 0 0.00000000\n 0 0 1 0.00000000",
            " 1 0 0 0.33333333\n 0 1 0-0.00000001\n 0 0 1 0.50000000",
        );
        let structure: Structure = text.parse().unwrap();
        let t = translations(&text, &structure).unwrap();
        assert_eq!(t[0], [0.3333333, 0.0, 0.5]);
        assert!(t[0][1].is_sign_negative());
    }
}
