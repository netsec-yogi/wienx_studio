//! The rules by which the density of spin down of an antiferromagnet follows from that of spin up
//! (`afminput` of WIEN2k): the text of `case.inclmcopy`, which [`crate::spin_copy`] reads.
//!
//! The magnetic order lowers the symmetry: an operation of the structure without moments (the "supergroup")
//! is lost, and it is this operation that turns the atoms with spin up into those with spin down. From it and
//! the struct file of the magnetic structure the rules are worked out: which atoms change places, and, for
//! each such pair, which lattice harmonics of the density change their sign or are exchanged with their
//! partner (cosine and sine combination of the same `L` and `M`) when the density of one atom is taken for the
//! other.
//!
//! For an atom whose site is not cubic the answer is worked out in the local axes of the two atoms, the axes
//! in which their lattice harmonics are defined (the local rotation matrices of the struct file): every
//! harmonic of the list, seen from the other atom through the operation, is expanded in the harmonics of the
//! list by integration over the sphere, and has to be one of them, with a sign. For a cubic site the cases of
//! the original are kept: the operation is turned into a rotation of the spherical harmonics (Euler angles,
//! Wigner matrices), and the entries of that matrix decide.
//!
//! Three differences from the original, on purpose. It takes all local axes for the axes of the crystal,
//! whatever the struct file says, and so gives wrong signs for atoms whose local axes are turned (the F atoms
//! of antiferromagnetic FeF2: 8 changes where there are 6, and a density of spin down that is off by 0.7 % of
//! its largest value; `docs/NUMERICAL_ALGORITHMS.md`, D-34). Where the local axes are those of the crystal, or
//! turned about an axis that the operation keeps, both ways give the same rules.
//!
//! The second: the original moves the identity to the front of the
//! operations of the struct file "for simplicity", and moves the rotations only: the translations stay where
//! they were, so that the operations between the old place of the identity and the front get the translation
//! of their neighbour. With translations that are all zero nothing changes. Here rotation and translation move
//! together (`docs/NUMERICAL_ALGORITHMS.md`, D-33).
//!
//! The third, an addition: an image of an atom is also looked for through the centring translation of a lattice
//! `CXY`, `CXZ` or `CYZ`. The original does that for `F` and `B` only and stops for a base-centred structure
//! whose operation does not put every atom exactly on a position of the file (antiferromagnetic FeF2 in the
//! cell of the WIEN2k example is one).

use crate::angular::{gpoint, real_harmonics, LMAX2};
use crate::lattice::{apply as times, Cell};
use std::fmt::Write as _;
use wienx_core::fortran::fixed_or_stars;
use wienx_core::{Error, Result};
use wienx_crystal::Structure;

/// The largest `L` whose harmonics are examined (`LMAX` of the original).
const LMAX: i32 = 8;

/// The operation that turns spin up into spin down, in lattice coordinates.
#[derive(Clone, Debug, PartialEq)]
pub struct Operation {
    /// Rotation, one inner array for each line.
    pub rotation: [[i32; 3]; 3],
    /// Translation in fractions of the lattice constants.
    pub translation: [f64; 3],
}

impl Operation {
    /// A translation alone.
    #[must_use]
    pub fn shift(translation: [f64; 3]) -> Self {
        Operation {
            rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            translation,
        }
    }
}

/// What the struct file of the structure without moments tells about the operation between the spins.
#[derive(Clone, Debug, PartialEq)]
pub enum FromSupergroup {
    /// Both structures have the same number of operations ("klassengleich"): the operation is a translation
    /// that the magnetic cell has lost, and it has to be given.
    TranslationNeeded,
    /// The first operation of the supergroup whose rotation the magnetic structure does not have
    /// ("translationengleich").
    Found(Operation),
}

/// Looks for the operation between the spins among the operations of the structure without moments.
///
/// # Errors
/// If the two structures have different numbers of operations and still every rotation of the supergroup is
/// one of the magnetic structure.
pub fn from_supergroup(structure: &Structure, supergroup: &Structure) -> Result<FromSupergroup> {
    if structure.operations.len() == supergroup.operations.len() {
        return Ok(FromSupergroup::TranslationNeeded);
    }
    supergroup
        .operations
        .iter()
        .find(|op| structure.operations.iter().all(|own| own.rotation != op.rotation))
        .map(|op| {
            FromSupergroup::Found(Operation {
                rotation: op.rotation,
                translation: op.translation,
            })
        })
        .ok_or_else(|| {
            Error::Invalid(
                "the struct file of the supergroup has no rotation that the magnetic structure lacks: the \
                 operation between the spins cannot be taken from it"
                    .into(),
            )
        })
}

/// `L` and `M` of the lattice harmonics of every atom, from the text of a density file (`case.clmup`).
///
/// # Errors
/// If the file has fewer atoms than `atoms`, or a line of `L` and `M` cannot be read.
pub fn harmonics(text: &str, atoms: usize) -> Result<Vec<Vec<(i32, i32)>>> {
    let field = |line: &str, from: usize, to: usize| -> Result<i32> {
        line.get(from..line.len().min(to))
            .map(str::trim)
            .and_then(|f| f.parse().ok())
            .ok_or_else(|| Error::Invalid(format!("the density file: no number in the columns of '{line}'")))
    };
    let mut lines = text.lines();
    let mut all = Vec::with_capacity(atoms);
    for atom in 1..=atoms {
        let count = loop {
            let Some(line) = lines.next() else {
                return Err(Error::Invalid(format!(
                    "the density file ends before the lattice harmonics of atom {atom}"
                )));
            };
            if line.get(13..15) == Some("LM") {
                break field(line, 15, 18)?;
            }
        };
        let mut list = Vec::new();
        while (list.len() as i32) < count {
            let Some(line) = lines.next() else {
                return Err(Error::Invalid(format!(
                    "the density file ends within the lattice harmonics of atom {atom}"
                )));
            };
            if line.get(14..15) == Some("L") {
                list.push((field(line, 15, 18)?, field(line, 23, 25)?));
            }
        }
        all.push(list);
    }
    Ok(all)
}

/// A position after an operation, brought back into the cell as the original does it.
fn wrap(x: f64) -> f64 {
    if x > 0.999_999_999_999_99 {
        x - 1.0
    } else if x < -0.000_000_000_000_1 {
        x + 1.0
    } else {
        x
    }
}

/// The next centring translation of a lattice `F`, `B` or `C` added to `r` (`shiftpos`, which knows `F` and
/// `B` only); `step` counts them and is zero again when there is none left. For `F` the third one is the original's, slip included (it takes the
/// third coordinate where the second is meant, in a branch that is reached only by a coordinate outside the
/// cell).
fn centre(r: &mut [f64; 3], lattice: &str, step: &mut u8) {
    match (lattice.chars().next(), *step) {
        (Some('F'), 0) => {
            r[0] = wrap(r[0] + 0.5);
            r[1] = wrap(r[1] + 0.5);
            *step = 1;
        }
        (Some('F'), 1) => {
            r[0] = wrap(r[0] - 0.5);
            r[2] = wrap(r[2] + 0.5);
            *step = 2;
        }
        (Some('F'), 2) => {
            r[1] -= 0.5;
            r[0] = wrap(r[0] + 0.5);
            if r[1] > 0.999_999_999_999_99 {
                r[1] = r[2] - 1.0;
            }
            if r[1] < -0.000_000_000_000_1 {
                r[1] = r[2] + 1.0;
            }
            *step = 3;
        }
        (Some('B'), 0) => {
            for x in r.iter_mut() {
                *x = wrap(*x + 0.5);
            }
            *step = 1;
        }
        // not in the original, which finds no image through the centring of a lattice C
        (Some('C'), 0) => {
            let (i, j) = match lattice.get(1..3) {
                Some("XZ") => (0, 2),
                Some("YZ") => (1, 2),
                _ => (0, 1),
            };
            r[i] = wrap(r[i] + 0.5);
            r[j] = wrap(r[j] + 0.5);
            *step = 1;
        }
        _ => *step = 0,
    }
}

type M3 = [[f64; 3]; 3];

fn inverse(a: &M3) -> M3 {
    let det = a[0][0] * a[1][1] * a[2][2] + a[0][1] * a[1][2] * a[2][0] + a[0][2] * a[1][0] * a[2][1]
        - a[2][0] * a[1][1] * a[0][2]
        - a[0][0] * a[2][1] * a[1][2]
        - a[1][0] * a[0][1] * a[2][2];
    [
        [
            (a[1][1] * a[2][2] - a[1][2] * a[2][1]) / det,
            (-a[0][1] * a[2][2] + a[0][2] * a[2][1]) / det,
            (a[0][1] * a[1][2] - a[0][2] * a[1][1]) / det,
        ],
        [
            (-a[1][0] * a[2][2] + a[1][2] * a[2][0]) / det,
            (a[0][0] * a[2][2] - a[0][2] * a[2][0]) / det,
            (-a[0][0] * a[1][2] + a[0][2] * a[1][0]) / det,
        ],
        [
            (a[1][0] * a[2][1] - a[1][1] * a[2][0]) / det,
            (-a[0][0] * a[2][1] + a[0][1] * a[2][0]) / det,
            (a[0][0] * a[1][1] - a[0][1] * a[1][0]) / det,
        ],
    ]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    let mut sum = 0.0;
    for i in 0..3 {
        sum += a[i] * b[i];
    }
    sum
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The Euler angles of a proper rotation (`euler` with the body-fixed axes).
fn euler(rotation: &M3) -> (f64, f64, f64) {
    const ZERO: f64 = 1.0e-20;
    let pi = (-1.0f64).acos();
    let clamp = |x: f64| if x.abs() > 1.0 { x / x.abs() } else { x };
    let y = [0.0, 1.0, 0.0];
    let z = [0.0, 0.0, 1.0];
    let new_y = [rotation[0][1], rotation[1][1], rotation[2][1]];
    let new_z = [rotation[0][2], rotation[1][2], rotation[2][2]];
    let mut node = cross(z, new_z);
    let length = dot(node, node).sqrt();
    if length < 1.0e-10 {
        let mut a = clamp(dot(y, new_y)).acos();
        if dot(z, new_z) > ZERO {
            if new_y[0] > ZERO {
                a = 2.0 * pi - a;
            }
            (a, ZERO, ZERO)
        } else {
            let mut c = a;
            if new_y[0] < ZERO {
                c = 2.0 * pi - c;
            }
            (ZERO, pi, c)
        }
    } else {
        for x in &mut node {
            *x /= length;
        }
        let b = clamp(dot(z, new_z)).acos();
        let mut a = clamp(dot(y, node)).acos();
        let mut c = clamp(dot(node, new_y)).acos();
        if node[0] > ZERO {
            a = 2.0 * pi - a;
        }
        if dot(cross(node, new_y), new_z) < -ZERO {
            c = 2.0 * pi - c;
        }
        (a, b, c)
    }
}

fn factorial(n: i32) -> f64 {
    (1..=n).fold(1.0, |f, j| f * f64::from(j))
}

/// An element of the reduced rotation matrix of the spherical harmonics (`find_dlmat`).
fn reduced(l: i32, n: i32, m: i32, b: f64) -> f64 {
    let half = b / 2.0;
    let mut sum = 0.0;
    for k in 0..=2 * l {
        if l - n - k >= 0 && l + m - k >= 0 && k - m + n >= 0 {
            sum += (-1.0f64).powi(k - m + n)
                * half.cos().powi(2 * l + m - n - 2 * k)
                * half.sin().powi(2 * k + n - m)
                * (factorial(l + n) * factorial(l + m) * factorial(l - n) * factorial(l - m)).sqrt()
                / (factorial(l - n - k) * factorial(l + m - k) * factorial(k) * factorial(k - m + n));
        }
    }
    sum
}

/// The element `(n, m)` of the rotation matrix for `l`, rounded to whole numbers: real and imaginary part.
fn element(l: i32, n: i32, m: i32, angles: (f64, f64, f64), improper: bool) -> (i64, i64) {
    let (a, b, c) = angles;
    let d = reduced(l, n, m, b);
    // exp(-i n c) d exp(-i m a)
    let first = ((f64::from(n) * c).cos() * d, -(f64::from(n) * c).sin() * d);
    let second = ((f64::from(m) * a).cos(), -(f64::from(m) * a).sin());
    let mut value = (
        first.0 * second.0 - first.1 * second.1,
        first.0 * second.1 + first.1 * second.0,
    );
    if improper && l % 2 != 0 {
        value = (-value.0, -value.1);
    }
    (value.0.round() as i64, value.1.round() as i64)
}

/// What becomes of one harmonic.
enum Fate {
    /// It stays as it is.
    Same,
    /// It keeps its place and changes sign.
    Minus,
    /// It is taken from its partner (the other combination of the same `L` and `M`) with this factor.
    Partner(f64),
}

/// The cases of the original for a harmonic with `M` not zero: `l` signed as in the list of the atom, the four
/// elements `(M,M)`, `(-M,-M)`, `(M,-M)`, `(-M,M)` of the rotation matrix.
fn fate(l: i32, m: i32, pp: (i64, i64), mm: (i64, i64), pm: (i64, i64), mp: (i64, i64)) -> Option<Fate> {
    let cosine = l > 0;
    let even = m % 2 == 0;
    let real = |x: (i64, i64), y: (i64, i64), v: i64| x.0 == v && y.0 == v;
    let imaginary = |x: (i64, i64), y: (i64, i64), v: i64| x.1 == v && y.1 == -v;
    // diagonal elements
    if real(pp, mm, 1) {
        return Some(Fate::Same);
    }
    if real(pp, mm, -1) {
        return Some(Fate::Minus);
    }
    if imaginary(pp, mm, 1) {
        return Some(Fate::Partner(if cosine { -1.0 } else { 1.0 }));
    }
    if imaginary(pp, mm, -1) {
        return Some(Fate::Partner(if cosine { 1.0 } else { -1.0 }));
    }
    // elements between M and -M: which sign leaves the harmonic as it is depends on the combination and on M
    let stays = match (cosine, even) {
        (true, true) | (false, false) => 1,
        (false, true) | (true, false) => -1,
    };
    if real(pm, mp, stays) {
        return Some(Fate::Same);
    }
    if real(pm, mp, -stays) {
        return Some(Fate::Minus);
    }
    if imaginary(pm, mp, 1) {
        return Some(Fate::Partner(-1.0));
    }
    if imaginary(pm, mp, -1) {
        return Some(Fate::Partner(1.0));
    }
    None
}

/// The spherical part (`L` = 0) of the density of every atom on its radial mesh, from the text of a density
/// file (`case.clmup`, `case.clmdn`).
///
/// # Errors
/// If the file has fewer atoms than the structure or fewer numbers than the mesh of an atom.
pub fn spherical(text: &str, structure: &Structure) -> Result<Vec<Vec<f64>>> {
    let mut lines = text.lines();
    let mut all = Vec::with_capacity(structure.sites.len());
    for (atom, site) in structure.sites.iter().enumerate() {
        let short = || Error::Invalid(format!("the density file ends within atom {}", atom + 1));
        loop {
            let line = lines.next().ok_or_else(short)?;
            if line.get(13..15) == Some("LM") {
                break;
            }
        }
        loop {
            let line = lines.next().ok_or_else(short)?;
            if line.get(14..15) == Some("L") {
                break;
            }
        }
        let mut values = Vec::with_capacity(site.mesh_points);
        while values.len() < site.mesh_points {
            let line = lines.next().ok_or_else(short)?;
            if let Some(row) = wienx_core::fortran::read_columns(line, 3, 19) {
                values.extend(row);
            }
        }
        values.truncate(site.mesh_points);
        all.push(values);
    }
    Ok(all)
}

/// The translations that the lattice has beside the whole ones, the zero translation first.
fn centrings(lattice: &str) -> Vec<[f64; 3]> {
    let mut all = vec![[0.0; 3]];
    match lattice.trim() {
        "F" => all.extend([[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]]),
        "B" => all.push([0.5, 0.5, 0.5]),
        "CXY" => all.push([0.5, 0.5, 0.0]),
        "CXZ" => all.push([0.5, 0.0, 0.5]),
        "CYZ" => all.push([0.0, 0.5, 0.5]),
        _ => {}
    }
    all
}

/// Looks for the operation between the spins without being told: an operation of the lattice that turns the
/// structure into itself when the moments are left out of account, and every atom into an atom whose density
/// of spin down is its own density of spin up.
///
/// The rotations tried are the matrices of -1, 0 and 1 in lattice coordinates that keep all lengths and
/// angles; the translations are those that bring the first position of one magnetic atom onto a position of
/// an atom with the opposite moment. Whether two atoms are of one kind is decided by nuclear charge, sphere
/// radius and radial mesh; whether their moments are opposite, by the spherical parts of the two densities
/// (`up` and `dn`, from [`spherical`]). An operation found in this way must also give rules ([`rules`]): the
/// lattice harmonics of every atom have to go over into each other. Pure translations are tried first.
///
/// Returns the operation and the text of the rules.
///
/// # Errors
/// If the two densities are equal (nothing is magnetic), or no operation does all that: the magnetic order
/// then is not one in which spin down is an image of spin up, and the calculation has to treat both spins.
pub fn find(
    structure: &Structure,
    harmonics: &[Vec<(i32, i32)>],
    up: &[Vec<f64>],
    dn: &[Vec<f64>],
) -> Result<(Operation, String)> {
    let atoms = structure.sites.len();
    if up.len() != atoms || dn.len() != atoms {
        return Err(Error::Invalid(format!(
            "densities of {} and {} atoms for a structure of {atoms}",
            up.len(),
            dn.len()
        )));
    }
    let alike = |a: &[f64], b: &[f64]| {
        let size = a.iter().fold(0.0f64, |m, x| m.max(x.abs()));
        a.len() == b.len() && a.iter().zip(b).all(|(x, y)| (x - y).abs() <= 1.0e-5 * size)
    };
    let same_kind = |a: usize, b: usize| {
        let (x, y) = (&structure.sites[a], &structure.sites[b]);
        (x.z - y.z).abs() < 1.0e-6 && (x.rmt - y.rmt).abs() < 1.0e-6 && x.mesh_points == y.mesh_points
    };
    let opposite = |a: usize, b: usize| same_kind(a, b) && alike(&up[a], &dn[b]) && alike(&dn[a], &up[b]);
    // the magnetic atom with the fewest positions fixes the translations to try
    let Some(anchor) = (0..atoms)
        .filter(|&a| !alike(&up[a], &dn[a]))
        .min_by_key(|&a| structure.sites[a].positions.len())
    else {
        return Err(Error::Invalid(
            "the densities of spin up and spin down are equal in every atom: there are no moments, and no \
             operation between the spins to look for"
                .into(),
        ));
    };
    let cell = Cell::new(&structure.lattice, structure.lengths, structure.angles)?;
    let mut to_cartesian = [[0.0; 3]; 3];
    for j in 0..3 {
        let mut unit = [0.0; 3];
        unit[j] = 1.0;
        let column = times(&cell.br1_dir, unit);
        for i in 0..3 {
            to_cartesian[i][j] = column[i];
        }
    }
    let from_cartesian = inverse(&to_cartesian);
    let centrings = centrings(&structure.lattice);
    let fraction = |x: f64| {
        let f = x - x.floor();
        if f > 1.0 - 1.0e-9 {
            0.0
        } else {
            f
        }
    };
    let turned = |rotation: &[[i32; 3]; 3], shift: &[f64; 3], p: &[f64; 3]| -> [f64; 3] {
        [0, 1, 2].map(|i| (0..3).map(|j| f64::from(rotation[i][j]) * p[j]).sum::<f64>() + shift[i])
    };
    // the atom at a point, through whole and centring translations
    let at = |point: &[f64; 3]| -> Option<usize> {
        structure.sites.iter().position(|site| {
            site.positions.iter().any(|q| {
                centrings.iter().any(|c| {
                    (0..3).all(|i| {
                        let d = point[i] + c[i] - q[i];
                        (d - d.round()).abs() < 1.0e-5
                    })
                })
            })
        })
    };
    // the rotations of the lattice, the identity first
    let mut rotations: Vec<[[i32; 3]; 3]> = vec![[[1, 0, 0], [0, 1, 0], [0, 0, 1]]];
    for code in 0..19_683 {
        let mut rotation = [[0; 3]; 3];
        let mut rest = code;
        for row in &mut rotation {
            for x in row {
                *x = rest % 3 - 1;
                rest /= 3;
            }
        }
        if rotation == rotations[0] {
            continue;
        }
        let real = rotation.map(|row| row.map(f64::from));
        let cartesian = product(&product(&to_cartesian, &real), &from_cartesian);
        let orthogonal = (0..3).all(|i| {
            (0..3).all(|j| {
                let dot: f64 = (0..3).map(|k| cartesian[k][i] * cartesian[k][j]).sum();
                (dot - if i == j { 1.0 } else { 0.0 }).abs() < 1.0e-6
            })
        });
        if orthogonal {
            rotations.push(rotation);
        }
    }
    let start = structure.sites[anchor].positions[0];
    let mut tried = 0;
    let mut last: Option<Error> = None;
    for rotation in &rotations {
        let image = turned(rotation, &[0.0; 3], &start);
        let mut shifts: Vec<[f64; 3]> = Vec::new();
        for other in (0..atoms).filter(|&b| opposite(anchor, b)) {
            for q in &structure.sites[other].positions {
                for c in &centrings {
                    let shift = [0, 1, 2].map(|i| fraction(q[i] + c[i] - image[i]));
                    if !shifts.iter().any(|s| (0..3).all(|i| (s[i] - shift[i]).abs() < 1.0e-9)) {
                        shifts.push(shift);
                    }
                }
            }
        }
        // small translations first, so that the answer does not depend on the order of the atoms
        shifts.sort_by(|a, b| {
            let size = |s: &[f64; 3]| s.iter().sum::<f64>();
            size(a)
                .total_cmp(&size(b))
                .then(a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal))
        });
        for shift in shifts {
            let fits = structure.sites.iter().enumerate().all(|(atom, site)| {
                site.positions
                    .iter()
                    .all(|p| at(&turned(rotation, &shift, p)).is_some_and(|other| opposite(atom, other)))
            });
            if !fits {
                continue;
            }
            tried += 1;
            let operation = Operation {
                rotation: *rotation,
                translation: shift,
            };
            match rules(structure, harmonics, &operation) {
                Ok(text) => return Ok((operation, text)),
                Err(e) => last = Some(e),
            }
        }
    }
    Err(Error::Invalid(match last {
        None => "no operation of the lattice turns every atom into an atom with the opposite moment: spin down is \
                 not an image of spin up in this structure, and both spins have to be calculated"
            .into(),
        Some(e) => format!(
            "{tried} operations turn every atom into an atom with the opposite moment, but none gives rules for \
             the lattice harmonics; the last one: {e}"
        ),
    }))
}

/// One harmonic, the harmonic it is taken from, and the factor.
type Change = ((i32, i32), (i32, i32), f64);
type Changes = Vec<Change>;

fn product(a: &M3, b: &M3) -> M3 {
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                out[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    out
}

/// The matrix that turns a Cartesian direction into the local axes of an atom, as `dstart` and `lapw0` take it
/// from the local rotation matrix of the struct file.
fn local_axes(site: &wienx_crystal::Site) -> M3 {
    let mut rotation = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            rotation[i][j] = site.local_rotation[j][i];
        }
    }
    crate::files::snap(&mut rotation);
    rotation
}

/// The changes of the lattice harmonics of an atom whose site is cubic: the cases of the original, from the
/// matrix of the rotation of the spherical harmonics.
fn by_table(list: &[(i32, i32)], angles: (f64, f64, f64), improper: bool, atom: usize) -> Result<Changes> {
    let mut changes: Changes = Vec::new();
    for l in 1..=LMAX {
        for (k, &(signed, m)) in list.iter().enumerate().skip(1) {
            if signed.abs() != l {
                continue;
            }
            let own = (signed, m);
            if m == 0 {
                if element(l, 0, 0, angles, improper).0 == -1 {
                    changes.push((own, own, -1.0));
                }
                continue;
            }
            let e = |n: i32, m: i32| element(l, n, m, angles, improper);
            let fate = fate(signed, m, e(m, m), e(-m, -m), e(m, -m), e(-m, m)).ok_or_else(|| {
                Error::Invalid(format!(
                    "the lattice harmonic L = {signed}, M = {m} of atom {} is not turned into a harmonic of \
                     the list by the operation: it is not a symmetry of the structure without moments",
                    atom + 1
                ))
            })?;
            match fate {
                Fate::Same => {}
                Fate::Minus => changes.push((own, own, -1.0)),
                Fate::Partner(factor) => {
                    // the sine combination follows the cosine combination in the list
                    let partner = if signed > 0 {
                        list.get(k + 1)
                    } else {
                        list.get(k.wrapping_sub(1))
                    };
                    match partner {
                        Some(&(other_l, other_m)) if other_l == -signed => {
                            changes.push((own, (other_l, other_m), factor));
                        }
                        _ => {
                            return Err(Error::Invalid(format!(
                                "the lattice harmonic L = {signed}, M = {m} of atom {} would be exchanged with \
                                 its partner, which is not next to it in the list of the density file",
                                atom + 1
                            )))
                        }
                    }
                }
            }
        }
    }
    Ok(changes)
}

/// The changes of the lattice harmonics of an atom, each of them in the local axes of its atom: every harmonic
/// of the list, turned by `q`, is expanded in the harmonics of the list, and has to be one of them, with a
/// sign.
fn by_projection(list: &[(i32, i32)], q: &M3, atom: usize) -> Result<Changes> {
    if let Some(&(l, m)) = list.iter().find(|(l, _)| l.unsigned_abs() as usize > LMAX2) {
        return Err(Error::Invalid(format!(
            "the lattice harmonic L = {l}, M = {m} of atom {}: L is larger than {LMAX2}",
            atom + 1
        )));
    }
    let (points, weights) = gpoint(LMAX2);
    let n = list.len();
    let mut overlap = vec![vec![0.0; n]; n];
    for (p, w) in points.iter().zip(&weights) {
        let here = real_harmonics(*p, list);
        let there = real_harmonics(times(q, *p), list);
        for i in 0..n {
            for j in 0..n {
                overlap[i][j] += w * here[i] * there[j];
            }
        }
    }
    let largest = list.iter().map(|(l, _)| l.abs()).max().unwrap_or(0);
    let mut changes = Vec::new();
    for l in 1..=largest {
        for (i, &own) in list.iter().enumerate().skip(1) {
            if own.0.abs() != l {
                continue;
            }
            let row = &overlap[i];
            let j = (0..n)
                .max_by(|a, b| row[*a].abs().total_cmp(&row[*b].abs()))
                .unwrap_or(i);
            let one = (row[j].abs() - 1.0).abs() < 1.0e-6;
            let rest = (0..n).filter(|k| *k != j).all(|k| row[k].abs() < 1.0e-6);
            if !(one && rest) {
                return Err(Error::Invalid(format!(
                    "the lattice harmonic L = {}, M = {} of atom {} is not turned into a harmonic of the list by \
                     the operation: it is not a symmetry of the structure without moments",
                    own.0,
                    own.1,
                    atom + 1
                )));
            }
            // the copy uses a rule in both directions, from the first atom of a pair to the second and back
            if j != i && (overlap[j][i] - row[j]).abs() > 1.0e-6 {
                return Err(Error::Invalid(format!(
                    "the lattice harmonics L = {}, M = {} and L = {}, M = {} of atom {} are exchanged with one sign \
                     on the way to the other atom and with the other sign on the way back; the rules of \
                     case.inclmcopy cannot say that",
                    own.0,
                    own.1,
                    list[j].0,
                    list[j].1,
                    atom + 1
                )));
            }
            if j != i || row[j] < 0.0 {
                changes.push((own, list[j], row[j].signum()));
            }
        }
    }
    Ok(changes)
}

/// The text of `case.inclmcopy` for a magnetic structure, the lattice harmonics of its atoms (from
/// [`harmonics`]) and the operation between the spins.
///
/// # Errors
/// If the operation does not turn every atom into an atom of the structure, if no operation of the structure
/// brings the image of an atom back to the first position of its set, or if a harmonic is turned into
/// something that is not a harmonic of the list (the operation then is not a symmetry of the structure without
/// moments).
pub fn rules(structure: &Structure, harmonics: &[Vec<(i32, i32)>], between: &Operation) -> Result<String> {
    let atoms = structure.sites.len();
    if harmonics.len() != atoms {
        return Err(Error::Invalid(format!(
            "lattice harmonics of {} atoms for a structure of {atoms}",
            harmonics.len()
        )));
    }
    // the identity first, as the original wants it; rotation and translation together
    let mut operations: Vec<([[i32; 3]; 3], [f64; 3])> = structure
        .operations
        .iter()
        .map(|op| (op.rotation, op.translation))
        .collect();
    let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let Some(at) = operations.iter().position(|op| op.0 == identity) else {
        return Err(Error::Invalid(
            "the struct file has no identity among its symmetry operations".into(),
        ));
    };
    let one = operations.remove(at);
    operations.insert(0, one);

    let apply = |rotation: &[[i32; 3]; 3], shift: &[f64; 3], p: &[f64; 3]| -> [f64; 3] {
        let mut out = [0.0; 3];
        for i in 0..3 {
            out[i] = wrap(
                f64::from(rotation[i][0]) * p[0]
                    + f64::from(rotation[i][1]) * p[1]
                    + f64::from(rotation[i][2]) * p[2]
                    + shift[i],
            );
        }
        out
    };
    let near = |a: &[f64; 3], b: &[f64; 3]| (0..3).all(|i| (a[i] - b[i]).abs() < 1.0e-5);

    // where the first position of every atom goes, and the operation that brings its image to the first
    // position of the atom it has become
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    let mut home: Vec<usize> = vec![0; atoms];
    for (atom, site) in structure.sites.iter().enumerate() {
        let image = apply(&between.rotation, &between.translation, &site.positions[0]);
        let mut found = None;
        'search: for (other, target) in structure.sites.iter().enumerate() {
            for position in &target.positions {
                let mut tried = image;
                let mut step = 0;
                loop {
                    if near(&tried, position) {
                        found = Some((other, *position));
                        break 'search;
                    }
                    centre(&mut tried, &structure.lattice, &mut step);
                    if step == 0 {
                        break;
                    }
                }
            }
        }
        let Some((other, position)) = found else {
            return Err(Error::Invalid(format!(
                "the operation turns atom {} at {:.5} {:.5} {:.5} into {:.5} {:.5} {:.5}, where the structure has \
                 no atom: it is not the operation between the two spins of this structure",
                atom + 1,
                site.positions[0][0],
                site.positions[0][1],
                site.positions[0][2],
                image[0],
                image[1],
                image[2]
            )));
        };
        if atom <= other {
            pairs.push((atom, other));
        }
        let first = structure.sites[other].positions[0];
        let back = operations.iter().position(|(rotation, shift)| {
            let mut tried = apply(rotation, shift, &position);
            let mut step = 0;
            loop {
                if near(&tried, &first) {
                    return true;
                }
                centre(&mut tried, &structure.lattice, &mut step);
                if step == 0 {
                    return false;
                }
            }
        });
        home[atom] = back.ok_or_else(|| {
            Error::Invalid(format!(
                "no symmetry operation of the structure brings the image of atom {} to the first position of \
                 atom {}",
                atom + 1,
                other + 1
            ))
        })?;
    }

    let cell = Cell::new(&structure.lattice, structure.lengths, structure.angles)?;
    let br1 = cell.br1_rec;
    let br1_inverse = inverse(&br1);
    let mut to_cartesian = [[0.0; 3]; 3];
    for j in 0..3 {
        let mut unit = [0.0; 3];
        unit[j] = 1.0;
        let column = times(&cell.br1_dir, unit);
        for i in 0..3 {
            to_cartesian[i][j] = column[i];
        }
    }
    let from_cartesian = inverse(&to_cartesian);
    let mut out = String::new();
    let _ = writeln!(out, "{:4}{}NUMBER of ATOMS to CHANGE", pairs.len(), " ".repeat(46));
    for (atom, other) in &pairs {
        let (rotation, shift) = &operations[home[*atom]];
        // the operation between the spins followed by the way home, in lattice and then Cartesian coordinates
        let mut combined = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    combined[i][j] += f64::from(between.rotation[i][k]) * f64::from(rotation[k][j]);
                }
            }
        }
        let mut cartesian = [[0.0; 3]; 3];
        for j in 0..3 {
            for k in 0..3 {
                for l in 0..3 {
                    for m in 0..3 {
                        cartesian[j][k] += br1[j][l] * combined[l][m] * br1_inverse[m][k];
                    }
                }
            }
        }
        let s = &cartesian;
        let determinant = s[0][0] * (s[1][1] * s[2][2] - s[2][1] * s[1][2])
            - s[0][1] * (s[1][0] * s[2][2] - s[2][0] * s[1][2])
            + s[0][2] * (s[1][0] * s[2][1] - s[1][1] * s[2][0]);
        let improper = determinant < 0.0;
        let mut proper = cartesian;
        if improper {
            for row in &mut proper {
                for x in row {
                    *x = -*x;
                }
            }
        }
        let angles = euler(&proper);

        let list = &harmonics[*atom];
        let site = &structure.sites[*atom];
        let changes = if site.index > 0 {
            by_table(list, angles, improper, *atom)?
        } else {
            // the way from the first position of the atom to that of the other one: the operation between the
            // spins and then the way home, as a rotation of Cartesian directions
            let mut way = [[0.0; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    for k in 0..3 {
                        way[i][j] += f64::from(rotation[i][k]) * f64::from(between.rotation[k][j]);
                    }
                }
            }
            let turn = product(&product(&to_cartesian, &way), &from_cartesian);
            // a direction in the local axes of the other atom, seen from the local axes of this one
            let q = product(
                &product(&local_axes(site), &inverse(&turn)),
                &inverse(&local_axes(&structure.sites[*other])),
            );
            by_projection(list, &q, *atom)?
        };

        let _ = writeln!(
            out,
            "{:4}{:4}{}INTERCHANGE these ATOMS",
            atom + 1,
            other + 1,
            " ".repeat(42)
        );
        for i in 0..3 {
            for j in 0..3 {
                out.push_str(&fixed_or_stars(cartesian[i][j], 15, 11));
            }
            for j in 0..3 {
                let _ = write!(out, "{:5}", rotation[i][j]);
            }
            out.push_str(&fixed_or_stars(shift[i], 11, 8));
            if i == 0 {
                out.push_str("     SYMMETRY OPERATION");
            }
            out.push('\n');
        }
        let _ = writeln!(out, "{:4}{}NUMBER of LM to CHANGE SIGN", changes.len(), " ".repeat(46));
        for (from, to, factor) in &changes {
            let _ = writeln!(
                out,
                "{:3}{:2}  {:3}{:2}{}",
                from.0,
                from.1,
                to.0,
                to.1,
                fixed_or_stars(*factor, 6, 2)
            );
        }
    }
    for i in 0..3 {
        let _ = writeln!(
            out,
            "{:4}{:4}{:4}{}",
            between.rotation[i][0],
            between.rotation[i][1],
            between.rotation[i][2],
            fixed_or_stars(between.translation[i], 10, 5)
        );
    }
    out.push_str(" The symmetry operation above is one of the operations of the NM-supergroup\n");
    out.push_str(" missing in the AFM-subgroup (transfers spin-up into spin-dn atom)\n");
    Ok(out)
}
