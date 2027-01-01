//! Optimization of the atomic positions: what `min_lapw` of WIEN2k does with its program `mini`, here with the
//! optimizers of [`wienx_scf::relax`].
//!
//! One geometry is one cycle that ends with total forces (`wienx scf -fc`). The forces move the first atom of
//! every set of equivalent atoms; the others follow by the symmetry operations that make them from the first,
//! so the symmetry of the structure is kept, and so are cell, sphere radii, k-mesh and basis limits. Every
//! geometry is written to the record of events with positions and forces: a run that was cut off goes on from
//! there.

use crate::volume::{bytewise, read_bytewise};
use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_electronic_structure::valence::lattice::Geometry as Lattice;
use wienx_potential::System;
use wienx_scf::relax::{self, Method};

/// eV/Å in one mRy/bohr.
pub(crate) const EV_ANGSTROM_PER_MRY_BOHR: f64 = 13.605_693_122_994 / 0.529_177_210_903 / 1000.0;

type M3 = [[f64; 3]; 3];

/// What `-positions` and its companions ask for.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Relaxation {
    /// How the steps are chosen.
    pub method: Method,
    /// The largest force on a free atom at which the positions count as optimized, mRy/bohr.
    pub threshold: f64,
    /// The largest number of geometries.
    pub steps: usize,
    /// The farthest an atom may move in one step, bohr.
    pub largest: f64,
    /// Inequivalent atoms that stay where they are, counted from zero.
    pub fixed: Vec<usize>,
    /// A layer whose atoms stay where they are: from this coordinate z of the struct file to that one.
    pub layer: Option<(f64, f64)>,
}

impl Relaxation {
    /// From the words after `-positions` (the method), `-fmax` (mRy/bohr), `-steps`, `-maxstep` (bohr) and
    /// `-fix` (numbers of inequivalent atoms, from one, with commas) and `-fixz` (two coordinates z of the
    /// struct file with a comma: the layer between them).
    pub(crate) fn new(
        method: &str,
        threshold: Option<&str>,
        steps: Option<&str>,
        largest: Option<&str>,
        fixed: Option<&str>,
        layer: Option<&str>,
    ) -> Result<Self> {
        let positive = |text: Option<&str>, default: f64, option: &str, unit: &str| -> Result<f64> {
            match text {
                None => Ok(default),
                Some(t) => t
                    .parse::<f64>()
                    .ok()
                    .filter(|v| v.is_finite() && *v > 0.0)
                    .ok_or_else(|| Error::Invalid(format!("{option} needs a positive number ({unit}), got '{t}'"))),
            }
        };
        let threshold = positive(threshold, 2.0, "-fmax", "mRy/bohr")?;
        let largest = positive(largest, 0.2, "-maxstep", "bohr")?;
        if largest > 1.0 {
            return Err(Error::Invalid(
                "-maxstep: an atom may move 1 bohr in one step at most".into(),
            ));
        }
        let steps = match steps {
            None => 40,
            Some(t) => t
                .parse::<usize>()
                .ok()
                .filter(|n| (1..=500).contains(n))
                .ok_or_else(|| Error::Invalid(format!("-steps needs a number from 1 to 500, got '{t}'")))?,
        };
        let mut atoms = Vec::new();
        for word in fixed.unwrap_or("").split(',').filter(|w| !w.is_empty()) {
            let number = word
                .parse::<usize>()
                .ok()
                .filter(|n| *n >= 1)
                .ok_or_else(|| Error::Invalid(format!("-fix needs numbers of atoms such as 1,3, got '{word}'")))?;
            if !atoms.contains(&(number - 1)) {
                atoms.push(number - 1);
            }
        }
        let layer = match layer {
            None => None,
            Some(text) => {
                let bounds: Vec<f64> = text.split(',').filter_map(|w| w.parse().ok()).collect();
                match bounds[..] {
                    [low, high]
                        if text.split(',').count() == 2 && (0.0..=1.0).contains(&low) && low <= high && high <= 1.0 =>
                    {
                        Some((low, high))
                    }
                    _ => {
                        return Err(Error::Invalid(format!(
                        "-fixz needs two coordinates z between 0 and 1, the lower first, such as 0,0.25; got '{text}'"
                    )))
                    }
                }
            }
        };
        Ok(Self {
            method: Method::parse(method).map_err(|e| Error::Invalid(format!("-positions: {e}")))?,
            threshold,
            steps,
            largest,
            fixed: atoms,
            layer,
        })
    }

    /// The same with the atoms of the layer among the fixed ones: every set of equivalent atoms of which an
    /// atom lies in it (they move together).
    pub(crate) fn resolved(&self, frame: &Frame) -> Self {
        let mut out = self.clone();
        if let Some((low, high)) = self.layer {
            for set in frame.in_layer(low, high) {
                if !out.fixed.contains(&set) {
                    out.fixed.push(set);
                }
            }
        }
        out
    }

    /// The limit for the forces in the cycle, if the options of the cycle name none: half the threshold, and
    /// 1 mRy/bohr at most.
    pub(crate) fn cycle_limit(&self) -> String {
        format!("{:.4}", (self.threshold / 2.0).min(1.0))
    }
}

/// One geometry that has been calculated.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Geometry {
    /// The first atom of every set in the coordinates of the struct file, not folded back into the cell.
    pub positions: Vec<[f64; 3]>,
    /// The total force on it in Cartesian coordinates, mRy/bohr.
    pub forces: Vec<[f64; 3]>,
    /// Total energy, Ry.
    pub energy: f64,
}

/// What of a structure the steps need.
#[derive(Clone, Debug)]
pub(crate) struct Frame {
    /// Cartesian coordinates in bohr from those of the struct file.
    to_cartesian: M3,
    /// The other way.
    to_fraction: M3,
    /// Per set of equivalent atoms: the index of its first atom in the cell and their number.
    sets: Vec<(usize, usize)>,
    /// Per set: global Cartesian components from those in the local coordinates of the atom.
    to_global: Vec<M3>,
    /// Per atom of the cell: how a displacement of the first atom of its set turns into its own, in the
    /// coordinates of the struct file.
    rotations: Vec<M3>,
    /// The positions of all atoms as the structure has them.
    start: Vec<[f64; 3]>,
}

fn apply(m: &M3, v: [f64; 3]) -> [f64; 3] {
    let mut out = [0.0; 3];
    for (o, row) in out.iter_mut().zip(m) {
        *o = row[0] * v[0] + row[1] * v[1] + row[2] * v[2];
    }
    out
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

impl Frame {
    /// The sets with an atom whose coordinate z, taken into the cell, lies between the two (the bounds
    /// included, with the tolerance of the eight digits of the struct file).
    pub(crate) fn in_layer(&self, low: f64, high: f64) -> Vec<usize> {
        let inside = |z: f64| {
            let z = z - z.floor();
            (low - 1e-8..=high + 1e-8).contains(&z)
                || (high >= 1.0 - 1e-8 && z < 1e-8)
                || (low <= 1e-8 && z > 1.0 - 1e-8)
        };
        self.sets
            .iter()
            .enumerate()
            .filter(|(_, (first, count))| self.start[*first..first + count].iter().any(|p| inside(p[2])))
            .map(|(n, _)| n)
            .collect()
    }

    /// For the structure the optimization starts from.
    pub(crate) fn new(structure: &Structure) -> Result<Self> {
        let system = System::new(structure)?;
        let lattice = Lattice::new(structure, &system)?;
        // K·r = 2π Σ K_i x_i for integer K with Cartesian components BR1 K: r = 2π (BR1⁻¹)ᵀ x
        let inverse = wienx_mixing::cell::invert(&lattice.br1)?;
        let tpi = 2.0 * std::f64::consts::PI;
        let mut to_cartesian = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                to_cartesian[i][j] = tpi * inverse[j][i];
            }
        }
        let to_fraction = wienx_mixing::cell::invert(&to_cartesian)?;
        let mut to_global = Vec::with_capacity(structure.sites.len());
        for site in &structure.sites {
            // as the mixer turns the forces: with the inverse of the matrix of the struct file
            let mut local = site.local_rotation;
            wienx_mixing::positions::snap(&mut local);
            let inverse = wienx_mixing::cell::invert(&local)?;
            let mut m = [[0.0; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    m[i][j] = inverse[j][i];
                }
            }
            to_global.push(m);
        }
        // x'(a) = Σ_b rotij(b, a) x(b)
        let rotations = lattice
            .rotij
            .iter()
            .map(|r| {
                let mut m = [[0.0; 3]; 3];
                for a in 0..3 {
                    for b in 0..3 {
                        m[a][b] = r[b][a];
                    }
                }
                m
            })
            .collect();
        Ok(Self {
            to_cartesian,
            to_fraction,
            sets: system.atoms.iter().map(|a| (a.first, a.multiplicity)).collect(),
            to_global,
            rotations,
            start: system.positions.clone(),
        })
    }

    /// Number of sets of equivalent atoms.
    pub(crate) fn sets(&self) -> usize {
        self.sets.len()
    }

    /// The first atom of every set as the structure has it.
    pub(crate) fn first_positions(&self) -> Vec<[f64; 3]> {
        self.sets.iter().map(|(first, _)| self.start[*first]).collect()
    }

    /// The positions of all atoms as the structure has them, set after set.
    pub(crate) fn start_positions(&self) -> &[[f64; 3]] {
        &self.start
    }

    /// Cartesian coordinates in bohr of a point or a difference given in the coordinates of the struct file.
    pub(crate) fn cartesian(&self, fraction: [f64; 3]) -> [f64; 3] {
        apply(&self.to_cartesian, fraction)
    }

    /// The Cartesian forces on all atoms of the cell from those on the first atoms of the sets: the force on
    /// an equivalent atom is the force on the first one turned by the operation that makes the atom from it.
    pub(crate) fn all_forces(&self, first: &[[f64; 3]]) -> Vec<[f64; 3]> {
        let mut all = vec![[0.0; 3]; self.start.len()];
        for ((at, mult), force) in self.sets.iter().zip(first) {
            // a rotation acts on a force as on a displacement: through the coordinates of the struct file
            let fraction = apply(&self.to_fraction, *force);
            for index in *at..*at + *mult {
                all[index] = apply(&self.to_cartesian, apply(&self.rotations[index], fraction));
            }
        }
        all
    }

    /// The mean of the forces on all atoms of the cell, Cartesian, from those on the first atoms of the sets.
    ///
    /// The energy does not change when all atoms move together, so the forces on all atoms sum to zero; what
    /// the calculated ones sum to is their numerical error. In a structure whose symmetry fixes the origin
    /// the sum over every set of equivalent atoms vanishes by itself; it does not along a polar axis, where
    /// all atoms may slide together.
    pub(crate) fn net_force(&self, first: &[[f64; 3]]) -> [f64; 3] {
        let all = self.all_forces(first);
        let mut sum = [0.0; 3];
        for force in &all {
            for c in 0..3 {
                sum[c] += force[c];
            }
        }
        sum.map(|s| s / all.len().max(1) as f64)
    }

    /// The mean force of [`Self::net_force`] with its length, and whether that length exceeds the threshold
    /// for the largest force, as the fields `net_force`, `net_force_size` and `net_force_large` of an event;
    /// all null when an atom is held (the forces are then taken as they are).
    ///
    /// The mean is an error that every calculated force shares, so its length measures how well the forces
    /// are known. Above the threshold, "the forces are below the threshold" says less than it seems to: the
    /// forces are not known that well (k-mesh, plane-wave limit, convergence of the cycle).
    pub(crate) fn net_force_fields(&self, first: &[[f64; 3]], relaxation: &Relaxation) -> [serde_json::Value; 3] {
        if !relaxation.fixed.is_empty() {
            return [
                serde_json::Value::Null,
                serde_json::Value::Null,
                serde_json::Value::Null,
            ];
        }
        let net = self.net_force(first);
        let size = net.iter().map(|x| x * x).sum::<f64>().sqrt();
        [
            serde_json::json!(net),
            serde_json::json!(size),
            serde_json::json!(size > relaxation.threshold),
        ]
    }

    /// The forces that an optimization follows and is judged by: those calculated, less their mean over all
    /// atoms of the cell if no atom is held. Without this the mean force, which is an error of the forces
    /// and has no minimum to lead to, would push a polar crystal along its axis for as long as the
    /// optimization runs, and a threshold below it could never be met. With an atom held the origin is
    /// fixed by it and the forces are taken as they are.
    pub(crate) fn driving(&self, first: &[[f64; 3]], fixed: &[usize]) -> Vec<[f64; 3]> {
        if !fixed.is_empty() {
            return first.to_vec();
        }
        let net = self.net_force(first);
        first
            .iter()
            .map(|f| [f[0] - net[0], f[1] - net[1], f[2] - net[2]])
            .collect()
    }

    /// Cartesian forces from the components in the local coordinates of the atoms.
    pub(crate) fn global(&self, local: &[[f64; 3]]) -> Vec<[f64; 3]> {
        local.iter().zip(&self.to_global).map(|(f, m)| apply(m, *f)).collect()
    }

    /// The positions of all atoms of the cell when the first atoms of the sets are at `first`, folded into
    /// the cell.
    pub(crate) fn all_positions(&self, first: &[[f64; 3]]) -> Vec<[f64; 3]> {
        let mut all = self.start.clone();
        for ((at, mult), new) in self.sets.iter().zip(first) {
            let old = self.start[*at];
            let moved = [new[0] - old[0], new[1] - old[1], new[2] - old[2]];
            for index in *at..*at + *mult {
                let d = apply(&self.rotations[index], moved);
                for c in 0..3 {
                    all[index][c] = (self.start[index][c] + d[c]).rem_euclid(1.0);
                }
            }
        }
        all
    }

    /// The points of the optimizers: Cartesian coordinates and gradients, each times the square root of the
    /// number of atoms that move with the first one of the set, so that the gradient is that of the energy
    /// of the cell with respect to the coordinate. Atoms that are fixed have no gradient.
    fn points(&self, history: &[Geometry], fixed: &[usize]) -> (Vec<relax::Point>, Vec<f64>) {
        let weights: Vec<f64> = self.sets.iter().map(|(_, mult)| (*mult as f64).sqrt()).collect();
        let points = history
            .iter()
            .map(|geometry| {
                let (mut x, mut g) = (Vec::new(), Vec::new());
                let forces = self.driving(&geometry.forces, fixed);
                for (set, (position, force)) in geometry.positions.iter().zip(&forces).enumerate() {
                    let r = apply(&self.to_cartesian, *position);
                    for c in 0..3 {
                        x.push(weights[set] * r[c]);
                        g.push(if fixed.contains(&set) {
                            0.0
                        } else {
                            -weights[set] * force[c] / 1000.0
                        });
                    }
                }
                relax::Point { x, g }
            })
            .collect();
        (points, weights)
    }

    /// The first atoms of the sets in the geometry that follows `history`, and the farthest that an atom
    /// moves, in bohr. `scale` shortens the step (1 for the step of the method).
    pub(crate) fn next(
        &self,
        relaxation: &Relaxation,
        history: &[Geometry],
        scale: f64,
    ) -> Result<(Vec<[f64; 3]>, f64)> {
        let (points, weights) = self.points(history, &relaxation.fixed);
        let step = relax::step(relaxation.method, &points, &weights, relaxation.largest)?;
        let last = &history[history.len() - 1];
        let mut farthest = 0.0f64;
        let mut first = Vec::with_capacity(self.sets.len());
        for (set, position) in last.positions.iter().enumerate() {
            let w = weights[set];
            let moved = [
                scale * step[3 * set] / w,
                scale * step[3 * set + 1] / w,
                scale * step[3 * set + 2] / w,
            ];
            farthest = farthest.max(norm(moved));
            let d = apply(&self.to_fraction, moved);
            first.push([position[0] + d[0], position[1] + d[1], position[2] + d[2]]);
        }
        Ok((first, farthest))
    }
}

/// The largest force on an atom that is free to move, mRy/bohr.
pub(crate) fn largest_force(forces: &[[f64; 3]], fixed: &[usize]) -> f64 {
    forces
        .iter()
        .enumerate()
        .filter(|(set, _)| !fixed.contains(set))
        .map(|(_, f)| norm(*f))
        .fold(0.0f64, f64::max)
}

/// A coordinate as the struct file holds it (`F10.8`), within the cell.
fn coordinate(x: f64) -> String {
    let text = format!("{:10.8}", x.rem_euclid(1.0));
    if text.starts_with('1') {
        "0.00000000".into()
    } else {
        text
    }
}

/// The text of a struct file with the atoms of the cell at `positions`, in the order of the file. Nothing
/// else changes, but a block of precise positions that the mixer added ends the file no longer: it belonged
/// to the positions before.
pub(crate) fn moved(text: &str, positions: &[[f64; 3]]) -> Result<String> {
    let mut out = String::with_capacity(text.len());
    let (mut at, mut atoms_done) = (0, false);
    for row in text.strip_suffix('\n').unwrap_or(text).split('\n') {
        if row.starts_with("Precise positions") {
            break;
        }
        atoms_done |= row.contains("NUMBER OF SYMMETRY OPERATIONS");
        let is_position = !atoms_done && row.get(8..12) == Some(": X=") && row.len() >= 48;
        if is_position {
            let p = positions
                .get(at)
                .ok_or_else(|| Error::Invalid("the struct file has more atoms than positions were given".into()))?;
            at += 1;
            out.push_str(&row[..12]);
            out.push_str(&coordinate(p[0]));
            out.push_str(&row[22..25]);
            out.push_str(&coordinate(p[1]));
            out.push_str(&row[35..38]);
            out.push_str(&coordinate(p[2]));
            out.push_str(&row[48..]);
        } else {
            out.push_str(row);
        }
        out.push('\n');
    }
    if at != positions.len() {
        return Err(Error::Invalid(format!(
            "the struct file has {at} atoms, positions were given for {}",
            positions.len()
        )));
    }
    Ok(out)
}

/// The struct file the optimization starts from, `CASE_start.struct`: read if it is there and not `fresh`,
/// else a copy of `CASE.struct`.
pub(crate) fn start(case: &str, fresh: bool) -> Result<String> {
    let file = format!("{case}_start.struct");
    if !fresh && std::fs::metadata(&file).is_ok_and(|m| m.len() > 0) {
        return read_bytewise(&file);
    }
    let text = read_bytewise(&format!("{case}.struct"))?;
    crate::programs::replace(&file, &bytewise(&text))?;
    Ok(text)
}

/// The table of the geometries, `CASE.outputmin`.
pub(crate) fn report(relaxation: &Relaxation, frame: &Frame, history: &[Geometry], converged: bool) -> String {
    use std::fmt::Write as _;
    let mut w = format!(
        "Optimization of the atomic positions, method {}\nthreshold for the largest force {:.4} mRy/bohr ({:.5} eV/A), \
         largest step {:.3} bohr\n",
        relaxation.method.name(),
        relaxation.threshold,
        relaxation.threshold * EV_ANGSTROM_PER_MRY_BOHR,
        relaxation.largest
    );
    if !relaxation.fixed.is_empty() {
        let numbers: Vec<String> = relaxation.fixed.iter().map(|a| (a + 1).to_string()).collect();
        let _ = writeln!(w, "atoms kept fixed: {}", numbers.join(" "));
    } else {
        w.push_str(
            "no atom is kept fixed: the largest force is that of the forces less their mean over all atoms of the \
             cell (their sum is an error of the forces: the energy does not change when all atoms move together)\n",
        );
    }
    w.push_str("\n geometry        energy (Ry)   largest force (mRy/bohr)   (eV/A)\n");
    for (n, geometry) in history.iter().enumerate() {
        let f = largest_force(&frame.driving(&geometry.forces, &relaxation.fixed), &relaxation.fixed);
        let _ = writeln!(
            w,
            "{:9}{:19.8}{:19.6}{:18.6}",
            n + 1,
            geometry.energy,
            f,
            f * EV_ANGSTROM_PER_MRY_BOHR
        );
    }
    if let Some(last) = history.last() {
        w.push_str("\nfirst atom of every set in the last geometry (coordinates of the struct file) and the force on it (Cartesian, mRy/bohr)\n");
        for (set, (p, f)) in last.positions.iter().zip(&last.forces).enumerate() {
            let _ = writeln!(
                w,
                "{:5}{:14.8}{:12.8}{:12.8}{:16.6}{:14.6}{:14.6}",
                set + 1,
                p[0].rem_euclid(1.0),
                p[1].rem_euclid(1.0),
                p[2].rem_euclid(1.0),
                f[0],
                f[1],
                f[2]
            );
        }
    }
    if let Some(last) = history.last().filter(|_| relaxation.fixed.is_empty()) {
        let net = frame.net_force(&last.forces);
        let _ = writeln!(
            w,
            "mean force on the atoms of the cell in the last geometry, not followed:{:14.6}{:14.6}{:14.6}",
            net[0], net[1], net[2]
        );
        let size = net.iter().map(|x| x * x).sum::<f64>().sqrt();
        if size > relaxation.threshold {
            let _ = writeln!(
                w,
                "WARNING: this mean force ({size:.6} mRy/bohr) is larger than the threshold ({:.6}). It is an error that every\n\
                 calculated force shares, so the forces are not known as well as the threshold asks: a denser k-mesh, a\n\
                 larger RKmax or a tighter convergence of the cycle make them so, or a larger threshold is the honest one.",
                relaxation.threshold
            );
        }
    }
    w.push_str(if converged {
        "\nthe forces are below the threshold\n"
    } else {
        "\nthe forces are NOT below the threshold\n"
    });
    w
}

#[cfg(test)]
mod tests {
    use super::*;

    #[rustfmt::skip]
    const ZNO: &str = r"ZnO
H   LATTICE,NONEQUIV.ATOMS:  2 186_P63mc
MODE OF CALC=RELA unit=bohr
  6.140000  6.140000  9.840000 90.000000 90.000000120.000000
ATOM  -1: X=0.33333333 Y=0.66666667 Z=0.00000000
          MULT= 2          ISPLIT= 4
      -1: X=0.66666667 Y=0.33333333 Z=0.50000000
Zn         NPT=  781  R0=0.00005000 RMT=    1.9000   Z:  30.00000
LOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000
                     0.0000000 1.0000000 0.0000000
                     0.0000000 0.0000000 1.0000000
ATOM  -2: X=0.33333333 Y=0.66666667 Z=0.38200000
          MULT= 2          ISPLIT= 4
      -2: X=0.66666667 Y=0.33333333 Z=0.88200000
O          NPT=  781  R0=0.00010000 RMT=    1.6500   Z:   8.00000
LOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000
                     0.0000000 1.0000000 0.0000000
                     0.0000000 0.0000000 1.0000000
   2      NUMBER OF SYMMETRY OPERATIONS
 1 0 0 0.00000000
 0 1 0 0.00000000
 0 0 1 0.00000000
       1
-1 0 0 0.00000000
 0-1 0 0.00000000
 0 0 1 0.50000000
       2
";

    #[test]
    fn options_are_read_and_refused() {
        let r = Relaxation::new("bfgs", None, None, None, None, None).expect("defaults");
        assert_eq!((r.threshold, r.steps, r.largest), (2.0, 40, 0.2));
        assert_eq!(r.cycle_limit(), "1.0000");
        let r = Relaxation::new("cg", Some("0.5"), Some("12"), Some("0.05"), Some("2,1,2"), None).expect("given");
        assert_eq!(
            (r.method, r.threshold, r.steps, r.largest),
            (Method::ConjugateGradient, 0.5, 12, 0.05)
        );
        assert_eq!(r.fixed, vec![1, 0]);
        assert_eq!(r.cycle_limit(), "0.2500");
        for bad in [
            Relaxation::new("newton", None, None, None, None, None),
            Relaxation::new("bfgs", Some("0"), None, None, None, None),
            Relaxation::new("bfgs", None, Some("0"), None, None, None),
            Relaxation::new("bfgs", None, None, Some("3"), None, None),
            Relaxation::new("bfgs", None, None, None, Some("0"), None),
            Relaxation::new("bfgs", None, None, None, None, Some("0.5")),
            Relaxation::new("bfgs", None, None, None, None, Some("0.5,0.2")),
            Relaxation::new("bfgs", None, None, None, None, Some("0,1.5")),
            Relaxation::new("bfgs", None, None, None, None, Some("0,x,1")),
        ] {
            assert!(bad.is_err());
        }
        // 1 mRy/bohr = 0.0257 eV/Å
        assert!((EV_ANGSTROM_PER_MRY_BOHR - 0.025_711).abs() < 1.0e-6);
    }

    #[test]
    fn positions_go_into_the_struct_file_and_nothing_else_changes() {
        let with_block =
            format!("{ZNO}Precise positions\n   0.333333333333333   0.666666666666667   0.000000000000000\n");
        let same = moved(
            &with_block,
            &[
                [1.0 / 3.0, 2.0 / 3.0, 0.0],
                [2.0 / 3.0, 1.0 / 3.0, 0.5],
                [1.0 / 3.0, 2.0 / 3.0, 0.382],
                [2.0 / 3.0, 1.0 / 3.0, 0.882],
            ],
        )
        .expect("same");
        assert_eq!(same, ZNO);
        let other = moved(ZNO, &[[0.1, 0.2, -0.25], [0.5, 0.5, 0.999_999_999], [0.0; 3], [0.0; 3]]).expect("moved");
        let lines: Vec<&str> = other.lines().collect();
        assert_eq!(lines[4], "ATOM  -1: X=0.10000000 Y=0.20000000 Z=0.75000000");
        assert_eq!(lines[6], "      -1: X=0.50000000 Y=0.50000000 Z=0.00000000");
        assert_eq!(lines[7], ZNO.lines().nth(7).unwrap());
        assert!(moved(ZNO, &[[0.0; 3]; 3]).is_err());
        assert!(moved(ZNO, &[[0.0; 3]; 5]).is_err());
    }

    #[test]
    fn equivalent_atoms_follow_the_first_and_a_force_moves_along_itself() {
        let structure: Structure = ZNO.parse().expect("structure");
        let frame = Frame::new(&structure).expect("frame");
        assert_eq!(frame.sets(), 2);
        let first = frame.first_positions();
        assert_eq!(first[1], [0.333_333_33, 0.666_666_67, 0.382]);
        // a force on oxygen along z, in mRy/bohr, with zinc held: both oxygen atoms move up by the same
        // amount, zinc stays
        let relaxation = Relaxation::new("bfgs", None, None, Some("0.5"), Some("1"), None).expect("options");
        let history = [Geometry {
            positions: first.clone(),
            forces: vec![[0.0; 3], [0.0, 0.0, 20.0]],
            energy: -1.0,
        }];
        let (next, farthest) = frame.next(&relaxation, &history, 1.0).expect("step");
        // 0.020 Ry/bohr over the stiffness of the first step
        let expected = 0.020 / relax::STIFFNESS;
        assert!((farthest - expected).abs() < 1.0e-12, "{farthest}");
        assert!((next[1][2] - 0.382 - expected / 9.84).abs() < 1.0e-12);
        assert_eq!(next[0], first[0]);
        let all = frame.all_positions(&next);
        assert!((all[3][2] - 0.882 - expected / 9.84).abs() < 1.0e-12);
        assert_eq!(&all[..2], &frame.all_positions(&first)[..2]);
        // a displacement in the plane turns round with the screw axis for the second atom
        let mut shifted = first.clone();
        shifted[1][0] += 0.01;
        shifted[1][1] += 0.03;
        let all = frame.all_positions(&shifted);
        assert!(
            (all[3][0] - (0.666_666_67 - 0.01)).abs() < 1.0e-12 && (all[3][1] - (0.333_333_33 - 0.03)).abs() < 1.0e-12
        );
        // half the step, and an atom that is fixed
        let (half, far) = frame.next(&relaxation, &history, 0.5).expect("step");
        assert!((far - expected / 2.0).abs() < 1.0e-12 && (half[1][2] - 0.382 - expected / 2.0 / 9.84).abs() < 1.0e-12);
        let fixed = Relaxation {
            fixed: vec![1],
            ..relaxation
        };
        assert_eq!(frame.next(&fixed, &history, 1.0).expect("step").1, 0.0);
        assert_eq!(largest_force(&history[0].forces, &fixed.fixed), 0.0);
        assert_eq!(largest_force(&history[0].forces, &[]), 20.0);
        let text = report(&fixed, &frame, &history, false);
        assert!(
            text.contains("atoms kept fixed: 2") && text.contains("NOT below"),
            "{text}"
        );
        assert_eq!(largest_force(&frame.driving(&history[0].forces, &[1]), &[1]), 0.0);
    }

    #[test]
    fn the_mean_force_along_a_polar_axis_is_not_followed_when_no_atom_is_held() {
        let structure: Structure = ZNO.parse().expect("structure");
        let frame = Frame::new(&structure).expect("frame");
        let first = frame.first_positions();
        let free = Relaxation::new("bfgs", None, None, Some("0.5"), None, None).expect("options");
        // forces as a calculation gives them at the minimum of wurtzite: nearly opposite along the axis, with
        // a sum that is their error; in the plane the two atoms of a set cancel by themselves
        let forces = vec![[3.0, -1.0, 0.41], [0.0, 0.0, 0.057]];
        let net = frame.net_force(&forces);
        assert!(
            net[0].abs() < 1e-12 && net[1].abs() < 1e-12 && (net[2] - 0.2335).abs() < 1e-12,
            "{net:?}"
        );
        let driving = frame.driving(&forces, &[]);
        assert!((driving[0][2] - 0.1765).abs() < 1e-12 && (driving[1][2] + 0.1765).abs() < 1e-12);
        assert_eq!(driving[0][0], 3.0);
        // the step keeps the centre of the atoms where it is: zinc and oxygen move by opposite amounts
        let history = [Geometry {
            positions: first.clone(),
            forces: vec![[0.0, 0.0, 0.41], [0.0, 0.0, 0.057]],
            energy: -1.0,
        }];
        let (next, _) = frame.next(&free, &history, 1.0).expect("step");
        let (zinc, oxygen) = (next[0][2] - first[0][2], next[1][2] - first[1][2]);
        assert!(zinc > 0.0 && (zinc + oxygen).abs() < 1e-15, "{zinc} {oxygen}");
        // judged by what is followed: 0.1765 mRy/bohr, below a threshold of 0.2 that 0.41 would never meet
        assert!((largest_force(&frame.driving(&history[0].forces, &[]), &[]) - 0.1765).abs() < 1e-12);
        let text = report(&free, &frame, &history, true);
        assert!(
            text.contains("no atom is kept fixed") && text.contains("not followed:"),
            "{text}"
        );
        // the mean force, 0.2335 mRy/bohr, against the threshold: larger than 0.2, which is said; not larger
        // than 0.25, and nothing is said; with an atom held there is no mean force to speak of
        let tight = Relaxation::new("bfgs", Some("0.2"), None, None, None, None).expect("options");
        let loose = Relaxation::new("bfgs", Some("0.25"), None, None, None, None).expect("options");
        let held = Relaxation::new("bfgs", Some("0.2"), None, None, Some("1"), None).expect("options");
        let [net, size, large] = frame.net_force_fields(&history[0].forces, &tight);
        assert!((net[2].as_f64().unwrap() - 0.2335).abs() < 1e-12 && (size.as_f64().unwrap() - 0.2335).abs() < 1e-12);
        assert_eq!(large, true);
        assert_eq!(frame.net_force_fields(&history[0].forces, &loose)[2], false);
        assert!(frame
            .net_force_fields(&history[0].forces, &held)
            .iter()
            .all(serde_json::Value::is_null));
        let warned = report(&tight, &frame, &history, true);
        assert!(
            warned.contains("WARNING: this mean force (0.233500 mRy/bohr) is larger than the threshold (0.200000)"),
            "{warned}"
        );
        assert!(!report(&loose, &frame, &history, true).contains("WARNING"));
        assert!(!report(&held, &frame, &history, true).contains("WARNING"));
        // with an atom held the forces are taken as they are
        assert_eq!(frame.driving(&history[0].forces, &[0]), history[0].forces);
    }

    #[test]
    fn a_layer_holds_the_sets_with_an_atom_in_it() {
        let structure: Structure = ZNO.parse().expect("structure");
        let frame = Frame::new(&structure).expect("frame");
        // zinc at z = 0 and 0.5, oxygen at 0.382 and 0.882
        assert_eq!(frame.in_layer(0.0, 0.1), [0]);
        assert_eq!(frame.in_layer(0.3, 0.4), [1]);
        assert_eq!(frame.in_layer(0.45, 0.9), [0, 1]);
        assert_eq!(frame.in_layer(0.9, 1.0), [0]);
        assert!(frame.in_layer(0.1, 0.3).is_empty());
        let asked = Relaxation::new("bfgs", None, None, None, Some("2"), Some("0.3,0.4")).expect("options");
        assert_eq!(asked.resolved(&frame).fixed, [1]);
        let asked = Relaxation::new("bfgs", None, None, None, None, Some("0,0.1")).expect("options");
        assert_eq!(asked.resolved(&frame).fixed, [0]);
    }
}
