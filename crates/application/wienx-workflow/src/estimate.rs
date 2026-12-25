//! How much memory the cycle of a calculation will hold, estimated from the files of its initialisation.
//!
//! All programs of the cycle run in one process, one after the other, so the process holds at most what
//! the largest of them holds. Each program is counted by its largest arrays, as the code allocates them;
//! what is not counted (lists of stars, tables of the spheres, text of the files) is covered by allowances
//! fitted to measurements. `validation/validate_memory.py` compares the estimate with the measured peak.
//!
//! The quantities that decide:
//! - `lapw0`: the points of its Fourier mesh, 40 bytes each (where the integrals between the spheres are
//!   taken: the step function and a product, both complex, and the real density).
//! - `lapw1`: the matrix size `n` (both matrices in one array, the factor of the overlap and the Hermitian
//!   matrix that is reduced: three matrices of `n²` numbers of 8 or 16 bytes for a moment, two after it), and
//!   the eigenvectors of one k-point; they are written to the vector file k-point by k-point.
//! - `lapw2`: the eigenvectors of one k-point, read from the vector file, and the radial products of every
//!   inequivalent atom.
//!
//! The number of eigenvalues per k-point is not known before `lapw1` has run; it is taken as half the valence
//! electrons plus 0.05 states per cubic bohr of the primitive cell (the window of 1.5 Ry above the Fermi
//! energy), which fitted the test structures within a third.

use crate::load;
use std::path::Path;
use wienx_core::{Error, Result};
use wienx_electronic_structure::lapw;

const MIB: f64 = 1_048_576.0;
/// Up to this many k-points have their plane waves counted, each one.
const COUNTED: usize = 1000;

/// The estimate and what it was made from.
#[derive(Clone, Debug)]
pub struct Estimate {
    /// What the process is expected to hold at most, in bytes.
    pub bytes: u64,
    /// The same for each program of the cycle, in the order `lapw0`, `lapw1`, `lapw2`, `mixer`.
    pub programs: [(&'static str, u64); 4],
    /// Fourier mesh of `lapw0`.
    pub mesh: [usize; 3],
    /// Largest matrix size among the k-points (plane waves and local orbitals).
    pub matrix: usize,
    /// Whether the matrices are complex (no inversion).
    pub complex: bool,
    /// k-points.
    pub k_points: usize,
    /// Eigenvalues per k-point, as assumed.
    pub eigenvalues: usize,
    /// Inequivalent atoms.
    pub atoms: usize,
}

fn text(case: &str, extension: &str) -> Result<String> {
    let path = format!("{case}.{extension}");
    std::fs::read_to_string(&path).map_err(|e| Error::Invalid(format!("{path}: {e}")))
}

/// The plane waves `k+K` with `|k+K| <= rkm`, counted as `lapw1` lists them (without its limits).
fn plane_waves(geometry: &lapw::lattice::Geometry, rkm: f64, k: [f64; 3]) -> usize {
    let (b, pia) = (&geometry.br2, &geometry.pia);
    let sk = if geometry.ortho {
        [k[0] * pia[0], k[1] * pia[1], k[2] * pia[2]]
    } else {
        std::array::from_fn(|i| k[0] * b[i][0] + k[1] * b[i][1] + k[2] * b[i][2])
    };
    // the box of indices that holds the sphere: along index j the planes of the lattice are 1/|a_j| apart,
    // where a_j is the row of the inverse of the reciprocal vectors
    let det = b[0][0] * (b[1][1] * b[2][2] - b[1][2] * b[2][1]) - b[0][1] * (b[1][0] * b[2][2] - b[1][2] * b[2][0])
        + b[0][2] * (b[1][0] * b[2][1] - b[1][1] * b[2][0]);
    let row = |j: usize| -> [f64; 3] {
        let (p, q) = ((j + 1) % 3, (j + 2) % 3);
        // cross product of the columns p and q, over the determinant
        let c = |i: usize| [b[i][p], b[i][q]];
        let (x, y, z) = (c(0), c(1), c(2));
        [
            (y[0] * z[1] - z[0] * y[1]) / det,
            (z[0] * x[1] - x[0] * z[1]) / det,
            (x[0] * y[1] - y[0] * x[1]) / det,
        ]
    };
    let reach = rkm + (sk[0] * sk[0] + sk[1] * sk[1] + sk[2] * sk[2]).sqrt();
    let bound: [i32; 3] = std::array::from_fn(|j| {
        let a = row(j);
        (reach * (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()).ceil() as i32 + 1
    });
    let mut count = 0;
    for ja in -bound[0]..=bound[0] {
        for jb in -bound[1]..=bound[1] {
            for jc in -bound[2]..=bound[2] {
                let (x, y, z) = (f64::from(ja), f64::from(jb), f64::from(jc));
                let s: [f64; 3] = std::array::from_fn(|i| sk[i] + x * b[i][0] + y * b[i][1] + z * b[i][2]);
                if s[0] * s[0] + s[1] * s[1] + s[2] * s[2] <= rkm * rkm {
                    count += 1;
                }
            }
        }
    }
    count
}

/// The estimate for the calculation `case`, whose initialisation must have finished.
///
/// # Errors
/// If a file of the initialisation is missing or cannot be read.
pub fn memory(case: &str) -> Result<Estimate> {
    let structure = load(&format!("{case}.struct"))?;
    let atoms = structure.sites.len();
    let complex = Path::new(&format!("{case}.in1c")).exists() && !Path::new(&format!("{case}.in1")).exists();
    let width = if complex { 16.0 } else { 8.0 };

    // lapw0: its mesh
    let system = wienx_potential::System::new(&structure)?;
    let request = wienx_potential::files::read_mesh(&text(case, "in0")?);
    let mesh = wienx_potential::mesh::mesh_size(&system, &[], request)
        .map_err(|e| Error::Invalid(format!("{case}.in0: {e}")))?;
    let points = mesh.iter().product::<usize>() as f64;

    // the spheres: values per radial point and LM combination, and the valence electrons
    let in2 = text(case, if complex { "in2c" } else { "in2" })?;
    let (lists, _) =
        wienx_density::files::read_in2(&in2, atoms).map_err(|e| Error::Invalid(format!("{case}.in2: {e}")))?;
    let radial: f64 = lists
        .iter()
        .zip(&structure.sites)
        .map(|(lm, site)| (lm.len() * site.mesh_points) as f64)
        .sum();
    let electrons: f64 = in2
        .lines()
        .nth(1)
        .and_then(|l| l.split_whitespace().nth(1))
        .and_then(|t| t.parse().ok())
        .ok_or_else(|| Error::Invalid(format!("{case}.in2: the number of electrons is not in the second line")))?;

    // lapw1: matrix size and eigenvalues
    let in1 = text(case, if complex { "in1c" } else { "in1" })?;
    let given = lapw::input::read(&in1, atoms).map_err(|e| Error::Invalid(format!("{case}.in1: {e}")))?;
    let geometry = lapw::lattice::Geometry::new(&structure)?;
    let smallest = geometry.rmt.iter().copied().fold(f64::INFINITY, f64::min);
    let rkm = given.rkmax / smallest;
    let mut local_orbitals = 0;
    for (atom, multiplicity) in given.atoms.iter().zip(&geometry.multiplicity) {
        let mut previous = None;
        for line in &atom.lines {
            // a second line for the same l is a local orbital, and so is the lo of APW+lo
            if previous == Some(line.l) || line.kind == 1 {
                local_orbitals += (2 * line.l + 1) * multiplicity;
            }
            previous = Some(line.l);
        }
    }
    let klist =
        lapw::input::read_klist(&text(case, "klist")?).map_err(|e| Error::Invalid(format!("{case}.klist: {e}")))?;
    let k_points = klist.len().max(1);
    // the largest of all k-points; of a very long list every few are counted, which misses a few waves at most
    let waves = klist
        .iter()
        .step_by(klist.len().div_ceil(COUNTED).max(1))
        .map(|point| plane_waves(&geometry, rkm, point.k))
        .max()
        .unwrap_or_else(|| plane_waves(&geometry, rkm, [0.0; 3]));
    let matrix = waves + local_orbitals;
    let n = matrix as f64;
    let volume = 1.0 / geometry.inverse_volume;
    let eigenvalues = (electrons / 2.0 + 0.05 * volume + 4.0)
        .ceil()
        .min(n)
        .min(lapw::run::NUME as f64);
    // one k-point in the vector file: the plane waves, and for every eigenvalue its vector and a header
    let record = 12.0 * n + eigenvalues * (width * n + 28.0) + 58.0;
    // the text of case.energy and case.output1 is collected for all k-points: some 60 bytes an eigenvalue
    let text = k_points as f64 * eigenvalues * 60.0;

    // 40 bytes a point are counted; 2 more and the megabytes were measured
    let lapw0 = 6.0 * MIB + 42.0 * points + 32.0 * radial;
    // three matrices while the array of both is copied, then two and the eigenvectors: as the solver found
    // them (real), with their phases, transformed back, and as they are written
    let matrices = (3.0 * width * n * n).max(2.0 * width * n * n + (8.0 + 2.0 * width) * n * eigenvalues);
    // fitted: megabytes for every inequivalent atom and bytes for every basis function (the tables of the
    // spheres and of the plane waves, which are not counted one by one)
    let tables = atoms as f64 * width * 0.45 * MIB + 800.0 * width * n;
    let lapw1 = 7.0 * MIB + record + text + matrices + tables;
    // the vectors of a k-point are complex in lapw2 whatever they are in the file
    let lapw2 = 6.0 * MIB + 16.0 * n * eigenvalues + atoms as f64 * 5.0 * MIB;
    // the mixer: two memories of eight vectors and about fifteen more, over the spheres and the plane waves
    let mixer = 8.0 * MIB + 8.0 * radial * 31.0;

    let programs = [
        ("lapw0", lapw0 as u64),
        ("lapw1", lapw1 as u64),
        ("lapw2", lapw2 as u64),
        ("mixer", mixer as u64),
    ];
    Ok(Estimate {
        bytes: programs.iter().map(|p| p.1).max().unwrap_or(0),
        programs,
        mesh,
        matrix,
        complex,
        k_points,
        eigenvalues: eigenvalues as usize,
        atoms,
    })
}

/// `wienx estimate CASE`: prints the estimate.
pub fn estimate(case: &str, options: &[&str]) -> Result<bool> {
    if let Some(unknown) = options.first() {
        return Err(Error::Invalid(format!("estimate: unknown option {unknown}")));
    }
    let e = memory(case)?;
    println!(
        "memory of the cycle, estimated: {:.0} MiB ({} bytes)",
        e.bytes as f64 / MIB,
        e.bytes
    );
    for (name, bytes) in e.programs {
        println!("  {name}: {:.0} MiB", bytes as f64 / MIB);
    }
    println!(
        "from: Fourier mesh {} x {} x {}, matrix size {} ({}), {} k-points, {} eigenvalues assumed, {} inequivalent atoms",
        e.mesh[0],
        e.mesh[1],
        e.mesh[2],
        e.matrix,
        if e.complex { "complex" } else { "real" },
        e.k_points,
        e.eigenvalues,
        e.atoms
    );
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Largest matrix size and largest number of eigenvalues among the k-points of a `case.energy`.
    fn recorded(case: &str) -> (usize, usize) {
        let mut largest = (0, 0);
        for line in std::fs::read_to_string(format!("{case}.energy")).unwrap().lines() {
            // the line of a k-point: three coordinates of 19 columns, a name, then the two counts
            if line.len() >= 79 && line[..57].matches('E').count() == 3 {
                let number = |from: usize| line[from..from + 6].trim().parse::<usize>().unwrap();
                largest = (largest.0.max(number(67)), largest.1.max(number(73)));
            }
        }
        largest
    }

    #[test]
    fn the_quantities_are_those_of_the_reference_calculations() {
        let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../validation/reference");
        for (name, mesh, complex) in [("si", [108; 3], false), ("gaas", [120; 3], true)] {
            let case = format!("{root}/{name}/{name}");
            let estimate = memory(&case).unwrap();
            let (matrix, eigenvalues) = recorded(&case);
            // the matrix size is counted, not estimated: it is that of the original lapw1
            assert_eq!(
                (estimate.matrix, estimate.mesh, estimate.complex),
                (matrix, mesh, complex),
                "{name}"
            );
            assert_eq!(estimate.k_points, 47, "{name}");
            // the eigenvalues are assumed: within a third of what the original found
            let ratio = estimate.eigenvalues as f64 / eigenvalues as f64;
            assert!(
                (0.67..=1.34).contains(&ratio),
                "{name}: {} assumed, {eigenvalues} found",
                estimate.eigenvalues
            );
            // on these small cells lapw0 holds the most: 40 bytes for each point of its mesh and little else
            let points = mesh.iter().product::<usize>() as f64;
            assert_eq!(estimate.bytes, estimate.programs[0].1, "{name}");
            assert!(
                (40.0 * points..45.0 * points + 16.0 * MIB).contains(&(estimate.bytes as f64)),
                "{name}"
            );
        }
    }
}
