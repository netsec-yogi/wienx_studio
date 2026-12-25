//! How much memory the cycle of a calculation will hold, estimated from the files of its initialisation.
//!
//! All programs of the cycle run in one process, one after the other, so the process holds at most what
//! the largest of them holds. Each program is counted by its largest arrays, as the code allocates them;
//! what is not counted (lists of stars, tables of the spheres, text of the files) is covered by allowances
//! fitted to measurements. `validation/validate_memory.py` compares the estimate with the measured peak.
//!
//! The quantities that decide:
//! - `lapw0`: the points of its Fourier mesh, 40 bytes each (where the integrals between the spheres are
//!   taken: the step function and a product, both complex, and the real density); in a spin-polarized
//!   calculation (the densities `case.clmup` and `case.clmdn` exist) 26 bytes more, as measured: the densities
//!   and the potentials of the two spins on the mesh.
//! - `lapw1`: the matrix size `n` (both matrices in one array, the factor of the overlap and the Hermitian
//!   matrix that is reduced: three matrices of `n²` numbers of 8 or 16 bytes for a moment, two after it), and
//!   the eigenvectors of one k-point; they are written to the vector file k-point by k-point. Several
//!   k-points are worked on at the same time ([`at_once`]): as many as there are threads, k-points, and
//!   room for their matrices in half of the memory that is free.
//! - `lapw2`: the eigenvectors of one k-point, read from the vector file, and the radial products of every
//!   inequivalent atom. The atoms of a k-point are worked on side by side, one for each thread.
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
    /// k-points that `lapw1` is expected to work on at the same time.
    pub together: usize,
    /// Whether the calculation is spin-polarized (the densities of both spins exist).
    pub spin_polarized: bool,
}

/// The threads of the engine: `OMP_NUM_THREADS` if it is a number above zero (a job of the application gets
/// its share that way), else the logical cores of the machine.
#[must_use]
pub fn threads() -> usize {
    std::env::var("OMP_NUM_THREADS")
        .ok()
        .and_then(|v| v.trim().parse::<usize>().ok())
        .filter(|&t| t > 0)
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, usize::from))
}

/// How many k-points `lapw1` works on at the same time: one for each thread, as long as their matrices fit
/// into half of the memory that is free now, or half of `WIENX_MEMORY_LIMIT` (bytes; the limit of the
/// application) if that is less. Where the free memory cannot be read, one k-point after the other.
#[must_use]
pub fn at_once() -> lapw::run::AtOnce {
    let free = std::fs::read_to_string("/proc/meminfo").ok().and_then(|text| {
        let line = text.lines().find(|l| l.starts_with("MemAvailable:"))?;
        line.split_whitespace()
            .nth(1)?
            .parse::<u64>()
            .ok()
            .map(|kib| kib * 1024)
    });
    let limit = std::env::var("WIENX_MEMORY_LIMIT")
        .ok()
        .and_then(|v| v.trim().parse::<u64>().ok())
        .filter(|&l| l > 0);
    let room = match (free, limit) {
        (Some(free), Some(limit)) => free.min(limit),
        (Some(free), None) => free,
        (None, _) => 0,
    };
    lapw::run::AtOnce {
        threads: threads(),
        matrix_bytes: room / 2,
    }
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
    memory_with(case, at_once())
}

/// The same for a given number of threads and room for the matrices of `lapw1`.
///
/// # Errors
/// As [`memory`].
pub fn memory_with(case: &str, shared: lapw::run::AtOnce) -> Result<Estimate> {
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

    // spin-polarized as lapw0 and the cycle decide it: the densities of both spins are there
    let filled = |ending: &str| std::fs::metadata(format!("{case}.{ending}")).is_ok_and(|m| m.len() > 0);
    let spin_polarized = filled("clmup") && filled("clmdn");
    let spins = if spin_polarized { 2.0 } else { 1.0 };
    // 40 bytes a point are counted; 2 more and the megabytes were measured. With two spins the energy integral
    // holds the step function, the sum over the spins, one density and one product: 56 bytes a point counted
    // and measured (bcc Fe, 13.8 million points), with the same margin 60.
    let lapw0 = 6.0 * MIB + (if spin_polarized { 60.0 } else { 42.0 }) * points + 32.0 * radial * spins;
    // three matrices while the array of both is copied, then two and the eigenvectors: as the solver found
    // them (real), with their phases, transformed back, and as they are written
    let matrices = (3.0 * width * n * n).max(2.0 * width * n * n + (8.0 + 2.0 * width) * n * eigenvalues);
    // fitted: megabytes for every inequivalent atom (the tables of the spheres) and bytes for every basis
    // function of a k-point (the tables of its plane waves), which are not counted one by one. Fitted to 108
    // measurements with one and with two k-points at a time so that none of 40 MiB or more is underestimated
    // by more than 7 %.
    let per_wave = 1600.0 * width * n;
    let tables = atoms as f64 * if complex { 6.0 } else { 2.0 } * MIB + per_wave;
    // several k-points at the same time: lapw1 starts another one while the matrices fit
    let wanted = shared.threads.min(k_points).max(1) as f64;
    let held = (wanted * matrices).min(matrices.max(shared.matrix_bytes as f64));
    let together = (held / matrices).max(1.0);
    // a further k-point adds its matrices if the moments in which each holds three of them coincide, and
    // less if they do not (measured: 0.7 to 2.9 times the three matrices): the estimate counts them all
    let lapw1 = 6.0 * MIB + record + text + held + tables + (together - 1.0) * (record + per_wave);
    // the vectors of a k-point are complex in lapw2 whatever they are in the file
    // several atoms at the same time, each with its coefficients for every state and plane wave of the
    // k-point (measured on YBa2Cu3O7 only: 29 MiB more with eight atoms side by side)
    let side_by_side = shared.threads.min(atoms).max(1) as f64;
    let lapw2 = 6.0 * MIB + 16.0 * n * eigenvalues * side_by_side + atoms as f64 * 5.0 * MIB;
    // the mixer: two memories of eight vectors and about fifteen more, over the spheres and the plane waves
    // (with two spins the vectors hold both)
    let mixer = 8.0 * MIB + 8.0 * radial * 31.0 * spins;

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
        together: together.round() as usize,
        spin_polarized,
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
        "from: Fourier mesh {} x {} x {}, matrix size {} ({}), {} k-points, {} eigenvalues assumed, {} inequivalent atoms, {} k-points at the same time{}",
        e.mesh[0],
        e.mesh[1],
        e.mesh[2],
        e.matrix,
        if e.complex { "complex" } else { "real" },
        e.k_points,
        e.eigenvalues,
        e.atoms,
        e.together,
        if e.spin_polarized { ", spin-polarized" } else { "" }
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
            let estimate = memory_with(&case, lapw::run::AtOnce::ONE).unwrap();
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
            // several k-points at the same time: lapw1 holds the matrices of each, as far as there is room
            assert_eq!(estimate.together, 1, "{name}");
            let matrices = lapw::run::AtOnce::bytes(matrix, complex);
            let lapw1 = |threads, room: u64| {
                let shared = lapw::run::AtOnce {
                    threads,
                    matrix_bytes: room * matrices,
                };
                let e = memory_with(&case, shared).unwrap();
                (e.together, e.programs[1].1)
            };
            let (one, eight, bounded, many) = (lapw1(1, 100), lapw1(8, 100), lapw1(8, 3), lapw1(100, 1000));
            assert_eq!((one.0, eight.0, bounded.0, many.0), (1, 8, 3, 47), "{name}");
            assert_eq!(one.1, estimate.programs[1].1, "{name}");
            // each further k-point adds its matrices (or the eigenvectors with two matrices, if that is more)
            // and the tables of its plane waves (megabytes); with room for three, no more than that room
            let more = eight.1 - one.1;
            assert!(
                more >= 7 * matrices && more < 7 * (2 * matrices + 8 * 1_048_576),
                "{name}: {more}"
            );
            let more = bounded.1 - one.1;
            assert!(more > 0 && more < 3 * matrices + 16 * 1_048_576, "{name}: {more}");
        }
    }
}
