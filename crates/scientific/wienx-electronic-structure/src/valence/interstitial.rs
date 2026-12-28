//! The valence density between the spheres as a Fourier series (`recfil`, `recpr`, `stern`, `fourir`, `getfft`
//! of `lapw2`).
//!
//! Every occupied wave function is transformed to a mesh in real space, the squares are added with the weights
//! of the states, and the sum is transformed back. Of the result one coefficient per star of reciprocal lattice
//! vectors is kept, the average over the members of the star with their phases.

use super::bands::Bands;
use super::fermi::Occupation;
use super::lattice::Geometry;
use super::vector::{Reader, Source};
use num_complex::Complex64;
use std::fmt::Write as _;
use wienx_core::fortran::scientific;
use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_density::lattice::Cell;
use wienx_density::stars::{fft_size, generate, Operation};
use wienx_fft::{Direction, Fast, Grid, Transform};

/// The stars of reciprocal lattice vectors up to the cutoff of the density.
#[derive(Debug, Clone, PartialEq)]
pub struct Stars {
    /// One vector of every star (`KZZ`), ordered by length.
    pub vectors: Vec<[i32; 3]>,
    /// The members of every star.
    pub members: Vec<Vec<[i32; 3]>>,
    /// The phase factor of every member, averaged over the operations that lead to it (`TAUK`). In the version
    /// for crystals with inversion symmetry only the real part is kept.
    pub phases: Vec<Vec<Complex64>>,
}

/// `STERN` of `lapw2`: the members of the star of `g` and their phase factors.
fn stern(g: [i32; 3], structure: &Structure, complex: bool) -> (Vec<[i32; 3]>, Vec<Complex64>) {
    let tpi = 2.0 * std::f64::consts::PI;
    let (mut members, mut phases, mut counts): (Vec<[i32; 3]>, Vec<Complex64>, Vec<i32>) =
        (Vec::new(), Vec::new(), Vec::new());
    for op in &structure.operations {
        let mut tk = 0.0;
        let mut k = [0; 3];
        for j in 0..3 {
            tk += op.translation[j] * f64::from(g[j]) * tpi;
            for l in 0..3 {
                // IZ(j,l) is column j of line l of the struct file
                k[j] += op.rotation[l][j] * g[l];
            }
        }
        let phase = if complex {
            Complex64::new(tk.cos(), tk.sin())
        } else {
            Complex64::new(tk.cos(), 0.0)
        };
        match members.iter().position(|m| *m == k) {
            Some(m) => {
                phases[m] += phase;
                counts[m] += 1;
            }
            None => {
                members.push(k);
                phases.push(phase);
                counts.push(1);
            }
        }
    }
    for (p, n) in phases.iter_mut().zip(&counts) {
        *p = Complex64::new(p.re / f64::from(*n), p.im / f64::from(*n));
    }
    (members, phases)
}

impl Stars {
    /// The list for vectors up to `gmax` (bohr⁻¹).
    ///
    /// # Errors
    /// If there are fewer than three vectors within the cutoff.
    pub fn new(structure: &Structure, geometry: &Geometry, gmax: f64, complex: bool) -> Result<Self> {
        let cell = Cell {
            lattice: structure.lattice.trim().to_string(),
            lengths: structure.lengths,
            pia: geometry.pia,
            br1_rec: geometry.br1,
            br2_rec: geometry.br2,
            br1_dir: [[0.0; 3]; 3],
            br2_dir: [[0.0; 3]; 3],
            volume: geometry.volume,
            ortho: geometry.ortho,
        };
        let operations: Vec<Operation> = structure
            .operations
            .iter()
            .map(|op| {
                let mut rotation = [[0; 3]; 3];
                for j in 0..3 {
                    for l in 0..3 {
                        rotation[j][l] = op.rotation[l][j];
                    }
                }
                Operation {
                    rotation,
                    translation: op.translation,
                }
            })
            .collect();
        let waves = generate(&cell, &operations, gmax, None)?;
        let (mut members, mut phases) = (Vec::new(), Vec::new());
        for g in &waves.vectors {
            let (m, p) = stern(*g, structure, complex);
            members.push(m);
            phases.push(p);
        }
        Ok(Self {
            vectors: waves.vectors,
            members,
            phases,
        })
    }
}

/// What [`density`] gives.
#[derive(Debug, Clone, PartialEq)]
pub struct Interstitial {
    /// The Fourier coefficient of the valence density for every star.
    pub coefficients: Vec<Complex64>,
    /// If asked for: per star the sum for the force, not yet scaled.
    pub kinetic: Option<Vec<Complex64>>,
    /// One over the number of mesh points, the factor the sums for the force still need.
    pub scale: f64,
}

/// The Fourier coefficient of the valence density for every star; with `force` also the sums for the term of
/// the force on the surfaces of the spheres ([`super::force::surface`]) and the factor they are to be scaled
/// with, one over the number of mesh points.
///
/// `vector` holds `case.vector`; `orbitals` is the number of basis functions that are local orbitals; `bands`
/// are the eigenvalues of `case.energy`, by which the original selects the states here.
///
/// # Errors
/// If the files do not fit together.
#[allow(clippy::too_many_arguments)]
pub fn density(
    geometry: &Geometry,
    stars: &Stars,
    vector: Source,
    atoms: usize,
    complex: bool,
    orbitals: usize,
    bands: &Bands,
    occupation: &Occupation,
    emin: f64,
    force: bool,
) -> Result<Interstitial> {
    let (mut reader, _) = Reader::new(vector, atoms, complex)?;
    let mut size = [0usize; 3];
    let mut kmax = [0i32; 3];
    let mut sum: Option<Grid> = None;
    let mut work: Option<Grid> = None;
    // Σ w (|∇ψ|² − ε |ψ|²) on the mesh, for the force
    let mut kinetic: Option<Grid> = None;
    let fft_error = |e: wienx_fft::Error| Error::Invalid(format!("mesh of the interstitial density: {e}"));
    let mut kkk = 0;
    while let Some(point) = reader.next_point()? {
        let waves = point
            .indices
            .len()
            .checked_sub(orbitals)
            .ok_or_else(|| Error::Invalid("case.vector has fewer basis functions than local orbitals".into()))?;
        if sum.is_none() {
            // The mesh follows from the plane waves of the first k-point.
            for g in &point.indices[..waves] {
                for d in 0..3 {
                    kmax[d] = kmax[d].max(g[d].abs());
                }
            }
            for d in 0..3 {
                kmax[d] += 1;
                size[d] = fft_size((2 * kmax[d] + 1) * 2) as usize;
            }
            sum = Some(Grid::zeros(size).map_err(fft_error)?);
            work = Some(Grid::zeros(size).map_err(fft_error)?);
            if force {
                kinetic = Some(Grid::zeros(size).map_err(fft_error)?);
            }
        }
        if kkk >= bands.points() || bands.counts[kkk] != point.energies.len() {
            return Err(Error::Invalid(format!(
                "case.vector and case.energy differ at k-point {}",
                kkk + 1
            )));
        }
        let ne = point.energies.len();
        let weights = &occupation.weights[kkk * occupation.width..][..ne];
        let (mut jmin, mut je) = (1usize, 0i64);
        for num in 0..ne {
            let e = bands.energy(kkk, num);
            if e < emin {
                jmin += 1;
            }
            if e <= occupation.shifted {
                je += 1;
            }
            if e >= emin && e <= occupation.shifted && weights[num].abs() < 1.0e-13 {
                je -= 1;
            }
        }
        kkk += 1;
        if je <= 0 {
            continue;
        }
        let (total, grid) = (sum.as_mut().expect("set above"), work.as_mut().expect("set above"));
        for je1 in (jmin..=je as usize).rev() {
            let w = weights[je1 - 1];
            if w == 0.0 {
                continue;
            }
            grid.values_mut().fill(Complex64::default());
            for i in 0..waves {
                let g = point.indices[i];
                let at = grid.index_of([i64::from(g[0]), i64::from(g[1]), i64::from(g[2])]);
                grid.values_mut()[at] = point.vectors[je1 - 1][i];
            }
            Fast.transform(grid, Direction::Forward);
            for (s, v) in total.values_mut().iter_mut().zip(grid.values()) {
                s.re += w * (v.re * v.re + v.im * v.im);
            }
            if let Some(tloc) = kinetic.as_mut() {
                let we = -w * point.energies[je1 - 1];
                for (s, v) in tloc.values_mut().iter_mut().zip(grid.values()) {
                    s.re += we * (v.re * v.re + v.im * v.im);
                }
                // the three Cartesian components of (k + K) ψ
                for ii in 0..3 {
                    grid.values_mut().fill(Complex64::default());
                    for i in 0..waves {
                        let g = point.indices[i];
                        let b = &geometry.br1[ii];
                        let component = (point.k[0] + f64::from(g[0])) * b[0]
                            + (point.k[1] + f64::from(g[1])) * b[1]
                            + (point.k[2] + f64::from(g[2])) * b[2];
                        let at = grid.index_of([i64::from(g[0]), i64::from(g[1]), i64::from(g[2])]);
                        grid.values_mut()[at] = component * point.vectors[je1 - 1][i];
                    }
                    Fast.transform(grid, Direction::Forward);
                    for (s, v) in tloc.values_mut().iter_mut().zip(grid.values()) {
                        s.re += w * (v.re * v.re + v.im * v.im);
                    }
                }
            }
        }
    }
    let Some(mut total) = sum else {
        return Err(Error::Invalid("case.vector holds no k-point".into()));
    };
    Fast.transform(&mut total, Direction::Backward);
    let fftin = 1.0 / (size[0] * size[1] * size[2]) as f64;
    total.scale(fftin);
    // the sum for the force is transformed back and left without the factor, which its user applies
    if let Some(tloc) = kinetic.as_mut() {
        Fast.transform(tloc, Direction::Backward);
    }

    // One value per member of every star. As in the original, the rest of a star is left out when one of its
    // members lies outside the mesh, and the values of the stars after it move up by the members left out.
    let members: usize = stars.members.iter().map(Vec::len).sum();
    let mut rho1 = vec![Complex64::default(); members + 1];
    let mut ekin1 = vec![Complex64::default(); if kinetic.is_some() { members + 1 } else { 0 }];
    let mut index = 0;
    'stars: for star in &stars.members {
        for g in star {
            index += 1;
            for d in 0..3 {
                if g[d].abs() > 2 * kmax[d] {
                    continue 'stars;
                }
            }
            let at = total.index_of([i64::from(g[0]), i64::from(g[1]), i64::from(g[2])]);
            rho1[index - 1] = total.values()[at];
            if let Some(tloc) = &kinetic {
                ekin1[index - 1] = tloc.values()[at];
            }
        }
    }
    let volin = 1.0 / geometry.volume;
    let mut coefficients = Vec::with_capacity(stars.vectors.len());
    let mut sums = Vec::with_capacity(if kinetic.is_some() { stars.vectors.len() } else { 0 });
    let mut at = 0;
    for phases in &stars.phases {
        let (mut value, mut ekin) = (Complex64::default(), Complex64::default());
        for phase in phases {
            let factor = if complex {
                phase.conj()
            } else {
                Complex64::new(phase.re, 0.0)
            };
            value += rho1[at] * factor;
            if kinetic.is_some() {
                ekin += ekin1[at] * factor;
            }
            at += 1;
        }
        coefficients.push(value * volin);
        if kinetic.is_some() {
            sums.push(ekin);
        }
    }
    Ok(Interstitial {
        coefficients,
        kinetic: kinetic.map(|_| sums),
        scale: fftin,
    })
}

/// The second part of `case.clmval`.
pub fn text(stars: &Stars, coefficients: &[Complex64]) -> String {
    let mut w = format!(
        "    VALENCE CHARGE DENSITY IN INTERSTITIAL \n\n         {:10} NUMBER OF PW\n",
        stars.vectors.len()
    );
    for (g, c) in stars.vectors.iter().zip(coefficients) {
        let _ = writeln!(
            w,
            "   {:5}{:5}{:5}{}{}",
            g[0],
            g[1],
            g[2],
            scientific(c.re, 19, 12),
            scientific(c.im, 19, 12)
        );
    }
    w
}
