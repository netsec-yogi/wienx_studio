//! Exchange-correlation potential and energy density between the spheres (`xcpot3.F`).
//!
//! The plane-wave density is put on a real-space mesh by a Fourier transform, the functional is
//! evaluated at every mesh point, and the result is transformed back and read off at the vectors
//! of the stars. Gradients are not taken in reciprocal space: at every point a polynomial of second
//! order is fitted to the density at the surrounding mesh points by least squares (`pwxad4.F`,
//! `pwxad5.f`), and its coefficients give the gradient, the Laplacian and `∇ρ·∇|∇ρ|`.
//!
//! The original calls FFTW and inverts the 10×10 matrix of the fit with LAPACK; neither rounds
//! like the transforms and the inverse used here, so this part agrees with the original to
//! rounding, not bit for bit (`validation/compare_mesh.py` measures the difference).
//!
//! Only densities without spin polarization so far.

use crate::coulomb::stern;
use crate::density::Density;
use crate::system::System;
use wienx_core::{Error, Result};
use wienx_density::stars::fft_size;
use wienx_density::superposition::in_parallel;
use wienx_density_functional::crystal::{available, evaluate, Spin};
use wienx_density_functional::Functional;
use wienx_fft::{Direction, Fast, Grid, Transform};
use wienx_math::Complex64;

/// Density at or below which gradient corrections are dropped on the mesh (`ChargeCut` of `pwxad5.f`).
pub const CUT_MESH: f64 = 1e-9;
/// Mesh points with a spin density below this get the average potential of the points between
/// [`RHO_MIN1`] and this (`rho_min0`).
pub const RHO_MIN0: f64 = 2e-8;
/// Lower end of the densities that enter that average (`rho_min1`).
pub const RHO_MIN1: f64 = 1e-9;

/// What `case.in0` asks for the mesh: explicit sizes (used where positive) and an enhancement factor.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MeshRequest {
    /// Mesh sizes; a size that is not positive is derived from the plane waves.
    pub sizes: [i32; 3],
    /// Factor on the sizes.
    pub factor: f64,
}

impl Default for MeshRequest {
    fn default() -> Self {
        Self {
            sizes: [0; 3],
            factor: 1.0,
        }
    }
}

/// Exchange and correlation between the spheres.
#[derive(Debug, Clone, PartialEq)]
pub struct MeshXc {
    /// Mesh size.
    pub size: [usize; 3],
    /// Star coefficients of the potential in Rydberg (`VKVXC`), in the order of the density.
    pub potential: Vec<Complex64>,
    /// Star coefficients of the energy per electron in Rydberg (`VKEXC`).
    pub energy: Vec<Complex64>,
    /// Number of mesh points whose potential was replaced by the low-density average.
    pub low_density_points: usize,
    /// If any point has a density in the low-density window: their number and the mean potential
    /// there, which replaced the potential of the points counted above.
    pub window: Option<(usize, f64)>,
    /// Number of points of the fit and its polynomial terms per point.
    pub stencil: usize,
}

/// Index of a plane wave along the three mesh axes (`SETFF1`, `GETFF1`).
fn mesh_index(system: &System, k: [i32; 3]) -> [i32; 3] {
    let l = &system.lattice;
    if !l.ortho {
        return k;
    }
    let [x, y, z] = k.map(f64::from);
    let along = |i: usize| ((l.avec[i][0] * x + l.avec[i][1] * y + l.avec[i][2] * z) / l.lengths[i]).round() as i32;
    [along(0), along(1), along(2)]
}

/// Mesh size as the main program of `lapw0` chooses it: twice the largest index of any plane wave
/// plus one, or the size asked for, times the factor, raised to a product of 2, 3 and 5.
///
/// # Errors
/// If a size comes out as less than one.
pub fn mesh_size(system: &System, stars: &[Vec<([i32; 3], Complex64)>], request: MeshRequest) -> Result<[usize; 3]> {
    let mut iff = [0i32; 3];
    for star in stars.iter().skip(1) {
        for (k, _) in star {
            let ii = mesh_index(system, *k);
            for d in 0..3 {
                iff[d] = iff[d].max(ii[d]).max(k[d]);
            }
        }
    }
    let mut size = [0usize; 3];
    for d in 0..3 {
        let mut n = (iff[d] + 1) * 2;
        if request.sizes[d] > 0 {
            n = request.sizes[d];
        }
        let n = (f64::from(n) * request.factor) as i32;
        if n < 1 {
            return Err(Error::Invalid(format!("FFT mesh of size {n} along axis {}", d + 1)));
        }
        size[d] = fft_size(n) as usize;
    }
    Ok(size)
}

/// `SETFF1` and the transform to real space: the function with star coefficients `coefficients`
/// on the mesh.
fn to_mesh(
    system: &System,
    stars: &[Vec<([i32; 3], Complex64)>],
    coefficients: &[Complex64],
    size: [usize; 3],
) -> Result<Grid> {
    let mut grid = Grid::zeros(size).map_err(|e| Error::Invalid(e.to_string()))?;
    for (star, c) in stars.iter().zip(coefficients) {
        let nst = star.len() as f64;
        for (k, taup) in star {
            let ii = mesh_index(system, *k);
            for d in 0..3 {
                if ((ii[d] + 1).unsigned_abs() as usize) * 2 > size[d] {
                    return Err(Error::Invalid(format!(
                        "the FFT mesh {size:?} is too small for the plane wave {k:?}"
                    )));
                }
            }
            let at = grid.index_of(ii.map(i64::from));
            grid.values_mut()[at] = c * taup / nst;
        }
    }
    Fast.transform(&mut grid, Direction::Forward);
    Ok(grid)
}

/// Transform back and `GETFF1`: the star coefficients of a real function given on the mesh.
fn from_mesh(
    system: &System,
    stars: &[Vec<([i32; 3], Complex64)>],
    vectors: &[[i32; 3]],
    values: impl Iterator<Item = f64>,
    size: [usize; 3],
) -> Vec<Complex64> {
    // room for all at once: the iterator does not tell its length, and a vector that grows would be copied
    // while both copies exist
    let mut data = Vec::with_capacity(size[0] * size[1] * size[2]);
    data.extend(values.map(|v| Complex64::new(v, 0.0)));
    let mut grid = Grid::from_values(size, data).expect("values for every mesh point");
    Fast.transform(&mut grid, Direction::Backward);
    grid.scale(1.0 / (size[0] * size[1] * size[2]) as f64);
    vectors
        .iter()
        .zip(stars)
        .map(|(k, star)| {
            let ii = mesh_index(system, *k);
            if (0..3).any(|d| ii[d].unsigned_abs() as usize >= size[d] / 2) {
                return Complex64::new(0.0, 0.0);
            }
            grid.values()[grid.index_of(ii.map(i64::from))] * star.len() as f64
        })
        .collect()
}

/// The least-squares fit of `pwxad4.F`: offsets of the mesh points used, and for each the ten
/// numbers that, summed with the density differences, give the coefficients of
/// `1, x, y, z, x², y², z², yz, xz, xy`.
struct Stencil {
    offsets: Vec<[i32; 3]>,
    rows: Vec<[f64; 10]>,
}

/// Inverse of a symmetric positive definite matrix by Cholesky factorization.
fn inverse(a: &[[f64; 10]; 10]) -> Result<[[f64; 10]; 10]> {
    let n = 10;
    let mut l = [[0.0; 10]; 10];
    for j in 0..n {
        let mut d = a[j][j];
        for k in 0..j {
            d -= l[j][k] * l[j][k];
        }
        if d <= 0.0 || !d.is_finite() {
            return Err(Error::Invalid(
                "the mesh points of the gradient fit do not determine a quadratic".into(),
            ));
        }
        l[j][j] = d.sqrt();
        for i in j + 1..n {
            let mut s = a[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            l[i][j] = s / l[j][j];
        }
    }
    // inverse of the factor, then of the matrix
    let mut li = [[0.0; 10]; 10];
    for j in 0..n {
        li[j][j] = 1.0 / l[j][j];
        for i in j + 1..n {
            let mut s = 0.0;
            for k in j..i {
                s -= l[i][k] * li[k][j];
            }
            li[i][j] = s / l[i][i];
        }
    }
    let mut inv = [[0.0; 10]; 10];
    for i in 0..n {
        for j in 0..=i {
            let mut s = 0.0;
            for k in i..n {
                s += li[k][i] * li[k][j];
            }
            inv[i][j] = s;
            inv[j][i] = s;
        }
    }
    Ok(inv)
}

fn stencil(system: &System, size: [usize; 3]) -> Result<Stencil> {
    let avec = &system.lattice.avec;
    let delt = |i: usize, j: usize| avec[i][j] / size[j] as f64;
    let hexagonal = system.lattice.hexagonal;
    let n0: i32 = if hexagonal { 2 } else { 1 };
    let mut offsets = Vec::new();
    let mut tvec: Vec<[f64; 10]> = Vec::new();
    let mut am = [[0.0; 10]; 10];
    for j in -n0..=n0 {
        for i in -n0..=n0 {
            for k in -1..=1 {
                // With the corner points in use every point of the block counts; the hexagonal
                // block is cut to the points nearest in the plane.
                if hexagonal && i * i + j * j - i * j + k * k >= 3 {
                    continue;
                }
                let (x, y, z) = (f64::from(i), f64::from(j), f64::from(k));
                let r: [f64; 3] = std::array::from_fn(|c| delt(c, 0) * x + delt(c, 1) * y + delt(c, 2) * z);
                let t = [
                    1.0,
                    r[0],
                    r[1],
                    r[2],
                    r[0] * r[0],
                    r[1] * r[1],
                    r[2] * r[2],
                    r[1] * r[2],
                    r[0] * r[2],
                    r[0] * r[1],
                ];
                for a in 0..10 {
                    for b in a..10 {
                        am[a][b] += t[a] * t[b];
                    }
                }
                offsets.push([i, j, k]);
                tvec.push(t);
            }
        }
    }
    for a in 0..10 {
        for b in 0..a {
            am[a][b] = am[b][a];
        }
    }
    let inv = inverse(&am)?;
    let rows = tvec
        .iter()
        .map(|t| std::array::from_fn(|a| (0..10).map(|b| inv[a][b] * t[b]).sum()))
        .collect();
    Ok(Stencil { offsets, rows })
}

/// Gradient quantities from the coefficients of the fitted quadratic (`pwxad5.f`): returns the
/// spin structure for the functional; `density` is passed through.
fn from_fit(bv: &[f64; 10], density: f64) -> Spin {
    const TWOBYRT3: f64 = 1.1547005383792517;
    const TOL: f64 = 1e-28;
    let (gx, gy, gz) = (bv[1], bv[2], bv[3]);
    let mut gmag = gx * gx + gy * gy + gz * gz;
    let g2 = 2.0 * (bv[4] + bv[5] + bv[6]);
    let (ggx, ggy, ggz);
    if gmag.abs() <= TOL {
        gmag = 0.0;
        ggx = TWOBYRT3 * bv[4];
        ggy = TWOBYRT3 * bv[5];
        ggz = TWOBYRT3 * bv[6];
    } else {
        gmag = gmag.sqrt();
        let fact = 1.0 / gmag;
        ggx = fact * (2.0 * bv[4] * gx + bv[9] * gy + bv[8] * gz);
        ggy = fact * (bv[9] * gx + 2.0 * bv[5] * gy + bv[7] * gz);
        ggz = fact * (bv[8] * gx + bv[7] * gy + 2.0 * bv[6] * gz);
    }
    Spin {
        density,
        gradient: [gx, gy, gz],
        magnitude: gmag,
        gradient_dot: gx * ggx + gy * ggy + gz * ggz,
        laplacian: g2,
    }
}

/// Exchange-correlation potential and energy density between the spheres for a density without
/// spin polarization.
///
/// # Errors
/// If the functional is not available or the mesh asked for cannot hold the plane waves.
pub fn interstitial(
    system: &System,
    density: &Density,
    functional: Functional,
    request: MeshRequest,
) -> Result<MeshXc> {
    let half: Vec<Complex64> = density.coefficients.iter().map(|c| c * 0.5).collect();
    let mut both = of_spins(system, &density.vectors, &[&half], functional, request)?;
    Ok(both.swap_remove(0))
}

/// As [`interstitial`] for the two spin densities of a spin-polarized calculation: spin up, then
/// spin down. The low-density average is taken for each spin with its own density.
///
/// # Errors
/// Those of [`interstitial`], or if the two densities do not have the same plane waves.
pub fn interstitial_of_spins(
    system: &System,
    up: &Density,
    down: &Density,
    functional: Functional,
    request: MeshRequest,
) -> Result<[MeshXc; 2]> {
    if up.vectors != down.vectors {
        return Err(Error::Invalid(
            "the two spin densities do not have the same plane waves".into(),
        ));
    }
    let mut both = of_spins(
        system,
        &up.vectors,
        &[&up.coefficients, &down.coefficients],
        functional,
        request,
    )?;
    let second = both.swap_remove(1);
    Ok([both.swap_remove(0), second])
}

/// `XCPOT3` up to the star coefficients, for one spin density that stands for both, or for two.
fn of_spins(
    system: &System,
    vectors: &[[i32; 3]],
    coefficients: &[&Vec<Complex64>],
    functional: Functional,
    request: MeshRequest,
) -> Result<Vec<MeshXc>> {
    if !available(functional) {
        return Err(Error::Invalid(format!(
            "the functional {functional:?} is not available for crystals yet"
        )));
    }
    let spins = coefficients.len();
    let stars: Vec<Vec<([i32; 3], Complex64)>> = vectors.iter().map(|g| stern(*g, system)).collect();
    let size = mesh_size(system, &stars, request)?;
    // What is held from here on decides the memory of lapw0: each spin density as real numbers (it is real; the
    // imaginary parts of the transform are rounding errors that were never used), then two numbers for every
    // point and spin, then one complex mesh for a transform back: 32 bytes for every point at most without spin
    // polarization, 48 with it.
    let mut values: Vec<Vec<f64>> = Vec::with_capacity(spins);
    for c in coefficients {
        let rho = to_mesh(system, &stars, c, size)?;
        values.push(rho.values().iter().map(|c| c.re).collect());
    }
    let [n1, n2, n3] = size;
    let gradients = functional.uses_gradient();
    let fit = if gradients { Some(stencil(system, size)?) } else { None };
    // neighbours, with the mesh continued periodically
    let wrap = |i: usize, d: i32, n: usize| (i as i64 + i64::from(d)).rem_euclid(n as i64) as usize;
    // potential and energy density of every point, spin after spin
    let width = 2 * spins;
    let mut planes: Vec<Vec<f64>> = in_parallel(n3, |i3| {
        let mut plane = Vec::with_capacity(n1 * n2 * width);
        for i2 in 0..n2 {
            for i1 in 0..n1 {
                let here = i1 + n1 * (i2 + n2 * i3);
                let mut both = [Spin::default(); 2];
                for (s, values) in values.iter().enumerate() {
                    both[s].density = values[here].max(0.0);
                }
                if spins == 1 {
                    both[1] = both[0];
                }
                let mut total_dot = 0.0;
                if let Some(fit) = &fit {
                    let mut bv = [[0.0; 10]; 2];
                    for (offset, row) in fit.offsets.iter().zip(&fit.rows) {
                        let at =
                            wrap(i1, offset[0], n1) + n1 * (wrap(i2, offset[1], n2) + n2 * wrap(i3, offset[2], n3));
                        for (s, values) in values.iter().enumerate() {
                            let d = values[at].max(0.0) - both[s].density;
                            for (b, t) in bv[s].iter_mut().zip(row) {
                                *b += d * t;
                            }
                        }
                    }
                    if spins == 1 {
                        bv[1] = bv[0];
                    }
                    both[0] = from_fit(&bv[0], both[0].density);
                    both[1] = if spins == 2 {
                        from_fit(&bv[1], both[1].density)
                    } else {
                        both[0]
                    };
                    let total: [f64; 10] = std::array::from_fn(|i| bv[0][i] + bv[1][i]);
                    total_dot = from_fit(&total, 0.0).gradient_dot;
                }
                let xc = evaluate(functional, &both[0], &both[1], total_dot, CUT_MESH);
                for s in 0..spins {
                    plane.push(xc.potential[s]);
                    plane.push(xc.energy[s]);
                }
            }
        }
        plane
    });
    let mut found = Vec::with_capacity(spins);
    for (s, values) in values.iter().enumerate() {
        let mut count = 0usize;
        let mut sum = 0.0;
        for (xc, rho) in planes.iter().flat_map(|p| p.chunks_exact(width)).zip(values) {
            if *rho < RHO_MIN0 && *rho > RHO_MIN1 {
                count += 1;
                sum += xc[2 * s];
            }
        }
        let mut low_density_points = 0;
        let mut window = None;
        if count > 0 {
            let average = sum / count as f64;
            window = Some((count, average));
            for (xc, rho) in planes.iter_mut().flat_map(|p| p.chunks_exact_mut(width)).zip(values) {
                if *rho < RHO_MIN0 {
                    xc[2 * s] = average;
                    low_density_points += 1;
                }
            }
        }
        found.push((low_density_points, window));
    }
    drop(values);
    let part = |which: usize| {
        planes
            .iter()
            .flat_map(|p| p.chunks_exact(width))
            .map(move |xc| xc[which])
    };
    Ok(found
        .into_iter()
        .enumerate()
        .map(|(s, (low_density_points, window))| MeshXc {
            size,
            potential: from_mesh(system, &stars, vectors, part(2 * s), size),
            energy: from_mesh(system, &stars, vectors, part(2 * s + 1), size),
            low_density_points,
            window,
            stencil: fit.as_ref().map_or(0, |f| f.offsets.len()),
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::lattice::Lattice;
    use wienx_density::stars::Operation;

    /// A primitive cell without atoms and with the identity as its only operation.
    fn empty_cell(lattice: &str, lengths: [f64; 3], angles: [f64; 3]) -> System {
        System {
            lattice: Lattice::new(lattice, lengths, angles).unwrap(),
            atoms: Vec::new(),
            positions: Vec::new(),
            operations: vec![Operation {
                rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
                translation: [0.0; 3],
            }],
            inversion: false,
        }
    }

    fn waves(vectors: &[[i32; 3]], coefficients: &[Complex64]) -> Density {
        Density {
            iteration: 0,
            lm: Vec::new(),
            clm: Vec::new(),
            vectors: vectors.to_vec(),
            coefficients: coefficients.to_vec(),
        }
    }

    #[test]
    fn inverse_of_a_positive_definite_matrix() {
        let mut a = [[0.0; 10]; 10];
        for i in 0..10 {
            for j in 0..10 {
                a[i][j] = 1.0 / (1.0 + (i as f64 - j as f64).abs()) + if i == j { 2.0 } else { 0.0 };
            }
        }
        let inv = inverse(&a).unwrap();
        for i in 0..10 {
            for j in 0..10 {
                let product: f64 = (0..10).map(|k| a[i][k] * inv[k][j]).sum();
                assert!((product - if i == j { 1.0 } else { 0.0 }).abs() < 1e-14);
            }
        }
        a[3] = [0.0; 10];
        assert!(inverse(&a).is_err());
    }

    #[test]
    fn fit_recovers_a_quadratic_exactly() {
        // f = c·(1, x, y, z, x², y², z², yz, xz, xy) on the points of the fit, for a skew cell
        let c = [0.0, 0.3, -0.2, 0.5, 0.11, -0.07, 0.05, 0.02, -0.04, 0.09];
        for (lattice, lengths, angles) in [
            ("P", [7.1, 8.3, 9.2], [81.0, 97.0, 105.0]),
            ("H", [6.0, 6.0, 9.8], [90.0, 90.0, 120.0]),
            ("F", [10.0, 10.0, 10.0], [90.0, 90.0, 90.0]),
        ] {
            let system = empty_cell(lattice, lengths, angles);
            let size = [24, 30, 36];
            let s = stencil(&system, size).unwrap();
            assert_eq!(s.offsets.len(), if lattice == "H" { 21 } else { 27 });
            let avec = &system.lattice.avec;
            let mut bv = [0.0; 10];
            for (offset, row) in s.offsets.iter().zip(&s.rows) {
                let r: [f64; 3] =
                    std::array::from_fn(|i| (0..3).map(|j| avec[i][j] / size[j] as f64 * f64::from(offset[j])).sum());
                let t = [
                    1.0,
                    r[0],
                    r[1],
                    r[2],
                    r[0] * r[0],
                    r[1] * r[1],
                    r[2] * r[2],
                    r[1] * r[2],
                    r[0] * r[2],
                    r[0] * r[1],
                ];
                let f: f64 = c.iter().zip(&t).map(|(c, t)| c * t).sum();
                for (b, w) in bv.iter_mut().zip(row) {
                    *b += f * w;
                }
            }
            for i in 0..10 {
                assert!((bv[i] - c[i]).abs() < 1e-9, "{lattice} term {i}: {} {}", bv[i], c[i]);
            }
            let g = from_fit(&bv, 1.0);
            let magnitude = (c[1] * c[1] + c[2] * c[2] + c[3] * c[3]).sqrt();
            assert!((g.magnitude - magnitude).abs() < 1e-9);
            assert!((g.laplacian - 2.0 * (c[4] + c[5] + c[6])).abs() < 1e-8);
            // ∇f·∇|∇f| = g·H·g/|g| with the Hessian H of the quadratic
            let h = [
                [2.0 * c[4], c[9], c[8]],
                [c[9], 2.0 * c[5], c[7]],
                [c[8], c[7], 2.0 * c[6]],
            ];
            let grad = [c[1], c[2], c[3]];
            let exact: f64 = (0..3)
                .map(|i| (0..3).map(|j| grad[i] * h[i][j] * grad[j]).sum::<f64>())
                .sum::<f64>()
                / magnitude;
            assert!((g.gradient_dot - exact).abs() < 1e-8);
        }
    }

    #[test]
    fn mesh_sizes() {
        let system = empty_cell("P", [8.0, 8.0, 8.0], [90.0, 90.0, 90.0]);
        let one = Complex64::new(1.0, 0.0);
        let stars = vec![vec![([0, 0, 0], one)], vec![([3, -5, 6], one)], vec![([-4, 2, 1], one)]];
        let size = |sizes, factor| mesh_size(&system, &stars, MeshRequest { sizes, factor }).unwrap();
        assert_eq!(size([0, 0, 0], 1.0), [8, 6, 15]);
        assert_eq!(size([-1, 20, 0], 2.0), [16, 40, 30]);
        assert_eq!(size([7, 7, 7], 1.5), [10, 10, 10]);
        assert!(mesh_size(
            &system,
            &stars,
            MeshRequest {
                sizes: [0; 3],
                factor: 0.0
            }
        )
        .is_err());
    }

    #[test]
    fn uniform_density_gives_the_functional_in_the_constant_term() {
        let system = empty_cell("P", [8.0, 9.0, 10.0], [90.0, 90.0, 90.0]);
        let zero = Complex64::new(0.0, 0.0);
        let density = waves(
            &[[0, 0, 0], [1, 0, 0], [0, 2, -1]],
            &[Complex64::new(0.03, 0.0), zero, zero],
        );
        for functional in [Functional::Lda, Functional::Pbe] {
            let x = interstitial(&system, &density, functional, MeshRequest::default()).unwrap();
            let half = Spin {
                density: 0.015,
                ..Spin::default()
            };
            let exact = evaluate(functional, &half, &half, 0.0, CUT_MESH);
            assert!((x.potential[0].re - exact.potential[0]).abs() < 1e-14);
            assert!((x.energy[0].re - exact.energy[0]).abs() < 1e-14);
            assert!(x.potential[1..].iter().chain(&x.energy[1..]).all(|z| z.norm() < 1e-15));
            assert_eq!(x.low_density_points, 0);
        }
    }

    #[test]
    fn coefficients_are_those_of_the_function_on_the_mesh() {
        // ρ(r) = ρ0 + A e^{iG·r} + A* e^{-iG·r}; the result must be (1/N) Σ v(ρ(r)) e^{-iK·r}
        let system = empty_cell("P", [8.0, 9.0, 10.0], [90.0, 90.0, 90.0]);
        let a = Complex64::new(0.004, 0.003);
        let vectors = [[0, 0, 0], [1, 2, 0], [-1, -2, 0], [2, 4, 0], [0, 0, 1]];
        let zero = Complex64::new(0.0, 0.0);
        let density = waves(&vectors, &[Complex64::new(0.03, 0.0), a, a.conj(), zero, zero]);
        let request = MeshRequest {
            sizes: [12, 20, 8],
            factor: 1.0,
        };
        let x = interstitial(&system, &density, Functional::Lda, request).unwrap();
        assert_eq!(x.size, [12, 20, 8]);
        let tau = std::f64::consts::TAU;
        let mut expected = [zero; 5];
        for i1 in 0..12 {
            for i2 in 0..20 {
                let phase = tau * (f64::from(i1) / 12.0 + 2.0 * f64::from(i2) / 20.0);
                let rho = 0.03 + 2.0 * (a * Complex64::from_polar(1.0, phase)).re;
                let half = Spin {
                    density: rho / 2.0,
                    ..Spin::default()
                };
                let v = evaluate(Functional::Lda, &half, &half, 0.0, CUT_MESH).potential[0];
                for (e, k) in expected.iter_mut().zip(&vectors) {
                    let kr = tau * (f64::from(k[0] * i1) / 12.0 + f64::from(k[1] * i2) / 20.0);
                    *e += Complex64::from_polar(v, -kr) / 240.0;
                }
            }
        }
        // the function does not depend on the third coordinate
        expected[4] = zero;
        for (ours, exact) in x.potential.iter().zip(&expected) {
            assert!((ours - exact).norm() < 1e-14, "{ours} {exact}");
        }
        assert!(x.potential[1].norm() > 1e-3 && x.potential[3].norm() > 1e-6 && x.potential[4].norm() < 1e-15);
        // a mesh that cannot hold the waves is refused
        let small = MeshRequest {
            sizes: [4, 20, 8],
            factor: 1.0,
        };
        assert!(interstitial(&system, &density, Functional::Lda, small).is_err());
    }

    #[test]
    fn very_low_densities_get_an_average_potential() {
        // a density that falls to 1e-8 in part of the cell
        let system = empty_cell("P", [8.0, 8.0, 8.0], [90.0, 90.0, 90.0]);
        let rho0 = 1.0e-8 + 0.5e-3;
        let density = waves(
            &[[0, 0, 0], [1, 0, 0], [-1, 0, 0]],
            &[
                Complex64::new(rho0, 0.0),
                Complex64::new(0.25e-3, 0.0),
                Complex64::new(0.25e-3, 0.0),
            ],
        );
        let request = MeshRequest {
            sizes: [16, 4, 4],
            factor: 1.0,
        };
        let x = interstitial(&system, &density, Functional::Lda, request).unwrap();
        // spin density at the minimum: (1e-8 + 5e-4 - 5e-4)/2 = 5e-9, between the two limits
        assert_eq!(x.low_density_points, 16);
    }
}
