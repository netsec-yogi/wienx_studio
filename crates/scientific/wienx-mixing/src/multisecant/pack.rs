//! `PackValues9`, `UnPackValues9`, `PWDegen`, `IPackCount`: the density as one vector.
//!
//! Order of the vector: the plane-wave coefficients (real parts only with inversion symmetry, else real and
//! imaginary part of each), then for each atom and each lattice harmonic the radial values. Scaling: a plane
//! wave is multiplied by `sqrt(V_cell) * sqrt(4 pi)` and divided by the square root of the size of its
//! star; a radial value is multiplied by the square root of the multiplicity of the atom and of the weight of
//! its mesh point in the radial integral, harmonics above the first also by `sqrt(4 pi)`. In a spin-polarized
//! calculation the plane waves of spin up are followed by those of spin down, and then the radial values of
//! spin up by those of spin down. Only what a calculation without density matrices and moving atoms needs is
//! here.

use super::blas::nrm2;
use std::f64::consts::PI;
use wienx_math::Complex64;

/// Weights of the first and last four points of the extended trapezoidal rule (`IntT0` to `IntT3`).
const ENDS: [f64; 4] = [17.0 / 48.0, 59.0 / 48.0, 43.0 / 48.0, 49.0 / 48.0];
/// Squared length below which a plane wave counts for the bound on the plane-wave change (`Gtol`,
/// `(2 pi / D)^2` for D = 7.5 Angstrom in bohr).
pub const G_TOLERANCE: f64 = 0.196_534_634;

/// One atom as the packing needs it.
#[derive(Clone, Debug)]
pub struct Sphere {
    /// Number of equivalent atoms.
    pub multiplicity: u32,
    /// First mesh radius.
    pub r0: f64,
    /// Logarithmic step of the mesh.
    pub dx: f64,
    /// Number of mesh points.
    pub points: usize,
    /// Number of lattice harmonics.
    pub harmonics: usize,
}

/// The sizes and scale factors of a packed vector.
#[derive(Clone, Debug)]
pub struct Layout {
    /// With inversion symmetry only the real parts of the plane waves are unknowns.
    pub inversion: bool,
    /// Number of spins packed: 1, or 2 in a spin-polarized calculation.
    pub spins: usize,
    /// Number of plane waves (stars) packed.
    pub waves: usize,
    /// Length of the plane-wave part (`NPLANE`).
    pub plane: usize,
    /// Length of plane-wave and sphere part together (`NCLM`): the whole length (`MAXMIX`) unless density
    /// matrices follow.
    pub length: usize,
    /// Number of entries after that which belong to density matrices (`NJustDen - NCLM`).
    pub matrices: usize,
    /// `scl_plane`.
    pub plane_scale: f64,
    /// `Degen`: square root of the size of the star of each plane-wave entry.
    pub degeneracy: Vec<f64>,
    /// `MaxKVal`: how many of the first plane waves count for the bound on the plane-wave change.
    pub low_waves: usize,
    /// The atoms.
    pub spheres: Vec<Sphere>,
}

/// `sqrt(4 pi)` as the original forms it, `dsqrt(4.D0*dacos(-1.D0))`.
#[must_use]
pub fn sqrt_four_pi() -> f64 {
    (4.0 * PI).sqrt()
}

impl Sphere {
    /// `sqrt(multiplicity)` (`WtMult`).
    fn weight(&self) -> f64 {
        f64::from(self.multiplicity).sqrt()
    }

    /// Applies the square roots of the end weights of the integration rule to the first and last four values.
    fn ends(values: &mut [f64]) {
        let n = values.len();
        for (k, w) in ENDS.iter().enumerate() {
            values[k] *= w.sqrt();
        }
        for (k, w) in ENDS.iter().enumerate() {
            values[n - 1 - k] *= w.sqrt();
        }
    }

    /// `RTMP`: the factor of each radial value in the vector.
    #[must_use]
    pub fn pack_weights(&self) -> Vec<f64> {
        let t = self.weight() * (self.dx / self.r0).sqrt();
        let mut w: Vec<f64> = (0..self.points)
            .map(|j| t * (-0.5 * self.dx * j as f64).exp())
            .collect();
        Self::ends(&mut w);
        w
    }

    /// `RWK`: the factor that turns the absolute change of a packed radial value into charge.
    #[must_use]
    pub fn charge_weights(&self) -> Vec<f64> {
        let t = self.r0 * (self.dx * self.r0).sqrt() / self.weight();
        let mut w: Vec<f64> = (0..self.points).map(|j| t * (1.5 * self.dx * j as f64).exp()).collect();
        Self::ends(&mut w);
        w
    }
}

impl Layout {
    /// The layout for `vectors` (the plane waves in the order of the density file) and the atoms. `star_size`
    /// gives the number of members of the star of a vector, `squared_length` its squared length in bohr^-2
    /// (`BR1` applied); `volume` is the volume of the unit cell (`VI` of the original when it packs).
    #[must_use]
    pub fn new(
        inversion: bool,
        spins: usize,
        vectors: &[[i32; 3]],
        star_size: &dyn Fn([i32; 3]) -> usize,
        squared_length: &dyn Fn([i32; 3]) -> f64,
        volume: f64,
        spheres: Vec<Sphere>,
    ) -> Self {
        let per_wave = if inversion { 1 } else { 2 };
        let mut degeneracy = vec![1.0; per_wave * vectors.len()];
        let mut low_waves = 1;
        for (i, &g) in vectors.iter().enumerate().skip(1) {
            let d = (star_size(g) as f64).sqrt();
            degeneracy[per_wave * i..per_wave * (i + 1)].fill(d);
            if squared_length(g) < G_TOLERANCE {
                low_waves = low_waves.max(i + 1);
            }
        }
        if spins == 2 {
            degeneracy.extend_from_within(..);
        }
        let plane = per_wave * vectors.len() * spins;
        let radial: usize = spheres.iter().map(|s| s.points * s.harmonics).sum();
        Layout {
            inversion,
            spins,
            waves: vectors.len(),
            plane,
            length: plane + radial * spins,
            matrices: 0,
            plane_scale: volume.sqrt() * sqrt_four_pi(),
            degeneracy,
            low_waves: low_waves.clamp(1, 64),
            spheres,
        }
    }

    /// `PWScaler`: the degeneracy factors of the first [`Layout::low_waves`] entries.
    #[must_use]
    pub fn low_wave_scales(&self) -> &[f64] {
        &self.degeneracy[..self.low_waves]
    }

    fn pack_one(&self, waves: &[Vec<Complex64>], spheres: &[Vec<Vec<Vec<f64>>>]) -> Vec<f64> {
        let mut v = Vec::with_capacity(self.length);
        for spin in &waves[..self.spins] {
            for c in &spin[..self.waves] {
                v.push(c.re);
                if !self.inversion {
                    v.push(c.im);
                }
            }
        }
        let wm = sqrt_four_pi();
        for spin in &spheres[..self.spins] {
            for (sphere, values) in self.spheres.iter().zip(spin) {
                let w = sphere.pack_weights();
                for (lh, radial) in values.iter().enumerate().take(sphere.harmonics) {
                    for j in 0..sphere.points {
                        let x = radial[j] * w[j];
                        v.push(if lh == 0 { x * 1.0 } else { x * wm });
                    }
                }
            }
        }
        v
    }

    /// The old density as position `P` and the difference new minus old as residual `F`, both scaled.
    /// `spheres[spin][atom][harmonic][point]` are the radial values as the mixer holds them, `waves[spin]` the
    /// plane-wave coefficients.
    #[must_use]
    pub fn pack(
        &self,
        old_waves: &[Vec<Complex64>],
        new_waves: &[Vec<Complex64>],
        old_spheres: &[Vec<Vec<Vec<f64>>>],
        new_spheres: &[Vec<Vec<Vec<f64>>>],
    ) -> (Vec<f64>, Vec<f64>) {
        let mut p = self.pack_one(old_waves, old_spheres);
        let mut f = self.pack_one(new_waves, new_spheres);
        // The plane waves: difference first, then the scale, then the degeneracy, as the original.
        for k in 0..self.plane {
            f[k] -= p[k];
            f[k] *= self.plane_scale;
            p[k] *= self.plane_scale;
            f[k] /= self.degeneracy[k];
            p[k] /= self.degeneracy[k];
        }
        for k in self.plane..self.length {
            f[k] -= p[k];
        }
        (p, f)
    }

    /// The lines `:PLANE:` and `:CHARG:` need these: the norms of position and residual per atom, for the
    /// plane-wave part and the sphere part (`TPLANE`, `SPLANE`, `TCHARGE`, `SCHARGE`), brought to the size they
    /// have without spin polarization.
    #[must_use]
    pub fn norms(&self, p: &[f64], f: &[f64]) -> [f64; 4] {
        let atoms = self.spheres.len() as f64;
        let one = (self.spins as f64).sqrt();
        [
            nrm2(&p[..self.plane]) * one / atoms,
            nrm2(&f[..self.plane]) * one / atoms,
            nrm2(&p[self.plane..self.length]) / atoms * one,
            nrm2(&f[self.plane..self.length]) / atoms * one,
        ]
    }

    /// A packed vector back into plane waves and radial values. The plane waves beyond those packed, and with
    /// inversion symmetry the imaginary parts, keep what `waves` holds.
    pub fn unpack(&self, vector: &[f64], waves: &mut [Vec<Complex64>], spheres: &mut [Vec<Vec<Vec<f64>>>]) {
        let scale = 1.0 / self.plane_scale;
        let plane: Vec<f64> = (0..self.plane)
            .map(|k| vector[k] * self.degeneracy[k] * scale)
            .collect();
        let per_spin = self.plane / self.spins;
        for (spin, list) in waves.iter_mut().enumerate().take(self.spins) {
            let plane = &plane[spin * per_spin..];
            for (i, c) in list.iter_mut().enumerate().take(self.waves) {
                if self.inversion {
                    c.re = plane[i];
                } else {
                    *c = Complex64::new(plane[2 * i], plane[2 * i + 1]);
                }
            }
        }
        let wm = sqrt_four_pi();
        let mut at = self.plane;
        for spin in spheres.iter_mut().take(self.spins) {
            for (sphere, values) in self.spheres.iter().zip(spin.iter_mut()) {
                let w = sphere.pack_weights();
                for (lh, radial) in values.iter_mut().enumerate().take(sphere.harmonics) {
                    let m = if lh == 0 { 1.0 } else { wm };
                    for j in 0..sphere.points {
                        radial[j] = vector[at + j] / (w[j] * m);
                    }
                    at += sphere.points;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn layout(inversion: bool) -> Layout {
        layout_of(inversion, 1)
    }

    fn layout_of(inversion: bool, spins: usize) -> Layout {
        let vectors = [[0, 0, 0], [1, 1, 1], [2, 0, 0], [2, 2, 0]];
        let sphere = Sphere {
            multiplicity: 2,
            r0: 1e-4,
            dx: 0.02,
            points: 12,
            harmonics: 2,
        };
        let size = |g: [i32; 3]| if g == [1, 1, 1] { 8 } else { 6 };
        let length = |g: [i32; 3]| 0.05 * f64::from(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        Layout::new(inversion, spins, &vectors, &size, &length, 100.0, vec![sphere])
    }

    type Spheres = Vec<Vec<Vec<f64>>>;

    fn data(shift: f64) -> (Vec<Complex64>, Spheres) {
        let waves = (0..5)
            .map(|i| Complex64::new(0.1 * f64::from(i) + shift, 0.01 * f64::from(i) - shift))
            .collect();
        let radial = |l: usize| (0..12).map(|j| 0.3 + 0.01 * (j + 7 * l) as f64 + shift).collect();
        (waves, vec![vec![radial(0), radial(1)]])
    }

    #[test]
    fn sizes_and_weights() {
        let with = layout(true);
        assert_eq!((with.plane, with.length, with.low_waves), (4, 28, 2));
        assert_eq!(with.degeneracy, [1.0, 8f64.sqrt(), 6f64.sqrt(), 6f64.sqrt()]);
        assert_eq!(with.low_wave_scales(), [1.0, 8f64.sqrt()]);
        let without = layout(false);
        assert_eq!((without.plane, without.length), (8, 32));
        assert_eq!(without.degeneracy[..4], [1.0, 1.0, 8f64.sqrt(), 8f64.sqrt()]);
        // Pack weight squared times charge weight squared is r^3 dx times the rule's weight squared... the
        // product of the two is r dx times the weight of the rule: the radial integral of r^2 rho over dr.
        let s = &with.spheres[0];
        let (a, b) = (s.pack_weights(), s.charge_weights());
        for j in 0..12 {
            let r = s.r0 * (s.dx * j as f64).exp();
            let rule = if j < 4 {
                ENDS[j]
            } else if j > 7 {
                ENDS[11 - j]
            } else {
                1.0
            };
            assert!((a[j] * b[j] / (r * s.dx * rule) - 1.0).abs() < 1e-14, "{j}");
        }
    }

    #[test]
    fn unpacking_returns_what_was_packed() {
        for (inversion, spins) in [(true, 1), (false, 1), (true, 2), (false, 2)] {
            let l = layout_of(inversion, spins);
            let both = |shift: f64| -> (Vec<Vec<Complex64>>, Vec<Spheres>) {
                (0..spins).map(|spin| data(shift + 0.5 * spin as f64)).unzip()
            };
            let ((ow, os), (nw, ns)) = (both(0.0), both(0.25));
            let (p, f) = l.pack(&ow, &nw, &os, &ns);
            assert_eq!((p.len(), f.len()), (l.length, l.length));
            assert_eq!(l.length, spins * layout(inversion).length);
            // Position plus residual is the new density.
            let sum: Vec<f64> = p.iter().zip(&f).map(|(a, b)| a + b).collect();
            let (mut w, mut s) = both(9.0);
            l.unpack(&sum, &mut w, &mut s);
            for spin in 0..spins {
                for i in 0..4 {
                    assert!((w[spin][i].re - nw[spin][i].re).abs() < 1e-14);
                    let im = if inversion {
                        both(9.0).0[spin][i].im
                    } else {
                        nw[spin][i].im
                    };
                    assert!((w[spin][i].im - im).abs() < 1e-14);
                }
                assert_eq!(
                    w[spin][4],
                    both(9.0).0[spin][4],
                    "a wave that is not packed is left alone"
                );
                for (a, b) in s[spin][0].iter().flatten().zip(ns[spin][0].iter().flatten()) {
                    assert!((a - b).abs() < 1e-14);
                }
            }
            let n = l.norms(&p, &f);
            assert!(n.iter().all(|v| *v > 0.0));
        }
        // The second spin follows the first in both parts of the vector.
        let l = layout_of(true, 2);
        let (w, s): (Vec<_>, Vec<_>) = [data(0.0), data(0.5)].into_iter().unzip();
        let (p, _) = l.pack(&w, &w, &s, &s);
        let one = layout(true);
        let (first, _) = one.pack(&w[..1], &w[..1], &s[..1], &s[..1]);
        assert_eq!(p[..4], first[..4]);
        assert_eq!(p[8..32], first[4..]);
        assert_eq!(l.degeneracy[4..], l.degeneracy[..4]);
    }
}
