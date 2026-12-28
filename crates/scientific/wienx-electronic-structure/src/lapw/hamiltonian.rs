//! Hamiltonian and overlap matrix of one k-point (`hamilt.F`, `hns.F`, `make_albl.F`, `lmsort.f`, `lohns.f`).
//!
//! [`spherical`] sets up the overlap and the part of the Hamiltonian that comes from the spherical potential inside
//! the spheres and from the interstitial; [`add_nonspherical`] adds the matrix elements of the other harmonics of
//! the potential inside the spheres. The original computes the matrices in blocks of columns; the blocks do not
//! change any element, so the code here works column by column. Every expression keeps the order of operations
//! of the original.

use super::atomic::{AtomBasis, Basis};
use super::element::Element;
use super::input::block_size;
use super::lattice::{rotate, Geometry};
use super::special::{dvbes1, sphbes, ylm};
use super::warp::Warp;
use super::waves::Waves;
use super::LOMAX;
use num_complex::Complex64;
use wienx_core::{Error, Result};
use wienx_potential::special::powi;

/// Below this product of two lengths the cosine of the angle between two vectors is not normalised (`TOL`).
const TOL: f64 = 1.0e-8;
/// Above this cosine the Legendre polynomials are replaced by powers (`UTOP`).
const UTOP: f64 = 0.999_999_9;

/// Hamiltonian and overlap of one k-point, stored as the original stores them: one square array with the
/// Hamiltonian in the lower triangle including the diagonal and the overlap above the diagonal, and the diagonal
/// of the overlap apart.
#[derive(Debug, Clone, PartialEq)]
pub struct Matrices<T> {
    /// Number of basis functions.
    pub size: usize,
    pub(super) hs: Vec<T>,
    overlap_diagonal: Vec<T>,
}

impl<T: Element> Matrices<T> {
    /// Element of the Hamiltonian, `row >= column`.
    pub fn h(&self, row: usize, column: usize) -> T {
        debug_assert!(row >= column);
        self.hs[column * self.size + row]
    }

    /// Element of the overlap, `row <= column`.
    pub fn s(&self, row: usize, column: usize) -> T {
        debug_assert!(row <= column);
        if row == column {
            self.overlap_diagonal[row]
        } else {
            self.hs[column * self.size + row]
        }
    }

    /// The array of both matrices, by columns: the Hamiltonian in the lower triangle with the diagonal, and
    /// the element of row `i` and column `j > i` of the overlap at row `i` of column `j`; and the diagonal of the
    /// overlap.
    pub fn into_parts(self) -> (Vec<T>, Vec<T>) {
        (self.hs, self.overlap_diagonal)
    }

    fn store(&mut self, column: usize, hpanel: &[T], spanel: &[T]) {
        let n = self.size;
        for j in 0..column {
            self.hs[j * n + column] = hpanel[j];
            self.hs[column * n + j] = spanel[j];
        }
        self.hs[column * n + column] = hpanel[column];
        self.overlap_diagonal[column] = spanel[column];
    }
}

/// Index of the first atom of every set in the list of all atoms.
pub(super) fn first_atoms(geometry: &Geometry) -> Vec<usize> {
    let mut first = Vec::with_capacity(geometry.multiplicity.len());
    let mut n = 0;
    for &m in &geometry.multiplicity {
        first.push(n);
        n += m;
    }
    first
}

/// `AL` and `BL`: for each plane wave and `l`.
type Coefficients = (Vec<Vec<f64>>, Vec<Vec<f64>>);

/// Matching coefficients of the plane waves to the radial functions of one atom up to `ltop`, as `make_albl`
/// forms them: `[plane wave][l]` for `u` (`AL`) and for its energy derivative (`BL`).
pub(super) fn matching(atom: &AtomBasis, r: f64, ltop: usize, lengths: &[f64]) -> Result<Coefficients> {
    let ltop2 = ltop.max(2);
    let mut fj = vec![0.0; ltop2 + 2];
    let mut dfj = vec![0.0; ltop2 + 2];
    let mut al = Vec::with_capacity(lengths.len());
    let mut bl = Vec::with_capacity(lengths.len());
    for &rkn in lengths {
        sphbes(ltop2, r * rkn, &mut fj)?;
        dvbes1(&fj, &mut dfj, rkn, r, ltop + 1);
        let mut a = vec![0.0; ltop + 1];
        let mut b = vec![0.0; ltop + 1];
        for l in 0..=ltop {
            if atom.lapw[l] {
                a[l] = rkn * dfj[l] * atom.udot[l] - fj[l] * atom.dudot[l];
                b[l] = fj[l] * atom.du[l] - rkn * dfj[l] * atom.u[l];
            } else {
                a[l] = fj[l] / atom.u[l] / (r * r);
            }
        }
        al.push(a);
        bl.push(b);
    }
    Ok((al, bl))
}

/// The same coefficients as `make_alblH` forms them for the plane-wave part of the matrices: the derivative of the
/// Bessel function is multiplied with the length first, and the APW coefficient with the reciprocal of `r²`.
///
/// `bessel_radius` is the radius the Bessel functions are evaluated with, which in the original is not always
/// that of the atom (see [`bessel_radii`]).
fn matching_h(atom: &AtomBasis, r: f64, bessel_radius: f64, ltop: usize, lengths: &[f64]) -> Result<Coefficients> {
    let ltop2 = ltop.max(2);
    let r2 = 1.0 / (r * r);
    let r = bessel_radius;
    let mut fj = vec![0.0; ltop2 + 2];
    let mut dfj = vec![0.0; ltop2 + 2];
    let mut al = Vec::with_capacity(lengths.len());
    let mut bl = Vec::with_capacity(lengths.len());
    for &rkn in lengths {
        sphbes(ltop2, r * rkn, &mut fj)?;
        dvbes1(&fj, &mut dfj, rkn, r, ltop + 1);
        for d in &mut dfj[..=ltop] {
            *d *= rkn;
        }
        let mut a = vec![0.0; ltop + 1];
        let mut b = vec![0.0; ltop + 1];
        for l in 0..=ltop {
            if atom.lapw[l] {
                a[l] = dfj[l] * atom.udot[l] - fj[l] * atom.dudot[l];
                b[l] = fj[l] * atom.du[l] - dfj[l] * atom.u[l];
            } else {
                a[l] = fj[l] / atom.u[l] * r2;
            }
        }
        al.push(a);
        bl.push(b);
    }
    Ok((al, bl))
}

/// The radius with which `HAMILT` has evaluated the Bessel functions when it comes to an atom: for the rows and
/// for the columns of the matrix, for every block of columns and every atom.
///
/// The original keeps the Bessel functions of the atom before and computes new ones only if the radius differs
/// from that atom's by more than 1e-10 (rows), or if in addition the block of columns has changed (columns).
/// The radii of the program are `R0 exp(DX (N-1))`, so two spheres with the same `RMT` in `case.struct` but
/// different `R0` differ in the last digits: the second one is then treated with the Bessel functions of the
/// first. The effect is of the order of 1e-15; it is reproduced because the matrices are compared bit by bit.
/// With several threads the original keeps this state per thread, so its result depends on the schedule.
fn bessel_radii(radii: &[f64], blocks: usize) -> Vec<Vec<(f64, f64)>> {
    let mut used = Vec::with_capacity(blocks);
    let (mut previous, mut rows, mut columns) = (-1.0f64, 0.0f64, 0.0f64);
    for _ in 0..blocks {
        let mut of_block = Vec::with_capacity(radii.len());
        for (jneq, &r) in radii.iter().enumerate() {
            let changed = (r - previous).abs() > 1.0e-10;
            if changed {
                rows = r;
            }
            // The limits of the block differ from those of the call before at the first atom of every block.
            if changed || jneq == 0 {
                columns = r;
            }
            previous = r;
            of_block.push((rows, columns));
        }
        used.push(of_block);
    }
    used
}

/// `HAMILT`: overlap matrix, and the Hamiltonian without the non-spherical potential inside the spheres.
///
/// # Errors
/// If the basis does not belong to the geometry, or fewer than three angular momenta are used.
pub fn spherical<T: Element>(geometry: &Geometry, basis: &Basis, waves: &Waves, warp: &Warp<T>) -> Result<Matrices<T>> {
    let nat = geometry.multiplicity.len();
    let nv = waves.plane_waves;
    let nlo = basis.local_orbitals;
    let n = nv + nlo;
    let ltop = basis.angular;
    if basis.atoms.len() != nat || waves.vectors.len() != n || waves.indices.len() != n {
        return Err(Error::Invalid(
            "basis functions and atoms do not belong together".into(),
        ));
    }
    if ltop < 3 {
        return Err(Error::Invalid(
            "fewer than three angular momenta in the wave functions are not supported".into(),
        ));
    }
    let pi = 4.0 * 1.0f64.atan();
    let vi = geometry.inverse_volume;
    let first = first_atoms(geometry);
    let two_pi_pos: Vec<[f64; 3]> = geometry
        .positions
        .iter()
        .map(|p| [p[0] * 2.0 * pi, p[1] * 2.0 * pi, p[2] * 2.0 * pi])
        .collect();
    let (xk, kzz, rk) = (&waves.vectors, &waves.indices, &waves.lengths);
    let mut m = Matrices {
        size: n,
        hs: vec![T::default(); n * n],
        overlap_diagonal: vec![T::default(); n],
    };

    // Plane waves.
    let xl: Vec<f64> = (1..ltop).map(|i| i as f64 / (i + 1) as f64).collect();
    let width = block_size(basis.block, T::COMPLEX, n);
    let radii = bessel_radii(&geometry.rmt, nv / width + 1);
    // Matching coefficients of every atom for each radius its Bessel functions are evaluated with.
    let mut coefficients: Vec<Vec<(f64, Coefficients)>> = vec![Vec::new(); nat];
    for of_block in &radii {
        for (jneq, &(rows, columns)) in of_block.iter().enumerate() {
            for radius in [rows, columns] {
                if !coefficients[jneq].iter().any(|(r, _)| r.to_bits() == radius.to_bits()) {
                    let c = matching_h(&basis.atoms[jneq], geometry.rmt[jneq], radius, ltop - 1, &rk[..nv])?;
                    coefficients[jneq].push((radius, c));
                }
            }
        }
    }
    let with_radius = |jneq: usize, radius: f64| -> &Coefficients {
        let found = coefficients[jneq].iter().find(|(r, _)| r.to_bits() == radius.to_bits());
        &found.expect("computed above").1
    };
    let mut x2 = vec![0.0; nv];
    let mut slen = vec![0.0; nv];
    let mut x = vec![0.0; nv];
    let mut pplx = vec![0.0; nv];
    let mut pply = vec![0.0; nv];
    let mut p = vec![vec![0.0; nv]; ltop];
    let mut phase = vec![T::default(); nv];
    let mut spanelus = vec![T::default(); nv];
    let mut spanel = vec![T::default(); n];
    let mut hpanel = vec![T::default(); n];
    let mut tmp1 = vec![0.0; nv];
    let mut tmp2 = vec![0.0; nv];
    for i in 0..nv {
        let rows = i + 1;
        let c = xk[i];
        for j in 0..rows {
            let v = xk[j];
            x2[j] = c[0] * v[0] + c[1] * v[1] + c[2] * v[2];
            slen[j] =
                ((v[0] - c[0]) * (v[0] - c[0]) + (v[1] - c[1]) * (v[1] - c[1]) + (v[2] - c[2]) * (v[2] - c[2])).sqrt();
            x[j] = x2[j];
            let den = rk[i] * rk[j];
            if den > TOL {
                x[j] /= den;
            }
            pplx[j] = x[j] * x[j];
            pply[j] = pplx[j] - 1.0;
            p[0][j] = 1.0;
            p[1][j] = x[j];
        }
        for k in 2..=ltop - 2 {
            for j in 0..rows {
                if x[j].abs() < UTOP {
                    p[k][j] = pplx[j] + xl[k - 2] * pply[j];
                    pplx[j] = x[j] * p[k][j];
                    pply[j] = pplx[j] - p[k - 1][j];
                } else {
                    p[k][j] = x[j] * p[k - 1][j];
                }
            }
        }
        for j in 0..rows {
            p[ltop - 1][j] = if x[j].abs() < UTOP {
                pplx[j] + xl[ltop - 3] * pply[j]
            } else {
                x[j] * p[ltop - 2][j]
            };
        }
        for j in 0..rows {
            spanel[j] = T::default();
            hpanel[j] = T::default();
            spanelus[j] = T::default();
        }
        for jneq in 0..nat {
            let atom = &basis.atoms[jneq];
            let r = geometry.rmt[jneq];
            let mult = geometry.multiplicity[jneq];
            let volume = 4.0 * pi * vi * powi(r, 3) / 3.0;
            let vifpr4 = 4.0 * pi * vi * powi(r, 4);
            let (row_radius, column_radius) = radii[i / width][jneq];
            let (al, bl) = with_radius(jneq, row_radius);
            let (al_c, bl_c) = with_radius(jneq, column_radius);
            let (al_c, bl_c) = (&al_c[i], &bl_c[i]);
            for ph in &mut phase[..rows] {
                *ph = T::default();
            }
            for jeq in 0..mult {
                let t = two_pi_pos[first[jneq] + jeq];
                let argxx = t[0] * f64::from(kzz[i][0]) + t[1] * f64::from(kzz[i][1]) + t[2] * f64::from(kzz[i][2]);
                for j in 0..rows {
                    let mut argx = t[0] * f64::from(kzz[j][0]) - argxx;
                    argx += t[1] * f64::from(kzz[j][1]);
                    argx += t[2] * f64::from(kzz[j][2]);
                    phase[j] += T::phase(argx);
                }
            }
            // Step function of the interstitial.
            let v3 = 3.0 * volume;
            for j in 0..i {
                let help1 = slen[j] * r;
                let mut tmp_y = help1 * help1 * help1;
                let help_sin = help1.sin();
                let help_cos = help1.cos();
                tmp_y = 1.0 / tmp_y;
                let besr = (help1 * help_cos - help_sin) * tmp_y;
                spanelus[j] += phase[j] * v3 * besr;
            }
            spanelus[i] += T::parts(1.0 / nat as f64, 0.0);
            spanelus[i] += T::parts(-(volume * mult as f64), 0.0);
            if jneq == nat - 1 {
                for j in 0..rows {
                    spanel[j] += spanelus[j];
                    hpanel[j] += spanelus[j] * x2[j];
                    hpanel[j] += warp.get([kzz[j][0] - kzz[i][0], kzz[j][1] - kzz[i][1], kzz[j][2] - kzz[i][2]]);
                }
            }
            // Spheres.
            for j in 0..rows {
                tmp1[j] = 0.0;
                tmp2[j] = 0.0;
            }
            for l in 0..ltop {
                let dll1 = (l + l + 1) as f64 * vifpr4;
                let e = atom.energy[l];
                let pl = &p[l];
                if !atom.lapw[l] {
                    let atmp = al_c[l] * dll1;
                    let atmp1 = atmp * atom.u[l] * atom.du[l] * (r * r);
                    for j in 0..rows {
                        let tmp3 = pl[j];
                        let stmp = atmp * al[j][l] * tmp3;
                        tmp2[j] += stmp;
                        tmp1[j] += stmp * e;
                        tmp1[j] += tmp3 * atmp1 * al[j][l];
                    }
                } else {
                    let mut atmp = al_c[l];
                    let mut btmp = bl_c[l] * atom.norm[l];
                    let mut atmp1 = (r * r) * (atmp * atom.u[l] * atom.du[l] + bl_c[l] * atom.udot[l] * atom.du[l]);
                    let mut btmp1 =
                        (r * r) * (bl_c[l] * atom.udot[l] * atom.dudot[l] + al_c[l] * atom.u[l] * atom.dudot[l]);
                    atmp *= dll1;
                    btmp *= dll1;
                    atmp1 *= dll1;
                    btmp1 *= dll1;
                    for j in 0..rows {
                        let tmp3 = pl[j];
                        let mut stmp = atmp * al[j][l];
                        stmp = (stmp + btmp * bl[j][l]) * tmp3;
                        tmp2[j] += stmp;
                        let htmp = atmp * bl[j][l] * tmp3;
                        tmp1[j] = tmp1[j] + htmp + stmp * e;
                        tmp1[j] += tmp3 * (atmp1 * al[j][l] + btmp1 * bl[j][l]);
                    }
                }
            }
            for j in 0..rows {
                spanel[j] += phase[j] * tmp2[j];
                hpanel[j] += phase[j] * tmp1[j];
            }
        }
        m.store(i, &hpanel, &spanel);
    }
    if nlo == 0 {
        return Ok(m);
    }

    // Local orbitals.
    let multmax = geometry.multiplicity.iter().copied().max().unwrap_or(1);
    let mut yl = vec![vec![[Complex64::default(); (LOMAX + 1) * (LOMAX + 1)]; n]; multmax];
    let mut phsc = vec![Complex64::default(); n];
    let direction =
        |atom: usize, jneq: usize, v: [f64; 3]| rotate(rotate(v, &geometry.rotij[atom]), &geometry.rotloc[jneq]);
    let mut nnlo = 0usize;
    for jneq in 0..nat {
        // The original starts every atom with this factor at one and never turns it by i for the next l; it
        // drops out of every product, but only the same values give the same rounding.
        let (clr, cli) = (1.0f64, 0.0f64);
        let atom = &basis.atoms[jneq];
        let r = geometry.rmt[jneq];
        let mult = geometry.multiplicity[jneq];
        let (al, bl) = matching(atom, r, LOMAX, rk)?;
        for jeq in 0..mult {
            for j in 0..nv {
                ylm(direction(first[jneq] + jeq, jneq, xk[j]), LOMAX, &mut yl[jeq][j]);
            }
        }
        let pi4r2v = 4.0 * pi * vi.sqrt() * r * r;
        for l in 0..=LOMAX {
            let (e, chn) = (atom.energy[l], atom.norm[l]);
            let (u, up, du, dup) = (atom.u[l], atom.udot[l], atom.du[l], atom.dudot[l]);
            let locals = &atom.local[l];
            let overlap = &atom.local_overlap[l];
            for (jlo, lo) in locals.iter().enumerate() {
                let [alo, blo, clo] = lo.coefficients;
                let (pi12, pe12, elo) = (lo.with_u, lo.with_udot, atom.local_energy[l][jlo]);
                let c1r = alo + pi12 * clo;
                let c2r = blo * chn + pe12 * clo;
                let (c11r, c12r) = if lo.second_derivative {
                    (
                        alo * e + 0.5 * blo + e * clo * pi12,
                        0.5 * alo + e * blo * chn + e * clo * pe12 + clo * chn + 0.5 * clo * pi12,
                    )
                } else {
                    (
                        alo * e + 0.5 * (blo + clo * pi12 * (elo + e)),
                        blo * chn * e + 0.5 * (alo + clo * pi12 + clo * pe12 * (elo + e)),
                    )
                };
                let mut c3r = vec![0.0; jlo + 1];
                let mut c13r = vec![0.0; jlo + 1];
                for jlop in 0..=jlo {
                    let other = &locals[jlop];
                    let elop = atom.local_energy[l][jlop];
                    let pilolo = overlap[jlop][jlo];
                    c3r[jlop] = clo * pilolo + blo * other.with_udot + alo * other.with_u;
                    c13r[jlop] = if lo.second_derivative {
                        if other.second_derivative {
                            e * blo * other.with_udot
                                + blo * chn
                                + e * clo * pilolo
                                + 2.0 * clo * other.with_udot
                                + e * alo * pi12
                                + blo * pi12
                        } else {
                            0.5 * (e + elop) * alo * other.with_u
                                + 0.5 * (e + elop) * blo * other.with_udot
                                + 0.5 * (e + elop) * clo * pilolo
                                + 0.5 * blo * other.with_u
                                + clo * other.with_udot
                        }
                    } else {
                        0.5 * clo * (elo + elop) * pilolo
                            + 0.5 * (blo * other.with_u + (elop + e) * (alo * other.with_u + blo * other.with_udot))
                    };
                }
                let akinlor = 0.5 * (r * r) * (alo * du + blo * dup + clo * lo.slope);
                let block = (2 * l + 1) * mult;
                for jeqo in 0..mult {
                    for mo1 in 0..2 * l + 1 {
                        nnlo += 1;
                        let column = nv + nnlo - 1;
                        for j in 0..=column {
                            spanel[j] = T::default();
                            hpanel[j] = T::default();
                        }
                        for jeq in 0..mult {
                            let a = first[jneq] + jeq;
                            let t = two_pi_pos[a];
                            ylm(direction(a, jneq, xk[column]), l, &mut yl[jeq][column]);
                            for j in 0..=column {
                                let argx = t[0] * f64::from(kzz[column][0] - kzz[j][0]);
                                let argy = t[1] * f64::from(kzz[column][1] - kzz[j][1]);
                                let argz = t[2] * f64::from(kzz[column][2] - kzz[j][2]);
                                let arg = argx + argy + argz;
                                phsc[j] = Complex64::new(arg.cos(), -arg.sin());
                            }
                            for mo2 in 0..2 * l + 1 {
                                let l0m0 = l * l + mo2;
                                let y = yl[jeq][column][l0m0];
                                let clylnr = clr * y.re + cli * y.im;
                                let clylni = cli * y.re - clr * y.im;
                                let c1rup = c1r * clylnr * pi4r2v;
                                let c1iup = c1r * clylni * pi4r2v;
                                let c2rup = c2r * clylnr * pi4r2v;
                                let c2iup = c2r * clylni * pi4r2v;
                                let c11rup = c11r * clylnr * pi4r2v;
                                let c11iup = c11r * clylni * pi4r2v;
                                let c12rup = c12r * clylnr * pi4r2v;
                                let c12iup = c12r * clylni * pi4r2v;
                                let akinlorup = akinlor * clylnr * pi4r2v;
                                let akinloiup = akinlor * clylni * pi4r2v;
                                for j in 0..nv {
                                    let y = yl[jeq][j][l0m0];
                                    let ph = phsc[j];
                                    let clylr = clr * y.re + cli * y.im;
                                    let clyli = cli * y.re - clr * y.im;
                                    let c6r = clylr * al[j][l] * pi4r2v;
                                    let c6i = clyli * al[j][l] * pi4r2v;
                                    let c7r = clylr * bl[j][l] * pi4r2v;
                                    let c7i = clyli * bl[j][l] * pi4r2v;
                                    let cabr = c6r * c1rup + c7r * c2rup + c6i * c1iup + c7i * c2iup;
                                    let cabi = -c6i * c1rup - c7i * c2rup + c6r * c1iup + c7r * c2iup;
                                    spanel[j] += T::parts(cabr * ph.re - cabi * ph.im, cabr * ph.im + cabi * ph.re);
                                    let cabr = c6r * c11rup + c7r * c12rup + c6i * c11iup + c7i * c12iup;
                                    let cabi = -c6i * c11rup - c7i * c12rup + c6r * c11iup + c7r * c12iup;
                                    let akinbr = (c6r * u + c7r * up) * akinlorup + (c6i * u + c7i * up) * akinloiup;
                                    let akinbi = (c6r * u + c7r * up) * akinloiup - (c6i * u + c7i * up) * akinlorup;
                                    hpanel[j] += T::parts(cabr * ph.re - cabi * ph.im, cabr * ph.im + cabi * ph.re);
                                    hpanel[j] +=
                                        T::parts(akinbr * ph.re - akinbi * ph.im, akinbr * ph.im + akinbi * ph.re);
                                }
                                for jlop in 0..=jlo {
                                    let [alop, blop, clop] = locals[jlop].coefficients;
                                    let c3rup = c3r[jlop] * clylnr * pi4r2v;
                                    let c3iup = c3r[jlop] * clylni * pi4r2v;
                                    let c13rup = c13r[jlop] * clylnr * pi4r2v;
                                    let c13iup = c13r[jlop] * clylni * pi4r2v;
                                    // First function of the block of `jlop`, and the last one not beyond this column.
                                    let nv1 = column - mo1 - (2 * l + 1) * jeqo - (jlo - jlop) * block;
                                    let nv2 = (nv1 + block - 1).min(column);
                                    for j in nv1..=nv2 {
                                        let y = yl[jeq][j][l0m0];
                                        let ph = phsc[j];
                                        let clylr = clr * y.re + cli * y.im;
                                        let clyli = cli * y.re - clr * y.im;
                                        let c6r = clylr * alop * pi4r2v;
                                        let c6i = clyli * alop * pi4r2v;
                                        let c7r = clylr * blop * pi4r2v;
                                        let c7i = clyli * blop * pi4r2v;
                                        let c8r = clylr * clop * pi4r2v;
                                        let c8i = clyli * clop * pi4r2v;
                                        let cabcr = c6r * c1rup
                                            + c6i * c1iup
                                            + c7r * c2rup
                                            + c7i * c2iup
                                            + c8r * c3rup
                                            + c8i * c3iup;
                                        let cabci = -c6i * c1rup + c6r * c1iup - c7i * c2rup + c7r * c2iup
                                            - c8i * c3rup
                                            + c8r * c3iup;
                                        spanel[j] +=
                                            T::parts(cabcr * ph.re - cabci * ph.im, cabcr * ph.im + cabci * ph.re);
                                        let cabcr = c6r * c11rup
                                            + c6i * c11iup
                                            + c7r * c12rup
                                            + c7i * c12iup
                                            + c8r * c13rup
                                            + c8i * c13iup;
                                        let cabci = -c6i * c11rup + c6r * c11iup - c7i * c12rup + c7r * c12iup
                                            - c8i * c13rup
                                            + c8r * c13iup;
                                        hpanel[j] +=
                                            T::parts(cabcr * ph.re - cabci * ph.im, cabcr * ph.im + cabci * ph.re);
                                    }
                                }
                            }
                        }
                        m.store(column, &hpanel, &spanel);
                    }
                }
            }
        }
    }
    Ok(m)
}

/// The combinations of angular momenta of one atom, sorted and grouped as `LMSORT` does.
struct Outer {
    l0: usize,
    m0: i32,
    inner: Vec<Inner>,
}

struct Inner {
    lp: usize,
    mp: i32,
    /// Index of the harmonic of the potential and the Gaunt factor.
    terms: Vec<(usize, Complex64)>,
}

fn sorted_terms(atom: &AtomBasis) -> Vec<Outer> {
    let Some(ns) = &atom.nonspherical else {
        return Vec::new();
    };
    // In the names of HNS the right function of ATPAR is the outer one.
    let mut list: Vec<(usize, i32, usize, i32, usize, Complex64)> = ns
        .terms
        .iter()
        .map(|t| (t.lp, t.mp, t.l0, t.m, t.lm, t.gaunt))
        .collect();
    list.sort_by_key(|t| (t.0, t.1, t.2, t.3, t.4));
    let mut out: Vec<Outer> = Vec::new();
    for (l0, m0, lp, mp, lmx, gaunt) in list {
        if out.last().is_none_or(|o| (o.l0, o.m0) != (l0, m0)) {
            out.push(Outer {
                l0,
                m0,
                inner: Vec::new(),
            });
        }
        let inner = &mut out.last_mut().expect("just pushed").inner;
        if inner.last().is_none_or(|i| (i.lp, i.mp) != (lp, mp)) {
            inner.push(Inner {
                lp,
                mp,
                terms: Vec::new(),
            });
        }
        let terms = &mut inner.last_mut().expect("just pushed").terms;
        // LMSORT keeps the first of several entries for the same harmonic.
        if terms.last().is_none_or(|t| t.0 != lmx) {
            terms.push((lmx, gaunt));
        }
    }
    out
}

/// `C(i,j) += sum_n A2(i,n) A1(j,n)` for `i >= j >= offset`, in the lower triangle that holds the Hamiltonian.
/// The real version subtracts the product of the imaginary parts in a second pass, as the original does.
fn update<T: Element>(
    m: &mut Matrices<T>,
    offset: usize,
    a2: (&[Vec<f64>], &[Vec<f64>]),
    a1: (&[Vec<f64>], &[Vec<f64>]),
) {
    let n = m.size;
    for j in offset..n {
        let column = &mut m.hs[j * n + j..(j + 1) * n];
        if T::COMPLEX {
            for ((a2r, a2i), (a1r, a1i)) in a2.0.iter().zip(a2.1).zip(a1.0.iter().zip(a1.1)) {
                let temp = T::parts(a1r[j], a1i[j]);
                for ((c, re), im) in column.iter_mut().zip(&a2r[j..]).zip(&a2i[j..]) {
                    *c += temp * T::parts(*re, *im);
                }
            }
        } else {
            for (sign, a2, a1) in [(1.0, a2.0, a1.0), (-1.0, a2.1, a1.1)] {
                for (a2, a1) in a2.iter().zip(a1) {
                    let temp = sign * a1[j];
                    for (c, v) in column.iter_mut().zip(&a2[j..]) {
                        *c += T::parts(temp * v, 0.0);
                    }
                }
            }
        }
    }
}

/// `HNS`: adds the matrix elements of the non-spherical potential inside the spheres to the Hamiltonian.
///
/// # Errors
/// If the basis does not belong to the geometry.
pub fn add_nonspherical<T: Element>(
    m: &mut Matrices<T>,
    geometry: &Geometry,
    basis: &Basis,
    waves: &Waves,
) -> Result<()> {
    let nat = geometry.multiplicity.len();
    let nv = waves.plane_waves;
    let nlo = basis.local_orbitals;
    let n = nv + nlo;
    if basis.atoms.len() != nat || m.size != n || waves.vectors.len() != n {
        return Err(Error::Invalid(
            "basis functions and atoms do not belong together".into(),
        ));
    }
    let nnsl = basis.lnsmax + 1;
    let nsl2 = nnsl * nnsl;
    let nloat = basis.slots;
    let pi = 4.0 * 1.0f64.atan();
    let vi = geometry.inverse_volume;
    let first = first_atoms(geometry);
    let (xk, kzz, rk) = (&waves.vectors, &waves.indices, &waves.lengths);
    let zeros = |count: usize| vec![vec![0.0f64; n]; count];
    let (mut almr, mut almi, mut blmr, mut blmi, mut clmr, mut clmi) = (
        zeros(nsl2),
        zeros(nsl2),
        zeros(nsl2),
        zeros(nsl2),
        zeros(nsl2),
        zeros(nsl2),
    );
    let (mut a1r, mut a1i, mut b1r, mut b1i) = (zeros(nsl2), zeros(nsl2), zeros(nsl2), zeros(nsl2));
    let (mut a2r, mut a2i, mut b2r, mut b2i) = (zeros(nsl2), zeros(nsl2), zeros(nsl2), zeros(nsl2));
    // Index 0 of the local functions stands for "none", as in the original.
    let per_local = || (0..=nloat).map(|_| zeros(nsl2)).collect::<Vec<_>>();
    let (mut c1r, mut c1i, mut c2r, mut c2i) = (per_local(), per_local(), per_local(), per_local());
    let mut i2jlo = vec![0usize; n];
    let mut phs = vec![Complex64::default(); n];
    let mut yl = vec![vec![Complex64::default(); nsl2.max(4)]; n];
    let mut lo_before = 0usize;
    for jneq in 0..nat {
        let atom = &basis.atoms[jneq];
        let r = geometry.rmt[jneq];
        let mult = geometry.multiplicity[jneq];
        let ilo = |l: usize| if l <= LOMAX { atom.local[l].len() } else { 0 };
        let lo_here: usize = (0..=LOMAX).map(|l| ilo(l) * (2 * l + 1) * mult).sum();
        let groups = sorted_terms(atom);
        let (al, bl) = matching(atom, r, nnsl - 1, rk)?;
        let rhoatm = 4.0 * pi * vi.sqrt() * r * r;
        for jeq in 0..mult {
            let a = first[jneq] + jeq;
            let pos = geometry.positions[a];
            for i in 0..n {
                let argx = pos[0] * f64::from(kzz[i][0]);
                let argy = pos[1] * f64::from(kzz[i][1]);
                let argz = pos[2] * f64::from(kzz[i][2]);
                let arg = (argx + argy + argz) * 2.0 * pi;
                phs[i] = Complex64::new(arg.cos(), arg.sin());
                let v = rotate(rotate(xk[i], &geometry.rotij[a]), &geometry.rotloc[jneq]);
                ylm(v, nnsl - 1, &mut yl[i]);
            }
            let mut cil = Complex64::new(1.0, 0.0);
            let mut l0m0 = 0;
            for l0 in 0..nnsl {
                for _m0 in 0..2 * l0 + 1 {
                    for i in 0..nv {
                        let base = cil * phs[i] * yl[i][l0m0].conj();
                        let (re, im) = (rhoatm * base.re, rhoatm * base.im);
                        blmr[l0m0][i] = bl[i][l0] * re;
                        blmi[l0m0][i] = bl[i][l0] * im;
                        almr[l0m0][i] = al[i][l0] * re;
                        almi[l0m0][i] = al[i][l0] * im;
                        clmr[l0m0][i] = 0.0;
                        clmi[l0m0][i] = 0.0;
                    }
                    for i in nv..n {
                        almr[l0m0][i] = 0.0;
                        almi[l0m0][i] = 0.0;
                        blmr[l0m0][i] = 0.0;
                        blmi[l0m0][i] = 0.0;
                        clmr[l0m0][i] = 0.0;
                        clmi[l0m0][i] = 0.0;
                    }
                    // LOHNS: the local orbitals of this atom, `l` and radial function.
                    let mut start = nv + lo_before + (0..l0).map(|l| ilo(l) * (2 * l + 1) * mult).sum::<usize>();
                    for jlo in 0..ilo(l0) {
                        let [alo, blo, clo] = atom.local[l0][jlo].coefficients;
                        for i in start..start + (2 * l0 + 1) * mult {
                            let base = cil * phs[i] * yl[i][l0m0].conj();
                            let (re, im) = (rhoatm * base.re, rhoatm * base.im);
                            blmr[l0m0][i] = blo * re;
                            blmi[l0m0][i] = blo * im;
                            clmr[l0m0][i] = clo * re;
                            clmi[l0m0][i] = clo * im;
                            almr[l0m0][i] = alo * re;
                            almi[l0m0][i] = alo * im;
                            i2jlo[i] = jlo + 1;
                        }
                        start += (2 * l0 + 1) * mult;
                    }
                    l0m0 += 1;
                }
                cil *= Complex64::new(0.0, 1.0);
            }
            let Some(ns) = &atom.nonspherical else { continue };
            let mut lindex = 0;
            for outer in &groups {
                let l0 = outer.l0;
                let l0m0 = (l0 * (l0 + 1)) as i32 + outer.m0;
                let l0m0 = l0m0 as usize;
                a1r[lindex].copy_from_slice(&almr[l0m0]);
                a1i[lindex].copy_from_slice(&almi[l0m0]);
                b1r[lindex].copy_from_slice(&blmr[l0m0]);
                b1i[lindex].copy_from_slice(&blmi[l0m0]);
                for j in 0..n {
                    let jlo = i2jlo[j];
                    if jlo > 0 {
                        c1r[jlo][lindex][j] = clmr[l0m0][j];
                        c1i[jlo][lindex][j] = clmi[l0m0][j];
                    }
                }
                a2r[lindex].fill(0.0);
                a2i[lindex].fill(0.0);
                b2r[lindex].fill(0.0);
                b2i[lindex].fill(0.0);
                for jlo in 1..=nloat {
                    c2r[jlo][lindex].fill(0.0);
                    c2i[jlo][lindex].fill(0.0);
                }
                let local_l0 = l0 <= LOMAX && atom.local_orbital[l0];
                for inner in &outer.inner {
                    let lp = inner.lp;
                    let lpmp = ((lp * (lp + 1)) as i32 + inner.mp) as usize;
                    let (mut tuur, mut tuui, mut tdur, mut tdui) = (0.0, 0.0, 0.0, 0.0);
                    let (mut tudr, mut tudi, mut tddr, mut tddi) = (0.0, 0.0, 0.0, 0.0);
                    let mut t21 = vec![[0.0f64; 4]; nloat + 1]; // TUUR21, TUUI21, TUDR21, TUDI21
                    let mut t12 = vec![[0.0f64; 4]; nloat + 1]; // TUUR12, TUUI12, TDUR12, TDUI12
                    let mut t22 = vec![vec![[0.0f64; 2]; nloat + 1]; nloat + 1]; // TUUR22, TUUI22
                    for &(lmx, g) in &inner.terms {
                        tuur += g.re * ns.integral(0, lp, lmx, l0);
                        tuui += g.im * ns.integral(0, lp, lmx, l0);
                        tdur += g.re * ns.integral(2, l0, lmx, lp);
                        tdui += g.im * ns.integral(2, l0, lmx, lp);
                        tudr += g.re * ns.integral(2, lp, lmx, l0);
                        tudi += g.im * ns.integral(2, lp, lmx, l0);
                        tddr += g.re * ns.integral(1, lp, lmx, l0);
                        tddi += g.im * ns.integral(1, lp, lmx, l0);
                        for jlo0 in 1..=ilo(l0) {
                            t12[jlo0][0] += g.re * ns.local(0, l0, lmx, lp, jlo0 - 1);
                            t12[jlo0][1] += g.im * ns.local(0, l0, lmx, lp, jlo0 - 1);
                            t12[jlo0][2] += g.re * ns.local(1, l0, lmx, lp, jlo0 - 1);
                            t12[jlo0][3] += g.im * ns.local(1, l0, lmx, lp, jlo0 - 1);
                        }
                        for jlop in 1..=ilo(lp) {
                            for jlo0 in 1..=ilo(l0) {
                                t22[jlo0][jlop][0] += g.re * ns.local_local(lp, lmx, l0, jlop - 1, jlo0 - 1);
                                t22[jlo0][jlop][1] += g.im * ns.local_local(lp, lmx, l0, jlop - 1, jlo0 - 1);
                            }
                            t21[jlop][0] += g.re * ns.local(0, lp, lmx, l0, jlop - 1);
                            t21[jlop][1] += g.im * ns.local(0, lp, lmx, l0, jlop - 1);
                            t21[jlop][2] += g.re * ns.local(1, lp, lmx, l0, jlop - 1);
                            t21[jlop][3] += g.im * ns.local(1, lp, lmx, l0, jlop - 1);
                        }
                    }
                    let (ar, ai, br, bi, cr, ci) = (
                        &almr[lpmp],
                        &almi[lpmp],
                        &blmr[lpmp],
                        &blmi[lpmp],
                        &clmr[lpmp],
                        &clmi[lpmp],
                    );
                    for i in 0..n {
                        let [tuur21, tuui21, tudr21, tudi21] = t21[i2jlo[i]];
                        let mut tmp = tuur * ar[i];
                        tmp += tuui * ai[i];
                        tmp += tdur * br[i];
                        tmp += tdui * bi[i];
                        tmp += tuur21 * cr[i];
                        tmp += tuui21 * ci[i];
                        a2r[lindex][i] += tmp;
                        let mut tmp = tuui * ar[i];
                        tmp -= tuur * ai[i];
                        tmp -= tdur * bi[i];
                        tmp += tdui * br[i];
                        tmp -= tuur21 * ci[i];
                        tmp += tuui21 * cr[i];
                        a2i[lindex][i] += tmp;
                        let mut tmp = tudr * ar[i];
                        tmp += tudi * ai[i];
                        tmp += tddr * br[i];
                        tmp += tddi * bi[i];
                        tmp += tudr21 * cr[i];
                        tmp += tudi21 * ci[i];
                        b2r[lindex][i] += tmp;
                        let mut tmp = tudi * ar[i];
                        tmp -= tudr * ai[i];
                        tmp -= tddr * bi[i];
                        tmp += tddi * br[i];
                        tmp -= tudr21 * ci[i];
                        tmp += tudi21 * cr[i];
                        b2i[lindex][i] += tmp;
                    }
                    if local_l0 {
                        for jlo0 in 1..=ilo(l0) {
                            let [tuur12, tuui12, tdur12, tdui12] = t12[jlo0];
                            for i in 0..n {
                                let [tuur22, tuui22] = t22[jlo0][i2jlo[i]];
                                let mut tmp = tuur12 * ar[i];
                                tmp += tuui12 * ai[i];
                                tmp += tdur12 * br[i];
                                tmp += tdui12 * bi[i];
                                tmp += tuur22 * cr[i];
                                tmp += tuui22 * ci[i];
                                c2r[jlo0][lindex][i] += tmp;
                                let mut tmp = tuui12 * ar[i];
                                tmp -= tuur12 * ai[i];
                                tmp -= tdur12 * bi[i];
                                tmp += tdui12 * br[i];
                                tmp -= tuur22 * ci[i];
                                tmp += tuui22 * cr[i];
                                c2i[jlo0][lindex][i] += tmp;
                            }
                        }
                    }
                }
                lindex += 1;
            }
            update(m, 0, (&a2r[..lindex], &a2i[..lindex]), (&a1r[..lindex], &a1i[..lindex]));
            update(m, 0, (&b2r[..lindex], &b2i[..lindex]), (&b1r[..lindex], &b1i[..lindex]));
            if nlo > 0 {
                let most = (0..=LOMAX).map(ilo).max().unwrap_or(0);
                for jlo in 1..=most {
                    update(
                        m,
                        nv,
                        (&c2r[jlo][..lindex], &c2i[jlo][..lindex]),
                        (&c1r[jlo][..lindex], &c1i[jlo][..lindex]),
                    );
                }
            }
        }
        lo_before += lo_here;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::bessel_radii;

    #[test]
    fn bessel_functions_are_kept_for_nearly_equal_radii() {
        let (a, near, b) = (2.5, 2.5 + 4.0e-15, 2.0);
        // Equal radii, or clearly different ones: every atom has its own.
        assert_eq!(bessel_radii(&[a, b], 2), vec![vec![(a, a), (b, b)]; 2]);
        // Two nearly equal radii: the second atom is treated with the first one's, in every block.
        assert_eq!(bessel_radii(&[a, near], 2), vec![vec![(a, a), (a, a)]; 2]);
        // Separated by another atom: from the second block on, the rows of the first atom keep the radius of
        // the third, while its columns are computed again.
        let used = bessel_radii(&[a, b, near], 2);
        assert_eq!(used[0], vec![(a, a), (b, b), (near, near)]);
        assert_eq!(used[1], vec![(near, a), (b, b), (near, near)]);
    }
}
