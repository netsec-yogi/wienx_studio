//! What `lapw0` reports in `case.scf0`: the Hellmann-Feynman force term, the potential along the
//! axes (`workf1.f`), and the file itself.

use crate::coulomb::Coulomb;
use crate::density::Density;
use crate::efg::{gradient, Components, Gradient};
use crate::system::System;
use crate::total::{Potential, Request};
use std::f64::consts::PI;
use wienx_core::fortran::{exponential, fixed_or_stars, int_or_stars, list_real};
use wienx_core::Result;
use wienx_density_functional::Functional;
use wienx_math::Complex64;

/// The field gradient of every atom that has one: atoms that are not cubic, with more than one
/// harmonic, and whose radial mesh reaches the nuclear radius.
///
/// # Errors
/// If a tensor cannot be diagonalized.
pub fn gradients(system: &System, density: &Density, coulomb: &Coulomb) -> Result<Vec<Option<Gradient>>> {
    let mut all = Vec::with_capacity(system.atoms.len());
    for (i, atom) in system.atoms.iter().enumerate() {
        let lm = &density.lm[i];
        let nuc = coulomb.nucleus[i];
        if atom.cubic || lm.len() <= 1 || nuc >= atom.points {
            all.push(None);
            continue;
        }
        let mut c = Components::default();
        for (k, &(l, m)) in lm.iter().enumerate() {
            let pair = [-coulomb.spheres[i][k][nuc], coulomb.surface_at_nucleus[i][k]];
            match (l, m) {
                (2 | -2, 0) => c.v20 = pair,
                (2, 2) => c.v22 = pair,
                (-2, 2) => c.v22m = pair,
                (2, 1) => c.v21 = pair,
                (-2, 1) => c.v21m = pair,
                _ => {}
            }
        }
        all.push(Some(gradient(c, atom.mesh()[nuc])?));
    }
    Ok(all)
}

/// The Hellmann-Feynman force on the nucleus of each atom from the `L = 1` harmonics of the
/// Coulomb potential at the first mesh point, `Z √(3/4π) V_1M(r₁)/r₁`, in Ry/bohr and in the
/// local frame: `[|F|, F_x, F_y, F_z]`. `None` if no atom has an `L = 1` harmonic.
pub fn forces(system: &System, density: &Density, coulomb: &Coulomb) -> Option<Vec<[f64; 4]>> {
    let mut any = false;
    let mut all = Vec::with_capacity(system.atoms.len());
    for (i, atom) in system.atoms.iter().enumerate() {
        let mut f = [0.0; 4];
        let r1 = atom.r0;
        for (k, &(l, m)) in density.lm[i].iter().enumerate() {
            if l.abs() == 1 {
                any = true;
                let ik = ((l + m + 1) % 3 + 1) as usize;
                f[ik] = coulomb.spheres[i][k][0] / r1 * atom.z * (3.0f64 / 4.0 / PI).sqrt();
            }
        }
        f[0] = (f[1] * f[1] + f[2] * f[2] + f[3] * f[3]).sqrt();
        all.push(f);
    }
    any.then_some(all)
}

/// Sums of the plane-wave coefficients along one axis (`workf1.f`): the potential at the origin
/// and at half a lattice vector along that axis, averaged over the plane across it.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Along {
    /// Coulomb potential at 0 and at ½.
    pub coulomb: [f64; 2],
    /// Exchange-correlation potential at 0 and at ½.
    pub xc: [f64; 2],
}

/// `workf1`: the sums for the z, y and x axes.
pub fn along_axes(vectors: &[[i32; 3]], coulomb: &[Complex64], xc: &[Complex64]) -> [Along; 3] {
    let mut axes = [Along::default(); 3];
    for ((k, c), x) in vectors.iter().zip(coulomb).zip(xc) {
        // z: x and y indices zero; y: x and z; x: z and y
        for (axis, (index, others)) in [(k[2], [k[0], k[1]]), (k[1], [k[0], k[2]]), (k[0], [k[2], k[1]])]
            .into_iter()
            .enumerate()
        {
            if others == [0, 0] {
                let phs = if index % 2 == 0 { 1.0 } else { -1.0 };
                axes[axis].coulomb[0] += c.re;
                axes[axis].xc[0] += x.re;
                axes[axis].coulomb[1] += c.re * phs;
                axes[axis].xc[1] += x.re * phs;
            }
        }
    }
    axes
}

/// What the file needs from `case.struct` beyond the [`System`].
#[derive(Debug, Clone, Copy)]
pub struct Header<'a> {
    /// Title line.
    pub title: &'a str,
    /// Lattice type as written in the file (`F`, `B`, `CXY`, `H`, `R`, `P`, …).
    pub lattice: &'a str,
    /// Lattice constants in bohr.
    pub lengths: [f64; 3],
    /// Angles in degrees.
    pub angles: [f64; 3],
    /// `RELA` or `NREL`.
    pub mode: &'a str,
    /// Iteration number: the one in the head of the density file plus one.
    pub iteration: i32,
    /// `LUSE` as read from `case.in0`.
    pub luse: i32,
    /// Enhancement factor of the FFT mesh as read from `case.in0`.
    pub factor: f64,
}

fn f(v: f64, width: usize, decimals: usize) -> String {
    fixed_or_stars(v, width, decimals)
}

fn i(v: usize, width: usize) -> String {
    int_or_stars(v as i64, width)
}

/// `case.scf0` in the layout of the original.
pub fn scf0(header: &Header, system: &System, request: &Request, p: &Potential, vectors: &[[i32; 3]]) -> String {
    let mut s = String::new();
    for line in [
        "Euler-Maclaurian Coulomb",
        "Consistent 3/8+Simpson combinations at start/end",
        "New Mode for Coulomb Integral",
        "Extension of core to zero",
        "LDM version in phi",
        "Fifth-order quadrature in outwin",
        "Lebedev-Laikov Grid in lapw0",
    ] {
        s.push_str(&format!(" {line}\n"));
    }
    let iteration = i64::from(header.iteration);
    s.push_str(&format!(
        "\n\n            ---------\n:ITE{iteration:03}:{}. ITERATION\n            ---------\n\n",
        int_or_stars(iteration, 3)
    ));
    let total: usize = system.atoms.iter().map(|a| a.multiplicity).sum();
    s.push_str(&format!(
        ":NATO :{} INDEPENDENT AND{} TOTAL ATOMS IN UNITCELL\n",
        i(system.atoms.len(), 5),
        i(total, 5)
    ));
    let title: String = header.title.chars().take(60).collect();
    s.push_str(&format!("       SUBSTANCE: {title:<60}\n\n"));
    let lattice: String = header.lattice.chars().take(4).collect();
    s.push_str(&format!("       LATTICE                      = {lattice:<4}\n"));
    s.push_str(":LAT  : LATTICE CONSTANTS=");
    for a in header.lengths {
        s.push_str(&f(a, 9, 5));
    }
    if !matches!(header.lattice.as_bytes().first(), Some(b'H' | b'R')) {
        for a in header.angles {
            let degrees = if a.abs() < 1e-5 { 90.0 } else { a };
            s.push_str(&f(degrees * PI / 180.0, 9, 3));
        }
    }
    s.push('\n');
    s.push_str(&format!(
        ":VOL  : UNIT CELL VOLUME ={}\n",
        f(system.lattice.volume, 14, 5)
    ));
    let name = match request.functional {
        Functional::Lda => "LDA",
        Functional::Pbe => "PBE",
        Functional::PbeSol => "PBESOL",
        _ => "?",
    };
    s.push_str(&format!(
        ":POT  : POTENTIAL OPTION EX_{name} EC_{name} VX_{name} VC_{name}\n"
    ));
    let supn = request.settings.background;
    if supn.abs() > 1e-6 {
        s.push_str(&format!(
            ":INFO  :        CHARGED CELL with {}\n        an energy correction like C Q**2/(L eps) is not included (PRB51,4014; PRB73,35215)\n",
            f(supn, 7, 3)
        ));
    }
    let mode: String = header.mode.chars().take(4).collect();
    s.push_str(&format!("       MODE OF CALCULATION IS       = {mode:<4}\n"));
    s.push_str(if p.down.is_some() {
        "       SPINPOLARIZED CALCULATION\n"
    } else {
        "       NON-SPINPOLARIZED CALCULATION\n"
    });
    s.push_str(&format!(
        ":IFFT  : FFT-parameters:{}{}{} Factor:{}\n",
        i(p.mesh.size[0], 5),
        i(p.mesh.size[1], 5),
        i(p.mesh.size[2], 5),
        f(header.factor, 5, 2)
    ));
    s.push_str(&format!(
        "\n\n   CONVERGENCE PARAMETER FOR PSEUDOCHARGE: NCON= {}\n   MAXIMAL VALUE OF RMT(JATOM)*ABSK(NKK) : RK  ={}\n\n\n",
        int_or_stars(i64::from(request.settings.ncon), 2),
        f(p.coulomb.rk, 8, 5)
    ));
    if let Some(c) = p.coulomb.convergence {
        s.push_str(&format!(
            ":VKCOUL :  VK-COUL convergence:{}\n",
            exponential(c, 10, 3, 'E')
        ));
        if c > 1e-5 {
            s.push_str(":WARN     VK-COUL not well converged: Increase GMAX or decrease NCON\n");
        }
    }
    if let Some(n) = p.spheres.directions.first() {
        s.push_str(&format!(" Lebedev grid of {}\n", i(*n, 12)));
    }
    s.push_str(&format!(
        " :rho_min:{}{}\n",
        list_real(crate::mesh::RHO_MIN0),
        list_real(crate::mesh::RHO_MIN1)
    ));
    // without spin polarization the original takes the same average for either spin
    let down = p.down.as_ref();
    for (spin, mesh) in [("up", &p.mesh), ("dn", down.map_or(&p.mesh, |d| &d.mesh))] {
        if let Some((count, average)) = mesh.window {
            s.push_str(&format!(
                " :INFO  :V_xc-{spin} average in interstital:{}{}\n",
                i(count, 12),
                list_real(average)
            ));
        }
    }
    for (k, atom) in system.atoms.iter().enumerate() {
        let name: String = atom.name.chars().take(7).collect();
        s.push_str(&format!(
            ":VCOUL{:03} ATOMNUMBER={} {name:<7} VCOUL-ZERO = {}\n",
            k + 1,
            i(k + 1, 3),
            exponential(p.coulomb.at_surface[k], 12, 5, 'E')
        ));
        if let Some(g) = &p.gradients[k] {
            let c = &g.components;
            s.push_str(&format!(
                ":EFG{:03}:{:24}EFG         ={}   *10**21  V / m**2\n",
                k + 1,
                "",
                f(g.vzz, 12, 5)
            ));
            for (label, pair, gap) in [
                ("V20 ", c.v20, ""),
                ("V22 ", c.v22, ""),
                ("V22M", c.v22m, ""),
                ("V21 ", c.v21, ""),
                ("V21M", c.v21m, "\n"),
            ] {
                s.push_str(&format!(
                    "{:31}{label} TOT/SRF={}{}\n{gap}",
                    "",
                    f(pair[0], 12, 5),
                    f(pair[1], 12, 5)
                ));
            }
            for row in 0..3 {
                s.push_str(&format!("{:10}", ""));
                for column in 0..3 {
                    s.push_str(&f(g.tensor[row][column], 11, 5));
                }
                s.push_str("    ");
                for column in 0..3 {
                    let v = if row == column { g.principal[row] } else { 0.0 };
                    s.push_str(&f(v, 11, 5));
                }
                s.push('\n');
            }
            s.push_str(&format!("\n{:9}MAIN DIRECTIONS OF THE EFG ", ""));
            for row in 0..3 {
                if row > 0 {
                    s.push_str(&format!("{:36}", ""));
                }
                for column in 0..3 {
                    s.push_str(&f(g.directions[row][column], 8, 4));
                }
                s.push('\n');
            }
            s.push_str(&format!(
                ":ANG{:03}:  ANGLE WITH OLD X-AXIS =    {}\n",
                k + 1,
                f(g.angle, 8, 1)
            ));
            s.push_str(&format!(
                "\n:ETA{:03}:{:25}ASYMM. ETA ={}\n\n\n",
                k + 1,
                "",
                f(g.eta, 12, 5)
            ));
        }
    }
    if let Some(forces) = &p.forces {
        for (k, force) in forces.iter().enumerate() {
            s.push_str("     HELLMANN-FEYNMAN-FORCE IN mRy/a.u. = |F|  Fx       Fy             Fz\n");
            s.push_str(&format!(":FHF{:03}: {}.ATOM", k + 1, i(k + 1, 3)));
            for component in force {
                s.push_str(&f(component * 1e3, 20, 12));
            }
            s.push_str("\n\n");
        }
    }
    for (k, sigma) in p.spheres.sigma.iter().enumerate() {
        for sigma in [*sigma, down.map_or(*sigma, |d| d.spheres.sigma[k])] {
            s.push_str(&format!(
                ":FIT{:03}: LUSE={} SIGMA OF V-XC FIT FOR ATOM{}{}\n",
                k + 1,
                int_or_stars(i64::from(header.luse), 3),
                i(k + 1, 3),
                exponential(sigma, 15, 7, 'E')
            ));
        }
    }
    let energy = p.energy.as_ref();
    s.push_str(&format!(
        ":DEN  : DENSITY INTEGRAL  = {}   (Ry)\n",
        f(energy.map_or(0.0, |e| e.density_integral), 22, 8)
    ));
    if let (Some(e), true) = (energy, request.components) {
        s.push_str(&format!(
            ":INTRV: RHO*V_eff INTEGRAL= {}   (Ry)\n",
            f(e.effective, 22, 8)
        ));
        s.push_str(&format!(
            ":EXC  : XC ENERGY         = {}   (Ry)\n",
            f(e.exchange_correlation, 22, 8)
        ));
    }
    if p.coulomb.background_density.abs() > 1e-14 {
        s.push_str(&format!(
            ":EBG   :  Background correction{}\n",
            f(energy.map_or(0.0, |e| e.background), 20, 6)
        ));
    }
    let [z, y, x] = along_axes(vectors, &p.coulomb.waves, &p.mesh.potential);
    for (label, a) in [("Z", z), ("Y", y)] {
        s.push_str(&format!(
            "       ELS_POTENTIAL_AT {label}=0 and {label}=0.5:{}{}\n",
            f(a.coulomb[0], 10, 5),
            f(a.coulomb[1], 10, 5)
        ));
    }
    for (label, a) in [("VZERO", z), ("VZERY", y), ("VZERX", x)] {
        s.push_str(&format!(":{label}:v0,v0c,v0x"));
        for v in [a.coulomb[0] + a.xc[0], a.coulomb[0], a.xc[0]] {
            s.push_str(&f(v, 10, 5));
        }
        s.push_str(" v5,v5c,v5x");
        for v in [a.coulomb[1] + a.xc[1], a.coulomb[1], a.xc[1]] {
            s.push_str(&f(v, 10, 5));
        }
        s.push('\n');
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn potential_along_the_axes() {
        // V(z) = 1 + 0.5 cos(2πz) + 0.25 cos(4πz): 1.75 at the origin, 0.75 at z = ½
        let re = |v: f64| Complex64::new(v, 0.0);
        let vectors = [
            [0, 0, 0],
            [0, 0, 1],
            [0, 0, -1],
            [0, 0, 2],
            [0, 0, -2],
            [1, 0, 0],
            [0, 3, 0],
            [1, 1, 1],
        ];
        let c = [1.0, 0.25, 0.25, 0.125, 0.125, 0.5, 0.2, 9.0].map(re);
        let x = [0.0; 8].map(re);
        let [z, y, xx] = along_axes(&vectors, &c, &x);
        assert!((z.coulomb[0] - 1.75).abs() < 1e-15 && (z.coulomb[1] - 0.75).abs() < 1e-15);
        assert!((y.coulomb[0] - 1.2).abs() < 1e-15 && (y.coulomb[1] - 0.8).abs() < 1e-15);
        assert!((xx.coulomb[0] - 1.5).abs() < 1e-15 && (xx.coulomb[1] - 0.5).abs() < 1e-15);
        assert_eq!(z.xc, [0.0, 0.0]);
    }
}
