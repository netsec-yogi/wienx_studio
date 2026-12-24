//! The starting density itself (`make_spheres.F`, `make_inter.F`, `old_dstart.F` and helpers).

use crate::angular::{gpoint, real_harmonics, Cubic, LMAX1D};
use crate::files;
use crate::lattice::{apply, Cell};
use crate::stars::{fft_size, generate, star, Operation, Waves};
use std::fmt::Write as _;
use wienx_core::{Error, Result};
use wienx_math::mesh::integrate;
use wienx_math::Complex64;

/// Largest number of mesh points of an atomic density (`NPT`).
pub const NPT: usize = 1000;

/// One inequivalent atom.
#[derive(Debug, Clone, PartialEq)]
pub struct Atom {
    /// Name from the struct file.
    pub name: String,
    /// True if the site has cubic point symmetry (positive atom number in the struct file).
    pub cubic: bool,
    /// Position of its first equivalent atom in [`Input::positions`].
    pub first: usize,
    /// Number of equivalent atoms.
    pub multiplicity: usize,
    /// Mesh points inside the sphere.
    pub points: usize,
    /// First mesh point, bohr.
    pub r0: f64,
    /// Logarithmic step.
    pub dx: f64,
    /// Sphere radius: the last mesh point inside, bohr.
    pub rmt: f64,
    /// Nuclear charge.
    pub z: f64,
    /// Local rotation matrix, `[i][j]` as `ROTLOC(i,j)`.
    pub rotation: [[f64; 3]; 3],
    /// Lattice harmonics of the density inside the sphere.
    pub lm: Vec<(i32, i32)>,
    /// Number of points of the free-atom density.
    pub density_points: usize,
    /// Free-atom density `4π r² ρ`, padded with zeros to [`NPT`] values.
    pub density: Vec<f64>,
}

impl Atom {
    /// Mesh point `i` (from zero), also beyond the sphere.
    fn r(&self, i: usize) -> f64 {
        self.r0 * (i as f64 * self.dx).exp()
    }
}

/// Input of a run.
#[derive(Debug, Clone, PartialEq)]
pub struct Input {
    /// Title of the structure.
    pub title: String,
    /// Lattice.
    pub cell: Cell,
    /// Inequivalent atoms.
    pub atoms: Vec<Atom>,
    /// Positions of all atoms in fractions of the conventional cell.
    pub positions: Vec<[f64; 3]>,
    /// Symmetry operations.
    pub operations: Vec<Operation>,
    /// True if the inversion at the origin is one of them.
    pub inversion: bool,
    /// `RMT·KMAX` of the wave functions.
    pub rkmax: f64,
    /// Cutoff of the plane waves of the density, bohr⁻¹.
    pub gmax: f64,
    /// Starting order of the angular integration (`LUSE`).
    pub angular_order: usize,
    /// First line of `case.in0`.
    pub in0_first_line: String,
    /// Smoothing mode of `case.indstart`.
    pub smoothing: i32,
}

/// What to calculate.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Mode {
    /// Superposition of core densities (`-lcore`): all plane waves get a coefficient and the
    /// spherical part is not scaled by √4π.
    pub core: bool,
    /// Only determine the FFT mesh (`-fft`).
    pub fft_only: bool,
}

/// Result of a run.
#[derive(Debug, Clone, PartialEq)]
pub struct Start {
    /// Text of the density file; none with [`Mode::fft_only`].
    pub density: Option<String>,
    /// Text of `case.in0_std`.
    pub in0_std: String,
    /// Text of `case.outputd`.
    pub report: String,
    /// Charge inside one sphere of each inequivalent atom.
    pub sphere_charges: Vec<f64>,
    /// Charge between the spheres before normalisation.
    pub interstitial_charge: Option<f64>,
    /// Factor applied to the plane waves to make the cell neutral.
    pub normalisation: Option<f64>,
    /// Smallest FFT mesh for `lapw0`.
    pub fft: [i32; 3],
    /// The plane waves.
    pub waves: Waves,
}

/// `SOMM` with `M = 0`: integral of `p(r)` over the first `np` points of a logarithmic mesh, with
/// the piece from the origin to the first point.
fn somm(r: &[f64], p: &[f64], dpas: f64, np: usize) -> f64 {
    let d1 = 1.0 + 1.0;
    let (mut da, mut db) = (0.0, 0.0);
    for i in 1..=np {
        let mut dl = r[i - 1];
        if i != 1 && i != np {
            dl += dl;
            if i % 2 == 0 {
                dl += dl;
            }
        }
        let dc = p[i - 1] * dl;
        if dc < 0.0 {
            db += dc;
        } else if dc > 0.0 {
            da += dc;
        }
    }
    let da = dpas * (da + db) / 3.0;
    let dc = dpas.exp() - 1.0;
    let db = d1 * (d1 + 1.0) * dc * ((d1 - 1.0) * dpas).exp();
    let db = r[0] / db;
    let dc = r[0] * (1.0 + 1.0 / (dc * (d1 + 1.0))) / d1;
    da + dc * p[0] - db * p[1]
}

fn norm(v: [f64; 3]) -> f64 {
    let mut s = 0.0;
    for x in v {
        s += x * x;
    }
    s.sqrt()
}

/// Run `f(i)` for `i` in `0..n` on several threads; the results come back in order, and each is
/// computed independently, so the number of threads does not change them. As for the original,
/// `OMP_NUM_THREADS` sets the number of threads; without it all cores are used.
pub fn in_parallel<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let wanted = std::env::var("OMP_NUM_THREADS")
        .ok()
        .and_then(|v| v.trim().parse::<usize>().ok())
        .filter(|&t| t > 0);
    let threads = wanted
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, usize::from))
        .min(n.max(1));
    let chunk = n.div_ceil(threads).max(1);
    let f = &f;
    std::thread::scope(|scope| {
        let handles: Vec<_> = (0..n)
            .step_by(chunk)
            .map(|start| scope.spawn(move || (start..(start + chunk).min(n)).map(f).collect::<Vec<T>>()))
            .collect();
        handles
            .into_iter()
            .flat_map(|h| h.join().expect("worker thread panicked"))
            .collect()
    })
}

/// Neighbours whose free-atom density reaches the atom at `positions[index]`
/// (`make_neigh_list`): kind of atom and position relative to it, bohr.
fn neighbours(input: &Input, index: usize, ncut: [i32; 3]) -> Vec<(usize, [f64; 3])> {
    let cell = &input.cell;
    let mut list = Vec::new();
    for i1 in -ncut[0]..=ncut[0] {
        for i2 in -ncut[1]..=ncut[1] {
            for i3 in -ncut[2]..=ncut[2] {
                let shift = apply(&cell.br2_dir, [f64::from(i1), f64::from(i2), f64::from(i3)]);
                for (i, atom) in input.atoms.iter().enumerate() {
                    let reach = atom.r(atom.density_points - 1);
                    for p in &input.positions[atom.first..atom.first + atom.multiplicity] {
                        let d = [0, 1, 2].map(|c| p[c] - input.positions[index][c]);
                        let d = apply(&cell.br1_dir, d);
                        let d = [0, 1, 2].map(|c| d[c] + shift[c]);
                        if norm(d) < reach {
                            list.push((i, d));
                        }
                    }
                }
            }
        }
    }
    list
}

/// `atom_superpos`: sum of the free-atom densities `4π ρ` at a point.
fn superposition(atoms: &[Atom], neighbours: &[(usize, [f64; 3])], point: [f64; 3]) -> f64 {
    let mut total = 0.0;
    for (ja, position) in neighbours {
        let atom = &atoms[*ja];
        let dd = norm([0, 1, 2].map(|c| position[c] - point[c]));
        let ddi = (dd / atom.r0).ln() / atom.dx + 1.0;
        let i1 = ddi as i64;
        let value = if i1 < 1 {
            atom.density[0]
        } else if (i1 as usize) < atom.density_points {
            let (i, t1, t2) = (i1 as usize, atom.density[i1 as usize - 1], atom.density[i1 as usize]);
            t2 * (ddi - i as f64) + t1 * ((i + 1) as f64 - ddi)
        } else {
            0.0
        };
        total += value / (dd * dd);
    }
    total
}

struct Sphere {
    clm: Vec<Vec<f64>>,
    charge: f64,
    z: f64,
}

/// `make_spheres` for one atom.
fn sphere(
    input: &Input,
    ia: usize,
    luse: &mut usize,
    ncut: [i32; 3],
    mode: Mode,
    report: &mut String,
) -> Result<Sphere> {
    let atom = &input.atoms[ia];
    let pi = std::f64::consts::PI;
    let rat: Vec<f64> = (0..NPT).map(|i| atom.r(i)).collect();
    let inside = somm(&rat, &atom.density, atom.dx, atom.points);
    let tail = somm(&rat, &atom.density, atom.dx, atom.density_points) - inside;
    let z = if (atom.z - inside - tail).abs() > 1e-3 {
        inside + tail
    } else {
        atom.z
    };
    let list: String = atom.lm.iter().map(|(l, m)| format!("{l:3}{m:2}")).collect();
    let _ = write!(
        report,
        "\n\nATOM = {:4}   ATOMNAME ={:<10}\nLMAX = {:2}  LM = {list}\nCharge decomposition:     ZZ           MT      tail   MT+tail\n{:21}{z:10.5}{inside:10.5}{tail:10.5}{:10.5}\n",
        ia + 1,
        atom.name,
        atom.lm.len(),
        "",
        inside + tail
    );

    for (l, _) in &atom.lm {
        *luse = (*luse).max(l.unsigned_abs() as usize);
    }
    *luse = (*luse).min(LMAX1D - 1);
    let near = neighbours(input, atom.first, ncut);
    let _ = writeln!(report, "Calculated number of neighbours, nneig ={:6}", near.len());
    let (points, weights) = gpoint(*luse);

    let cubic = if atom.cubic && atom.lm.len() > 1 {
        Some(Cubic::new(&atom.lm)?)
    } else {
        None
    };
    let mut sum0 = 0.0;
    let yy: Vec<Vec<f64>> = points
        .iter()
        .zip(&weights)
        .map(|(p, w)| {
            let mut local = [0.0; 3];
            for (jc, x) in local.iter_mut().enumerate() {
                for j in 0..3 {
                    *x += p[j] * atom.rotation[jc][j];
                }
            }
            let mut y = real_harmonics(local, &atom.lm);
            sum0 += y[0] * w;
            if let Some(c) = &cubic {
                c.combine(&mut y);
            }
            y
        })
        .collect();

    let lmmax = atom.lm.len();
    let rows = in_parallel(atom.points, |i| {
        let r = atom.r(i);
        let mut zhu = 0.0;
        let values: Vec<f64> = points
            .iter()
            .enumerate()
            .map(|(j, p)| {
                let v = superposition(&input.atoms, &near, [p[0] * r, p[1] * r, p[2] * r]);
                zhu += v * weights[j] * yy[j][0];
                v
            })
            .collect();
        // Sum of the deviations from the mean, with compensation.
        let (mut bbu, mut kbu) = (vec![0.0; lmmax], vec![0.0; lmmax]);
        for (j, v) in values.iter().enumerate() {
            let t = (v - zhu) * weights[j];
            for k in 0..lmmax {
                let y = yy[j][k] * t - kbu[k];
                let s = bbu[k] + y;
                kbu[k] = (s - bbu[k]) - y;
                bbu[k] = s;
            }
        }
        bbu[0] += zhu * sum0;
        let mut row = match &cubic {
            Some(c) => {
                let mut out = vec![0.0; lmmax];
                c.expand(&bbu[..c.len()], &mut out);
                out
            }
            None => bbu,
        };
        if !mode.core {
            row[0] *= (4.0 * pi).sqrt();
        }
        for x in &mut row {
            *x = *x * r * r / (4.0 * pi);
        }
        row
    });
    let clm: Vec<Vec<f64>> = (0..lmmax).map(|k| rows.iter().map(|row| row[k]).collect()).collect();
    let mut charge = integrate(&rat[..atom.points], atom.dx, &clm[0]);
    if mode.core {
        charge *= (4.0 * pi).sqrt();
    }
    let _ = writeln!(
        report,
        ":NTO{:03}: CHARGE SPHERE{:3}    = {charge:12.6}",
        ia + 1,
        ia + 1
    );
    Ok(Sphere { clm, charge, z })
}

/// `kapp`: Fourier integral over the sphere of the smooth function that continues the density
/// inwards, `b / (1 + eps·exp(a r))`, times `r²` (`akk` = 0) or `r sin(akk r)`.
fn cap(akk: f64, akap: [f64; 3], rmt: f64) -> f64 {
    let [aa, b, eps] = akap;
    let simpson = |f: &dyn Fn(f64) -> f64, aaf: f64| {
        let dx0 = 1.0 / aaf / 40.0;
        let iptx = 2 * ((rmt / dx0 / 2.0 + 50.0) as i64);
        let dx = rmt / iptx as f64;
        let mut da = f(0.0) + f(rmt);
        let mut four = true;
        for ir in 1..iptx {
            let x = rmt * ir as f64 / iptx as f64;
            let w = if four { 4.0 } else { 2.0 };
            four = !four;
            da += f(x) * w;
        }
        dx * da * b / 3.0
    };
    if akk < f64::from(1.0e-6f32) {
        simpson(&|x| x * x * (-aa * x).exp() / (eps + (-aa * x).exp()), aa)
    } else {
        simpson(
            &|x| x * (-aa * x).exp() / (eps + (-aa * x).exp()) * (akk * x).sin(),
            akk.max(aa),
        )
    }
}

/// Length of a plane wave, bohr⁻¹.
fn wave_length(cell: &Cell, k: [i32; 3]) -> f64 {
    let b = &cell.br1_rec;
    let [kx, ky, kz] = k.map(f64::from);
    let akx = kx * b[0][0] + ky * b[0][1] + kz * b[0][2];
    let aky = kx * b[1][0] + ky * b[1][1] + kz * b[1][2];
    let akz = kx * b[2][0] + ky * b[2][1] + kz * b[2][2];
    (akx * akx + aky * aky + akz * akz).sqrt()
}

/// Fourier transform of the density of one atom with the part inside its sphere replaced by the
/// smooth cap (`old_dstart`, mode 0), for the first `used` plane waves.
fn atom_transform(input: &Input, atom: &Atom, waves: &Waves, report: &mut String) -> Result<Vec<f64>> {
    let r: Vec<f64> = (0..NPT).map(|i| atom.r(i)).collect();
    let rho = &atom.density;
    let imax = atom.points;
    let inside = somm(&r, rho, atom.dx, imax);
    let tail = somm(&r, rho, atom.dx, atom.density_points) - inside;

    // Value and slope at the sphere fix the cap.
    let at = |i: usize| rho[i - 1] / r[i - 1] / r[i - 1];
    let akap1 = at(imax);
    let akap2 = (at(imax + 1) - at(imax - 1)) / 2.0 / atom.dx / r[imax - 1];
    let aksi = 1.0 + 1.5 * atom.rmt * atom.rmt;
    let afak = -atom.rmt * akap2 / akap1 * aksi / (aksi - 1.0);
    let mut ar = afak * (1.0 - (-afak).exp());
    let mut it = 0;
    loop {
        it += 1;
        let ar1 = afak * (1.0 - (-ar).exp());
        if (ar - ar1).abs() < f64::from(1.0e-5f32) {
            break;
        }
        if it > 1000 || !ar1.is_finite() {
            return Err(Error::Invalid(format!(
                "atom {}: the logarithmic derivative of the density at the sphere cannot be matched",
                atom.name
            )));
        }
        ar = ar1;
    }
    let eps = (aksi - 1.0) / (ar.exp() - aksi);
    let akap = [ar / atom.rmt, akap1 * (eps * ar.exp() + 1.0), eps];
    let _ = writeln!(
        report,
        " density_cutoff, atom {} = {:.15E}\n {}\n   Kappe: a,b,eps:  {:10.5}{:10.5}{:10.5}",
        atom.name, akap1, atom.name, akap[0], akap[1], akap[2]
    );

    let rmt = r[imax - 1];
    Ok(in_parallel(waves.used, |ik| {
        let akk = wave_length(&input.cell, waves.vectors[ik]);
        if akk < 1e-6 {
            return tail + cap(akk, akap, rmt);
        }
        // Beyond the sphere the density is taken as exponential between mesh points.
        let mut rr1 = rmt;
        let mut g1 = (rho[imax - 1] / rr1 / rr1).ln();
        let mut hint = 0.0;
        for ir in imax + 1..=atom.density_points {
            let rr2 = r[ir - 1];
            let g2 = (rho[ir - 1] / rr2 / rr2).ln();
            let ac = -(g2 - g1) / (rr2 - rr1);
            let bc = (((g1 + g2) + ac * (rr1 + rr2)) * 0.5).exp();
            let akn = ac * ac + akk * akk;
            let primitive = |rr: f64| {
                let akr = akk * rr;
                let ak1 = -rr * (-ac * rr).exp() / akn;
                let ak2 = -(-ac * rr).exp() / (akn * akn);
                (
                    ak1 * (ac * akr.sin() + akk * akr.cos()),
                    ak2 * ((ac * ac - akk * akk) * akr.sin() + 2.0 * ac * akk * akr.cos()),
                )
            };
            let (a2, b2) = primitive(rr2);
            let (a1, b1) = primitive(rr1);
            let mut h1 = a2;
            h1 += b2;
            h1 -= a1;
            h1 -= b1;
            h1 *= bc;
            hint += h1;
            rr1 = rr2;
            g1 = g2;
        }
        hint += cap(akk, akap, rmt);
        hint / akk
    }))
}

/// `rhoatthesame`: two atoms have the same free-atom density.
fn same_density(a: &Atom, b: &Atom) -> bool {
    let n = a.density_points.min(b.density_points);
    a.density[..n]
        .iter()
        .zip(&b.density[..n])
        .all(|(x, y)| (x - y).abs() <= 1e-10)
}

/// `setn`: Fourier coefficients of the function that is 1 between the spheres and 0 inside.
fn step_function(input: &Input, waves: &Waves) -> Vec<Complex64> {
    let cell = &input.cell;
    let pi2 = 2.0 * (-1f64).acos();
    let volumes: Vec<f64> = input
        .atoms
        .iter()
        .map(|a| 2.0 * pi2 / 3.0 * (a.rmt * a.rmt * a.rmt))
        .collect();
    let mut u0 = cell.volume;
    for (a, v) in input.atoms.iter().zip(&volumes) {
        u0 -= v * a.multiplicity as f64;
    }
    let mut out = vec![Complex64::new(u0, 0.0)];
    out.extend(in_parallel(waves.used.saturating_sub(1), |n| {
        let k = waves.vectors[n + 1];
        let s = wave_length(cell, k);
        let sk = k.map(|x| f64::from(x) * pi2);
        let mut uu = Complex64::new(0.0, 0.0);
        for (atom, v) in input.atoms.iter().zip(&volumes) {
            let q = s * atom.rmt;
            let bess = (q * q.cos() - q.sin()) / (q * q * q) * v;
            let mut phase = Complex64::new(0.0, 0.0);
            for p in &input.positions[atom.first..atom.first + atom.multiplicity] {
                let arg = p[0] * sk[0] + p[1] * sk[1] + p[2] * sk[2];
                phase.re += arg.cos();
                if !input.inversion {
                    phase.im += -arg.sin();
                }
            }
            uu.re += bess * phase.re;
            if !input.inversion {
                uu.im += bess * phase.im;
            }
        }
        Complex64::new(uu.re * 3.0, uu.im * 3.0)
    }));
    out
}

/// Compensated sum of products as `ddotK`, including its final correction.
fn compensated_dot(pairs: impl Iterator<Item = (f64, f64)>) -> f64 {
    let (mut c, mut sum) = (0.0, 0.0);
    for (a, b) in pairs {
        let y = a * b - c;
        let t = sum + y;
        c = (t - sum) - y;
        sum = t;
    }
    sum - c * 0.5
}

/// `ROTDEF`: every equivalent atom must be the image of the first one of its kind under one of
/// the symmetry operations, possibly with a centring translation.
fn check_equivalent_atoms(input: &Input) -> Result<()> {
    const TOLER: f64 = 1e-7;
    let lattice = input.cell.lattice.as_str();
    let (face, body) = (lattice.starts_with('F'), lattice.starts_with('B'));
    let small = |x: &[f64; 3]| x.iter().fold(0.0f64, |m, v| m.max(v.abs())) < 1.5 * TOLER;
    let shift = |x: &mut [f64; 3], axes: &[usize]| {
        for &a in axes {
            x[a] = (x[a] + 0.5 + TOLER) % 1.0 - TOLER;
        }
    };
    let undo = |x: &mut [f64; 3], axes: &[usize]| {
        for &a in axes {
            x[a] = (x[a] + 0.5) % 1.0;
        }
    };
    for (ia, atom) in input.atoms.iter().enumerate() {
        let first = input.positions[atom.first];
        for (m, p) in input.positions[atom.first..atom.first + atom.multiplicity]
            .iter()
            .enumerate()
        {
            let found = input.operations.iter().any(|op| {
                let mut x = [0.0; 3];
                for k in 0..3 {
                    for j in 0..3 {
                        x[j] += f64::from(op.rotation[k][j]) * first[k];
                    }
                }
                let mut x1 = [0, 1, 2].map(|j| ((x[j] + op.translation[j] - p[j]).abs() + TOLER) % 1.0 - TOLER);
                if small(&x1) {
                    return true;
                }
                if body {
                    shift(&mut x1, &[0, 1, 2]);
                    if small(&x1) {
                        return true;
                    }
                }
                for (applies, axes) in [
                    (face || lattice == "CXY", [0, 1]),
                    (face || lattice == "CXZ", [0, 2]),
                    (face || lattice == "CYZ", [1, 2]),
                ] {
                    if applies {
                        shift(&mut x1, &axes);
                        if small(&x1) {
                            return true;
                        }
                        undo(&mut x1, &axes);
                    }
                }
                false
            });
            if !found {
                return Err(Error::Invalid(format!(
                    "atom {} ({}): no symmetry operation takes its first position {first:?} to its position number {} {p:?}; the struct file needs the output of nn and symmetry",
                    ia + 1,
                    atom.name.trim(),
                    m + 1
                )));
            }
        }
    }
    Ok(())
}

/// Starting density of a crystal.
///
/// # Errors
/// For a smoothing mode other than 0, equivalent atoms that the symmetry operations do not connect,
/// an LM list that does not fit the site, or input for which the method breaks down.
pub fn run(input: &Input, mode: Mode) -> Result<Start> {
    if input.smoothing != 0 {
        return Err(Error::Invalid(format!(
            "smoothing mode {} of case.indstart is not available; only mode 0 is",
            input.smoothing
        )));
    }
    check_equivalent_atoms(input)?;
    let cell = &input.cell;
    let mut report = String::new();
    let _ = writeln!(
        report,
        "   SUBSTANCE                    = {}\n\n   LATTICE                      = {:<4}",
        input.title, cell.lattice
    );
    let _ = writeln!(
        report,
        "   LATTICE CONSTANTS ARE        = {:12.7}{:12.7}{:12.7}",
        cell.lengths[0], cell.lengths[1], cell.lengths[2]
    );
    let _ = writeln!(report, "   NUMBER OF ATOMS IN UNITCELL  = {:3}", input.atoms.len());

    let smallest = input.atoms.iter().map(|a| a.rmt).fold(f64::INFINITY, f64::min);
    let gmin = input.rkmax / smallest * 2.0;
    let _ = writeln!(
        report,
        "\nrmt(min)*kmax = {:10.5}\ngmin = {gmin:10.5}\ngmax = {:10.5}",
        input.rkmax, input.gmax
    );
    if gmin > input.gmax {
        let _ = writeln!(
            report,
            ":WARN  :  GMAX  .lt. GMIN; You should increase GMAX in case.in2"
        );
    }

    // How many cells around an atom can contribute.
    let dcut = input
        .atoms
        .iter()
        .map(|a| a.r(a.density_points - 1))
        .fold(-1.0, f64::max);
    let d = &cell.br2_dir;
    let column = |j: usize| [d[0][j], d[1][j], d[2][j]];
    let difference = |a: usize, b: usize| norm([0, 1, 2].map(|i| d[i][a] - d[i][b]));
    let (d11, d22, d33) = (norm(column(0)), norm(column(1)), norm(column(2)));
    let nint = |x: f64| x.round() as i32;
    let mut ncut = [nint(dcut / d11) + 1, nint(dcut / d22) + 1, nint(dcut / d33) + 1];
    let dmin1 = d11.min(d22).min(d33);
    let dmin2 = difference(1, 0).min(difference(2, 0)).min(difference(2, 1));
    if dmin2 < dmin1 {
        ncut = [nint(dcut / dmin2) + 1; 3];
    }
    let _ = writeln!(
        report,
        "\n\ncutoff distance for superposition:{dcut:10.3}\nunitcell range:{:5}{:5}{:5}",
        ncut[0], ncut[1], ncut[2]
    );

    let mut density = String::new();
    let mut charges = Vec::new();
    let mut nuclear: Vec<f64> = input.atoms.iter().map(|a| a.z).collect();
    if !mode.fft_only {
        density.push_str(&files::density_head(input));
        let mut luse = input.angular_order;
        for (ia, atom) in input.atoms.iter().enumerate() {
            let s = sphere(input, ia, &mut luse, ncut, mode, &mut report)?;
            density.push_str(&files::density_atom(ia + 1, &atom.lm, &s.clm));
            charges.push(s.charge);
            nuclear[ia] = s.z;
        }
    }

    let waves = generate(cell, &input.operations, input.gmax, (!mode.core).then_some(gmin))?;
    let fft = waves.largest.map(|k| fft_size((k + 1) * 2));
    let _ = writeln!(report, "\n{:10} PLANE WAVES GENERATED\n{:10} FOURIER COEFFICIENTS CALCULATED\n LARGEST COMPONENTS:{:4}{:4}{:4}\n MINIMUM FFT-mesh in LAPW0{:5}{:5}{:5}", waves.vectors.len(), waves.used, waves.largest[0], waves.largest[1], waves.largest[2], fft[0], fft[1], fft[2]);
    let in0_std = files::in0_std(&input.in0_first_line, fft);
    if mode.fft_only {
        return Ok(Start {
            density: None,
            in0_std,
            report,
            sphere_charges: charges,
            interstitial_charge: None,
            normalisation: None,
            fft,
            waves,
        });
    }

    // Transform of each distinct atomic density, then the structure factors (`rgen`).
    let mut transforms: Vec<Vec<f64>> = Vec::new();
    let mut which = Vec::with_capacity(input.atoms.len());
    for (ia, atom) in input.atoms.iter().enumerate() {
        match (0..ia).find(|&i| same_density(&input.atoms[i], atom)) {
            Some(i) => which.push(which[i]),
            None => {
                which.push(transforms.len());
                transforms.push(atom_transform(input, atom, &waves, &mut report)?);
            }
        }
    }
    let tpi = 2.0 * (-1f64).acos();
    let mut rhok: Vec<Complex64> = (0..waves.used)
        .map(|ik| {
            let k = waves.vectors[ik].map(f64::from);
            let mut total = Complex64::new(0.0, 0.0);
            for (atom, &id) in input.atoms.iter().zip(&which) {
                let mut ch2 = Complex64::new(0.0, 0.0);
                for p in &input.positions[atom.first..atom.first + atom.multiplicity] {
                    let tk = (k[0] * p[0] + k[1] * p[1] + k[2] * p[2]) * tpi;
                    ch2.re += tk.cos();
                    ch2.im += -tk.sin();
                }
                let c = transforms[id][ik];
                total.re += ch2.re * c - ch2.im * 0.0;
                total.im += ch2.re * 0.0 + ch2.im * c;
            }
            let nst = star(waves.vectors[ik], &input.operations).len() as f64;
            Complex64::new(total.re * nst / cell.volume, total.im * nst / cell.volume)
        })
        .collect();

    let step = step_function(input, &waves);
    let qpw = if input.inversion {
        compensated_dot(step.iter().zip(&rhok).map(|(a, b)| (a.re, b.re)))
    } else {
        compensated_dot(step.iter().zip(&rhok).flat_map(|(a, b)| [(a.re, b.re), (a.im, b.im)]))
    };
    let _ = writeln!(report, ": NT   : INTERSTITIAL CHARGE = {qpw:12.6}");

    // Scale the plane waves so that the cell is neutral (`normal`).
    let (mut z, mut q) = (0.0, qpw);
    for ((atom, zz), qel) in input.atoms.iter().zip(&nuclear).zip(&charges) {
        z += zz * atom.multiplicity as f64;
        q += qel * atom.multiplicity as f64;
    }
    let qfix = (qpw + z - q) / qpw;
    let _ = writeln!(report, "\n:NEC01: NUCLEAR AND ELECTRONIC CHARGE {z:12.5}{q:12.5}");
    let mut normalisation = None;
    if (1.0 - qfix).abs() >= 1e-12 {
        let _ = writeln!(report, " Normalization of interstitial by {qfix}");
        for c in &mut rhok {
            *c = Complex64::new(c.re * qfix, c.im * qfix);
        }
        normalisation = Some(qfix);
    }
    density.push_str(&files::density_waves(&waves.vectors, &rhok));
    Ok(Start {
        density: Some(density),
        in0_std,
        report,
        sphere_charges: charges,
        interstitial_charge: Some(qpw),
        normalisation,
        fft,
        waves,
    })
}
