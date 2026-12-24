//! Output of `lstart`: report, atomic densities and potentials, and templates of the SCF input files.

use crate::configuration::Configuration;
use crate::free_atom::{
    FreeAtom, Nucleus, Spins, EIGENVALUE_TOLERANCE, ENERGY_TOLERANCE, FUNCTION_TOLERANCE, MAX_CORRECTIONS, MAX_STEPS,
};
use std::fmt::Write as _;
use wien2k_core::fortran::{exponential, fixed_or_stars, fixed_times_ten, int_or_stars, list_real, scientific};
use wien2k_core::radial_file::{atom_section, format_values};
use wien2k_crystal::Site;
use wien2k_density_functional::Functional;

/// How core and valence states are separated.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CoreCriterion {
    /// Core states lie below this energy in Ry.
    Energy(f64),
    /// Core states have more than this fraction of their charge inside the sphere.
    Localization(f64),
}

impl CoreCriterion {
    /// WIEN2k's convention: a value above 0.9 is a fraction of the charge, others are energies.
    ///
    /// # Errors
    /// If the value is outside -12 to -1 Ry and 0.9 to 1.
    pub fn from_number(v: f64) -> wien2k_core::Result<Self> {
        if (-12.0..=-1.0).contains(&v) {
            Ok(Self::Energy(v))
        } else if v > 0.9 && v <= 1.0001 {
            Ok(Self::Localization(v))
        } else {
            Err(wien2k_core::Error::Invalid(format!(
                "core separation {v} is neither an energy from -12 to -1 Ry nor a localization from 0.9 to 1"
            )))
        }
    }

    fn energy(self) -> f64 {
        match self {
            Self::Energy(e) => e,
            Self::Localization(_) => -1.0,
        }
    }

    fn localization(self) -> f64 {
        match self {
            Self::Energy(_) => 0.0,
            Self::Localization(f) => f,
        }
    }
}

/// A calculated atom.
pub struct Solved<'a> {
    /// Atom in the crystal.
    pub site: &'a Site,
    /// Its input.
    pub configuration: &'a Configuration,
    /// The result.
    pub atom: FreeAtom,
}

/// Classification of the shells of one atom.
struct Shells {
    core: Vec<bool>,
    /// Fraction of the charge in the sphere.
    localization: Vec<f64>,
    /// All core electrons, and those inside the sphere.
    core_charge: [f64; 2],
}

/// First letters of the title: the name of the atom.
fn name(c: &Configuration, width: usize) -> &str {
    c.title.get(..width).unwrap_or("")
}

fn classify(s: &Solved<'_>, criterion: CoreCriterion) -> Shells {
    let shells = &s.atom.shells;
    let mut core: Vec<bool> = shells.iter().map(|x| x.energy[0] * 2.0 < criterion.energy()).collect();
    let mut localization = Vec::new();
    for (i, x) in shells.iter().enumerate() {
        let electrons = x.electrons[0] + x.electrons[1];
        if electrons * criterion.localization() > x.charge_in_sphere - 1e-8 {
            core[i] = false;
            // Both shells of a spin-orbit pair are treated alike.
            let k = x.shell.kappa;
            if (-4..=-2).contains(&k) && i > 0 && shells[i - 1].shell.kappa == -k - 1 {
                core[i - 1] = false;
            }
        }
        localization.push(x.charge_in_sphere / electrons.max(1e-6));
    }
    let mut density = vec![0.0; s.atom.r.len()];
    for (x, _) in shells.iter().zip(&core).filter(|(_, c)| **c) {
        let [up, dn] = [0, 1].map(|spin| {
            let [p, q] = &x.functions[spin];
            let n = x.electrons[spin];
            move |i: usize| n * (p[i] * p[i] + q[i] * q[i])
        });
        for (i, d) in density.iter_mut().enumerate() {
            *d = *d + up(i) + dn(i);
        }
    }
    let core_charge = [
        s.atom.integrate(&density),
        s.atom.integrate(&density[..s.atom.sphere_points]),
    ];
    Shells {
        core,
        localization,
        core_charge,
    }
}

/// Linearization energies of one atom, and what remains as core after semicore states are made valence.
struct Template {
    lines: Vec<String>,
    core: Vec<bool>,
    core_shift: f64,
    valence_electrons: f64,
    /// Message for the user.
    note: &'static str,
}

/// Choose linearization energies and local orbitals (`write1.f`).
fn template(s: &Solved<'_>, core: &[bool], criterion: CoreCriterion, atoms: usize, hdlo: bool) -> Template {
    const SEMICORE: f64 = -3.0;
    const VALENCE: f64 = 0.3;
    let (z, rmt) = (s.site.z, s.site.rmt);
    let shallow = match z {
        z if z < 2.1 && atoms == 1 => -1.3,
        z if z < 54.1 => -1.0,
        _ => -0.9,
    };
    let mult = s.site.positions.len() as f64;
    let shells = &s.atom.shells;
    let mut t = Template {
        lines: Vec::new(),
        core: core.to_vec(),
        core_shift: 0.0,
        valence_electrons: 0.0,
        note: "",
    };
    let line = |l: i32, e: f64, de: f64, mode: &str, kind: u8| {
        format!("{l:2}{}{de:11.4} {mode} {kind}\n", fixed_or_stars(e, 8, 2))
    };
    let electrons = |i: usize| (shells[i].electrons[0] + shells[i].electrons[1]) * mult;
    // Whether an energy parameter for l is still to be written.
    let mut open = [true; 4];
    for i in 0..shells.len() {
        let kappa = shells[i].shell.kappa;
        let l = shells[i].shell.l();
        let e = shells[i].energy[0] * 2.0;
        let channel = usize::try_from(l).ok().filter(|&l| l < 4);
        let upper = kappa < 0; // j = l + 1/2, the last shell of a pair
        let is_open = channel.is_some_and(|l| open[l]);
        if t.core[i] {
            // Stays core.
        } else if e < SEMICORE {
            t.valence_electrons += electrons(i);
            if let Some(l) = channel.filter(|_| upper) {
                if (1..=2).contains(&l) && i > 0 && t.core[i - 1] {
                    t.core[i - 1] = false;
                    t.valence_electrons += electrons(i - 1);
                }
                let partner_is_core = |j: Option<usize>| {
                    j.and_then(|j| shells.get(j))
                        .is_some_and(|x| x.shell.kappa == 3 && x.energy[0] * 2.0 < criterion.energy())
                };
                let by_energy = criterion.energy() != -1.0;
                if l == 3 && by_energy && (partner_is_core(i.checked_sub(1)) || partner_is_core(Some(i + 1))) {
                    t.core[i] = true;
                    t.valence_electrons -= electrons(i);
                    continue;
                }
                open[l] = false;
                t.lines.push(line(l as i32, VALENCE, 0.0, "CONT", 1));
                t.lines.push(line(l as i32, e + VALENCE, 0.0001, "STOP", 1));
            }
        } else if e < shallow {
            t.valence_electrons += electrons(i);
            if let Some(l) = channel.filter(|_| upper && is_open) {
                open[l] = false;
                let lower = line(l as i32, e + VALENCE, 0.001, "CONT", 1);
                let usual = line(l as i32, VALENCE, 0.0, "CONT", 1);
                if l == 0 && (z - 6.0).abs() < 1e-4 && rmt < 1.11 {
                    // A small carbon sphere has no room for a 2s local orbital.
                    t.note = " INFO: small C sphere detected. 2s-LO removed from case.in1\n";
                    t.lines.push(lower);
                } else if l == 3 {
                    t.lines.extend([lower, usual]);
                } else {
                    t.lines.extend([usual, lower]);
                }
            }
        } else {
            t.valence_electrons += electrons(i);
            if let Some(l) = channel.filter(|_| is_open) {
                // Unlike the others, s stays open: a second valence s shell gets its own line.
                if l > 0 {
                    open[l] = false;
                }
                t.lines
                    .push(line(l as i32, VALENCE, if l >= 2 { 0.001 } else { 0.0 }, "CONT", 1));
                let large_sphere =
                    (z < 2.1 && rmt > 1.5) || (z < 1.1 && rmt > 0.9) || (z < 14.1 && z > 13.9 && rmt > 2.0);
                if hdlo && (l > 0 || large_sphere) {
                    t.lines.push(line(l as i32, VALENCE, 0.0, "CONT", 2));
                }
            }
        }
        // A shallow core state: put the valence energy above it and shift the potential in lcore.
        if t.core[i] && e > -2.0 {
            if let Some(l) = channel.filter(|&l| open[l]) {
                t.core_shift = 1.0;
                if l > 0 {
                    open[l] = false;
                }
                t.lines.push(line(l as i32, 1.0 + VALENCE, 0.0, "CONT", 1));
            }
        }
    }
    t
}

/// What to calculate and write besides the standard files.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Settings {
    /// Functional.
    pub functional: Functional,
    /// Separation of core and valence.
    pub criterion: CoreCriterion,
    /// Kinetic energy densities.
    pub kinetic: bool,
    /// High-derivative local orbitals in the `in1` template.
    pub hdlo: bool,
}

/// All output files as pairs of extension and contents, and a summary for the terminal.
pub struct Output {
    /// Extension and contents of each file.
    pub files: Vec<(&'static str, String)>,
    /// Orbital energies and warnings.
    pub summary: String,
}

/// Write everything for the atoms of a crystal. `inst` is the name of the configuration file.
pub fn output(solved: &[Solved<'_>], settings: &Settings, inst: &str) -> Output {
    let mut o = Files::new(solved.len());
    let mut valence = 0.0;
    let mut previous_z = 0.0;
    for (i, s) in solved.iter().enumerate() {
        let shells = classify(s, settings.criterion);
        let is_new = s.site.z != previous_z;
        previous_z = s.site.z;
        o.report(s, settings, &shells, is_new);
        o.functions(i + 1, s, settings, inst);
        let t = template(s, &shells.core, settings.criterion, solved.len(), settings.hdlo);
        valence += t.valence_electrons;
        o.summary.push_str(t.note);
        o.templates(i + 1, s, &t);
    }
    o.finish(settings, valence)
}

#[derive(Default)]
struct Files {
    outputst: String,
    summary: String,
    potentials: [String; 2],
    scaled_potentials: [String; 2],
    densities: [String; 3],
    kinetic: [String; 3],
    sigma: String,
    rsigma: String,
    in1: String,
    inc: String,
    inq: String,
}

fn sum(d: &Spins) -> Vec<f64> {
    d[0].iter().zip(&d[1]).map(|(a, b)| a + b).collect()
}

impl Files {
    fn new(atoms: usize) -> Self {
        let head = "     TOTAL SPHERICAL POTENTIAL IN MT SPHERES\n     NORM  OF V(0,0) = V(0,0)*R/SQRT(4.*PI)\n\n";
        Self {
            potentials: [head.into(), head.into()],
            in1: "WFFIL  EF= 0.50000       (WFFIL, WFPRI, ENFIL, SUPWF)\n  7.00     10   4   ELPA pxq BL 64 (R-MT*K-MAX,MAX L IN WF,V-NMT,LIB)\n".into(),
            inq: format!("-9.0   3.0           Emin  Emax\n{atoms:4}                 number of atoms\n"),
            ..Default::default()
        }
    }

    /// The report `case.outputst` and the summary.
    fn report(&mut self, s: &Solved<'_>, settings: &Settings, shells: &Shells, is_new: bool) {
        let (w, a, c) = (&mut self.outputst, &s.atom, s.configuration);
        let nucleus = Nucleus {
            z: s.site.z,
            r0: s.site.r0,
            rmt: s.site.rmt,
            points: s.site.mesh_points,
        };
        let title = format!("\n{:20}{}RHFS\n\n", "", c.title);
        if let Some(warning) = mesh_warning(&nucleus, s.site.index) {
            w.push_str(&warning);
            self.summary.push_str(&warning);
        }
        let _ = write!(
            w,
            "\n\n\n\n{:20}{}RHFS\n\n     NUMBER OF ITERATIONS{MAX_STEPS:4}\n\n     PRECISION OF ENERGIES{}\n\n{:18}WAVEFUNCTION{}\n\n{:18}POTENTIAL{}\n\n",
            "",
            c.title,
            scientific(ENERGY_TOLERANCE, 9, 2),
            "",
            scientific(FUNCTION_TOLERANCE, 9, 2),
            "",
            scientific(FUNCTION_TOLERANCE, 9, 2),
        );
        let _ = write!(
            w,
            " INTEGRATION WITH {} POINTS STARTING AT{}/{} AND INCREMENT {}\n\n     ORBITAL      OCCUPATION     TRIAL ENERGIES\n\n",
            int_or_stars(a.planned_points as i64, 3),
            fixed_or_stars(nucleus.r0 * nucleus.z, 7, 4),
            int_or_stars((nucleus.z + 1e-7) as i64, 2),
            fixed_or_stars(a.dx, 7, 4),
        );
        for x in &c.shells {
            for (electrons, flag) in x.electrons.iter().zip(x.flag) {
                let _ = writeln!(
                    w,
                    "       {}{electrons:16.3}{}     {}",
                    x.shell,
                    scientific(x.shell.start_energy(nucleus.z), 23, 7),
                    flag
                );
            }
        }
        if (c.electrons() + 1e-9).floor() != (nucleus.z + 1e-7).floor() {
            let text = format!(
                " NUMBER OF ELECTRONS NE IZ {}{:12}\n",
                list_real(c.electrons()),
                (nucleus.z + 1e-7) as i64
            );
            w.push_str(&text);
            self.summary.push_str(&text);
        }
        let _ = write!(
            w,
            "\n\n A RELATIVE ENERGY PRESSION OF{}\n IS USED IN {MAX_CORRECTIONS:3} ATTEMPTS\n\n IEX={:3}     ICUT=  1     IPRAT={:3}\n\n",
            scientific(EIGENVALUE_TOLERANCE, 9, 2),
            settings.functional.index(),
            i32::from(c.mixing.is_some()),
        );
        match c.mixing {
            // The original prints the mixing factor when Pratt's scheme is used, and its name when not.
            Some(f) => {
                let _ = write!(w, "\n  DCOP={}\n\n", scientific(f, 14, 7));
            }
            None => w.push_str("\n  THE PRATT SCHEME IS USED\n\n"),
        }
        if !a.reaches_limit {
            let n = a.planned_points;
            let _ = writeln!(w, "{:12}{n:12}", n + 1);
            w.push_str("  NOTE: For good atomic total energies you should change the radial mesh (reduce NRAD or increase R0), or increase PARAMETERS NPT and NPT00 (ignore this message, if you only need starting densities for scf)\n");
        }
        let _ = write!(
            w,
            "{:12}  RADIAL MESH POINTS REACH UP TO{}  A.U.\n\n",
            a.r.len(),
            list_real(a.r[a.r.len() - 1])
        );

        w.push_str(&title);
        if let Some((radius, charge)) = c.watson {
            let _ = write!(
                w,
                " Watson radius={}\n Watson charge={}\n\n",
                list_real(radius),
                list_real(charge)
            );
        }
        w.push_str(" ITER    DVMAX          R              VN-1             VN          DEMAX      DPMAX         PN-1             PN\n");
        for (i, step) in a.steps.iter().enumerate() {
            let e = |v: f64| scientific(v, 16, 6);
            let _ = writeln!(
                w,
                "{:5}{}{}{}{}{}{}{}{}",
                i + 1,
                scientific(step.potential_change, 11, 2),
                e(step.at[0]),
                e(step.at[1]),
                e(step.at[2]),
                scientific(step.energy_change, 11, 2),
                scientific(step.function_change, 11, 2),
                e(step.function[0]),
                e(step.function[1]),
            );
            for (x, [up, dn]) in a.shells.iter().zip(&step.energies) {
                // Ry, printed from a fifth of the energy through a scale factor of ten.
                let _ = writeln!(
                    w,
                    "{:3}{}{}{}",
                    x.shell.n,
                    x.shell.symbol(),
                    fixed_times_ten(up / 5.0, 15, 5),
                    fixed_times_ten(dn / 5.0, 15, 5)
                );
            }
            w.push('\n');
            if i + 1 < a.steps.len() || !a.converged {
                let _ = writeln!(w, "{:12}{MAX_STEPS:12}", i + 2);
            }
        }
        if !a.converged {
            let _ = writeln!(w, " NUMBER OF ITERATIONS GREATER THAN{MAX_STEPS:4}");
        }

        w.push_str(&title);
        let last = a.sphere_points - 1;
        for spin in 0..2 {
            let v = a.potential[spin][last];
            let _ = writeln!(
                w,
                " FOR SPIN{:3}   R-MT={}   R*V={}  V={}",
                spin + 1,
                fixed_or_stars(a.r[last], 10, 5),
                fixed_or_stars(v * a.r[last] * 2.0, 10, 5),
                fixed_or_stars(v * 2.0, 10, 5)
            );
        }
        w.push('\n');
        for (density, what, total, inside) in [
            (&a.density, "FOR SPIN ", " :               ", "  INSIDE SPHERE: "),
            (
                &a.plot_density,
                "in sigma FOR SPIN ",
                " :              ",
                " INSIDE SPHERE: ",
            ),
        ] {
            for (spin, d) in density.iter().enumerate() {
                let q = [a.integrate(d), a.integrate(&d[..a.sphere_points])];
                let _ = writeln!(w, " TOTAL CHARGE {what}{:12}{total}{}", spin + 1, list_real(q[0]));
                let _ = writeln!(w, " TOTAL CHARGE {what}{:12}{inside}{}", spin + 1, list_real(q[1]));
            }
        }

        let mut table = String::from("\n          E-up(Ry)      E-dn(Ry)   Occupancy   q/sphere  core-state\n");
        for (i, x) in a.shells.iter().enumerate() {
            let _ = writeln!(
                table,
                "{:3}{}{}{}{:6.2}{:6.2}{:10.4}{:>3}",
                x.shell.n,
                x.shell.symbol(),
                fixed_or_stars(x.energy[0] * 2.0, 14, 6),
                fixed_or_stars(x.energy[1] * 2.0, 14, 6),
                x.electrons[0],
                x.electrons[1],
                shells.localization[i],
                if shells.core[i] { 'T' } else { 'F' }
            );
        }
        w.push_str(&table);
        if is_new {
            let _ = write!(
                self.summary,
                "\nAtomic configuration for atom: {:5.5} Z= {:6.2}{table}",
                s.site.name, nucleus.z
            );
        }
        let [charge, inside] = shells.core_charge;
        let leak = charge - inside;
        let _ = write!(
            w,
            "\n TOTAL CORE-CHARGE:                {charge:12.6}\n TOTAL CORE-CHARGE INSIDE SPHERE:  {inside:12.6}\n TOTAL CORE-CHARGE OUTSIDE SPHERE: {leak:12.6}\n"
        );
        if leak > 0.01 {
            let _ = write!(
                w,
                "\nWARNING:{leak:8.3} {} CORE electrons leak out of MT-sphere !!!!\n touch .lcore and run scf-cycle with core density superposition\n Or: rerun lstart with lower E-core separation energy (or increase sphere size)\n",
                name(c, 4)
            );
            let shallow = a.shells.iter().zip(&shells.core).filter(|(x, core)| {
                let e = x.energy[0] * 2.0;
                **core && e > -11.0 && e < settings.criterion.energy()
            });
            let line = |start: &str, x: &crate::free_atom::AtomicShell| {
                format!(
                    "{start}ORBITAL:{:3}{}{:10.3}{:10.3}\n",
                    x.shell.n,
                    x.shell.symbol(),
                    x.energy[0] * 2.0,
                    x.energy[1] * 2.0
                )
            };
            if is_new {
                let _ = write!(
                    self.summary,
                    "\n:WARNING:{leak:10.3}  {} CORE electrons leak out of MT-sphere !!!!\n:WARNING: touch .lcore and run scf-cycle with core density superposition\n:WARNING: Or: rerun lstart with lower E-core separation energy \n",
                    name(c, 4)
                );
                for (x, _) in shallow {
                    w.push_str(&line(&format!(":WARNING: {}  ", name(c, 2)), x));
                    self.summary.push_str(&line(":WARNING:     ", x));
                }
            }
        }

        let e = &a.energies;
        let f = |v: f64| scientific(v * 2.0, 14, 7);
        let _ = writeln!(
            w,
            "\n TOTAL ENERGY (RYD):{:24.6}\n     SUM OF EI:{}     NUC:{}     COUL:{}\n     V-XC SPIN 1:{}     E-XC SPIN 1:{}\n     V-XC SPIN 2:{}     E-XC SPIN 2:{}",
            e.total * 2.0,
            f(e.orbitals),
            f(e.nucleus),
            f(e.coulomb),
            f(e.xc_potential[0]),
            f(e.xc[0]),
            f(e.xc_potential[1]),
            f(e.xc[1])
        );
        if a.shells.len() > 1 {
            let _ = write!(w, "{title}\n{:47}ORTHOGONALITY INTEGRALS\n\n", "");
            for (i, x) in a.shells.iter().enumerate() {
                for spin in 0..2 {
                    for y in a.shells[..i].iter().filter(|y| y.shell.kappa == x.shell.kappa) {
                        let _ = writeln!(
                            w,
                            "{:34}{}{:3}{}{:19.7}",
                            "",
                            x.shell,
                            y.shell.n,
                            y.shell.symbol(),
                            a.overlap(x, y, spin)
                        );
                    }
                }
            }
        }
    }

    /// Densities and potentials on the radial mesh.
    fn functions(&mut self, atom: usize, s: &Solved<'_>, settings: &Settings, inst: &str) {
        let (a, z) = (&s.atom, s.site.z);
        let caption = "RLM(R) FOR L=";
        let density = |file: &mut String, d: &[f64]| file.push_str(&atom_section(atom, z, caption, d));
        for spin in 0..2 {
            density(&mut self.densities[spin], &a.density[spin]);
        }
        density(&mut self.densities[2], &sum(&a.density));
        if settings.kinetic {
            // In Ry; the last points are not reliable.
            let mut t = a.kinetic.clone();
            let cut = a.r.len() - 6;
            t.iter_mut().for_each(|t| t[cut..].fill(0.0));
            let double = |t: &[f64]| -> Vec<f64> { t.iter().map(|t| t * 2.0).collect() };
            for spin in 0..2 {
                density(&mut self.kinetic[spin], &double(&t[spin]));
            }
            density(&mut self.kinetic[2], &double(&sum(&t)));
        }
        for spin in 0..2 {
            let rv: Vec<f64> = a.potential[spin].iter().zip(&a.r).map(|(v, r)| v * r * 2.0).collect();
            let r2v: Vec<f64> = rv.iter().zip(&a.r).map(|(v, r)| v * r).collect();
            self.scaled_potentials[spin].push_str(&atom_section(atom, z, "V(R)*R*R FOR L=", &r2v));
            let _ = write!(
                self.potentials[spin],
                "   ATOMNUMBER ={atom:3}     RADIAL MESH POINTS: \n   NUMBER OF LM  1\n\n\n   VLM(R) FOR L  0   M= 0\n\n{}\n\n\n\n\n\n",
                format_values(&rv[..a.sphere_points])
            );
        }

        let plot = sum(&a.plot_density);
        let _ = writeln!(
            self.sigma,
            "{inst:80}\n{:4}{}{}",
            a.r.len(),
            exponential(a.r[0], 12, 6, 'E'),
            exponential(a.dx, 12, 6, 'E')
        );
        for row in plot.chunks(5) {
            let row: String = row.iter().map(|v| exponential(*v, 16, 9, 'D')).collect();
            let _ = writeln!(self.sigma, "{row}");
        }
        let _ = write!(self.rsigma, "\n{:20}{}RHFS\n\n", "", s.configuration.title);
        for (r, d) in a.r.iter().zip(&plot) {
            let _ = writeln!(
                self.rsigma,
                "{}{}{}",
                list_real(*r),
                list_real(*d),
                list_real(d / (r * r))
            );
        }
    }

    /// Input templates of one atom.
    fn templates(&mut self, atom: usize, s: &Solved<'_>, t: &Template) {
        let _ = write!(
            self.in1,
            "  0.30{:5}  0      (GLOBAL E-PARAMETER WITH n OTHER CHOICES, global APW/LAPW)\n{}",
            t.lines.len(),
            t.lines.concat()
        );
        let core: Vec<_> = s
            .atom
            .shells
            .iter()
            .zip(&t.core)
            .filter(|(_, c)| **c)
            .map(|(x, _)| x.shell)
            .collect();
        // Without core states, one empty state keeps lcore running.
        let (count, shift) = if core.is_empty() {
            (1, 0.0)
        } else {
            (core.len(), t.core_shift)
        };
        let _ = writeln!(
            self.inc,
            "{count:2}{shift:5.2}  0  NUMBER OF ORBITALS (EXCLUDING SPIN), SHIFT, IPRINT"
        );
        let mut line = |x: crate::dirac::Shell, n: i32| {
            let _ = writeln!(self.inc, "{},{:2},{n}               ( N,KAPPA,OCCUP)", x.n, x.kappa);
        };
        core.iter().for_each(|x| line(*x, x.capacity()));
        if core.is_empty() {
            line(s.atom.shells[0].shell, 0);
        }

        let z = s.site.z;
        let l_values = if z < 20.1 {
            "2   0  1             nL, l-values"
        } else if z < 56.1 || (70.1..88.1).contains(&z) {
            "3   0  1  2          nL, l-values"
        } else {
            "4   0  1  2  3       nL, l-values"
        };
        let _ = writeln!(
            self.inq,
            "{atom:4}  -2  0  0       iatom,qsplit,symmetrize,locrot\n{l_values}"
        );
    }

    fn finish(mut self, settings: &Settings, valence: f64) -> Output {
        let bottom = match settings.criterion {
            CoreCriterion::Energy(e) if e != -1.0 => e - 3.0,
            _ => -11.0,
        };
        let bands = (valence * 2.0 + 5.0) as i64;
        let _ = writeln!(
            self.in1,
            "K-VECTORS FROM UNIT:4  {bottom:5.1}       1.5 {bands:5}   emin / de (emax=Ef+de) / nband"
        );
        self.inc.push_str(" 0\n");
        let in2 = format!(
            "TOT             (TOT,FOR,STR,STRF,QTL,EFG,FERMI)\n{:8.1}{valence:8.1}   0.50 0.05  1   EMIN, NE, ESEPERMIN, ESEPER0, iqtlsave\nTETRA    0.000      (GAUSS,ROOT,TEMP,TETRA,ALL      eval)\n",
            bottom - 3.0
        );
        let in0 = match settings.functional {
            Functional::Pbe => "TOT  XC_PBE     (XC_LDA,XC_PBESOL,XC_WC,XC_MBJ,XC_SCAN)",
            Functional::Wc => "TOT  XC_WC      (XC_LDA,XC_PBESOL,XC_PBE,XC_MBJ,XC_SCAN)",
            Functional::PbeSol => "TOT  XC_PBESOL  (XC_LDA,XC_PBE,XC_WC,XC_MBJ,XC_SCAN)",
            Functional::Lda => "TOT  XC_LDA     (XC_PBE,XC_PBESOL,XC_WC,XC_MBJ,XC_SCAN)",
        };
        let inm = "MSR1   0.0   YES  (BROYD/PRATT, BG charge (-1 for core hole), norm)
0.20            mixing FACTOR for BROYD/PRATT scheme
1.00  1.00      PW and CLM-scaling factors
9999  8        idum, HISTORY
#STIFFER         # or  STIFF   uncomment for difficult problems
#FIX             # sets SLAMBDA=1 for difficult problems 
#TOLE   1.2      # tolerance for LMbak
#TOLR   2.0      # tolerance for BakTr
";
        let restart = "PRATT  0.0   YES   (BROYD/PRATT, BG charge (-1 for core hole), norm)\n0.10      FACTOR\n";
        let [vsp, vspdn] = self.potentials;
        let [potup, potdn] = self.scaled_potentials;
        let [rspup, rspdn, rsp] = self.densities;
        let mut files = vec![
            ("outputst", self.outputst),
            ("vsp_st", vsp),
            ("vspdn_st", vspdn),
            ("potup", potup),
            ("potdn", potdn),
            ("rspup", rspup),
            ("rspdn", rspdn),
            ("rsp", rsp),
            ("sigma", self.sigma),
            ("rsigma", self.rsigma),
            ("in0_st", format!("{in0}\nNR2V\n")),
            ("in1_st", self.in1),
            ("in2_ls", in2),
            ("inc_st", self.inc),
            ("inm_st", inm.into()),
            ("inm_restart_st", restart.into()),
            ("inq_st", self.inq),
        ];
        if settings.kinetic {
            let [up, dn, both] = self.kinetic;
            files.extend([("tspup", up), ("tspdn", dn), ("tsp", both)]);
        }
        Output {
            files,
            summary: self.summary,
        }
    }
}

/// The first mesh point must be small enough for the charge of the nucleus.
fn mesh_warning(nucleus: &Nucleus, index: i32) -> Option<String> {
    let limits: [(f64, f32, &str); 4] = [
        (f64::NEG_INFINITY, 0.00011, "0.0001"),
        (18.0, 0.000051, "0.00005"),
        (36.0, 0.000011, "0.00001"),
        (71.0, 0.0000051, "0.000005"),
    ];
    let (_, _, advice) = limits
        .iter()
        .find(|(z, r0, _)| nucleus.z > *z && nucleus.r0 > f64::from(*r0))?;
    let (r0, z) = (fixed_or_stars(nucleus.r0, 8, 6), nucleus.z);
    Some(format!(
        "\nWARNING: R0={r0} for atom{index:5} Z={z:6.2} too big. Use {advice}\n\n"
    ))
}
