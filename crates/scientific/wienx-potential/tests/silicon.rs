//! Silicon: the Coulomb potential must be the one the original `lapw0` writes to `case.vcoul` for
//! the same density (`validation/golden/lapw0_si.vcoul`, from the reference build described in
//! `validation/compare_coulomb.py`, run on one thread with the option `R2V`), and exchange and
//! correlation in the sphere must be what that build prints at the end of `xcpot1`
//! (`validation/golden/lapw0_si.xc`, see `validation/compare_xc.py`). Between the spheres the
//! coefficients pass through a Fourier transform and agree to rounding (`lapw0_si.mesh`, what the
//! build prints after `xcpot3`; `lapw0_si.vsp` and `lapw0_si.vns`, the files of the same run).

use wienx_crystal::Structure;
use wienx_density_functional::Functional;
use wienx_potential::{coulomb, density, energy, files, mesh, potential, scf, step, xc, Request, Spins, System};

fn root(path: &str) -> String {
    let path = format!("{}/../../../validation/{path}", env!("CARGO_MANIFEST_DIR"));
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

#[test]
fn coulomb_potential_file_is_that_of_the_original() {
    let structure: Structure = root("reference/si/si.struct").parse().expect("struct file");
    let system = System::new(&structure).expect("structure");
    let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
    let rho = density::read(&root("golden/dstart_si.clmsum"), &points).expect("density");
    assert_eq!((rho.lm[0].len(), rho.vectors.len()), (6, 529));
    let settings = files::settings(&root("reference/si/si.in0"), &root("reference/si/si.inm")).expect("settings");
    assert_eq!((settings.ncon, settings.background), (9, 0.0));
    let v = coulomb(&system, &rho, settings).expect("coulomb");
    assert!(
        files::vcoul(&system, &rho, &v) == root("golden/lapw0_si.vcoul"),
        "vcoul differs from the original"
    );
    // Lines of case.scf0 of the original run:
    // :VKCOUL :  VK-COUL convergence: 0.108E-07
    // :VCOUL001 ATOMNUMBER=  1 Si      VCOUL-ZERO =  0.61034E-01
    assert!((v.convergence.unwrap() - 0.108e-7).abs() < 0.5e-10);
    assert!((v.at_surface[0] - 0.61034e-1).abs() < 0.5e-6);
    // The first star is the constant, which carries no potential; stars of the diamond lattice
    // have 1, 8, 6, 12, 24 ... members.
    assert_eq!(v.waves[0], wienx_math::Complex64::new(0.0, 0.0));
    assert_eq!(&v.star_sizes[..5], &[1, 8, 6, 12, 24]);
}

#[test]
fn result_does_not_depend_on_the_number_of_threads() {
    let structure: Structure = root("reference/si/si.struct").parse().expect("struct file");
    let system = System::new(&structure).expect("structure");
    let rho = density::read(&root("golden/dstart_si.clmsum"), &[system.atoms[0].points]).expect("density");
    let run = |threads: &str| {
        std::env::set_var("OMP_NUM_THREADS", threads);
        coulomb(&system, &rho, Default::default()).expect("coulomb")
    };
    let (one, many) = (run("1"), run("5"));
    std::env::remove_var("OMP_NUM_THREADS");
    assert!(one == many);
}

#[test]
fn exchange_correlation_in_the_sphere_is_that_of_the_original() {
    let structure: Structure = root("reference/si/si.struct").parse().expect("struct file");
    let system = System::new(&structure).expect("structure");
    let rho = density::read(&root("golden/dstart_si.clmsum"), &[system.atoms[0].points]).expect("density");
    let in0 = root("reference/si/si.in0");
    let functional = files::read_functional(&in0).expect("functional");
    let luse = files::read_luse(&in0).expect("order of the angular rule");
    assert_eq!((functional, luse), (Functional::Pbe, 13));
    let run = |threads: &str| {
        std::env::set_var("OMP_NUM_THREADS", threads);
        xc::spheres(&system, &rho, functional, luse).expect("xc")
    };
    let x = run("1");
    assert!(x == run("5"), "result depends on the number of threads");
    std::env::remove_var("OMP_NUM_THREADS");

    let golden = root("golden/lapw0_si.xc");
    let mut tokens = golden.split_whitespace();
    let mut word = |expected: &str| assert_eq!(tokens.next(), Some(expected));
    for expected in ["XC", "1", "6", "350"] {
        word(expected);
    }
    assert_eq!(x.directions, [350]);
    let mut numbers = 0;
    for (k, lm) in rho.lm[0].iter().enumerate() {
        for expected in ["VXC", &lm.0.to_string(), &lm.1.to_string()] {
            assert_eq!(tokens.next(), Some(expected));
        }
        for (v, e) in x.potential[0][k].iter().zip(&x.energy[0][k]) {
            for ours in [v, e] {
                let theirs: f64 = tokens.next().expect("number").parse().expect("number");
                assert!(
                    ours.to_bits() == theirs.to_bits(),
                    "harmonic {lm:?}: {ours:e} is not {theirs:e}"
                );
                numbers += 1;
            }
        }
    }
    assert_eq!(numbers, 2 * 6 * system.atoms[0].points);
    assert_eq!(tokens.next(), Some("SIGMA"));
    let sigma: f64 = tokens.next().expect("sigma").parse().expect("sigma");
    assert_eq!(x.sigma[0].to_bits(), sigma.to_bits());
    // :FIT001: LUSE= 13 SIGMA OF V-XC FIT FOR ATOM  1  0.5738090E-03 in case.scf0 of the original
    assert!((sigma - 0.5738090e-3).abs() < 0.5e-10);
    // Of each cubic harmonic only the first entry of the LM list carries the potential.
    assert_eq!(rho.lm[0][1..3], [(4, 0), (4, 4)]);
    assert!(x.potential[0][2].iter().all(|v| *v == 0.0) && x.potential[0][1].iter().any(|v| *v != 0.0));
}

/// Largest difference of two lists of complex numbers relative to the largest of the first.
fn relative(theirs: &[(f64, f64)], ours: &[wienx_math::Complex64]) -> f64 {
    assert_eq!(theirs.len(), ours.len());
    let size = theirs.iter().map(|t| t.0.hypot(t.1)).fold(0.0, f64::max);
    let diff = theirs
        .iter()
        .zip(ours)
        .map(|(t, o)| (t.0 - o.re).hypot(t.1 - o.im))
        .fold(0.0, f64::max);
    diff / size
}

#[test]
fn potential_between_the_spheres_and_energy_are_those_of_the_original() {
    let structure: Structure = root("reference/si/si.struct").parse().expect("struct file");
    let system = System::new(&structure).expect("structure");
    let rho = density::read(&root("golden/dstart_si.clmsum"), &[system.atoms[0].points]).expect("density");
    let in0 = root("reference/si/si.in0");
    let functional = files::read_functional(&in0).expect("functional");
    let request = files::read_mesh(&in0);
    let mode = files::read_mode(&in0);
    assert_eq!(mode.switch, "TOT");
    let settings = files::settings(&in0, &root("reference/si/si.inm")).expect("settings");
    let v = coulomb(&system, &rho, settings).expect("coulomb");
    let x = xc::spheres(&system, &rho, functional, 13).expect("xc in the spheres");
    let m = mesh::interstitial(&system, &rho, functional, request).expect("xc between the spheres");
    assert_eq!((m.size, m.stencil, m.low_density_points), ([108, 108, 108], 27, 0));

    // star coefficients of the potential and the energy density after xcpot3
    let golden = root("golden/lapw0_si.mesh");
    let numbers: Vec<f64> = golden
        .split_whitespace()
        .skip(5)
        .map(|t| t.parse().expect("number"))
        .collect();
    let column = |c: usize| -> Vec<(f64, f64)> { numbers.chunks(4).map(|n| (n[c], n[c + 1])).collect() };
    assert!(relative(&column(0), &m.potential) < 1e-11);
    assert!(relative(&column(2), &m.energy) < 1e-11);

    // case.vsp has no part that passes through a transform
    assert!(
        files::vsp(&system, 1, &v, &x) == root("golden/lapw0_si.vsp"),
        "vsp differs from the original"
    );

    // case.vns: the spheres as printed, the plane waves to rounding
    let total: Vec<_> = v.waves.iter().zip(&m.potential).map(|(c, x)| x + c).collect();
    let u = step::step_function(&system, m.size).expect("step function");
    let stepped = step::times_step(&system, &rho.vectors, &total, u.clone()).expect("product");
    let ours = files::vns(&system, &rho, &v, &x, &stepped);
    let theirs = root("golden/lapw0_si.vns");
    let split = |text: &str| -> (String, Vec<(f64, f64)>) {
        let at = text.find("NUMBER OF PW\n").expect("plane waves") + 13;
        let waves = text[at..]
            .lines()
            .map(|l| (l[18..37].trim().parse().unwrap(), l[37..56].trim().parse().unwrap()))
            .collect();
        (text[..at].to_string(), waves)
    };
    let ((head_ours, waves_ours), (head_theirs, waves_theirs)) = (split(&ours), split(&theirs));
    assert!(head_ours == head_theirs, "vns differs in the spheres");
    let ours: Vec<_> = waves_ours
        .iter()
        .map(|w| wienx_math::Complex64::new(w.0, w.1))
        .collect();
    assert!(relative(&waves_theirs, &ours) < 1e-11);

    // :DEN  : DENSITY INTEGRAL  =          -525.74171914   (Ry) in case.scf0 of the original;
    // with KXC instead of TOT it also prints
    // :INTRV: RHO*V_eff INTEGRAL=          1798.26677708   (Ry)
    // :EXC  : XC ENERGY         =           -83.42713593   (Ry)
    let potentials = step::Potentials {
        coulomb: &v.waves,
        xc: &m.potential,
        exc: &m.energy,
    };
    let integrals = step::integrals(
        &system,
        &rho.vectors,
        &[&rho.half_between()],
        &[potentials],
        &u,
        true,
        false,
    )
    .expect("integrals");
    let e = energy::energy(&system, &rho, &[&rho.half_in_spheres()], &v, &[&x], &integrals, true);
    assert!(
        (e.density_integral + 525.74171914).abs() < 0.6e-8,
        "{}",
        e.density_integral
    );
    assert!((e.effective - 1798.26677708).abs() < 0.6e-8, "{}", e.effective);
    assert!(
        (e.exchange_correlation + 83.42713593).abs() < 0.6e-8,
        "{}",
        e.exchange_correlation
    );
    // the sphere holds most of the 14 electrons of each atom
    assert!(v.electrons[0] > 9.0 && v.electrons[0] < 14.0);
}

#[test]
fn scf_file_is_that_of_the_original() {
    let structure: Structure = root("reference/si/si.struct").parse().expect("struct file");
    let system = System::new(&structure).expect("structure");
    let rho = density::read(&root("golden/dstart_si.clmsum"), &[system.atoms[0].points]).expect("density");
    let in0 = root("reference/si/si.in0");
    let request = Request {
        settings: files::settings(&in0, &root("reference/si/si.inm")).expect("settings"),
        functional: files::read_functional(&in0).expect("functional"),
        luse: files::read_luse(&in0).expect("order of the angular rule"),
        mesh: files::read_mesh(&in0),
        energy: true,
        components: false,
    };
    let p = potential(&system, &rho, None, &request).expect("potential");
    // silicon sits on a cubic site: no field gradient, and no L = 1 harmonic, so no force term
    assert!(p.gradients == [None] && p.forces.is_none());
    let header = scf::Header {
        title: &structure.title,
        lattice: &structure.lattice,
        lengths: structure.lengths,
        angles: structure.angles,
        mode: &structure.mode,
        iteration: rho.iteration + 1,
        luse: request.luse,
        factor: request.mesh.factor,
    };
    let ours = scf::scf0(&header, &system, &request, &p, &rho.vectors);
    let theirs = root("golden/lapw0_si.scf0");
    assert_eq!(ours.lines().count(), theirs.lines().count());
    for (a, b) in ours.lines().zip(theirs.lines()) {
        // numbers summed from plane-wave coefficients may differ in the last printed digit
        let rounded = [":DEN", ":VZER", "       ELS_POTENTIAL"]
            .iter()
            .any(|p| b.starts_with(p));
        if !rounded {
            assert_eq!(a, b);
            continue;
        }
        let (ta, tb): (Vec<&str>, Vec<&str>) = (a.split_whitespace().collect(), b.split_whitespace().collect());
        assert_eq!(ta.len(), tb.len(), "{a} | {b}");
        for (x, y) in ta.iter().zip(&tb) {
            match (x.parse::<f64>(), y.parse::<f64>()) {
                (Ok(x), Ok(y)) => assert!(
                    (x - y).abs() < 2.1e-5 * if b.starts_with(":DEN") { 1e-3 } else { 1.0 },
                    "{a} | {b}"
                ),
                _ => assert_eq!(x, y, "{a} | {b}"),
            }
        }
    }
}

/// Spin-polarized bcc iron: the files `init_lapw -sp` and `x lapw0` of the original leave for the
/// spin densities of the atoms (`validation/golden/lapw0_fe_sp.*`; the densities come from the
/// `dstart` whose `tau_mode` is defined, defect D-18).
#[test]
fn spin_polarized_potentials_are_those_of_the_original() {
    let structure: Structure = root("golden/lapw0_fe_sp.struct").parse().expect("struct file");
    let system = System::new(&structure).expect("structure");
    let points = [system.atoms[0].points];
    let read =
        |extension: &str| density::read(&root(&format!("golden/lapw0_fe_sp.{extension}")), &points).expect("density");
    let (rho, up, down) = (read("clmsum"), read("clmup"), read("clmdn"));
    let in0 = root("golden/lapw0_fe_sp.in0");
    let request = Request {
        settings: files::settings(&in0, &root("golden/lapw0_fe_sp.inm")).expect("settings"),
        functional: files::read_functional(&in0).expect("functional"),
        luse: files::read_luse(&in0).expect("order of the angular rule"),
        mesh: files::read_mesh(&in0),
        energy: true,
        components: false,
    };
    let spins = Spins { up: &up, down: &down };
    let p = potential(&system, &rho, Some(spins), &request).expect("potential");
    let d = p.down.as_ref().expect("potential of spin down");
    let iteration = rho.iteration + 1;
    assert!(files::vsp(&system, iteration, &p.coulomb, &p.spheres) == root("golden/lapw0_fe_sp.vspup"));
    assert!(files::vsp(&system, iteration, &p.coulomb, &d.spheres) == root("golden/lapw0_fe_sp.vspdn"));
    // the majority spin is bound more strongly
    assert!(p.mesh.potential[0].re < d.mesh.potential[0].re);
    let header = scf::Header {
        title: &structure.title,
        lattice: &structure.lattice,
        lengths: structure.lengths,
        angles: structure.angles,
        mode: &structure.mode,
        iteration,
        luse: request.luse,
        factor: request.mesh.factor,
    };
    // on this file the numbers summed from plane waves round to the digits of the original
    assert_eq!(
        scf::scf0(&header, &system, &request, &p, &rho.vectors),
        root("golden/lapw0_fe_sp.scf0")
    );
    // spin densities that do not belong to the total are refused
    let mut other = up.clone();
    other.vectors.pop();
    other.coefficients.pop();
    let wrong = Spins {
        up: &other,
        down: &down,
    };
    assert!(potential(&system, &rho, Some(wrong), &request).is_err());
    // two equal spin densities give what the calculation without spin polarization gives
    let mut half = rho.clone();
    half.clm = rho.half_in_spheres();
    half.coefficients = rho.half_between();
    let same = Spins { up: &half, down: &half };
    let (a, b) = (
        potential(&system, &rho, Some(same), &request).expect("potential"),
        potential(&system, &rho, None, &request).expect("potential"),
    );
    assert!(a.spheres == b.spheres && a.mesh == b.mesh && a.stepped == b.stepped && a.energy == b.energy);
    let a = a.down.expect("potential of spin down");
    assert!(a.spheres == b.spheres && a.mesh == b.mesh && a.stepped == b.stepped);
}
