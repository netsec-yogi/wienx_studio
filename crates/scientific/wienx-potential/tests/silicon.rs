//! Silicon: the Coulomb potential must be the one the original `lapw0` writes to `case.vcoul` for
//! the same density (`validation/golden/lapw0_si.vcoul`, from the reference build described in
//! `validation/compare_coulomb.py`, run on one thread with the option `R2V`), and exchange and
//! correlation in the sphere must be what that build prints at the end of `xcpot1`
//! (`validation/golden/lapw0_si.xc`, see `validation/compare_xc.py`).

use wienx_crystal::Structure;
use wienx_density_functional::Functional;
use wienx_potential::{coulomb, density, files, xc, System};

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
