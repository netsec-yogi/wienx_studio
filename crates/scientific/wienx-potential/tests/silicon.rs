//! Silicon: the Coulomb potential must be the one the original `lapw0` writes to `case.vcoul` for
//! the same density (`validation/golden/lapw0_si.vcoul`, from the reference build described in
//! `validation/compare_coulomb.py`, run on one thread with the option `R2V`).

use wienx_crystal::Structure;
use wienx_potential::{coulomb, density, files, System};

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
