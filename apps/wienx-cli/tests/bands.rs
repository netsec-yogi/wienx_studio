//! `wienx bands` on silicon against the files that `x lapw1 -band` and `x spaghetti` of WIEN2k 24.1 leave for
//! the same path and the same `case.insp` (recorded with the potential of a converged calculation of the
//! original; the path has a jump, which the original draws as a break).

use std::path::PathBuf;
use std::process::Command;

#[test]
fn silicon_as_lapw1_band_and_spaghetti() {
    let golden = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden/bands_si");
    let work = std::env::temp_dir().join(format!("wienx-bands-test-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&work);
    std::fs::create_dir_all(&work).unwrap();
    for name in ["struct", "in1", "vsp", "vns", "scf"] {
        std::fs::copy(golden.join(format!("si.{name}")), work.join(format!("si.{name}"))).unwrap();
    }
    // what the cycle left for the k-mesh must be there afterwards
    std::fs::write(work.join("si.energy"), "of the mesh\n").unwrap();
    let wienx = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_wienx"))
            .args(args)
            .current_dir(&work)
            .env("OMP_NUM_THREADS", "2")
            .output()
            .unwrap()
    };
    let corners = "L 1/2 1/2 1/2, GAMMA 0 0 0, X 1 0 0 | K 3/4 3/4 0, GAMMA 0 0 0";
    let run = wienx(&[
        "bands", "si", "-points", "30", "-emin", "-13", "-emax", "7", "-corners", corners,
    ]);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    for name in ["klist_band", "insp", "spaghetti_ene", "bands.agr"] {
        let ours = std::fs::read(work.join(format!("si.{name}"))).unwrap_or_else(|_| panic!("si.{name} is missing"));
        let theirs = std::fs::read(golden.join(format!("si.{name}"))).unwrap();
        assert!(ours == theirs, "si.{name} differs from the recorded file");
    }
    assert_eq!(
        std::fs::read_to_string(work.join("si.energy")).unwrap(),
        "of the mesh\n"
    );
    assert!(!work.join("si.vector").exists() && work.join("si.output1_band").exists());
    let plot: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(work.join("si.bands.json")).unwrap()).unwrap();
    assert_eq!(plot["unit"], "eV");
    let spin = &plot["spins"][0];
    assert!(spin["spin"].is_null());
    assert_eq!(spin["distance"].as_array().unwrap().len(), 32);
    assert_eq!(spin["bands"].as_array().unwrap().len(), 15);
    let labels: Vec<&str> = spin["ticks"]
        .as_array()
        .unwrap()
        .iter()
        .map(|t| t["label"].as_str().unwrap())
        .collect();
    assert_eq!(labels, ["L", "GAMMA", "X", "K", "GAMMA"]);
    assert_eq!(spin["jumps"], serde_json::json!([19]));
    // the top of the valence band of silicon is at GAMMA, at the Fermi energy of the insulator
    let top = spin["bands"][3][9].as_f64().unwrap();
    assert!(top.abs() < 1e-3, "valence band maximum at {top} eV");

    // the path alone, and the usual path of the fcc lattice
    let run = wienx(&["kpath", "si"]);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let path = std::fs::read_to_string(work.join("si.klist_band")).unwrap();
    assert!(path.starts_with("W         "));
    assert_eq!(path.lines().filter(|l| !l.starts_with(' ') && *l != "END").count(), 6);
    // spaghetti refuses bands weighted by partial charges instead of writing plain ones
    let insp = std::fs::read_to_string(work.join("si.insp"))
        .unwrap()
        .replace("\n0      1    0.2", "\n1      1    0.2");
    std::fs::write(work.join("si.insp"), insp).unwrap();
    std::fs::copy(work.join("si.output1_band"), work.join("si.output1")).unwrap();
    let run = wienx(&["spaghetti", "si"]);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("partial charges"));
    let _ = std::fs::remove_dir_all(&work);
}
