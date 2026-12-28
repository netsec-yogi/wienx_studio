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

    // the irreducible representations as `x irrep` of the original finds them from its own eigenvectors, and
    // the lines between the bands as its spaghetti draws them (recorded from a copy that reports every line;
    // it draws only inside the window, the file of wienx lists the lines of all eigenvalues)
    let body = |text: &str| text.lines().skip(1).map(str::to_owned).collect::<Vec<_>>();
    let ours = std::fs::read_to_string(work.join("si.irrep")).unwrap();
    let theirs = std::fs::read_to_string(golden.join("si.irrep")).unwrap();
    assert!(body(&ours) == body(&theirs), "si.irrep differs from the recorded file");
    let rows = |text: &str| {
        text.lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                l.split_whitespace()
                    .map(|w| w.parse::<usize>().unwrap())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
    };
    let ours = rows(&std::fs::read_to_string(work.join("si.spaghetti_links")).unwrap());
    let theirs = rows(&std::fs::read_to_string(golden.join("si.spaghetti_links")).unwrap());
    assert_eq!(theirs.len(), 234);
    for line in &theirs {
        assert!(ours.contains(line), "the line {line:?} of the original is not drawn");
    }
    let drawn: Vec<(usize, usize)> = theirs.iter().map(|l| (l[0], l[1])).collect();
    assert_eq!(ours.iter().filter(|l| drawn.contains(&(l[0], l[1]))).count(), 234);
    // in the plot: bands of different symmetry cross between the 13th and the 14th k-point, none is drawn
    // over the jump, and the states at GAMMA carry their names
    let links = spin["links"].as_array().unwrap();
    assert_eq!(links.len(), 31);
    assert_eq!(
        links[12].as_array().unwrap()[5..8],
        serde_json::json!([6, 7, 5]).as_array().unwrap()[..]
    );
    assert_eq!(
        links[0].as_array().unwrap()[..3],
        serde_json::json!([0, 1, 2]).as_array().unwrap()[..]
    );
    assert!(links[19].as_array().unwrap().iter().all(serde_json::Value::is_null));
    let symmetry = spin["symmetry"].as_array().unwrap();
    assert_eq!(symmetry.len(), 32);
    assert_eq!(symmetry[0]["group"], "D3d");
    assert_eq!(symmetry[9]["group"], "Oh");
    assert_eq!(
        symmetry[9]["labels"].as_array().unwrap()[..6],
        serde_json::json!(["G1+", "G5+", "G5+", "G5+", "G4-", "G4-"])
            .as_array()
            .unwrap()[..]
    );

    // the path alone, and the usual path of the fcc lattice
    let run = wienx(&["kpath", "si"]);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let path = std::fs::read_to_string(work.join("si.klist_band")).unwrap();
    assert!(path.starts_with("W         "));
    assert_eq!(path.lines().filter(|l| !l.starts_with(' ') && *l != "END").count(), 6);
    // spaghetti refuses bands weighted by partial charges that are not there instead of writing plain ones
    let insp = std::fs::read_to_string(work.join("si.insp"))
        .unwrap()
        .replace("\n0      1    0.2", "\n1      1    0.2");
    std::fs::write(work.join("si.insp"), insp).unwrap();
    std::fs::copy(work.join("si.output1_band"), work.join("si.output1")).unwrap();
    let run = wienx(&["spaghetti", "si"]);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("partial charges"));
    std::fs::remove_file(work.join("si.output1")).unwrap();

    // bands weighted by the p charge of the atom: lapw2 -band on the path too, against the files of
    // x lapw2 -band -qtl and x spaghetti of the original for the same case.insp
    std::fs::copy(golden.join("../dos_si/si.in2"), work.join("si.in2")).unwrap();
    std::fs::write(work.join("si.qtl"), "of the mesh\n").unwrap();
    let run = wienx(&[
        "bands", "si", "-points", "30", "-emin", "-13", "-emax", "7", "-corners", corners, "-atom", "1", "-part", "p",
    ]);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    for (ours, theirs) in [
        ("insp", "insp_p"),
        ("qtl_band", "qtl_band"),
        ("bands.agr", "bands_p.agr"),
        ("spaghetti_ene", "spaghetti_ene"),
    ] {
        let mine = std::fs::read(work.join(format!("si.{ours}"))).unwrap_or_else(|_| panic!("si.{ours} is missing"));
        assert!(
            mine == std::fs::read(golden.join(format!("si.{theirs}"))).unwrap(),
            "si.{ours} differs from the recorded file"
        );
    }
    // the partial charges of the k-mesh (of wienx dos) are as before
    assert_eq!(std::fs::read_to_string(work.join("si.qtl")).unwrap(), "of the mesh\n");
    let plot: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(work.join("si.bands.json")).unwrap()).unwrap();
    assert_eq!(plot["weight"], serde_json::json!({ "atoms": [1], "part": "p" }));
    let weights = &plot["spins"][0]["weights"];
    // at GAMMA the lowest band is s-like, the top of the valence band p-like
    assert!(weights[0][9].as_f64().unwrap() < 1e-4);
    assert!(weights[3][9].as_f64().unwrap() > 0.2);
    // an atom or a part that is not there is said
    let run = wienx(&["bands", "si", "-atom", "2"]);
    assert!(String::from_utf8_lossy(&run.stderr).contains("inequivalent atoms 1 to 1"));
    let run = wienx(&["bands", "si", "-atom", "1", "-part", "PX"]);
    assert!(String::from_utf8_lossy(&run.stderr).contains("-part PX"));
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

/// The usual paths of lattices whose corners follow the cell, as recorded when they were compared with the
/// tables of another program and, through the energies of corners that are one point, with `lapw1`
/// (`validation/compare_kpath.py`, `validation/compare_bands.py`): centred monoclinic, body-centred
/// tetragonal, rhombohedral and face-centred orthorhombic.
#[test]
fn usual_paths_whose_corners_follow_the_cell() {
    let golden = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden/kpath");
    let work = std::env::temp_dir().join(format!("wienx-kpath-test-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&work);
    std::fs::create_dir_all(&work).unwrap();
    for (name, corners) in [("mclc", 16), ("bct", 13), ("rhl", 13), ("orcf", 18)] {
        std::fs::copy(
            golden.join(format!("{name}.struct")),
            work.join(format!("{name}.struct")),
        )
        .unwrap();
        let run = Command::new(env!("CARGO_BIN_EXE_wienx"))
            .args(["kpath", name, "-points", "60"])
            .current_dir(&work)
            .output()
            .unwrap();
        assert!(run.status.success(), "{name}: {}", String::from_utf8_lossy(&run.stderr));
        let mine = std::fs::read_to_string(work.join(format!("{name}.klist_band"))).unwrap();
        let theirs = std::fs::read_to_string(golden.join(format!("{name}.klist_band"))).unwrap();
        assert_eq!(mine, theirs, "{name}");
        assert_eq!(
            mine.lines().filter(|l| !l.starts_with(' ') && *l != "END").count(),
            corners,
            "{name}"
        );
    }
    // pyrite (Pa-3): cubic without fourfold axes; the line from X to the M of another face is no line of the
    // lattice's path for this crystal (the same line is X1 - M of Hinuma et al. for these space groups)
    std::fs::copy(golden.join("pyrite.struct"), work.join("pyrite.struct")).unwrap();
    let kpath = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_wienx"))
            .args([&["kpath", "pyrite", "-points", "40"], args].concat())
            .current_dir(&work)
            .output()
            .unwrap()
    };
    let corners = || -> Vec<String> {
        std::fs::read_to_string(work.join("pyrite.klist_band"))
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with(' ') && *l != "END")
            .map(|l| l[..30].split_whitespace().collect::<Vec<_>>().join(" "))
            .collect()
    };
    let run = kpath(&[]);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    assert!(String::from_utf8_lossy(&run.stdout).contains("X - M'"));
    assert_eq!(
        corners(),
        [
            "R 11 11 11 22",
            "GAMMA 0 0 0 22",
            "X 7 0 0 14",
            "M 7 7 0 14",
            "GAMMA 0 0 0 18",
            "X 7 0 0 14",
            "M' 7 0 7 14"
        ]
    );
    let run = kpath(&["-lattice"]);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    assert!(!String::from_utf8_lossy(&run.stdout).contains("less symmetry"));
    assert_eq!(corners().len(), 5);
    assert!(!kpath(&["-lattice", "-corners", "GAMMA 0 0 0, X 1/2 0 0"])
        .status
        .success());
    // 2000 k-points: more on a line than the columns hold exactly between corners in 1/1000
    let run = Command::new(env!("CARGO_BIN_EXE_wienx"))
        .args(["kpath", "mclc", "-points", "2000"])
        .current_dir(&work)
        .output()
        .unwrap();
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let many = std::fs::read_to_string(work.join("mclc.klist_band")).unwrap();
    assert!(many.lines().count() > 1990);
    assert!(many.lines().all(|l| l == "END" || l.len() == 35 || l.len() == 45));
    let _ = std::fs::remove_dir_all(&work);
}
