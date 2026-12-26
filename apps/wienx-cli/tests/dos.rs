//! `wienx lapw2 -qtl`, `wienx tetra` and `wienx dos` on silicon against the files that `x lapw1`, `x lapw2 -qtl`
//! and `x tetra` of WIEN2k 24.1 leave for the same potential (that of a converged calculation of the original,
//! the one of the band structure test) and the same `case.int`.

use std::path::PathBuf;
use std::process::Command;

#[test]
fn silicon_as_lapw2_qtl_and_tetra() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden");
    let golden = root.join("dos_si");
    let work = std::env::temp_dir().join(format!("wienx-dos-test-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&work);
    std::fs::create_dir_all(&work).unwrap();
    for name in ["struct", "vsp", "vns"] {
        std::fs::copy(
            root.join(format!("bands_si/si.{name}")),
            work.join(format!("si.{name}")),
        )
        .unwrap();
    }
    for name in ["in1", "in2", "klist", "kgen", "int"] {
        std::fs::copy(golden.join(format!("si.{name}")), work.join(format!("si.{name}"))).unwrap();
    }
    let wienx = |args: &[&str]| {
        let run = Command::new(env!("CARGO_BIN_EXE_wienx"))
            .args(args)
            .current_dir(&work)
            .env("OMP_NUM_THREADS", "2")
            .output()
            .unwrap();
        (run.status.success(), String::from_utf8_lossy(&run.stderr).to_string())
    };
    let ok = |args: &[&str]| {
        let (success, errors) = wienx(args);
        assert!(success, "{args:?}: {errors}");
    };
    ok(&["lapw1", "si"]);
    std::fs::write(work.join("si.clmval"), "of the cycle\n").unwrap();
    ok(&["lapw2", "si", "-qtl"]);
    // the density of the cycle is not touched by the partial charges
    assert_eq!(
        std::fs::read_to_string(work.join("si.clmval")).unwrap(),
        "of the cycle\n"
    );
    ok(&["tetra", "si"]);
    for name in ["qtl", "dos1", "dos1ev", "dossum", "dossumev"] {
        let ours = std::fs::read(work.join(format!("si.{name}"))).unwrap_or_else(|_| panic!("si.{name} is missing"));
        // the original takes three characters of the heading of the interstitial column from memory it has
        // not set, zero bytes in the recorded files (defect D-30); here they are blanks
        let theirs: Vec<u8> = std::fs::read(golden.join(format!("si.{name}")))
            .unwrap()
            .into_iter()
            .map(|b| if b == 0 { b' ' } else { b })
            .collect();
        assert!(ours == theirs, "si.{name} differs from the recorded file");
    }

    // in one step, with the columns WienX asks for
    ok(&["dos", "si", "-emin", "-13", "-emax", "6"]);
    let plot: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(work.join("si.dos.json")).unwrap()).unwrap();
    assert_eq!(plot["unit"], "eV");
    assert_eq!(plot["density_unit"], "states/eV");
    let spin = &plot["spins"][0];
    assert!(spin["spin"].is_null());
    let energies: Vec<f64> = spin["energies"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| e.as_f64().unwrap())
        .collect();
    assert!((energies[0] + 13.0).abs() < 1e-3 && (energies[energies.len() - 1] - 6.0).abs() < 0.03);
    let columns = spin["columns"].as_array().unwrap();
    let parts: Vec<(u64, &str)> = columns
        .iter()
        .map(|c| (c["atom"].as_u64().unwrap(), c["part"].as_str().unwrap()))
        .collect();
    assert_eq!(parts, [(0, "total"), (1, "total"), (1, "s"), (1, "p"), (1, "d")]);
    assert_eq!(columns[1]["name"], "Si");
    assert_eq!(columns[1]["atoms_counted"], 2);
    // the four valence bands of silicon hold eight electrons: the states below the Fermi energy. The curve is
    // the density at the points of the mesh, smoothed, so its sum comes near that number and does not reach it
    // (7.92 with these ten k-points; the count of states from the tetrahedra is tested in the crate)
    let density: Vec<f64> = columns[0]["density"]
        .as_array()
        .unwrap()
        .iter()
        .map(|d| d.as_f64().unwrap())
        .collect();
    let step = energies[1] - energies[0];
    let below: f64 = energies
        .iter()
        .zip(&density)
        .filter(|(e, _)| **e < 0.3)
        .map(|(_, d)| d * step)
        .sum();
    assert!((below - 8.0).abs() < 0.15, "{below} states below the gap");
    // and none in the gap
    let gap = energies.iter().position(|e| *e > 0.3).unwrap();
    assert!(density[gap] < 1e-3, "density {} in the gap", density[gap]);

    assert_eq!(
        (plot["k_points"].as_u64(), plot["own_mesh"].as_bool()),
        (Some(10), Some(false))
    );

    // on a mesh of its own: kgen and lapw1 once more; the files of the mesh of the cycle stay as they are
    let kept = ["klist", "kgen", "energy", "vector", "qtl"];
    let before: Vec<Vec<u8>> = kept
        .iter()
        .map(|name| std::fs::read(work.join(format!("si.{name}"))).unwrap())
        .collect();
    ok(&["dos", "si", "-numk", "400", "-emin", "-13", "-emax", "6"]);
    for (name, bytes) in kept.iter().zip(&before) {
        assert!(
            std::fs::read(work.join(format!("si.{name}"))).unwrap() == *bytes,
            "si.{name} of the mesh of the cycle was changed"
        );
    }
    for name in ["klist_dos", "kgen_dos", "qtl_dos"] {
        assert!(work.join(format!("si.{name}")).exists(), "si.{name} is missing");
    }
    assert!(!work.join("si.klist.of_the_mesh").exists());
    let dense: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(work.join("si.dos.json")).unwrap()).unwrap();
    assert_eq!(dense["own_mesh"], true);
    assert!(dense["k_points"].as_u64().unwrap() > 10);
    // lapw1 was asked for the eigenvalues of case.in1, 1.5 Ry above the Fermi energy: they reach 6 eV
    assert_eq!(dense["window"], serde_json::json!([-13.0, 6.0]));
    assert_eq!(dense["eigenvalues_above_fermi_ry"], 1.5);
    // the single step on that mesh gives the same files again
    let first = std::fs::read(work.join("si.dos1")).unwrap();
    std::fs::remove_file(work.join("si.dos1")).unwrap();
    ok(&["tetra", "si", "-mesh", "dos"]);
    assert!(std::fs::read(work.join("si.dos1")).unwrap() == first);

    // curves up to 25 eV need more bands than 1.5 Ry above the Fermi energy give at every k-point: tetra would
    // end them where the highest band that all k-points have begins, so lapw1 runs again with a higher limit
    let end = |work: &std::path::Path| {
        let plot: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(work.join("si.dos.json")).unwrap()).unwrap();
        let last = plot["spins"][0]["energies"]
            .as_array()
            .unwrap()
            .last()
            .unwrap()
            .as_f64()
            .unwrap();
        (last, plot["eigenvalues_above_fermi_ry"].as_f64().unwrap())
    };
    ok(&["dos", "si", "-numk", "30", "-emax", "25", "-step", "0.1"]);
    let (last, limit) = end(&work);
    assert!(
        (last - 25.0).abs() < 0.11 && limit > 1.5,
        "ends at {last} eV with {limit} Ry"
    );
    // with the limit given it runs once, and the curve ends where it must
    ok(&["dos", "si", "-numk", "30", "-emax", "25", "-step", "0.1", "-de", "1.5"]);
    let (last, limit) = end(&work);
    assert!(last < 24.0 && limit == 1.5, "ends at {last} eV with {limit} Ry");
    let (success, errors) = wienx(&["dos", "si", "-de", "3"]);
    assert!(!success && errors.contains("-de belongs to -numk"), "{errors}");
    // the files of the mesh of the cycle are still as they were
    for (name, bytes) in kept.iter().zip(&before) {
        assert!(
            std::fs::read(work.join(format!("si.{name}"))).unwrap() == *bytes,
            "si.{name}"
        );
    }

    // a file of one's own is kept, and what cannot be done is said
    ok(&["dos", "si", "-int"]);
    let (success, errors) = wienx(&["dos", "si", "-emin", "3", "-emax", "1"]);
    assert!(!success && errors.contains("-emin must be below -emax"), "{errors}");
    std::fs::remove_file(work.join("si.vector")).unwrap();
    let (success, errors) = wienx(&["dos", "si"]);
    assert!(!success && errors.contains("si.vector is not there"), "{errors}");
    let _ = std::fs::remove_dir_all(&work);
}
