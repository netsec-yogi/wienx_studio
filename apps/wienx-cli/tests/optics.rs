//! The optics chain on silicon against optic, joint and kram of WIEN2k 24.1 (validation/golden/optic_si: the
//! files of the original after its cycle with 200 k-points, and what its three programs wrote with the
//! templates), and the static dielectric tensor that `wienx epsilon` makes from the same density.

use serde_json::json;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn golden() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden/optic_si")
}

fn wienx(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_wienx"))
        .args(args)
        .current_dir(dir)
        .env("OMP_NUM_THREADS", "2")
        .env("RAYON_NUM_THREADS", "2")
        .output()
        .unwrap()
}

fn done(dir: &Path, args: &[&str]) -> String {
    let run = wienx(dir, args);
    assert!(
        run.status.success(),
        "{args:?}: {}{}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );
    String::from_utf8_lossy(&run.stdout).into_owned()
}

fn with_files(name: &str, extensions: &[&str]) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("wienx-optics-test-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    for extension in extensions {
        std::fs::copy(
            golden().join(format!("si.{extension}")),
            dir.join(format!("si.{extension}")),
        )
        .unwrap();
    }
    dir
}

/// The numbers of the lines that are no comments.
fn rows(text: &str) -> Vec<Vec<f64>> {
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| l.split_whitespace().map(|w| w.parse().unwrap()).collect())
        .collect()
}

/// The products of `case.symmat`: (3X, 2I4, 9E13.6) below the heads of the k-points.
fn products(text: &str) -> Vec<f64> {
    text.lines()
        .skip(1)
        .filter(|l| !l.contains("KP:") && !l.trim().is_empty())
        .flat_map(|l| {
            (0..(l.len() - 11) / 13)
                .map(|i| l[11 + 13 * i..24 + 13 * i].trim().parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        })
        .collect()
}

#[test]
fn matrix_elements_and_dielectric_function_are_those_of_the_original() {
    let original = |extension: &str| std::fs::read_to_string(golden().join(format!("si.{extension}"))).unwrap();
    // optic, with what the original leaves out left out
    let dir = with_files("optic", &["struct", "in1", "vsp", "vector", "inop"]);
    done(&dir, &["optic", "si", "-as-wien2k"]);
    let (ours, theirs) = (
        products(&std::fs::read_to_string(dir.join("si.symmat")).unwrap()),
        products(&original("symmat")),
    );
    assert_eq!(ours.len(), theirs.len());
    let worst = ours.iter().zip(&theirs).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    assert!(worst <= 1e-5, "case.symmat differs by {worst}");
    let _ = std::fs::remove_dir_all(&dir);
    // joint on the files of the original: pi is a single precision number there (5.6e-8)
    let dir = with_files("joint", &["struct", "injoint", "symmat", "weight", "kgen"]);
    done(&dir, &["joint", "si"]);
    let (ours, theirs) = (
        rows(&std::fs::read_to_string(dir.join("si.joint")).unwrap()),
        rows(&original("joint")),
    );
    assert_eq!(ours.len(), theirs.len());
    let largest = theirs.iter().map(|r| r[1].abs()).fold(0.0, f64::max);
    for (a, b) in ours.iter().zip(&theirs) {
        assert_eq!(a[0], b[0], "the energies differ");
        assert!(
            (a[1] - b[1]).abs() <= 2e-7 * largest && (a[2] - b[2]).abs() <= 2e-7 * largest,
            "{a:?} {b:?}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
    // kram on case.joint of the original: the same file, but for blanks at the ends of the lines
    let dir = with_files("kram", &["inkram", "joint"]);
    let said = done(&dir, &["kram", "si"]);
    let trimmed = |text: &str| text.lines().map(str::trim_end).collect::<Vec<_>>().join("\n");
    assert_eq!(
        trimmed(&std::fs::read_to_string(dir.join("si.epsilon")).unwrap()),
        trimmed(&original("epsilon"))
    );
    assert!(said.contains("static limit of Re_eps_xx without broadening"), "{said}");
    // what is not available is refused by name
    std::fs::write(dir.join("si.inkram"), "  0.1\n  0.0\n  1\n 12.60\n  0.20\n").unwrap();
    let refused = wienx(&dir, &["kram", "si"]);
    assert!(!refused.status.success() && String::from_utf8_lossy(&refused.stderr).contains("intraband"));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn the_static_dielectric_tensor_of_silicon() {
    let dir = with_files(
        "epsilon",
        &["struct", "in1", "in2", "vsp", "vns", "clmsum", "klist", "kgen"],
    );
    let said = done(&dir, &["epsilon", "si", "-k", "200", "-de", "2.0"]);
    let found: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("si.epsilon0.json")).unwrap()).unwrap();
    let at = |i: usize, j: usize| found["tensor"][i][j].as_f64().unwrap();
    // cubic: one number, nothing off the diagonal; with so few k-points it is far from converged, and the
    // number is the one of this mesh
    assert!(
        (at(0, 0) - at(1, 1)).abs() < 1e-8 && (at(0, 0) - at(2, 2)).abs() < 1e-8,
        "{found}"
    );
    assert!(
        at(0, 1).abs() < 1e-8 && at(0, 2).abs() < 1e-8 && at(1, 2).abs() < 1e-8,
        "{found}"
    );
    assert!((at(0, 0) - 14.7).abs() < 0.3, "{found}");
    assert_eq!(found["kpoints"], 200);
    assert_eq!(found["spins"][0]["full_bands"], 4);
    assert_eq!(found["valence_electrons"], 8.0);
    let counted = found["sum_rule_electrons"].as_f64().unwrap();
    assert!(counted > 6.0 && counted < 8.0, "{counted}");
    assert!(said.contains("independent particles"), "{said}");
    // the files of the cycle are put back
    for extension in ["in1", "klist", "kgen"] {
        assert_eq!(
            std::fs::read(dir.join(format!("si.{extension}"))).unwrap(),
            std::fs::read(golden().join(format!("si.{extension}"))).unwrap(),
            "si.{extension}"
        );
    }
    // options that do not exist, and settings out of range
    for (args, word) in [
        (vec!["epsilon", "si", "-k", "5"], "from 10 to 1000000"),
        (vec!["epsilon", "si", "-de", "0.1"], "0.5 to 50"),
        (vec!["epsilon", "si", "-so"], "does not know the option"),
    ] {
        let out = wienx(&dir, &args);
        let message = String::from_utf8_lossy(&out.stderr).to_string();
        assert!(!out.status.success() && message.contains(word), "{word}: {message}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn the_optical_spectra_of_silicon() {
    let dir = with_files(
        "spectra",
        &["struct", "in1", "in2", "vsp", "vns", "clmsum", "klist", "kgen"],
    );
    let said = done(&dir, &["optics", "si", "-numk", "200", "-de", "2.0", "-gamma", "0.05"]);
    assert!(
        said.contains("si.optics.json holds the spectra up to 27.21 eV"),
        "{said}"
    );
    let found: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("si.optics.json")).unwrap()).unwrap();
    assert!(
        found["approximation"]
            .as_str()
            .unwrap()
            .contains("independent particles"),
        "{found}"
    );
    // cubic: one component stands for the three, and nothing off the diagonal is written
    let components = found["components"].as_array().unwrap();
    assert_eq!(components.len(), 1, "{}", found["components"]);
    let only = &components[0];
    assert_eq!(
        (&only["label"], &only["diagonal"]),
        (&json!("xx = yy = zz"), &json!(true))
    );
    let energies: Vec<f64> = found["energies_ev"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| e.as_f64().unwrap())
        .collect();
    let of = |key: &str| -> Vec<f64> {
        only[key]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_f64().unwrap())
            .collect()
    };
    for key in [
        "epsilon_re",
        "epsilon_im",
        "conductivity",
        "absorption",
        "loss",
        "refractive_index",
        "extinction",
        "reflectivity",
    ] {
        assert_eq!(of(key).len(), energies.len(), "{key}");
    }
    // what the file says about itself
    assert_eq!(
        (&found["kpoints"], &found["metal"], &found["intraband"]),
        (&json!(200), &json!(false), &json!(false))
    );
    assert_eq!(
        (&found["broadening_ev"], &found["shift_ev"]),
        (&json!(0.05), &json!(0.0))
    );
    let complete = found["complete_up_to_ev"].as_f64().unwrap();
    assert!(
        (complete - 2.0 * 13.605_698).abs() < 1e-3 && energies.last().unwrap() <= &(complete + 1e-9),
        "{complete}"
    );
    // the static value is the one wienx epsilon finds on the same mesh (the test above: 14.7 within 0.3)
    let fixed = only["static"].as_f64().unwrap();
    assert!((fixed - 14.7).abs() < 0.3, "{fixed}");
    // the curves are those of the file of kram, row by row: energy, Re, Im of the first column
    let table = rows(&std::fs::read_to_string(dir.join("si.epsilon")).unwrap());
    let (re, im) = (of("epsilon_re"), of("epsilon_im"));
    for (i, energy) in energies.iter().enumerate() {
        let row = &table[i];
        assert!((row[0] - energy).abs() < 1e-5, "{row:?} {energy}");
        assert!(
            (row[1] - re[i]).abs() < 1e-5 * re[i].abs().max(1.0),
            "{row:?} {}",
            re[i]
        );
        assert!(
            (row[2] - im[i]).abs() < 1e-5 * im[i].abs().max(1.0),
            "{row:?} {}",
            im[i]
        );
    }
    // n and k are the root of epsilon, the reflectivity that of normal incidence, the loss -Im 1/epsilon
    let (n, k, r, loss) = (of("refractive_index"), of("extinction"), of("reflectivity"), of("loss"));
    for i in (0..energies.len()).step_by(17) {
        assert!(
            (n[i] * n[i] - k[i] * k[i] - re[i]).abs() < 1e-8 * re[i].abs().max(1.0),
            "n, k at {i}"
        );
        assert!(
            (2.0 * n[i] * k[i] - im[i]).abs() < 1e-8 * im[i].abs().max(1.0),
            "n, k at {i}"
        );
        let normal = ((n[i] - 1.0).powi(2) + k[i] * k[i]) / ((n[i] + 1.0).powi(2) + k[i] * k[i]);
        assert!((r[i] - normal).abs() < 1e-10, "reflectivity at {i}");
        assert!(
            (loss[i] - im[i] / (re[i] * re[i] + im[i] * im[i])).abs() < 1e-10,
            "loss at {i}"
        );
    }
    // the files of the cycle are put back
    for extension in ["in1", "klist", "kgen"] {
        assert_eq!(
            std::fs::read(dir.join(format!("si.{extension}"))).unwrap(),
            std::fs::read(golden().join(format!("si.{extension}"))).unwrap(),
            "si.{extension}"
        );
    }
    // a shift moves the absorption edge up, and no static value is given with it
    done(&dir, &["optics", "si", "-numk", "200", "-de", "2.0", "-shift", "1.0"]);
    let shifted: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("si.optics.json")).unwrap()).unwrap();
    assert_eq!(
        (&shifted["shift_ev"], &shifted["components"][0]["static"]),
        (&json!(1.0), &serde_json::Value::Null)
    );
    // what is refused: no k-points, values out of range, options that do not exist
    for (args, word) in [
        (vec!["optics", "si"], "optics needs -numk N"),
        (vec!["optics", "si", "-numk", "5"], "from 10 to 1000000"),
        (vec!["optics", "si", "-numk", "200", "-gamma", "9"], "from 0 to 5"),
        (vec!["optics", "si", "-numk", "200", "-shift", "-1"], "from 0 to 20"),
        (vec!["optics", "si", "-numk", "200", "-so"], "does not know the option"),
        (vec!["calculate", "si", "-post"], "-post needs -bands, -dos or -optics"),
        (vec!["calculate", "si", "-post", "-optics"], "optics needs -numk N"),
        (
            vec!["calculate", "si", "-scf", "-so", "-optics", "-numk", "200"],
            "does not go with spin-orbit",
        ),
        (
            vec!["calculate", "si", "-phonons", "2,2,2", "-optics", "-numk", "200"],
            "-bands, -dos or -optics",
        ),
    ] {
        let out = wienx(&dir, &args);
        let message = String::from_utf8_lossy(&out.stderr).to_string();
        assert!(!out.status.success() && message.contains(word), "{word}: {message}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
