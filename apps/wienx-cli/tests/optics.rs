//! The optics chain on silicon against optic, joint and kram of WIEN2k 24.1 (validation/golden/optic_si: the
//! files of the original after its cycle with 200 k-points, and what its three programs wrote with the
//! templates), and the static dielectric tensor that `wienx epsilon` makes from the same density.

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
