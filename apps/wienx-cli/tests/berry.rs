//! Berry phases and polarization: `wienx berry` after a cycle of WienX against BerryPI after a cycle of
//! WIEN2k 24.1, on GaAs with As moved off its site (validation/golden/berry_gaas).

use serde_json::Value;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn golden() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden/berry_gaas")
}

fn wienx(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_wienx"))
        .args(args)
        .current_dir(dir.join("case"))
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

/// The three numbers in the brackets of the first line of BerryPI's summary that starts with `label` and
/// contains `with`.
fn printed(text: &str, label: &str, with: &str, which: usize) -> [f64; 3] {
    let line = text
        .lines()
        .filter(|l| l.starts_with(label) && l.contains(with))
        .nth(which)
        .unwrap_or_else(|| panic!("{label} is not in the output of BerryPI"));
    let inside = line.split_once('[').unwrap().1.split_once(']').unwrap().0;
    let values: Vec<f64> = inside.split(',').map(|w| w.trim().parse().unwrap()).collect();
    [values[0], values[1], values[2]]
}

fn three(value: &Value) -> [f64; 3] {
    let v: Vec<f64> = value.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();
    [v[0], v[1], v[2]]
}

#[test]
fn phases_and_polarization_are_those_of_berrypi() {
    let dir = std::env::temp_dir().join(format!("wienx-berry-test-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("case")).unwrap();
    std::fs::copy(golden().join("gaas_moved.struct"), dir.join("case/case.struct")).unwrap();
    done(
        &dir,
        &[
            "calculate",
            "case",
            "-events",
            "../events.jsonl",
            "-init",
            "-numk",
            "30",
            "-scf",
            "-ec",
            "0.00001",
            "-cc",
            "0.0001",
        ],
    );
    // a mesh over the whole zone that is not the one of the phases is refused
    let refused = wienx(&dir, &["berry", "case", "-c", "-k", "2", "2", "2"]);
    let message = String::from_utf8_lossy(&refused.stderr).to_string();
    assert!(
        !refused.status.success() && message.contains("not the whole mesh"),
        "{message}"
    );
    done(&dir, &["kgen", "case", "-fbz", "-div", "2", "2", "2"]);
    done(&dir, &["lapw1", "case", "-c"]);
    let told = done(&dir, &["berry", "case", "-c", "-k", "2", "2", "2"]);
    assert!(told.contains("14 occupied bands"), "{told}");
    let ours: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("case/case.berry")).unwrap()).unwrap();
    let theirs = std::fs::read_to_string(golden().join("berrypi_k222.txt")).unwrap();
    // the phases of the electrons along the three reciprocal vectors: two cycles of their own, each converged to
    // a charge distance of 0.0001, the same phases
    let (a, b) = (
        three(&ours["spins"][0]["phase"]),
        printed(&theirs, "Berry phase wrapped (rad)", "sp(1)", 0),
    );
    for i in 0..3 {
        assert!((a[i] - b[i]).abs() < 1e-4, "phase {}: {} against {}", i + 1, a[i], b[i]);
    }
    assert!((a[0] - a[1]).abs() > 0.5 && (a[1] - a[2]).abs() < 1e-9, "{a:?}");
    // the whole polarization, up to the quanta e a_i / volume of the face-centred lattice
    let (p, q) = (
        three(&ours["total_polarization_c_m2"]),
        printed(&theirs, "TOTAL POLARIZATION", "both", 0),
    );
    let quantum = ours["quantum_c_m2"][0][1].as_f64().unwrap();
    let d = [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
    // d = n1 (0,1,1) + n2 (1,0,1) + n3 (1,1,0), in units of the quantum
    let n = [
        (-d[0] + d[1] + d[2]) / (2.0 * quantum),
        (d[0] - d[1] + d[2]) / (2.0 * quantum),
        (d[0] + d[1] - d[2]) / (2.0 * quantum),
    ];
    for x in n {
        assert!(
            (x - x.round()).abs() < 1e-4,
            "polarization {p:?} against {q:?}: {n:?} quanta"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}
