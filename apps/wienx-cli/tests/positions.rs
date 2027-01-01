//! Forces and the optimization of atomic positions: `wienx scf -fc` against `run_lapw -fc` of WIEN2k 24.1,
//! and `wienx calculate -positions` on a cell whose minimum is known from its symmetry.

use serde_json::Value;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn golden() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden/forces_sige")
}

/// A directory `case` with the struct file of the golden files in it.
fn work(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("wienx-positions-test-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("case")).unwrap();
    std::fs::copy(golden().join("sige.struct"), dir.join("case/case.struct")).unwrap();
    dir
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

fn events(dir: &Path) -> Vec<Value> {
    std::fs::read_to_string(dir.join("events.jsonl"))
        .unwrap()
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect()
}

fn of<'a>(events: &'a [Value], kind: &str, state: Option<&str>) -> Vec<&'a Value> {
    events
        .iter()
        .filter(|e| e["event"] == kind && state.is_none_or(|s| e["state"] == s))
        .collect()
}

/// The numbers of a line of case.scf behind its label.
fn numbers(line: &str) -> Vec<f64> {
    line.split_whitespace().filter_map(|w| w.parse().ok()).collect()
}

#[test]
fn the_cycle_with_forces_is_that_of_the_original() {
    let dir = work("fc");
    let init = wienx(&dir, &["init", "case", "-numk", "60"]);
    assert!(init.status.success(), "{}", String::from_utf8_lossy(&init.stderr));
    let run = wienx(&dir, &["scf", "case", "-fc", "0.5", "-ec", "0.00001"]);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let said = String::from_utf8_lossy(&run.stdout);
    assert!(said.contains("total forces, the largest 124.732 mRy/bohr"), "{said}");
    let scf = std::fs::read_to_string(dir.join("case/case.scf")).unwrap();
    let theirs = std::fs::read_to_string(golden().join("run_lapw_fc.txt")).unwrap();
    let mut lines = theirs.lines();
    // as many iterations: the forces were tested and made total in the same ones
    let iterations: usize = lines.next().unwrap().trim_start_matches("iterations ").parse().unwrap();
    assert_eq!(scf.matches(":ITE").count(), iterations);
    for line in lines {
        let label = &line[..7];
        let ours = scf
            .lines()
            .rfind(|l| l.starts_with(label))
            .unwrap_or_else(|| panic!("no line {label}"));
        if label.starts_with(":ENE") || label.starts_with(":FOR") {
            assert_eq!(ours, line);
        } else {
            // nine decimals of mRy/bohr: the last one depends on the order of sums
            assert_eq!(ours.contains("total forces"), line.contains("total forces"));
            for (a, b) in numbers(ours).iter().zip(numbers(line)) {
                assert!((a - b).abs() < 5e-8, "{ours}\n{line}");
            }
        }
    }
    // the mode of lapw2 stays the one the forces need, as run_lapw leaves it
    let in2 = std::fs::read_to_string(dir.join("case/case.in2c")).unwrap();
    assert!(in2.starts_with("FOR"), "{}", in2.lines().next().unwrap_or(""));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn positions_are_optimized_and_the_run_goes_on_behind_its_geometries() {
    let dir = work("relax");
    let options = |steps: &'static str| {
        let mut all = vec!["calculate", "case", "-events", "../events.jsonl"];
        if steps == "40" {
            all.push("-continue");
        }
        all.extend([
            "-positions",
            "bfgs",
            "-fmax",
            "1",
            "-steps",
            steps,
            "-init",
            "-numk",
            "60",
            "-scf",
        ]);
        all
    };
    // two geometries are not enough: the run ends as not converged, with what it has
    let run = wienx(&dir, &options("2"));
    let all = events(&dir);
    assert_eq!(
        all.last().unwrap()["result"],
        "not_converged",
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let first = of(&all, "geometry", Some("finished"));
    assert_eq!(first.len(), 2);
    assert_eq!(first[0]["energy_text"], "-4778.18738151");
    // the forces as calculated: the largest is what it was before the mean force was taken off (D-080)
    let forces: Vec<[f64; 3]> = serde_json::from_value(first[0]["forces"].clone()).unwrap();
    let size = |f: [f64; 3]| (f[0] * f[0] + f[1] * f[1] + f[2] * f[2]).sqrt();
    let calculated = forces.iter().map(|f| size(*f)).fold(0.0f64, f64::max);
    assert!((calculated - 124.731_654).abs() < 1e-5, "{calculated}");
    // no atom is held: the optimization is judged by the forces less their mean over the two atoms, which
    // is small beside them and recorded
    let net: [f64; 3] = serde_json::from_value(first[0]["net_force"].clone()).unwrap();
    assert!(size(net) > 0.0 && size(net) < 0.5, "{net:?}");
    let mean: Vec<f64> = (0..3).map(|c| (forces[0][c] + forces[1][c]) / 2.0).collect();
    assert!((0..3).all(|c| (net[c] - mean[c]).abs() < 1e-9));
    // its length beside it, and that it is not larger than the threshold of 1 mRy/bohr: no warning
    assert!((first[0]["net_force_size"].as_f64().unwrap() - size(net)).abs() < 1e-12);
    assert_eq!(first[0]["net_force_large"], false);
    let followed = forces
        .iter()
        .map(|f| size([f[0] - net[0], f[1] - net[1], f[2] - net[2]]))
        .fold(0.0f64, f64::max);
    assert!((first[0]["largest_force"].as_f64().unwrap() - followed).abs() < 1e-9);
    assert_eq!(first[0]["displacement"], 0.0);
    // the first step is as long as allowed, along the forces
    assert!((first[1]["displacement"].as_f64().unwrap() - 0.2).abs() < 1e-9);
    assert!(first[1]["energy"].as_f64().unwrap() < first[0]["energy"].as_f64().unwrap());
    let summary = of(&all, "relaxation", None);
    assert_eq!(
        (&summary[0]["converged"], &summary[0]["geometries"]),
        (&Value::Bool(false), &Value::from(2))
    );
    let before = all.len();

    // the same calculation with more geometries goes on behind the two
    let run = wienx(&dir, &options("40"));
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let all = events(&dir);
    assert_eq!(all[before]["event"], "continued");
    let finished = of(&all, "geometry", Some("finished"));
    let numbers: Vec<u64> = finished.iter().map(|g| g["number"].as_u64().unwrap()).collect();
    assert_eq!(
        numbers,
        (1..=finished.len() as u64).collect::<Vec<_>>(),
        "no geometry twice"
    );
    assert!((3..=8).contains(&finished.len()), "{numbers:?}");
    let last = finished[finished.len() - 1];
    assert_eq!(last["converged"], true);
    assert!(last["largest_force"].as_f64().unwrap() < 1.0);
    let summary = of(&all, "relaxation", None);
    let summary = summary[summary.len() - 1];
    assert_eq!(summary["converged"], true);
    assert_eq!(summary["method"], "bfgs");
    assert!((summary["threshold_ev_angstrom"].as_f64().unwrap() - 0.025_711).abs() < 1e-6);
    assert_eq!(all.last().unwrap()["result"], "converged");
    // zincblende is the minimum: the two atoms a quarter of the diagonal apart, on the diagonal
    let positions = summary["positions"].as_array().unwrap();
    let at = |atom: usize, axis: usize| positions[atom][axis].as_f64().unwrap();
    for axis in 0..3 {
        let apart = (at(0, axis) - at(1, axis)).rem_euclid(1.0);
        assert!((apart - 0.25).abs() < 5e-4, "{positions:?}");
        assert!((at(0, axis) - at(0, 0)).abs() < 1e-9);
    }
    // the energy fell by 20 mRy, and every iteration names its geometry
    let gained = summary["energy_change"].as_f64().unwrap();
    assert!((-0.0205..-0.0195).contains(&gained), "{gained}");
    let iterations = of(&all, "iteration", None);
    assert!(iterations.iter().all(|i| i["geometry"].is_u64()));
    assert_eq!(iterations.last().unwrap()["total_forces"], true);
    assert_eq!(iterations[0]["total_forces"], false);
    // the files: where it started, the table, the records of the cycles before the last
    let start = std::fs::read_to_string(dir.join("case/case_start.struct")).unwrap();
    assert!(start.contains("X=0.13000000 Y=0.13000000 Z=0.13000000"));
    let now = std::fs::read_to_string(dir.join("case/case.struct")).unwrap();
    assert!(!now.contains("X=0.13000000"));
    let table = std::fs::read_to_string(dir.join("case/case.outputmin")).unwrap();
    assert!(table.contains("the forces are below the threshold"), "{table}");
    assert_eq!(table.lines().filter(|l| l.contains("-4778.")).count(), finished.len());
    let kept = std::fs::read_to_string(dir.join("case/case.scf_geometries")).unwrap();
    assert!(kept.contains(":ENE  : ********** TOTAL ENERGY IN Ry =        -4778.18738151"));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn what_cannot_be_optimized_is_refused() {
    let dir = work("refused");
    let refused = |args: &[&str], word: &str| {
        let run = wienx(&dir, args);
        let said = String::from_utf8_lossy(&run.stderr).to_string();
        assert!(!run.status.success() && said.contains(word), "{args:?}: {said}");
    };
    // before anything runs
    refused(
        &["calculate", "case", "-fmax", "1", "-init", "-scf"],
        "belong to -positions",
    );
    refused(
        &["calculate", "case", "-positions", "newton", "-init", "-scf"],
        "-positions",
    );
    refused(
        &[
            "calculate",
            "case",
            "-positions",
            "bfgs",
            "-fixz",
            "0.5,0.2",
            "-init",
            "-scf",
        ],
        "-fixz",
    );
    refused(
        &["calculate", "case", "-positions", "bfgs", "-init", "-scf", "-fsm", "1"],
        "fixed spin moment",
    );
    refused(&["calculate", "case", "-positions", "bfgs", "-post", "-dos"], "-post");
    assert!(!dir.join("case/case.in0").exists());
    // after the initialisation, when the atoms are known: an atom that is not there, nothing left to move
    refused(
        &[
            "calculate",
            "case",
            "-positions",
            "bfgs",
            "-fix",
            "3",
            "-init",
            "-numk",
            "60",
            "-scf",
        ],
        "the structure has 2 inequivalent atoms",
    );
    refused(
        &[
            "calculate",
            "case",
            "-positions",
            "bfgs",
            "-fix",
            "1",
            "-fixz",
            "0.85,0.95",
            "-init",
            "-numk",
            "60",
            "-scf",
        ],
        "nothing is left to optimize",
    );
    // a cycle with a limit for forces needs an atom that can move
    let _ = std::fs::remove_dir_all(&dir);
    let dir = work("fixed");
    let silicon = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden/bands_si/si.struct");
    std::fs::copy(silicon, dir.join("case/case.struct")).unwrap();
    let init = wienx(&dir, &["init", "case", "-numk", "10"]);
    assert!(init.status.success(), "{}", String::from_utf8_lossy(&init.stderr));
    let run = wienx(&dir, &["scf", "case", "-fc", "1"]);
    let said = String::from_utf8_lossy(&run.stderr).to_string();
    assert!(!run.status.success() && said.contains("Forces not present"), "{said}");
    let _ = std::fs::remove_dir_all(&dir);
}
