//! Phonons by finite displacements: `wienx calculate -phonons` on silicon, with the displaced cell against
//! `run_lapw -fc` of WIEN2k 24.1 on the same cell (`validation/golden/phonons_si`, made by
//! `validation/compare_phonons.py`).
//!
//! Phonopy is not part of WienX. Where it is not installed, the test of the calculation says so and tests
//! nothing: it does not count as a check of the phonons then.

use serde_json::Value;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn golden() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden/phonons_si")
}

fn work(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("wienx-phonons-test-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("case")).unwrap();
    std::fs::copy(golden().join("si.struct"), dir.join("case/case.struct")).unwrap();
    dir
}

fn wienx(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_wienx"))
        .args(args)
        .current_dir(dir.join("case"))
        .env("OMP_NUM_THREADS", "4")
        .env("RAYON_NUM_THREADS", "4")
        .output()
        .unwrap()
}

fn phonopy() -> Value {
    // tests run side by side in one process: each look gets a directory of its own
    static LOOKS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let dir = work(&format!(
        "look{}",
        LOOKS.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
    ));
    let out = wienx(&dir, &["phonopy"]);
    let _ = std::fs::remove_dir_all(&dir);
    assert!(out.status.success());
    serde_json::from_str(String::from_utf8_lossy(&out.stdout).trim()).expect("one line of JSON")
}

fn events(dir: &Path) -> Vec<Value> {
    std::fs::read_to_string(dir.join("events.jsonl"))
        .unwrap()
        .lines()
        .map(|l| serde_json::from_str(l).unwrap())
        .collect()
}

/// The lines of the last iteration that begin with the label, as numbers.
fn last(scf: &str, label: &str) -> Vec<f64> {
    let line = scf.lines().rev().find(|l| l.starts_with(label)).unwrap_or("");
    line.split_whitespace().filter_map(|w| w.parse().ok()).collect()
}

const OPTIONS: [&str; 15] = [
    "calculate",
    "case",
    "-events",
    "../events.jsonl",
    "-phonons",
    "1,1,1",
    "-init",
    "-numk",
    "200",
    "-red",
    "3",
    "-scf",
    "-ec",
    "0.00001",
    "-fc",
];

#[test]
fn the_engine_says_whether_phonopy_is_there() {
    let answer = phonopy();
    match answer["available"].as_bool() {
        Some(true) => assert!(
            answer["version"].is_string() && answer["python"].is_string(),
            "{answer}"
        ),
        Some(false) => assert!(
            answer["message"]
                .as_str()
                .is_some_and(|m| m.contains("not part of WienX")),
            "{answer}"
        ),
        None => panic!("no word on availability: {answer}"),
    }
}

#[test]
fn phonons_are_refused_with_what_they_do_not_go_with() {
    let dir = work("refused");
    for (extra, word) in [
        (vec!["-volumes", "-3,-1,1,3"], "-volumes"),
        (vec!["-positions", "bfgs"], "-positions"),
        (vec!["-hubbard", "1:d:1", "-init", "-sp"], "number of an atom"),
        (vec!["-bands"], "-bands"),
    ] {
        let mut args = vec!["calculate", "case", "-phonons", "1,1,1"];
        args.extend(extra);
        let out = wienx(&dir, &args);
        let message = String::from_utf8_lossy(&out.stderr).to_string();
        assert!(!out.status.success() && message.contains(word), "{word}: {message}");
    }
    let out = wienx(&dir, &["calculate", "case", "-phonons", "7,1,1"]);
    assert!(!out.status.success(), "a supercell of 7 cells was accepted");
    // Born effective charges belong to phonons, and the dielectric constant to them
    for (args, word) in [
        (vec!["calculate", "case", "-born", "4,4,4"], "belong to -phonons"),
        (
            vec!["calculate", "case", "-phonons", "1,1,1", "-epsilon", "10.9"],
            "-epsilon belongs to -born",
        ),
        (
            vec!["calculate", "case", "-phonons", "1,1,1", "-epsilon-k", "3000"],
            "-epsilon belongs to -born",
        ),
        (
            vec![
                "calculate",
                "case",
                "-phonons",
                "1,1,1",
                "-born",
                "4,4,4",
                "-epsilon",
                "10.9",
                "-epsilon-k",
                "3000",
            ],
            "belong to -epsilon calculated",
        ),
        (
            vec![
                "calculate",
                "case",
                "-phonons",
                "1,1,1",
                "-born",
                "4,4,4",
                "-epsilon",
                "calculated",
                "-epsilon-k",
                "3",
            ],
            "whole number from 10 to 1000000",
        ),
        (
            vec!["calculate", "case", "-phonons", "1,1,1", "-born", "4,4"],
            "-born needs three whole numbers",
        ),
        (
            vec![
                "calculate",
                "case",
                "-phonons",
                "1,1,1",
                "-born",
                "4,4,4",
                "-epsilon",
                "0.5",
            ],
            "-epsilon needs the dielectric constant",
        ),
        (
            vec![
                "calculate",
                "case",
                "-phonons",
                "1,1,1",
                "-born",
                "4,4,4",
                "-epsilon",
                "5,6",
            ],
            "-epsilon needs the dielectric constant",
        ),
        (
            vec![
                "calculate",
                "case",
                "-phonons",
                "1,1,1",
                "-born",
                "4,4,4",
                "-scf",
                "-so",
            ],
            "spin-orbit",
        ),
    ] {
        let out = wienx(&dir, &args);
        let message = String::from_utf8_lossy(&out.stderr).to_string();
        assert!(!out.status.success() && message.contains(word), "{word}: {message}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// The helper that asks Phonopy, tested by itself with the Phonopy found here and with every further Python
/// named in `WIENX_TEST_PHONOPY_PYTHONS` (separated by colons): symmetry datasets of either kind, supercell,
/// displacements, force constants, dispersion, density of states (`phonons_helper.py`).
#[test]
fn the_helper_works_with_the_phonopy_that_is_here() {
    let found = phonopy();
    if found["available"] != true {
        eprintln!("NOT TESTED: Phonopy is not installed here, so its helper was not run");
        return;
    }
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let mut pythons = vec![found["python"].as_str().expect("a python").to_string()];
    if let Ok(more) = std::env::var("WIENX_TEST_PHONOPY_PYTHONS") {
        pythons.extend(more.split(':').filter(|p| !p.is_empty()).map(str::to_string));
    }
    for (n, python) in pythons.iter().enumerate() {
        let dir = work(&format!("helper{n}"));
        let out = Command::new(python)
            .arg(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/phonons_helper.py"))
            .arg(root.join("crates/application/wienx-workflow/src/phonons.py"))
            .arg(root.join("validation/golden/phonopy_requests"))
            .arg(dir.join("run"))
            .output()
            .expect("python starts");
        let said = String::from_utf8_lossy(&out.stdout);
        assert!(
            out.status.success() && said.lines().last() == Some("passed 13"),
            "{python}:\n{said}\n{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// What the user had: a Phonopy whose answers the helper cannot use must end the calculation with the task,
/// the exception, the place and the versions in one line, and leave the traceback in a file next to the case.
#[test]
fn a_failure_of_phonopy_is_reported_with_its_traceback() {
    let found = phonopy();
    if found["available"] != true {
        eprintln!("NOT TESTED: Phonopy is not installed here");
        return;
    }
    // a Python whose spglib gives the helper a symmetry dataset of a kind it does not know (Phonopy itself
    // still gets the real one): the Python found, with that one function wrapped
    let dir = work("failing");
    let site = dir.join("site");
    std::fs::create_dir_all(&site).unwrap();
    std::fs::write(
        site.join("sitecustomize.py"),
        "import sys\nimport spglib\n_real = spglib.get_symmetry_dataset\ndef _other(*a, **k):\n    \
         return {'number': 1} if sys._getframe(1).f_code.co_name == 'symmetry_of' else _real(*a, **k)\n\
         spglib.get_symmetry_dataset = _other\n",
    )
    .unwrap();
    let dir = dir.join("case");
    let out = Command::new(env!("CARGO_BIN_EXE_wienx"))
        .args([
            "calculate",
            "case",
            "-phonons",
            "1,1,1",
            "-init",
            "-numk",
            "200",
            "-red",
            "3",
        ])
        .current_dir(&dir)
        .env("PYTHONPATH", &site)
        .env("WIENX_PHONOPY_PYTHON", found["python"].as_str().unwrap())
        .output()
        .expect("wienx runs");
    let message = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(!out.status.success(), "{message}");
    let last = message.lines().last().unwrap_or("");
    for word in [
        "Phonopy (displacements): RuntimeError: the symmetry dataset has no entry 'equivalent_atoms' (it has: number)",
        "[in field, line ",
        "[Phonopy ",
        "spglib ",
        "the traceback is in phonons_displacements_error.log",
    ] {
        assert!(last.contains(word), "'{word}' is not in: {last}");
    }
    // the whole of it in the output and in the file, and the request kept
    assert!(message.contains("Traceback (most recent call last)"), "{message}");
    let log = std::fs::read_to_string(dir.join("phonons_displacements_error.log")).expect("the log");
    assert!(
        log.contains("Traceback") && log.contains("spglib: ") && log.contains("Python that ran: "),
        "{log}"
    );
    assert!(dir.join("phonons_displacements.json").exists());
    // the struct file is still that of the unit cell (the initialisation set its sphere radii, nothing more)
    let lines = |path: PathBuf| -> Vec<String> {
        let text = std::fs::read_to_string(path).unwrap();
        text.lines().take(4).map(str::to_string).collect()
    };
    assert!(lines(dir.join("case.struct")) == lines(golden().join("si.struct")));
    let _ = std::fs::remove_dir_all(dir.parent().unwrap());
}

#[test]
fn silicon_gives_the_forces_of_the_original_and_its_optical_mode() {
    if phonopy()["available"] != true {
        eprintln!("NOT TESTED: Phonopy is not installed here, so no phonon calculation ran");
        return;
    }
    let dir = work("si");
    let mut args = OPTIONS.to_vec();
    args.push("0.1");
    let run = wienx(&dir, &args);
    assert!(
        run.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );
    let case = dir.join("case");

    // one displacement in the cell of 8 atoms, which leaves 5 inequivalent atoms
    let record = events(&dir);
    let of = |kind: &str| {
        record
            .iter()
            .filter(|e| e["event"] == kind)
            .cloned()
            .collect::<Vec<_>>()
    };
    assert_eq!(of("phonopy")[0]["displacements"], 1);
    let finished: Vec<Value> = of("displacement")
        .into_iter()
        .filter(|e| e["state"] == "finished")
        .collect();
    assert_eq!(finished.len(), 1);
    assert_eq!(finished[0]["forces"].as_array().map(Vec::len), Some(8));

    // the displaced cell: energy and total forces of run_lapw -ec 0.00001 -fc 0.1 on the same struct file
    let ours = std::fs::read_to_string(case.join("case_displacement_001.scf")).unwrap();
    let theirs = std::fs::read_to_string(golden().join("run_lapw_displacement_001.txt")).unwrap();
    assert_eq!(last(&ours, ":ENE"), last(&theirs, ":ENE"), "total energy");
    for atom in 1..=5 {
        let label = format!(":FGL{atom:03}:");
        let (a, b) = (last(&ours, &label), last(&theirs, &label));
        assert_eq!((a.len(), b.len()), (3, 3), "{label} {a:?} {b:?}");
        for (x, y) in a.iter().zip(&b) {
            assert!((x - y).abs() < 2e-5, "{label} {x} against {y} mRy/bohr");
        }
    }

    // what Phonopy makes of the forces
    let result: Value =
        serde_json::from_str(&std::fs::read_to_string(case.join("case.phonons.json")).unwrap()).unwrap();
    assert_eq!(result["born_charges"], false);
    assert_eq!(
        result["intensities"],
        serde_json::json!({ "infrared": false, "raman": false })
    );
    assert_eq!(result["imaginary"], false);
    let frequencies: Vec<f64> = result["gamma"]["frequencies"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(Value::as_f64)
        .collect();
    assert_eq!(frequencies.len(), 6);
    assert!(
        frequencies[..3].iter().all(|f| f.abs() < 1e-3),
        "acoustic modes {frequencies:?}"
    );
    // measured: 15.53 THz
    assert!(
        frequencies[3..].iter().all(|f| (f - 15.45).abs() < 0.02),
        "optical mode {frequencies:?}"
    );
    let sets = result["gamma"]["sets"].as_array().unwrap();
    assert_eq!(sets.len(), 2);
    assert_eq!(
        (&sets[0]["label"], &sets[0]["acoustic"]),
        (&Value::from("T1u"), &Value::from(true))
    );
    assert_eq!(
        (&sets[1]["label"], &sets[1]["infrared"], &sets[1]["raman"]),
        (&Value::from("T2g"), &Value::from(false), &Value::from(true))
    );
    assert_eq!(result["dispersion"]["branches"].as_array().map(Vec::len), Some(6));
    assert_eq!(result["thermal"]["temperatures"].as_array().map(Vec::len), Some(101));
    for file in [
        "FORCE_SETS",
        "phonopy_disp.yaml",
        "phonopy_params.yaml",
        "case_unit.struct",
    ] {
        assert!(case.join(file).exists(), "{file} is missing");
    }

    // going on with a finished calculation: no cell is calculated again, the phonons are made from the record
    let before = events(&dir).iter().filter(|e| e["event"] == "iteration").count();
    let mut again = OPTIONS.to_vec();
    again.insert(4, "-continue");
    again.push("0.1");
    let run = wienx(&dir, &again);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let record = events(&dir);
    assert_eq!(record.iter().filter(|e| e["event"] == "iteration").count(), before);
    assert_eq!(
        record.last().map(|e| e["result"].clone()),
        Some(Value::from("converged"))
    );
    let again: Value = serde_json::from_str(&std::fs::read_to_string(case.join("case.phonons.json")).unwrap()).unwrap();
    let optical = again["gamma"]["frequencies"][5].as_f64().unwrap();
    assert!(
        (optical - frequencies[5]).abs() < 1e-9,
        "{optical} after going on, {} before",
        frequencies[5]
    );

    // Raman activities asked for afterwards: the supercell with forces is taken from the record, the two unit
    // cells with an atom moved forth and back are calculated, each with its dielectric tensor. With 30 k-points
    // the numbers are far from converged; what symmetry and the definitions fix holds on any mesh
    let mut with_raman = OPTIONS.to_vec();
    with_raman.insert(4, "-continue");
    with_raman.push("0.1");
    for (at, word) in ["-raman", "30", "-raman-de", "2"].into_iter().enumerate() {
        with_raman.insert(7 + at, word);
    }
    let run = wienx(&dir, &with_raman);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let record = events(&dir);
    let cells = |kind: &str| {
        record
            .iter()
            .filter(|e| e["event"] == "displacement" && e["state"] == "finished" && e["kind"] == kind)
            .count()
    };
    assert_eq!(cells("raman"), 2);
    let result: Value =
        serde_json::from_str(&std::fs::read_to_string(case.join("case.phonons.json")).unwrap()).unwrap();
    assert_eq!(
        result["intensities"],
        serde_json::json!({ "infrared": false, "raman": true })
    );
    assert!((result["gamma"]["frequencies"][5].as_f64().unwrap() - frequencies[5]).abs() < 1e-9);
    let made = &result["raman"];
    assert_eq!((&made["cells"], &made["kpoints"]), (&Value::from(2), &Value::from(30)));
    let derivative = made["atoms"][0]["derivative"][0][1][2].as_f64().unwrap().abs();
    assert!(derivative > 1.0, "{derivative}");
    // one number: xy for z and its permutations, nothing else; the two sublattices against each other
    for atom in made["atoms"].as_array().unwrap() {
        for (a, b, c) in (0..27).map(|n| (n / 9, n / 3 % 3, n % 3)) {
            let value = atom["derivative"][a][b][c].as_f64().unwrap();
            let expected = if a != b && b != c && a != c { derivative } else { 0.0 };
            assert!((value.abs() - expected).abs() < 1e-8 * derivative, "{a}{b}{c}: {value}");
        }
    }
    assert!(made["sum_rule"]["largest"].as_f64().unwrap() < 1e-9 * derivative);
    let lines: Vec<&Value> = result["gamma"]["raman"]["lines"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|l| l["acoustic"] == false)
        .collect();
    assert_eq!(lines.len(), 1);
    assert_eq!(lines[0]["modes"], serde_json::json!([3, 4, 5]));
    // three modes, each with one pair of off-diagonal elements d sqrt(2/M): 45 a² + 7 γ² = 126 d²/M
    let activity = lines[0]["activity"].as_f64().unwrap();
    let expected = 126.0 * derivative * derivative / 28.0855;
    assert!(
        (activity - expected).abs() < 1e-6 * expected,
        "{activity} against {expected}"
    );
    assert!((lines[0]["depolarization"].as_f64().unwrap() - 0.75).abs() < 1e-9);
    let sets = result["gamma"]["sets"].as_array().unwrap();
    assert!((sets[1]["raman_activity"].as_f64().unwrap() - activity).abs() < 1e-9 * activity);
    assert!(sets[0]["raman_activity"].as_f64().unwrap() < 1e-12 * activity);

    // the settings of the Raman activities
    for (extra, word) in [
        (vec!["-raman-de", "3"], "belong to -raman N"),
        (vec!["-raman", "5"], "from 10 to 1000000"),
        (vec!["-raman", "100", "-raman-finer", "1"], "from 2 to 15"),
        (vec!["-raman", "100", "-scf", "-so"], "spin-orbit"),
    ] {
        let mut args = vec!["calculate", "case", "-phonons", "1,1,1"];
        args.extend(extra);
        let out = wienx(&dir, &args);
        let message = String::from_utf8_lossy(&out.stderr).to_string();
        assert!(!out.status.success() && message.contains(word), "{word}: {message}");
    }
    let out = wienx(&dir, &["calculate", "case", "-raman", "100"]);
    assert!(!out.status.success() && String::from_utf8_lossy(&out.stderr).contains("belong to -phonons"));
    // the spectrum drawn from the one line: a Lorentzian at the optical mode, of the area of the line
    let out = wienx(&dir, &["spectra", "case", "-width", "0.2", "-laser", "532"]);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let drawn: Value = serde_json::from_slice(&out.stdout).expect("one JSON object");
    assert!(drawn.get("infrared").is_none());
    assert_eq!(drawn["raman"]["quantity"], "stokes_intensity");
    assert_eq!(drawn["raman"]["temperature_k"], 300.0);
    let lines = drawn["raman"]["lines"].as_array().expect("lines");
    assert_eq!((lines.len(), &lines[0]["intensity"]), (1, &serde_json::json!(1.0)));
    let mode = lines[0]["frequency"].as_f64().unwrap();
    let grid: Vec<f64> = serde_json::from_value(drawn["frequencies"].clone()).unwrap();
    let curve: Vec<f64> = serde_json::from_value(drawn["raman"]["spectrum"].clone()).unwrap();
    let top = (0..grid.len()).max_by(|&a, &b| curve[a].total_cmp(&curve[b])).unwrap();
    let step = drawn["step_thz"].as_f64().unwrap();
    assert!((grid[top] - mode).abs() <= step && (curve[top] - 2.0 / (std::f64::consts::PI * 0.2)).abs() < 0.01);
    let area: f64 = curve.iter().sum::<f64>() * step;
    assert!((area - 1.0).abs() < 0.03, "{area}");
    let out = wienx(&dir, &["spectra", "case", "-width", "0"]);
    assert!(!out.status.success() && String::from_utf8_lossy(&out.stderr).contains("0.001 to 30"));

    // Born charges asked for as well, with the two displaced unit cells at the same time: they are calculated
    // again (their Berry phases are missing), each in a directory of its own, and their dielectric tensors are
    // those of the cells calculated one after the other above
    let before: Vec<Value> = record
        .iter()
        .filter(|e| e["event"] == "displacement" && e["state"] == "finished" && e["kind"] == "raman")
        .cloned()
        .collect();
    let mut together = with_raman.clone();
    for (at, word) in ["-born", "2,2,2", "-at-once", "2"].into_iter().enumerate() {
        together.insert(7 + at, word);
    }
    let run = wienx(&dir, &together);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let record = events(&dir);
    let at_once = record
        .iter()
        .rfind(|e| e["event"] == "cells_at_once")
        .expect("cells at once");
    assert_eq!(
        (&at_once["cells"], &at_once["pending"]),
        (&serde_json::json!(2), &serde_json::json!(2))
    );
    // the memory the job manager checks is that of the two cells
    let estimate = record.iter().rfind(|e| e["event"] == "estimate").expect("an estimate");
    assert_eq!(estimate["cells_at_once"], 2);
    let after: Vec<&Value> = record
        .iter()
        .filter(|e| e["event"] == "displacement" && e["state"] == "finished" && e["kind"] == "born")
        .collect();
    assert_eq!(after.len(), 2);
    for cell in &before {
        let again = after
            .iter()
            .find(|e| e["number"] == cell["number"])
            .expect("the same cell");
        assert_eq!(again["energy"], cell["energy"]);
        assert_eq!(again["dielectric"]["tensor"], cell["dielectric"]["tensor"]);
        assert!(again["phases"].is_object());
    }
    let result: Value =
        serde_json::from_str(&std::fs::read_to_string(case.join("case.phonons.json")).unwrap()).unwrap();
    assert_eq!(
        result["intensities"],
        serde_json::json!({ "infrared": true, "raman": true })
    );
    // silicon: the charges vanish (acoustic sum rule imposed, and every atom has the same), the activity stays
    let sets = result["gamma"]["sets"].as_array().unwrap();
    assert!((sets[1]["raman_activity"].as_f64().unwrap() - activity).abs() < 1e-9 * activity);
    for number in ["002", "003"] {
        assert!(!case.join(format!("displacement_{number}")).exists());
        assert!(case.join(format!("case_displacement_{number}.scf")).exists());
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// The forces of the displaced cells that the record names as finished, by the number of the cell.
fn forces_of(all: &[Value]) -> std::collections::BTreeMap<u64, (String, Vec<Vec<f64>>)> {
    all.iter()
        .filter(|e| e["event"] == "displacement" && e["state"] == "finished")
        .map(|e| {
            (
                e["number"].as_u64().unwrap(),
                (
                    e["energy"].as_str().unwrap().to_string(),
                    serde_json::from_value(e["forces"].clone()).unwrap(),
                ),
            )
        })
        .collect()
}

#[test]
fn displaced_cells_at_the_same_time_give_what_they_give_one_after_the_other() {
    if phonopy()["available"] != true {
        eprintln!("NOT TESTED: Phonopy is not installed, no phonon calculation ran");
        return;
    }
    // GaAs in its cubic cell of 8 atoms: two displaced cells, one for each element
    let structure = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/reference/gaas/gaas.struct");
    let options = |more: &[&'static str]| -> Vec<&'static str> {
        let mut all = vec!["calculate", "case", "-events", "../events.jsonl", "-phonons", "1,1,1"];
        all.extend(more);
        all.extend(["-init", "-numk", "10", "-red", "3", "-scf", "-ec", "0.0001"]);
        all
    };
    let one = work("gaas-one");
    std::fs::copy(&structure, one.join("case/case.struct")).unwrap();
    let run = wienx(&one, &options(&[]));
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let after_each_other = forces_of(&events(&one));
    assert_eq!(after_each_other.len(), 2);

    // both at once, and asked to stop after the first iteration that is recorded
    let two = work("gaas-two");
    std::fs::copy(&structure, two.join("case/case.struct")).unwrap();
    let mut child = Command::new(env!("CARGO_BIN_EXE_wienx"))
        .args(options(&["-at-once", "2"]))
        .current_dir(two.join("case"))
        .env("OMP_NUM_THREADS", "4")
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null())
        .spawn()
        .unwrap();
    let recorded = |kind: &str| {
        std::fs::read_to_string(two.join("events.jsonl"))
            .unwrap_or_default()
            .lines()
            .filter_map(|l| serde_json::from_str::<Value>(l).ok())
            .filter(|e| e["event"] == kind)
            .collect::<Vec<Value>>()
    };
    let begun = std::time::Instant::now();
    while recorded("iteration").is_empty() {
        assert!(begun.elapsed().as_secs() < 600, "no iteration within ten minutes");
        assert!(
            child.try_wait().unwrap().is_none(),
            "the calculation ended before an iteration"
        );
        std::thread::sleep(std::time::Duration::from_millis(100));
    }
    // each cell in a directory of its own, with the files of a case of the same name
    for number in ["001", "002"] {
        assert!(two.join(format!("case/displacement_{number}/case.struct")).exists());
    }
    std::fs::write(two.join("case/.stop"), "").unwrap();
    child.wait().unwrap();
    let all = events(&two);
    let at_once = all.iter().find(|e| e["event"] == "cells_at_once").unwrap();
    assert_eq!(
        (&at_once["cells"], &at_once["threads_each"]),
        (&serde_json::json!(2), &serde_json::json!(2))
    );
    assert_eq!(all.last().unwrap()["result"], "stopped", "{}", all.last().unwrap());
    assert!(!two.join("case/.stop").exists());
    assert!(forces_of(&all).is_empty());
    // both cells had begun, and both ended after the iteration they were in
    let begun: Vec<u64> = all
        .iter()
        .filter(|e| e["event"] == "displacement" && e["state"] == "started")
        .map(|e| e["number"].as_u64().unwrap())
        .collect();
    assert_eq!(begun.len(), 2);
    let iterations_before = recorded("iteration").len();
    assert!(
        (2..=4).contains(&iterations_before),
        "{iterations_before} iterations before the stop"
    );
    // the memory told to the job manager is that of both cells
    let estimate = all.iter().find(|e| e["event"] == "estimate" && e["cells_at_once"] == 2);
    assert!(estimate.is_some());

    // continued: both cells again, from their start, and the result of the calculation one after the other
    let mut again = options(&["-at-once", "2"]);
    again.insert(2, "-continue");
    let run = wienx(&two, &again);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let all = events(&two);
    let together = forces_of(&all);
    assert_eq!(together.len(), 2);
    for (number, (energy, forces)) in &after_each_other {
        let (same_energy, same_forces) = &together[number];
        assert_eq!(energy, same_energy, "cell {number}");
        for (a, b) in forces.iter().flatten().zip(same_forces.iter().flatten()) {
            assert!((a - b).abs() < 1e-9, "cell {number}: {a} and {b}");
        }
    }
    // the iterations are numbered through, whichever cell they belong to
    let numbers: Vec<u64> = recorded("iteration")[iterations_before..]
        .iter()
        .map(|e| e["number"].as_u64().unwrap())
        .collect();
    let first = numbers[0];
    assert!(
        numbers.iter().enumerate().all(|(i, n)| *n == first + i as u64),
        "{numbers:?}"
    );
    // the same phonons, and what is kept of every cell stands beside the case; the directories are gone
    let read = |dir: &Path| -> Value {
        serde_json::from_str(&std::fs::read_to_string(dir.join("case/case.phonons.json")).unwrap()).unwrap()
    };
    assert_eq!(read(&one)["gamma"]["frequencies"], read(&two)["gamma"]["frequencies"]);
    for number in ["001", "002"] {
        assert!(two.join(format!("case/case_displacement_{number}.scf")).exists());
        assert!(two.join(format!("case/case_displacement_{number}.struct")).exists());
        assert!(!two.join(format!("case/displacement_{number}")).exists());
    }
    let refused = wienx(&two, &options(&["-at-once", "0"]));
    assert!(String::from_utf8_lossy(&refused.stderr).contains("-at-once needs the number of displaced cells"));
    let _ = std::fs::remove_dir_all(&one);
    let _ = std::fs::remove_dir_all(&two);
}
