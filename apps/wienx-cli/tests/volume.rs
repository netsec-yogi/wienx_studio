//! The series of volumes and the equation of state: `wienx optimize` and `wienx eosfit` against the files of
//! `x optimize` and `x eosfit` of WIEN2k 24.1, and `wienx calculate -volumes` on silicon.

use serde_json::Value;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn golden() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden")
}

fn work(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("wienx-volume-test-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::copy(golden().join("bands_si/si.struct"), dir.join("si.struct")).unwrap();
    dir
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

fn events(dir: &Path) -> Vec<Value> {
    std::fs::read_to_string(dir.join("events.jsonl"))
        .unwrap()
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect()
}

/// The events of one kind and state.
fn of<'a>(events: &'a [Value], kind: &str, state: Option<&str>) -> Vec<&'a Value> {
    events
        .iter()
        .filter(|e| e["event"] == kind && state.is_none_or(|s| e["state"] == s))
        .collect()
}

#[test]
fn struct_files_and_fit_are_those_of_the_original() {
    let dir = work("files");
    let gold = golden().join("optimize_si");
    let run = wienx(&dir, &["optimize", "si", "-volumes", "-5,3.33,10"]);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    for name in [
        "si_initial.struct",
        "si_vol___-5.00.struct",
        "si_vol____3.33.struct",
        "si_vol___10.00.struct",
    ] {
        assert_eq!(
            std::fs::read(dir.join(name)).unwrap(),
            std::fs::read(gold.join(name)).unwrap(),
            "{name}"
        );
    }
    // the template is used the next time, as by the original
    std::fs::write(dir.join("si.struct"), "changed\n").unwrap();
    let again = wienx(&dir, &["optimize", "si", "-volumes", "-5"]);
    assert!(String::from_utf8_lossy(&again.stdout).contains("using si_initial.struct as template"));
    assert_eq!(
        std::fs::read(dir.join("si_vol___-5.00.struct")).unwrap(),
        std::fs::read(gold.join("si_vol___-5.00.struct")).unwrap()
    );
    assert!(!wienx(&dir, &["optimize", "si"]).status.success());

    // the energies of run_lapw of WIEN2k at five volumes, and what x eosfit made of them:
    // V0,B(GPa),BP,E0       276.9574        89.4435         3.5450      -1160.138865
    std::fs::copy(gold.join("si.vol"), dir.join("si.vol")).unwrap();
    let fit = wienx(&dir, &["eosfit", "si"]);
    assert!(fit.status.success(), "{}", String::from_utf8_lossy(&fit.stderr));
    let text = std::fs::read_to_string(dir.join("si.outputeos")).unwrap();
    let line = text.lines().find(|l| l.starts_with("V0 (bohr**3)")).unwrap();
    let found: Vec<f64> = line.split_whitespace().filter_map(|w| w.parse().ok()).collect();
    let original = std::fs::read_to_string(gold.join("si.outputeos_wien2k")).unwrap();
    let theirs: Vec<f64> = original
        .lines()
        .find(|l| l.contains("V0,B(GPa),BP,E0"))
        .unwrap()
        .split_whitespace()
        .filter_map(|w| w.parse().ok())
        .collect();
    assert_eq!(theirs, [276.9574, 89.4435, 3.5450, -1_160.138_865]);
    assert!((found[0] - theirs[0]).abs() < 1.01e-4, "{line}");
    // the bulk modulus with the constant of the original, 14703.6 GPa per Ry/bohr^3
    assert!(
        (found[1] * 14_703.6 / 14_710.507_6 - theirs[1]).abs() < 1.01e-4,
        "{line}"
    );
    assert!((found[2] - theirs[2]).abs() < 1.01e-4, "{line}");
    assert!((found[3] - theirs[3]).abs() < 1.01e-6, "{line}");
    // second order: B' is 4 and said so
    let second = wienx(&dir, &["eosfit", "si", "-eos", "2"]);
    assert!(String::from_utf8_lossy(&second.stdout).contains("BP = 4 (second order)"));
    assert!(!wienx(&dir, &["eosfit", "si", "-eos", "5"]).status.success());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_series_of_volumes_ends_at_the_minimum_of_its_fit_and_goes_on_after_an_interruption() {
    let dir = work("series");
    let case = dir.join("si");
    std::fs::create_dir_all(&case).unwrap();
    std::fs::rename(dir.join("si.struct"), case.join("si.struct")).unwrap();
    let options = [
        "calculate",
        "si",
        "-events",
        "../events.jsonl",
        "-volumes",
        "-2,4,10,16",
        "-refine",
        "2",
        "-vtol",
        "0.5",
        "-init",
        "-numk",
        "10",
        "-scf",
        "-ec",
        "0.00001",
    ];
    let run = wienx(&case, &options);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let all = events(&dir);
    let finished = of(&all, "volume", Some("finished"));
    let changes: Vec<f64> = finished.iter().map(|e| e["change_percent"].as_f64().unwrap()).collect();
    assert_eq!(changes[..4], [-2.0, 4.0, 10.0, 16.0]);
    // calculations at the fitted minimum follow (one, or two if the first moved the minimum), and the case is
    // left there
    assert!(finished.len() == 5 || finished.len() == 6, "{changes:?}");
    assert_eq!(
        (&finished[3]["refinement"], &finished[4]["refinement"]),
        (&Value::Bool(false), &Value::Bool(true))
    );
    let fits = of(&all, "eos", None);
    assert_eq!(fits.len(), finished.len() - 3);
    assert_eq!(
        (&fits[0]["final"], &fits[fits.len() - 1]["final"]),
        (&Value::Bool(false), &Value::Bool(true))
    );
    let last = fits[fits.len() - 1];
    assert_eq!(last["points"].as_array().unwrap().len(), finished.len());
    assert_eq!(last["curve"].as_array().unwrap().len(), 61);
    assert_eq!(
        (&last["bracketed"], &last["settled"]),
        (&Value::Bool(true), &Value::Bool(true))
    );
    // silicon in PBE on this coarse mesh
    let (v0, b0, bp) = (
        last["volume"].as_f64().unwrap(),
        last["bulk_modulus_gpa"].as_f64().unwrap(),
        last["derivative"].as_f64().unwrap(),
    );
    assert!(
        (290.0..310.0).contains(&v0) && (50.0..110.0).contains(&b0) && (2.0..8.0).contains(&bp),
        "{last}"
    );
    let at_the_end = *changes.last().unwrap();
    assert!((at_the_end - last["change_percent"].as_f64().unwrap()).abs() < 0.5);
    let a0 = last["lattice"][0].as_f64().unwrap();
    assert!(
        (a0.powi(3) / 4.0 - v0).abs() < 1e-6 * v0,
        "the fcc cell holds a quarter of the cube"
    );
    assert!((last["lattice_angstrom"][0].as_f64().unwrap() - a0 * 0.529_177_210_903).abs() < 1e-12);
    // every iteration names its volume, and the numbers of the iterations run on
    let iterations = of(&all, "iteration", None);
    assert!(iterations.iter().all(|i| i["volume"].as_u64().is_some()));
    assert!(iterations
        .windows(2)
        .all(|w| w[1]["number"].as_u64() == w[0]["number"].as_u64().map(|n| n + 1)));
    // the files: the struct file of the last volume is the one of the case, every volume kept its case.scf
    let name = format!("si_vol_{:_>7}", format!("{at_the_end:.2}"));
    // (the mixer adds the positions with all their digits behind the last line, as the mixer of WIEN2k does)
    let of_the_volume = std::fs::read(case.join(format!("{name}.struct"))).unwrap();
    assert!(std::fs::read(case.join("si.struct"))
        .unwrap()
        .starts_with(&of_the_volume));
    assert_eq!(
        std::fs::read(case.join("si.scf")).unwrap(),
        std::fs::read(case.join(format!("{name}.scf"))).unwrap()
    );
    assert!(case.join("si_vol___-2.00.scf").exists() && case.join("si_vol___-2.00.clmsum").exists());
    assert_eq!(
        std::fs::read_to_string(case.join("si.vol")).unwrap().lines().count(),
        finished.len()
    );
    let report = std::fs::read_to_string(case.join("si.outputeos")).unwrap();
    assert!(report.contains("minimum within the volumes calculated"), "{report}");
    // the fit of the event is the one wienx eosfit makes of case.vol
    let again = wienx(&case, &["eosfit", "si"]);
    let line = String::from_utf8_lossy(&again.stdout)
        .lines()
        .find(|l| l.starts_with("V0 (bohr**3)"))
        .unwrap()
        .to_string();
    let refit: Vec<f64> = line.split_whitespace().filter_map(|w| w.parse().ok()).collect();
    assert!(
        (refit[0] - v0).abs() < 1e-4 && (refit[1] - b0).abs() < 1e-4,
        "{line} {last}"
    );

    // interrupted after the second volume: -continue keeps the two and goes on with the third
    let record = std::fs::read_to_string(dir.join("events.jsonl")).unwrap();
    let mut kept = String::new();
    let mut done = 0;
    for line in record.lines() {
        kept.push_str(line);
        kept.push('\n');
        if line.contains(r#""event":"volume""#) && line.contains(r#""state":"finished""#) {
            done += 1;
            if done == 2 {
                break;
            }
        }
    }
    std::fs::write(dir.join("events.jsonl"), &kept).unwrap();
    let mut continued = vec!["calculate", "si", "-continue"];
    continued.extend(&options[2..]);
    let run = wienx(&case, &continued);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let all = events(&dir);
    let position = all.iter().position(|e| e["event"] == "continued").unwrap();
    assert_eq!(all[position]["initialisation"], "kept");
    let begun: Vec<u64> = of(&all[position..], "volume", Some("started"))
        .iter()
        .map(|e| e["number"].as_u64().unwrap())
        .collect();
    assert_eq!(begun[..3], [3, 4, 5]);
    let after = of(&all, "volume", Some("finished"));
    assert!(after.len() >= 5);
    // the same volumes give the same energies again (to the convergence of the cycle), and the same minimum
    for (first, second) in finished.iter().zip(&after).take(5) {
        assert_eq!(first["change_percent"], second["change_percent"]);
        assert!((first["energy"].as_f64().unwrap() - second["energy"].as_f64().unwrap()).abs() < 2e-5);
    }
    let fit = of(&all, "eos", None).last().copied().unwrap().clone();
    assert!((fit["volume"].as_f64().unwrap() - v0).abs() < 0.005 * v0, "{fit}");
    assert_eq!(all.last().unwrap()["result"], "converged");

    // interrupted within the first volume, when case.struct already is the file of that volume: the series
    // still starts from the struct file of the initialisation (one iteration is enough to see it)
    let template = std::fs::read(case.join("si_initial.struct")).unwrap();
    let first = std::fs::read(case.join("si_vol___-2.00.struct")).unwrap();
    let begun: String = record
        .lines()
        .take_while(|line| !(line.contains(r#""event":"volume""#) && line.contains(r#""state":"finished""#)))
        .map(|line| format!("{line}\n"))
        .collect();
    assert!(begun.contains(r#""state":"started""#));
    std::fs::write(dir.join("events.jsonl"), &begun).unwrap();
    std::fs::copy(case.join("si_vol___16.00.struct"), case.join("si.struct")).unwrap();
    let mut short = continued.clone();
    let ec = short.iter().position(|o| *o == "-ec").unwrap();
    short.splice(ec..ec + 2, ["-i", "1"]);
    let run = wienx(&case, &short);
    assert_eq!(run.status.code(), Some(1), "{}", String::from_utf8_lossy(&run.stderr));
    assert_eq!(std::fs::read(case.join("si_initial.struct")).unwrap(), template);
    assert_eq!(std::fs::read(case.join("si_vol___-2.00.struct")).unwrap(), first);
    assert!(std::fs::read(case.join("si.struct")).unwrap().starts_with(&first));
    let all = events(&dir);
    assert_eq!(all.last().unwrap()["result"], "not_converged");
    assert!(of(&all, "volume", Some("finished")).is_empty() && of(&all, "eos", None).is_empty());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn what_cannot_be_a_series_is_refused_before_a_cycle_runs() {
    let dir = work("refused");
    // options that do not make a series: refused before anything is written
    for (options, word) in [
        (vec!["-volumes", "-5,0,5"], "at least 4 volumes"),
        (vec!["-volumes", "-5,0,5,x"], "not a change of the volume"),
        (vec!["-volumes", "-5,0,5,10", "-eos", "4"], "the order is 2 or 3"),
        (vec!["-eos", "3"], "belong to -volumes"),
        (vec!["-volumes", "-5,0,5,10", "-afm", "0.5,0.5,0.5"], "-afm"),
    ] {
        let mut args = vec!["calculate", "si"];
        args.extend(options);
        let run = wienx(&dir, &args);
        let message = String::from_utf8_lossy(&run.stderr).to_string();
        assert!(!run.status.success() && message.contains(word), "{args:?}: {message}");
        assert!(
            !dir.join("si.struct_given").exists(),
            "{args:?} began the initialisation"
        );
    }
    // spheres that overlap at the smallest volume: refused after the initialisation, before the first cycle
    let run = wienx(
        &dir,
        &[
            "calculate",
            "si",
            "-events",
            "events.jsonl",
            "-volumes",
            "-45,-30,-15,0",
            "-init",
            "-numk",
            "10",
        ],
    );
    let message = String::from_utf8_lossy(&run.stderr).to_string();
    assert!(!run.status.success(), "{message}");
    assert!(
        message.contains("with the volume changed by -45 per cent the spheres of atoms") && message.contains("-red"),
        "{message}"
    );
    let all = events(&dir);
    assert!(of(&all, "volume", None).is_empty() && of(&all, "iteration", None).is_empty());
    assert_eq!(all.last().unwrap()["result"], "failed");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_series_of_ratios_has_the_files_of_the_original_and_ends_at_the_minimum_of_its_fit() {
    let dir = work("ratios");
    let gold = golden().join("optimize_mg");
    std::fs::copy(gold.join("mg.struct"), dir.join("mg.struct")).unwrap();
    // the struct files of x optimize, choice 2
    let run = wienx(&dir, &["optimize", "mg", "-coa", "-3,0,2.5"]);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    for name in [
        "mg_initial.struct",
        "mg_coa___-3.00.struct",
        "mg_coa____0.00.struct",
        "mg_coa____2.50.struct",
    ] {
        assert_eq!(
            std::fs::read(dir.join(name)).unwrap(),
            std::fs::read(gold.join(name)).unwrap(),
            "{name}"
        );
        std::fs::remove_file(dir.join(name)).unwrap();
    }
    // what is not a series of ratios: refused before anything is written
    for (options, word) in [
        (vec!["-coa", "-3,3"], "at least 3 ratios"),
        (vec!["-coa", "-3,0,3", "-eos", "2"], "belong to -volumes"),
        (vec!["-ctol", "0.1"], "-ctol to -coa"),
    ] {
        let mut args = vec!["calculate", "mg"];
        args.extend(options);
        let run = wienx(&dir, &args);
        let message = String::from_utf8_lossy(&run.stderr).to_string();
        assert!(!run.status.success() && message.contains(word), "{args:?}: {message}");
        assert!(
            !dir.join("mg.struct_given").exists(),
            "{args:?} began the initialisation"
        );
    }
    // a cubic lattice has no ratio to vary: said after the initialisation, before a cycle
    let cubic = wienx(
        &dir,
        &[
            "calculate",
            "si",
            "-events",
            "cubic.jsonl",
            "-coa",
            "-2,0,2",
            "-init",
            "-numk",
            "10",
        ],
    );
    let message = String::from_utf8_lossy(&cubic.stderr).to_string();
    assert!(!cubic.status.success() && message.contains("a = b = c"), "{message}");
    // the series: three ratios, then the minimum of the parabola through them
    let run = wienx(
        &dir,
        &[
            "calculate",
            "mg",
            "-events",
            "events.jsonl",
            "-coa",
            "-4,0,4",
            "-init",
            "-numk",
            "100",
            "-fermit",
            "0.008",
            "-scf",
            "-ec",
            "0.00001",
        ],
    );
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let record = events(&dir);
    let points = of(&record, "volume", Some("finished"));
    assert!(points.len() == 3 || points.len() == 4, "{}", points.len());
    assert!(points.iter().all(|p| p["vary"] == "ratio"));
    let ratio = 9.8464 / 6.0649;
    for (point, change) in points.iter().zip([-4.0, 0.0, 4.0]) {
        assert_eq!(point["change_percent"], change);
        assert!((point["ratio"].as_f64().unwrap() - ratio * (1.0 + change / 100.0)).abs() < 1e-6);
        // the volume stays that of the structure given, to the digits of the struct file
        let volume = point["volume"].as_f64().unwrap();
        assert!(
            (volume / points[0]["volume"].as_f64().unwrap() - 1.0).abs() < 1e-6,
            "{volume}"
        );
    }
    // the energy at the ratio given lies below those at both ends: the minimum is between them
    let energy = |n: usize| points[n]["energy"].as_f64().unwrap();
    assert!(energy(1) < energy(0) && energy(1) < energy(2));
    let fits = of(&record, "shape", None);
    let first = fits[0];
    assert_eq!(
        (&first["degree"], &first["overdetermined"]),
        (&serde_json::json!(2), &serde_json::json!(false))
    );
    let minimum = first["change_percent"].as_f64().unwrap();
    assert!(first["bracketed"] == true && minimum.abs() < 2.0, "{minimum}");
    // the lattice parameters at the minimum have its ratio and the volume of the structure
    let lattice: Vec<f64> = serde_json::from_value(first["lattice"].clone()).unwrap();
    assert!((lattice[2] / lattice[0] - first["ratio"].as_f64().unwrap()).abs() < 1e-9);
    assert!((lattice[0] * lattice[1] * lattice[2] / (6.0649 * 6.0649 * 9.8464) - 1.0).abs() < 1e-6);
    let last = fits[fits.len() - 1];
    assert_eq!(last["final"], true);
    if points.len() == 4 {
        // the refinement was calculated at the minimum of the first fit, to two decimals
        assert!(points[3]["refinement"] == true);
        assert!((points[3]["change_percent"].as_f64().unwrap() - minimum).abs() <= 0.005 + 1e-9);
        assert_eq!(last["points"].as_array().unwrap().len(), 4);
    } else {
        // the ratio calculated last already was the minimum
        assert_eq!(first["settled"], true);
    }
    let report = std::fs::read_to_string(dir.join("mg.outputcoa")).unwrap();
    assert!(report.contains("minimum within the ratios calculated"), "{report}");
    for name in ["mg_coa___-4.00.scf", "mg_coa____4.00.clmsum", "mg_coa____0.00.struct"] {
        assert!(dir.join(name).exists(), "{name}");
    }
    assert_eq!(record.last().unwrap()["result"], "converged");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn volumes_and_ratios_together_have_the_files_of_the_original_and_a_harmonic_surface() {
    let dir = work("grid");
    let gold = golden().join("optimize_mg");
    std::fs::copy(gold.join("mg.struct"), dir.join("mg.struct")).unwrap();
    // the struct files of x optimize, choice 8: every volume at every ratio
    let run = wienx(&dir, &["optimize", "mg", "-volumes", "-5,0,6.5", "-coa", "-3,0,4"]);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let mut names = vec!["mg_initial.struct".to_string()];
    for volume in ["__-5.00", "___0.00", "___6.50"] {
        for ratio in ["__-3.00", "___0.00", "___4.00"] {
            names.push(format!("mg_v+c_{volume}{ratio}.struct"));
        }
    }
    for name in &names {
        assert_eq!(
            std::fs::read(dir.join(name)).unwrap(),
            std::fs::read(gold.join(name)).unwrap(),
            "{name}"
        );
        std::fs::remove_file(dir.join(name)).unwrap();
    }
    // what is not a grid: refused before anything is written
    for (options, word) in [
        (vec!["-volumes", "-4,0,4", "-coa", "-3,3"], "at least 3 ratios"),
        (vec!["-volumes", "-4,4", "-coa", "-3,0,3"], "at least 3 volumes"),
        (vec!["-volumes", "-4,0,4", "-coa", "-3,0,3", "-eos", "2"], "-eos"),
        (
            vec!["-volumes", "-4,0,4", "-coa", "-3,0,3", "-positions", "bfgs"],
            "not validated",
        ),
    ] {
        let mut args = vec!["calculate", "mg"];
        args.extend(options);
        let run = wienx(&dir, &args);
        let message = String::from_utf8_lossy(&run.stderr).to_string();
        assert!(!run.status.success() && message.contains(word), "{args:?}: {message}");
        assert!(
            !dir.join("mg.struct_given").exists(),
            "{args:?} began the initialisation"
        );
    }
    // the grid: three volumes at three ratios, then the minimum of the surface
    let run = wienx(
        &dir,
        &[
            "calculate",
            "mg",
            "-events",
            "events.jsonl",
            "-volumes",
            "-4,0,4",
            "-coa",
            "-4,0,4",
            "-init",
            "-numk",
            "100",
            "-fermit",
            "0.008",
            "-scf",
            "-ec",
            "0.00001",
        ],
    );
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let record = events(&dir);
    let points = of(&record, "volume", Some("finished"));
    assert_eq!(points.len(), 10, "nine points of the grid and one refinement");
    assert!(points.iter().all(|p| p["vary"] == "both"));
    // volume outer, ratio inner, as the original writes its job
    let order: Vec<(f64, f64)> = points[..9]
        .iter()
        .map(|p| {
            (
                p["change_percent"].as_f64().unwrap(),
                p["ratio_change_percent"].as_f64().unwrap(),
            )
        })
        .collect();
    assert_eq!(order[..4], [(-4.0, -4.0), (-4.0, 0.0), (-4.0, 4.0), (0.0, -4.0)]);
    // the ratio is changed at constant volume, the volume at constant ratio
    let volume = |p: &Value| p["volume"].as_f64().unwrap();
    let ratio = |p: &Value| p["ratio"].as_f64().unwrap();
    assert!((volume(points[0]) / volume(points[2]) - 1.0).abs() < 1e-6);
    assert!((ratio(points[0]) / ratio(points[3]) - 1.0).abs() < 1e-6);
    assert!((volume(points[8]) / volume(points[4]) - 1.04).abs() < 1e-5);
    assert!((ratio(points[8]) / ratio(points[4]) - 1.04).abs() < 1e-6);
    let surfaces = of(&record, "surface", None);
    assert_eq!(
        surfaces.len(),
        2,
        "one surface after the grid, one after the refinement"
    );
    let (first, last) = (surfaces[0], surfaces[1]);
    assert_eq!(first["final"], false);
    assert_eq!(last["final"], true);
    assert_eq!(first["minimum"], true);
    assert_eq!(first["bracketed"], true);
    assert_eq!(first["overdetermined"], true);
    assert_eq!(first["points"].as_array().unwrap().len(), 9);
    assert_eq!(last["points"].as_array().unwrap().len(), 10);
    assert_eq!(first["grid"]["energies"].as_array().unwrap().len(), 25);
    // hcp magnesium: the minimum is near the structure given (a 6.0649, c 9.8464 bohr)
    let lattice: Vec<f64> = first["lattice"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_f64().unwrap())
        .collect();
    assert!(
        (lattice[0] - 6.05).abs() < 0.05 && (lattice[2] - 9.80).abs() < 0.12,
        "{lattice:?}"
    );
    // the surface of the event is the least-squares one: its gradient of the squared differences vanishes, which
    // here is checked by the sum of the differences (the constant term) and their moments in a and c
    let differences: Vec<(f64, f64, f64)> = first["points"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| {
            (
                p["lattice"][0].as_f64().unwrap() - lattice[0],
                p["lattice"][2].as_f64().unwrap() - lattice[2],
                p["difference"].as_f64().unwrap(),
            )
        })
        .collect();
    let sigma = (differences.iter().map(|d| d.2 * d.2).sum::<f64>() / 8.0).sqrt();
    assert!((sigma - first["sigma"].as_f64().unwrap()).abs() < 1e-12);
    for moment in [
        differences.iter().map(|d| d.2).sum::<f64>(),
        differences.iter().map(|d| d.2 * d.0 * d.0).sum::<f64>(),
        differences.iter().map(|d| d.2 * d.1 * d.1).sum::<f64>(),
        differences.iter().map(|d| d.2 * d.0 * d.1).sum::<f64>(),
    ] {
        assert!(moment.abs() < 1e-9, "{moment:e}");
    }
    // the refinement is calculated at the minimum of the first surface, to two decimals of the changes
    let refined = points[9];
    assert_eq!(refined["refinement"], true);
    assert!(
        (refined["change_percent"].as_f64().unwrap() - first["change_percent"].as_f64().unwrap()).abs() <= 0.005001
    );
    assert!(
        (refined["ratio_change_percent"].as_f64().unwrap() - first["ratio_change_percent"].as_f64().unwrap()).abs()
            <= 0.005001
    );
    // the files of parabolfit_lapw, and the surface again from them
    let energies = std::fs::read_to_string(dir.join("mg.ene")).unwrap();
    let parameters = std::fs::read_to_string(dir.join("mg.latparam")).unwrap();
    assert_eq!(energies.lines().count(), 10);
    assert_eq!(parameters.lines().next().unwrap(), "    6.064900    9.452544");
    let report = std::fs::read_to_string(dir.join("mg.outputvc")).unwrap();
    assert!(
        report.contains("E = x1 + x2(a-x3)^2 + x4(c-x5)^2 + x6(a-x3)(c-x5)"),
        "{report}"
    );
    let again = wienx(&dir, &["parabolfit", "mg"]);
    assert!(again.status.success(), "{}", String::from_utf8_lossy(&again.stderr));
    let printed = String::from_utf8_lossy(&again.stdout).to_string();
    assert!(
        printed.contains("Fitparameter are") && printed.contains("Sigma:"),
        "{printed}"
    );
    // the calculation is left at the point calculated last, the refinement
    let left = std::fs::read_to_string(dir.join("mg.struct")).unwrap();
    let fourth = left.lines().nth(3).unwrap();
    let a: f64 = fourth[..10].trim().parse().unwrap();
    assert!((a - refined["lattice"][0].as_f64().unwrap()).abs() < 1e-6, "{fourth}");
}
