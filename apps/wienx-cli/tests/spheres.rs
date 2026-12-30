//! Sphere radii given by hand and the check of the spheres by nn: `wienx spheres`, and `wienx calculate` with
//! `-rmt` and `-nn` among the options of its initialisation.

use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn work(name: &str, structure: &str) -> PathBuf {
    let golden = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden");
    let dir = std::env::temp_dir().join(format!("wienx-spheres-test-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let case = dir.join("c");
    std::fs::create_dir_all(&case).unwrap();
    std::fs::copy(golden.join(structure), case.join("c.struct")).unwrap();
    dir
}

fn wienx(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_wienx"))
        .args(args)
        .current_dir(dir.join("c"))
        .env("OMP_NUM_THREADS", "2")
        .env("RAYON_NUM_THREADS", "2")
        .output()
        .unwrap()
}

fn last(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).lines().last().unwrap_or("").to_string()
}

/// The radii of the inequivalent atoms of a struct file.
fn radii(file: &Path) -> Vec<f64> {
    std::fs::read_to_string(file)
        .unwrap()
        .lines()
        .filter(|l| l.contains("NPT=") && l.contains("RMT="))
        .map(|l| {
            let after = &l[l.find("RMT=").unwrap() + 4..];
            after.split_whitespace().next().unwrap().parse().unwrap()
        })
        .collect()
}

#[test]
fn radii_by_hand_go_to_the_atoms_named_and_nn_says_what_overlaps() {
    // zinc blende SiGe with the atoms moved off their sites: nearest neighbours 4.0873 bohr apart
    let dir = work("preview", "forces_sige/sige.struct");
    let answer = |args: &[&str]| -> Value {
        std::fs::copy(
            PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden/forces_sige/sige.struct"),
            dir.join("c/c.struct"),
        )
        .unwrap();
        let mut all = vec!["spheres", "c"];
        all.extend(args);
        let run = wienx(&dir, &all);
        assert!(run.status.success(), "{args:?}: {}", last(&run.stderr));
        serde_json::from_str(&last(&run.stdout)).unwrap()
    };
    // nothing asked: the radii of the file, the estimate of setrmt beside them, nn with the factor 2
    let plain = answer(&[]);
    assert_eq!(plain["factor"], 2.0);
    assert_eq!(plain["radii_from"], "file");
    let atoms = plain["atoms"].as_array().unwrap();
    assert_eq!(atoms.len(), 2);
    assert_eq!(
        (
            &atoms[0]["element"],
            &atoms[0]["atomic_number"],
            &atoms[1]["element"],
            &atoms[1]["atomic_number"]
        ),
        (&json!("Si"), &json!(14), &json!("Ge"), &json!(32))
    );
    assert_eq!(
        (atoms[0]["rmt"].as_f64(), atoms[1]["rmt"].as_f64()),
        (Some(2.0), Some(2.0))
    );
    assert_eq!(
        (atoms[0]["estimate"].as_f64(), atoms[1]["estimate"].as_f64()),
        (Some(1.93), Some(2.13))
    );
    assert_eq!(
        (&atoms[0]["by_hand"], &plain["valid"], &plain["regrouped"]),
        (&json!(false), &json!(true), &json!(false))
    );
    let nearest = &atoms[0]["nearest"];
    assert_eq!((&nearest["atom"], &nearest["name"]), (&json!(2), &json!("Ge")));
    assert!((nearest["distance"].as_f64().unwrap() - 4.087_29).abs() < 1e-5);
    assert!((nearest["gap"].as_f64().unwrap() - 0.087_29).abs() < 1e-5);
    // one Ge near, three a little farther: nn lists them with the twelve Si only for a larger factor
    let shells = |v: &Value| -> Vec<(u64, u64)> {
        v["atoms"][0]["neighbours"]
            .as_array()
            .unwrap()
            .iter()
            .map(|n| (n["atom"].as_u64().unwrap(), n["count"].as_u64().unwrap()))
            .collect()
    };
    assert_eq!(shells(&plain), [(2, 1), (2, 3), (1, 12)]);
    assert_eq!(shells(&answer(&["-nn", "1.5"])), [(2, 1), (2, 3)]);
    assert!(plain["output"]
        .as_str()
        .unwrap()
        .contains("SUMS TO 4.00000  LT.  NN-DIST= 4.08729"));

    // with setrmt first the radii are its; one radius by hand leaves the other atom as it was
    let set = answer(&["-setrmt", "-rmt", "2:Ge:2.05"]);
    assert_eq!(set["radii_from"], "setrmt");
    assert_eq!(
        (set["atoms"][0]["rmt"].as_f64(), set["atoms"][1]["rmt"].as_f64()),
        (Some(1.93), Some(2.05))
    );
    assert_eq!(
        (&set["atoms"][0]["by_hand"], &set["atoms"][1]["by_hand"]),
        (&json!(false), &json!(true))
    );
    assert_eq!(radii(&dir.join("c/c.struct")), [1.93, 2.05]);

    // spheres that overlap are told with their pair, and no radius is changed
    let over = answer(&["-rmt", "1:Si:2.0,2:Ge:2.2"]);
    assert_eq!(over["valid"], false);
    let pair = &over["overlaps"][0];
    assert_eq!(pair["atoms"], json!([1, 2]));
    assert!((pair["by"].as_f64().unwrap() - 0.112_71).abs() < 1e-5);
    assert_eq!(
        (&over["atoms"][0]["status"], &over["atoms"][1]["status"]),
        (&json!("invalid"), &json!("invalid"))
    );
    assert_eq!(over["overlaps"].as_array().unwrap().len(), 1);
    assert_eq!(radii(&dir.join("c/c.struct")), [2.0, 2.2]);
    assert!(over["output"]
        .as_str()
        .unwrap()
        .contains("SUMS TO 4.20000 GT NNN-DIST= 4.08729"));
    // a sphere much smaller than setrmt would choose is pointed out, not refused
    let small = answer(&["-rmt", "1:Si:1.2"]);
    assert_eq!(
        (&small["valid"], &small["atoms"][0]["status"]),
        (&json!(true), &json!("warning"))
    );

    // radii for other atoms than those of the file are refused before anything is written
    for (list, told) in [
        ("1:Ge:2.0", "in the struct file it is Si"),
        ("3:Si:2.0", "has 2 inequivalent atoms"),
        ("1:Si:9", "between 0.3 and 5 bohr"),
        ("1:Si", "ATOM:ELEMENT:RADIUS"),
    ] {
        let run = wienx(&dir, &["spheres", "c", "-rmt", list]);
        assert!(
            !run.status.success() && last(&run.stderr).contains(told),
            "{list}: {}",
            last(&run.stderr)
        );
    }
    let run = wienx(&dir, &["spheres", "c", "-nn", "0.5"]);
    assert!(!run.status.success() && last(&run.stderr).contains("from 1 to 10"));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_calculation_keeps_the_radii_given_by_hand_at_every_volume_and_refuses_overlapping_ones() {
    let dir = work("series", "bands_si/si.struct");
    let calculate = |rmt: &str, more: &[&str]| {
        let mut options = vec!["calculate", "c", "-events", "../events.jsonl"];
        options.extend(more);
        options.extend(["-init", "-numk", "10", "-rmt", rmt, "-nn", "3", "-scf", "-ec", "0.001"]);
        wienx(&dir, &options)
    };
    // silicon: the atoms are 4.4428 bohr apart; spheres of 2.3 overlap, and the calculation ends before the
    // symmetry is set up, with the pair named
    let refused = calculate("1:Si:2.3", &[]);
    assert!(!refused.status.success());
    let message = last(&refused.stderr);
    assert!(
        message.contains("spheres overlap") && message.contains("radii together 4.6000"),
        "{message}"
    );
    assert!(!dir.join("c/c.in1").exists() && !dir.join("c/c.outputs").exists());
    // radii by hand with a reduction of the radii, or above what a high precision takes: refused, not changed
    let both = wienx(&dir, &["calculate", "c", "-init", "-rmt", "1:Si:2.0", "-red", "3"]);
    assert!(
        last(&both.stderr).contains("do not go together"),
        "{}",
        last(&both.stderr)
    );
    let high = wienx(&dir, &["calculate", "c", "-init", "-prec", "2", "-rmt", "1:Si:2.4"]);
    assert!(
        last(&high.stderr).contains("take no sphere above 2.35 bohr"),
        "{}",
        last(&high.stderr)
    );

    // a series of volumes with a radius of 2.0 where the file has 2.1
    let run = calculate("1:Si:2.0", &["-volumes", "-6,-2,2,6", "-refine", "0"]);
    assert!(run.status.success(), "{}", last(&run.stderr));
    let events: Vec<Value> = std::fs::read_to_string(dir.join("events.jsonl"))
        .unwrap()
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect();
    let spheres: Vec<&Value> = events.iter().filter(|e| e["event"] == "spheres").collect();
    assert!(!spheres.is_empty());
    for found in &spheres {
        assert_eq!(
            (found["atoms"][0]["rmt"].as_f64(), &found["atoms"][0]["by_hand"]),
            (Some(2.0), &json!(true))
        );
        assert_eq!((&found["factor"], &found["valid"]), (&json!(3.0), &json!(true)));
    }
    let volumes = events
        .iter()
        .filter(|e| e["event"] == "volume" && e["state"] == "finished")
        .count();
    assert_eq!(volumes, 4);
    // every struct file of the series has the radius given: none was set anew on the way
    let mut seen = 0;
    for entry in std::fs::read_dir(dir.join("c")).unwrap() {
        let path = entry.unwrap().path();
        if path.extension().is_some_and(|e| e == "struct") {
            assert_eq!(radii(&path), [2.0], "{}", path.display());
            seen += 1;
        }
    }
    assert!(seen >= 1);
    // the file that was given is kept as it was
    assert_eq!(radii(&dir.join("c/c.struct_given")), [2.1]);
    let _ = std::fs::remove_dir_all(&dir);
}
