//! Hubbard U in a calculation: `wienx calculate -hubbard` against four iterations of `runsp_lapw -orb` of
//! WIEN2k 24.1 on fcc nickel (U = 0.50 Ry, J = 0.07 Ry on the d shell, fully localized limit).

use serde_json::Value;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

/// 0.50 Ry and 0.07 Ry in eV, as the settings give them.
const SHELL: &str = "Ni:d:6.802846561497:0.95239851860958";

fn golden() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden/hubbard_ni")
}

fn work(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("wienx-hubbard-test-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("case")).unwrap();
    std::fs::copy(golden().join("ni.struct"), dir.join("case/case.struct")).unwrap();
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

fn numbers(text: &str) -> Vec<f64> {
    text.split_whitespace().filter_map(|w| w.parse().ok()).collect()
}

#[test]
fn four_iterations_with_hubbard_u_are_those_of_the_original() {
    let dir = work("cycle");
    let run = wienx(
        &dir,
        &[
            "calculate",
            "case",
            "-events",
            "../events.jsonl",
            "-hubbard",
            SHELL,
            "-dc",
            "fll",
            "-init",
            "-sp",
            "-numk",
            "200",
            "-scf",
            "-ec",
            "0.000000001",
            "-i",
            "4",
        ],
    );
    // the limit cannot be reached in four iterations: the calculation ends as not converged
    assert!(!run.status.success(), "{}", String::from_utf8_lossy(&run.stdout));
    let read = |name: &str| std::fs::read_to_string(dir.join("case").join(name)).unwrap();
    // the inputs as init_orb_lapw writes them, U and J in Ry
    let inorb = read("case.inorb");
    let lines: Vec<&str> = inorb.lines().collect();
    assert_eq!(numbers(lines[0])[..3], [1.0, 1.0, 0.0]);
    assert_eq!(numbers(lines[2])[..3], [1.0, 1.0, 2.0]);
    assert_eq!(numbers(lines[3])[0], 1.0);
    assert_eq!(numbers(lines[4])[..2], [0.5, 0.07]);
    assert_eq!(read("case.indm"), read("case.indmc"));
    assert_eq!(numbers(read("case.indm").lines().nth(2).unwrap())[..3], [1.0, 1.0, 2.0]);
    // energies, charge distances, moments and the energy of the orbital potential, line by line
    let scf = read("case.scf");
    let theirs = std::fs::read_to_string(golden().join("runsp_lapw_orb.txt")).unwrap();
    for label in [":ENE", ":DIS", ":EORB", ":MMTOT"] {
        let of = |text: &str| -> Vec<String> {
            text.lines()
                .filter(|l| l.starts_with(label))
                .map(String::from)
                .collect()
        };
        let (ours, wanted) = (of(&scf), of(&theirs));
        assert!(!wanted.is_empty(), "no lines {label} in the golden file");
        assert_eq!(ours, wanted, "{label}");
    }
    // the first iteration has no density matrix and no orbital potential: three iterations with :EORB
    assert_eq!(scf.matches(":ITE").count(), 4);
    assert_eq!(scf.lines().filter(|l| l.starts_with(":EORB")).count(), 6);
    // the mixed density matrix of spin up after the last iteration
    let (ours, wanted) = (
        numbers(&read("case.dmatup")),
        numbers(&std::fs::read_to_string(golden().join("dmatup")).unwrap()),
    );
    assert_eq!(ours.len(), wanted.len());
    let worst = ours.iter().zip(&wanted).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    assert!(worst < 1e-9, "density matrix differs by {worst:e}");
    // the record of events tells what was applied, in both units
    let events: Vec<Value> = std::fs::read_to_string(dir.join("events.jsonl"))
        .unwrap()
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect();
    let told = events
        .iter()
        .find(|e| e["event"] == "hubbard")
        .expect("the event hubbard");
    assert_eq!(told["double_counting"], "fll");
    let shell = &told["shells"][0];
    assert_eq!(
        (shell["atom"].as_u64(), shell["name"].as_str(), shell["shell"].as_str()),
        (Some(1), Some("Ni"), Some("d"))
    );
    assert!(
        (shell["u_ry"].as_f64().unwrap() - 0.5).abs() < 1e-12 && (shell["j_ry"].as_f64().unwrap() - 0.07).abs() < 1e-12
    );
    assert_eq!(events.last().unwrap()["result"], "not_converged");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The force of the orbital potential (`forb` of lapw2) in the total forces: a cell of one Ni and one O atom,
/// both free along z, against `runsp_lapw -orb -ec 0.00001 -fc 0.5` of WIEN2k 24.1.
#[test]
fn forces_with_hubbard_u_are_those_of_the_original() {
    let golden = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden/hubbard_forces_nio");
    let dir = work("forces");
    std::fs::copy(golden.join("nio.struct"), dir.join("case/case.struct")).unwrap();
    let run = wienx(
        &dir,
        &[
            "calculate",
            "case",
            "-events",
            "../events.jsonl",
            "-hubbard",
            SHELL,
            "-init",
            "-sp",
            "-numk",
            "200",
            "-scf",
            "-ec",
            "0.00001",
            "-fc",
            "0.5",
        ],
    );
    assert!(
        run.status.success(),
        "{}{}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );
    let scf = std::fs::read_to_string(dir.join("case/case.scf")).unwrap();
    let theirs = std::fs::read_to_string(golden.join("runsp_lapw_orb_fc.txt")).unwrap();
    let last = |text: &str, label: &str| -> Vec<Vec<f64>> {
        text.lines()
            .filter(|l| l.starts_with(label))
            .map(|l| numbers(l.split_once(':').unwrap().1.split_once(':').unwrap().1))
            .collect()
    };
    // the same iterations, the energies within what a different rounding of the last digit gives
    let (ours, wanted) = (last(&scf, ":ENE"), last(&theirs, ":ENE"));
    assert_eq!(ours.len(), wanted.len(), "iterations");
    for (n, (a, b)) in ours.iter().zip(&wanted).enumerate() {
        assert!(
            (a[0] - b[0]).abs() < 2.5e-8,
            "energy of iteration {}: {} against {}",
            n + 1,
            a[0],
            b[0]
        );
    }
    // total forces of both atoms, mRy/bohr; the part of the orbital potential in them is 1.3 mRy/bohr
    for label in [":FGL001", ":FGL002"] {
        let of = |text: &str| -> Vec<f64> {
            let line = text
                .lines()
                .rfind(|l| l.starts_with(label) && l.contains("total forces"))
                .unwrap_or_else(|| panic!("no total force {label}"));
            numbers(line.split_once(':').unwrap().1.split_once(':').unwrap().1)
        };
        let (a, b) = (of(&scf), of(&theirs));
        assert_eq!(a.len(), 3, "{label}");
        assert!(b[2].abs() > 5.0, "{label}: the golden force is not zero");
        for (x, y) in a.iter().zip(&b) {
            assert!((x - y).abs() < 1e-4, "{label}: {a:?} against {b:?}");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn hubbard_u_is_refused_where_the_orbital_potential_is_not_available() {
    let dir = work("refused");
    let said = |args: &[&str]| {
        let run = wienx(&dir, args);
        assert!(!run.status.success(), "{args:?}");
        String::from_utf8_lossy(&run.stderr).to_string()
    };
    // before anything is calculated
    assert!(said(&["calculate", "case", "-hubbard", SHELL, "-init", "-numk", "50"]).contains("spin-polarized"));
    assert!(said(&[
        "calculate",
        "case",
        "-hubbard",
        SHELL,
        "-init",
        "-sp",
        "-scf",
        "-fsm",
        "1"
    ])
    .contains("fixed spin moment"));
    assert!(
        said(&["calculate", "case", "-hubbard", SHELL, "-afm", "auto", "-init", "-sp"]).contains("antiferromagnet")
    );
    assert!(said(&["calculate", "case", "-dc", "amf", "-init", "-sp"]).contains("-dc belongs to -hubbard"));
    assert!(said(&["calculate", "case", "-hubbard", "Ni:d:0.5:0.9", "-init", "-sp"]).contains("above U"));
    assert!(!dir.join("case/case.in0").exists(), "nothing was initialised");
    // an element that is not in the structure, and a shell that is no correlated shell: after the initialisation
    let other = said(&["calculate", "case", "-hubbard", "Fe:d:4", "-init", "-sp", "-numk", "50"]);
    assert!(
        other.contains("no atom of the element 'fe'") && other.contains("Ni"),
        "{other}"
    );
    let shell = said(&["calculate", "case", "-hubbard", "Ni:f:4", "-init", "-sp", "-numk", "50"]);
    assert!(shell.contains("f shells begin at La"), "{shell}");
    // and the cycle by itself needs its inputs
    let _ = std::fs::remove_file(dir.join("case/case.inorb"));
    assert!(said(&["scf", "case", "-orb"]).contains("inorb"));
    let _ = std::fs::remove_dir_all(&dir);
}
