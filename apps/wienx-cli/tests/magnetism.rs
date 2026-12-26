//! The two cycles for magnetic materials beside the plain spin-polarized one, each from the struct file to the
//! converged energy on a coarse k-mesh: an antiferromagnet whose spin down follows from spin up
//! (`wienx scf -afm`, as `runafm_lapw`) and a fixed spin moment (`wienx scf -fsm`, as `runfsm_lapw`). The
//! numbers are those of the original after the same initialisation and with the same options.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn work(name: &str, source: &str) -> PathBuf {
    let inputs = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/reference/magnetism");
    let work = std::env::temp_dir().join(format!("wienx-magnetism-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&work);
    std::fs::create_dir_all(&work).unwrap();
    std::fs::copy(inputs.join(format!("{source}.struct")), work.join("c.struct")).unwrap();
    work
}

fn wienx(work: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_wienx"))
        .args(args)
        .current_dir(work)
        .env("OMP_NUM_THREADS", "2")
        .output()
        .unwrap()
}

fn done(run: &Output) {
    assert!(
        run.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );
}

/// The last line of the record that starts with `label`.
fn last(work: &Path, label: &str) -> String {
    let scf = String::from_utf8_lossy(&std::fs::read(work.join("c.scf")).unwrap()).into_owned();
    scf.lines()
        .rfind(|l| l.starts_with(label))
        .unwrap_or_else(|| panic!("no {label} in the record"))
        .trim_end()
        .to_string()
}

#[test]
fn antiferromagnetic_chromium_as_runafm_lapw() {
    let work = work("afm", "cr_afm");
    done(&wienx(
        &work,
        &["init", "c", "-sp", "-moments", "ud", "-numk", "100", "-rkmax", "7"],
    ));
    let scf = ["scf", "c", "-afm", "-ec", "0.0001", "-i", "40"];
    // without the rules there is no symmetry between the spins to use
    let refused = wienx(&work, &scf);
    assert!(!refused.status.success());
    let message = String::from_utf8_lossy(&refused.stderr).into_owned();
    assert!(message.contains("c.inclmcopy is missing or empty"), "{message}");

    let rules = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/reference/magnetism/cr_afm.inclmcopy");
    // the operation between the spins is found from the structure and the two densities
    let found = wienx(&work, &["afminput", "c", "-find"]);
    done(&found);
    let said = String::from_utf8_lossy(&found.stdout).into_owned();
    assert!(
        said.contains("  1  0  0   0.50000\n  0  1  0   0.50000\n  0  0  1   0.50000"),
        "{said}"
    );
    assert_eq!(
        std::fs::read(work.join("c.inclmcopy")).unwrap(),
        std::fs::read(&rules).unwrap()
    );
    std::fs::remove_file(work.join("c.inclmcopy")).unwrap();
    // or given, the translation between the two atoms: the file of afminput of WIEN2k
    let made = wienx(&work, &["afminput", "c", "-shift", "0.5,0.5,0.5"]);
    done(&made);
    let said = String::from_utf8_lossy(&made.stdout).into_owned();
    assert!(said.contains("c.inclmcopy written"), "{said}");
    assert_eq!(
        std::fs::read(work.join("c.inclmcopy")).unwrap(),
        std::fs::read(&rules).unwrap()
    );
    assert_eq!(
        std::fs::read(work.join("c.inclmcopy_st")).unwrap(),
        std::fs::read(work.join("c.inclmcopy")).unwrap()
    );
    // a second call leaves the rules that are there, and an operation that is none is refused
    done(&wienx(&work, &["afminput", "c", "-shift", "0.5,0.5,0.5"]));
    let refused = wienx(&work, &["afminput", "c", "-shift", "0.25,0,0"]);
    assert!(!refused.status.success());
    let message = String::from_utf8_lossy(&refused.stderr).into_owned();
    assert!(message.contains("where the structure has no atom"), "{message}");
    let run = wienx(&work, &scf);
    done(&run);
    let said = String::from_utf8_lossy(&run.stdout).into_owned();
    assert!(said.contains("Case   1: atom   1   interchanged with   2"), "{said}");
    // runafm_lapw: 15 iterations to this energy and these moments
    assert!(said.contains("converged after 15 iterations"), "{said}");
    assert!(
        last(&work, ":ENE").ends_with("-4203.54543373"),
        "{}",
        last(&work, ":ENE")
    );
    assert!(
        last(&work, ":MMI001").ends_with("=    1.27662"),
        "{}",
        last(&work, ":MMI001")
    );
    assert!(
        last(&work, ":MMI002").ends_with("=   -1.27662"),
        "{}",
        last(&work, ":MMI002")
    );
    assert!(
        last(&work, ":MMTOT").ends_with("=    0.00000"),
        "{}",
        last(&work, ":MMTOT")
    );
    // one diagonalization for both spins
    let read = |name: &str| std::fs::read(work.join(name)).unwrap();
    assert_eq!(read("c.energyup"), read("c.energydn"));
    let dayfile = String::from_utf8_lossy(&read("c.dayfile")).into_owned();
    assert!(
        !dayfile.contains("lapw1 -dn") && !dayfile.contains("lapw2 -dn"),
        "{dayfile}"
    );
    assert_eq!(dayfile.matches(">   clmcopy\t").count(), 15);
    assert_eq!(dayfile.matches(">   clmcopy -sum\t").count(), 15);
    // the structure fits the operation and was left as it is
    assert_eq!(
        String::from_utf8_lossy(&read("c.outputstruct_afm_check")),
        "Case   1: atom   1   interchanged with   2\n"
    );

    // a fixed moment and this symmetry exclude each other
    let both = wienx(&work, &["scf", "c", "-afm", "-fsm", "1", "-i", "1"]);
    assert!(!both.status.success());
    let message = String::from_utf8_lossy(&both.stderr).into_owned();
    assert!(message.contains("zero by symmetry"), "{message}");
    let _ = std::fs::remove_dir_all(&work);
}

#[test]
fn iron_with_a_fixed_spin_moment_as_runfsm_lapw() {
    let work = work("fsm", "fe_bcc");
    done(&wienx(&work, &["init", "c", "-sp", "-numk", "100", "-rkmax", "7"]));
    let in2 = std::fs::read(work.join("c.in2")).unwrap();
    let run = wienx(&work, &["scf", "c", "-fsm", "1.5", "-ec", "0.001", "-i", "40"]);
    done(&run);
    let said = String::from_utf8_lossy(&run.stdout).into_owned();
    // runfsm_lapw -m 1.5: 10 iterations, -2545.57581426 Ry, Fermi energies 0.5965785531 and 0.6545318646 Ry
    assert!(said.contains("converged after 10 iterations"), "{said}");
    let number = |line: String| -> f64 { line.rsplit('=').next().unwrap().trim().parse().unwrap() };
    let energy = number(last(&work, ":ENE"));
    assert!((energy + 2_545.575_814_26).abs() < 2.0e-7, "{energy}");
    assert!((number(last(&work, ":MMTOT")) - 1.5).abs() < 0.001);
    // each spin has its own Fermi energy: the record of spin up and that of spin down
    let part = |name: &str| -> f64 {
        let text = std::fs::read_to_string(work.join(name)).unwrap();
        number(text.lines().find(|l| l.starts_with(":FER")).unwrap().to_string())
    };
    assert!(
        (part("c.scf2up") - 0.596_578_553_1).abs() < 5.0e-8,
        "{}",
        part("c.scf2up")
    );
    assert!(
        (part("c.scf2dn") - 0.654_531_864_6).abs() < 5.0e-8,
        "{}",
        part("c.scf2dn")
    );
    // the input of lapw2 is as it was; those of the two spins have 14 electrons ± 1.5
    let read = |name: &str| std::fs::read(work.join(name)).unwrap();
    assert_eq!(read("c.in2"), in2);
    assert_eq!(read("c.in2_fsm"), in2);
    let electrons = |name: &str| -> String {
        let text = String::from_utf8(read(name)).unwrap();
        text.lines()
            .nth(1)
            .unwrap()
            .split_whitespace()
            .nth(1)
            .unwrap()
            .to_string()
    };
    assert_eq!(
        (electrons("c.in2"), electrons("c.in2up"), electrons("c.in2dn")),
        ("14.0".to_string(), "15.5".to_string(), "12.5".to_string())
    );
    assert!(work.join("c.energyUP").exists() && work.join("c.energyDN").exists());

    // a moment needs two spins and a number
    let wrong = wienx(&work, &["scf", "c", "-fsm", "much", "-i", "1"]);
    assert!(!wrong.status.success());
    let message = String::from_utf8_lossy(&wrong.stderr).into_owned();
    assert!(message.contains("must be a number"), "{message}");
    let _ = std::fs::remove_dir_all(&work);
}
