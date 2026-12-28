//! `wienx lapwso` and `wienx lapw2 -so` on silicon against the files that `x lapw1`, `x lapwso` and
//! `x lapw2 -c -so` of WIEN2k 24.1 leave for the same potential (that of the band structure test) and the same
//! `case.inso`.

use std::path::PathBuf;
use std::process::Command;

/// The numbers of a text, in order.
fn numbers(text: &str) -> Vec<f64> {
    text.split(|c: char| c.is_whitespace() || c == '=' || c == ':')
        .filter_map(|word| word.parse().ok())
        .collect()
}

#[test]
fn silicon_as_lapwso_and_lapw2_so() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden");
    let golden = root.join("so_si");
    let work = std::env::temp_dir().join(format!("wienx-so-test-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&work);
    std::fs::create_dir_all(&work).unwrap();
    let copy = |from: &str, name: &str| {
        std::fs::copy(root.join(format!("{from}/si.{name}")), work.join(format!("si.{name}"))).unwrap();
    };
    for name in ["struct", "vsp", "vns"] {
        copy("bands_si", name);
    }
    for name in ["in1", "in2", "klist", "kgen"] {
        copy("dos_si", name);
    }
    copy("so_si", "inso");
    // as init_so_lapw: the input of lapw2c is that of lapw2
    std::fs::copy(work.join("si.in2"), work.join("si.in2c")).unwrap();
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
    let read = |dir: &PathBuf, name: &str| std::fs::read_to_string(dir.join(format!("si.{name}"))).unwrap();
    ok(&["lapw1", "si"]);
    ok(&["lapwso", "si"]);
    assert_eq!(
        read(&work, "scfso"),
        read(&golden, "scfso"),
        "si.scfso is not the file of the original"
    );
    // the eigenvalues follow those of lapw1, which agree with the original's to about 1e-10 Ry
    let (ours, theirs) = (read(&work, "energyso"), read(&golden, "energyso"));
    assert_eq!(ours.lines().count(), theirs.lines().count());
    let mut states = 0;
    for (a, b) in ours.lines().zip(theirs.lines()).skip(4) {
        let (x, y) = (numbers(a), numbers(b));
        assert_eq!(x.len(), y.len(), "{a:?} against {b:?}");
        for (p, q) in x.iter().zip(&y) {
            assert!((p - q).abs() < 1e-8, "{a:?} against {b:?}");
        }
        states += usize::from(x.len() == 2);
    }
    assert!(states > 250, "{states} eigenvalues compared");
    // every state of silicon is twofold degenerate (inversion and time reversal)
    let pairs: Vec<f64> = ours.lines().skip(5).take(8).map(|l| numbers(l)[1]).collect();
    for pair in pairs.chunks(2) {
        assert!((pair[0] - pair[1]).abs() < 1e-9, "{pair:?}");
    }
    for name in [
        "vectorso",
        "vectorsodn",
        "normsoup",
        "normsodn",
        "energydum",
        "energysodn",
        "outputso",
    ] {
        assert!(
            work.join(format!("si.{name}")).metadata().unwrap().len() > 0,
            "si.{name}"
        );
    }

    ok(&["lapw2", "si", "-so"]);
    let (ours, theirs) = (read(&work, "scf2"), read(&golden, "scf2"));
    assert_eq!(ours.lines().count(), theirs.lines().count());
    for (a, b) in ours.lines().zip(theirs.lines()) {
        let (x, y) = (numbers(a), numbers(b));
        assert_eq!(x.len(), y.len(), "{a:?} against {b:?}");
        for (p, q) in x.iter().zip(&y) {
            assert!((p - q).abs() < 2e-7, "{a:?} against {b:?}");
        }
    }
    assert!(ours.contains(":SUM  :"), "{ours}");
    assert!(work.join("si.clmval").metadata().unwrap().len() > 0);

    // what is not there yet says so
    let (success, errors) = wienx(&["lapw2", "si", "-so", "-qtl"]);
    assert!(!success && errors.contains("not available yet"), "{errors}");
    let (success, errors) = wienx(&["lapwso", "si", "-orb"]);
    assert!(!success, "{errors}");
    let _ = std::fs::remove_dir_all(&work);
}
