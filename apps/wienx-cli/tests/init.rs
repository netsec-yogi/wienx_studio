//! `wienx init` on gallium arsenide against the files that `init_lapw -b -prec 0` of WIEN2k 24.1 leaves
//! (recorded by `validation/compare_init.py`, with the dstart whose `tau_mode` is defined, see defect D-18).

use std::path::PathBuf;
use std::process::Command;

const FILES: [&str; 16] = [
    "struct_nn",
    "struct",
    "inst",
    "in0",
    "in1c",
    "in2c",
    "inc",
    "inm",
    "inq",
    "klist",
    "kgen",
    "clmsum",
    "in0_std",
    "in1_st",
    "in2_st",
    "struct_orig",
];

#[test]
fn gallium_arsenide_as_init_lapw() {
    let golden = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden/init_gaas");
    let work = std::env::temp_dir().join(format!("wienx-init-test-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&work);
    let case = work.join("c");
    std::fs::create_dir_all(&case).unwrap();
    std::fs::copy(golden.join("input.struct"), case.join("c.struct")).unwrap();
    let run = Command::new(env!("CARGO_BIN_EXE_wienx"))
        .args(["init", "c", "-prec", "0"])
        .current_dir(&case)
        .output()
        .unwrap();
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    for name in FILES {
        let ours = std::fs::read(case.join(format!("c.{name}"))).unwrap_or_else(|_| panic!("c.{name} is missing"));
        let theirs = std::fs::read(golden.join(format!("c.{name}"))).unwrap();
        assert!(ours == theirs, "c.{name} differs from the file of init_lapw");
    }
    assert_eq!(
        std::fs::read(case.join("new_super.clmsum")).unwrap(),
        std::fs::read(golden.join("c.clmsum")).unwrap()
    );
    for absent in ["c.in1", "c.in2", ".lcore", "c.struct_init"] {
        assert!(!case.join(absent).exists(), "{absent} must not exist");
    }
    std::fs::remove_dir_all(&work).unwrap();
}

/// `wienx instgen -ask dn` against the file that `instgen_lapw -s -ask` writes for the answers d and n.
#[test]
fn configurations_with_a_moment_for_each_atom_as_instgen_lapw() {
    let golden = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden/init_gaas");
    let work = std::env::temp_dir().join(format!("wienx-instgen-test-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&work);
    std::fs::create_dir_all(&work).unwrap();
    std::fs::copy(golden.join("input.struct"), work.join("c.struct")).unwrap();
    let run = |options: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_wienx"))
            .args(["instgen", "c"])
            .args(options)
            .current_dir(&work)
            .output()
            .unwrap()
    };
    assert!(run(&["-ask", "dn"]).status.success());
    assert!(std::fs::read(work.join("c.inst")).unwrap() == std::fs::read(golden.join("c.inst_ask_dn")).unwrap());
    // without options: the file of the initialisation
    assert!(run(&[]).status.success());
    assert!(std::fs::read(work.join("c.inst")).unwrap() == std::fs::read(golden.join("c.inst")).unwrap());
    // one answer too many, or a letter that is none of the three
    for wrong in ["udn", "ux"] {
        let refused = run(&["-ask", wrong]);
        assert_eq!(refused.status.code(), Some(2), "{wrong}");
    }
    std::fs::remove_dir_all(&work).unwrap();
}
