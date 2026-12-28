//! The multisecant scheme MSR1 for silicon: the first two calls of the mixer in a cycle of the original program
//! (its copy linked with the BLAS of WIEN2k, recorded with `validation/record_mixer.sh`), replayed from the
//! files in `validation/golden/msr1_si`. Both calls are reproduced byte for byte, the state files included;
//! later calls, which need the singular values of small matrices, agree to rounding and are compared by
//! `validation/compare_msr1.py`.

use wienx_mixing::run::{run, Files, Output};

fn path(name: &str) -> String {
    format!(
        "{}/../../../validation/golden/msr1_si/{name}",
        env!("CARGO_MANIFEST_DIR")
    )
}

fn text(name: &str) -> String {
    std::fs::read_to_string(path(name)).unwrap_or_else(|e| panic!("{name}: {e}"))
}

fn bytes(name: &str) -> Vec<u8> {
    std::fs::read(path(name)).unwrap_or_else(|e| panic!("{name}: {e}"))
}

struct First {
    out: Output,
    structure: String,
    inm: String,
    inc: String,
}

fn first() -> First {
    let (structure, inm, inc) = (text("1/in.struct"), text("1/in.inm"), text("1/in.inc"));
    let (scf, valence, core, old, in1) = (
        text("1/in.scf"),
        text("1/in.clmval"),
        text("1/in.clmcor"),
        text("1/in.clmsum_old"),
        text("1/in.in1"),
    );
    let out = run(&Files {
        structure: &structure,
        inm: &inm,
        inc: &inc,
        scf: &scf,
        valence: &valence,
        core: Some(&core),
        semicore: None,
        superposed_core: false,
        old: Some(&old),
        history: Some(b""),
        histories: None,
        steps: &|_| None,
        in1: Some(&in1),
        in1c: None,
        restart_mark: false,
        step_limit: None,
        down: None,
        matrices: None,
        inc_of_spins: None,
    })
    .expect("first step");
    First {
        out,
        structure,
        inm,
        inc,
    }
}

#[test]
fn first_step_as_the_original() {
    let f = first();
    assert_eq!(f.out.scf, text("1/out.scfm"));
    let state = f.out.state.expect("state");
    assert_eq!(state.step.as_ref().map(|s| s.0), Some(1));
    assert!(state.delete.is_none() && state.in1.is_none());
    // The positions get their precise block in this call.
    assert!(f.out.structure.is_some());
}

#[test]
fn second_step_with_one_memory_as_the_original() {
    let f = first();
    let state = f.out.state.expect("state");
    let structure = f.out.structure.unwrap_or(f.structure);
    let (scf, valence, core, in1) = (
        text("2/in.scf"),
        text("2/in.clmval"),
        text("2/in.clmcor"),
        text("2/in.in1"),
    );
    let (number, file) = state.step.expect("file of the first step");
    let steps = move |n: usize| (n == number).then(|| file.clone());
    let files = Files {
        structure: &structure,
        inm: &f.inm,
        inc: &f.inc,
        scf: &scf,
        valence: &valence,
        core: Some(&core),
        semicore: None,
        superposed_core: false,
        old: Some(&f.out.density),
        history: Some(&state.main),
        histories: Some(&state.histories),
        steps: &steps,
        in1: Some(&in1),
        in1c: None,
        restart_mark: false,
        step_limit: None,
        down: None,
        matrices: None,
        inc_of_spins: None,
    };
    let out = run(&files).expect("second step");
    assert_eq!(out.scf, text("2/out.scfm"));
    assert!(out.density == text("2/out.clmsum"), "case.clmsum differs");
    let next = out.state.expect("state");
    assert!(next.main == bytes("2/out.broyd1"), "case.broyd1 differs");
    assert!(next.histories == bytes("2/out.broyd2"), "case.broyd2 differs");
    let (number, file) = next.step.expect("file of the second step");
    assert_eq!(number, 2);
    assert!(file == bytes("2/out.broyd2002"), "case.broyd2002 differs");
    assert_eq!(next.in1, Some((false, text("2/out.in1"))));
    assert!(next.delete.is_none() && out.structure.is_none());

    // Without the file of the first step there is nothing to continue from.
    let error = run(&Files {
        steps: &|_| None,
        ..files
    })
    .expect_err("refused");
    assert!(error.to_string().contains("broyd"), "{error}");
}
