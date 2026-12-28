//! The mixer in a spin-polarized calculation: the first call of the original program in a cycle of
//! `runsp_lapw` for bcc iron (its copy linked with the BLAS of WIEN2k, recorded with
//! `SP=1 validation/record_mixer.sh`), replayed from the files in `validation/golden/msr1_fe_sp`. It is the
//! first step of the multisecant scheme with the densities of both spins in one vector, from the densities
//! of `dstart` as the old ones. More cases, the state files and later calls are compared by
//! `validation/compare_spin_mixer.py` and `validation/compare_msr1.py`.

use wienx_mixing::run::{run, Down, Files};

fn text(name: &str) -> String {
    let path = format!(
        "{}/../../../validation/golden/msr1_fe_sp/{name}",
        env!("CARGO_MANIFEST_DIR")
    );
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

#[test]
fn first_call_of_a_spin_polarized_cycle_is_that_of_the_original() {
    let (structure, inm, inc, scf, in1) = (
        text("in.struct"),
        text("in.inm"),
        text("in.inc"),
        text("in.scf"),
        text("in.in1"),
    );
    let (valence, core, old) = (text("in.clmvalup"), text("in.clmcorup"), text("in.clmup_old"));
    let down = (text("in.clmvaldn"), text("in.clmcordn"), text("in.clmdn_old"));
    let files = Files {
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
        matrices: None,
        down: Some(Down {
            valence: &down.0,
            core: Some(&down.1),
            semicore: None,
            old: Some(&down.2),
        }),
        inc_of_spins: None,
    };
    let out = run(&files).expect("mixer");
    assert!(out.scf == text("out.scfm"), "case.scfm differs:\n{}", out.scf);
    let (up, dn) = out.spins.as_ref().expect("densities of both spins");
    assert!(*up == text("out.clmup"), "case.clmup differs");
    assert!(*dn == text("out.clmdn"), "case.clmdn differs");
    assert!(out.density == text("out.clmsum"), "case.clmsum differs");
    let state = out.state.as_ref().expect("state of the multisecant scheme");
    let path = format!(
        "{}/../../../validation/golden/msr1_fe_sp/out.broyd2",
        env!("CARGO_MANIFEST_DIR")
    );
    assert!(
        state.histories == std::fs::read(path).expect("out.broyd2"),
        "case.broyd2 differs"
    );
    // The moment is the one the file reports, and the charges of both spins add up to the electrons of iron.
    let moment = out.charges.moment.expect("moment");
    let line = out.scf.lines().find(|l| l.starts_with(":MMTOT:")).expect(":MMTOT");
    let printed: f64 = line.rsplit('=').next().expect("value").trim().parse().expect("number");
    assert!((moment - printed).abs() < 5.1e-6 && moment > 1.5, "{moment} {printed}");
    let electrons: f64 = out
        .charges
        .spins
        .iter()
        .map(|(between, spheres)| between + spheres[0])
        .sum();
    assert!((electrons - 26.0).abs() < 1e-8, "{electrons}");
    assert!((out.charges.interstitial + out.charges.spheres[0] - 26.0).abs() < 1e-8);

    // One spin without the other, or files that do not fit together, are refused with the names of the files.
    let mut broken = files;
    broken.down = Some(Down {
        valence: &down.0,
        core: None,
        semicore: None,
        old: Some(&down.2),
    });
    let message = run(&broken).expect_err("core density of one spin only").to_string();
    assert!(
        message.contains("case.clmcorup") && message.contains("case.clmcordn"),
        "{message}"
    );
    broken.down = Some(Down {
        valence: &down.0,
        core: Some(&down.1),
        semicore: None,
        old: None,
    });
    let message = run(&broken).expect_err("old density of one spin only").to_string();
    assert!(message.contains("case.clmdn_old"), "{message}");
}
