//! `wienx kmesh`: the k-mesh a calculation would get, counted by the steps of the initialisation.

use std::path::PathBuf;
use std::process::Command;

#[test]
fn silicon_meshes_are_counted_and_refused_as_kgen_does() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden");
    let work = std::env::temp_dir().join(format!("wienx-kmesh-test-{}", std::process::id()));
    let run = |args: &[&str]| {
        let _ = std::fs::remove_dir_all(&work);
        std::fs::create_dir_all(&work).unwrap();
        std::fs::copy(root.join("bands_si/si.struct"), work.join("si.struct")).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_wienx"))
            .arg("kmesh")
            .arg("si")
            .args(args)
            .current_dir(&work)
            .output()
            .unwrap();
        let last = |bytes: &[u8]| String::from_utf8_lossy(bytes).lines().last().unwrap_or("").to_string();
        (out.status.success(), last(&out.stdout), last(&out.stderr))
    };
    let json = |args: &[&str]| -> serde_json::Value {
        let (ok, line, errors) = run(args);
        assert!(ok, "{args:?}: {errors}");
        serde_json::from_str(&line).unwrap_or_else(|_| panic!("{line}"))
    };
    // fcc silicon: 29 k-points for 8 x 8 x 8, as kgen of WIEN2k gives for 512 k-points
    let mesh = json(&["-numk", "0", "8", "8", "8"]);
    assert_eq!(mesh["divisions"], serde_json::json!([8, 8, 8]));
    assert_eq!(
        (mesh["points"].as_u64(), mesh["irreducible"].as_u64()),
        (Some(512), Some(29))
    );
    assert_eq!((mesh["lattice"].as_str(), mesh["atoms"].as_u64()), (Some("F"), Some(2)));
    // the same mesh asked for by its number of points, and with the symmetry looked for first
    let by_number = json(&["-sgroup", "-numk", "512"]);
    assert_eq!(by_number["divisions"], mesh["divisions"]);
    assert_eq!(by_number["irreducible"], mesh["irreducible"]);
    assert_eq!(
        json(&["-numk", "0", "4", "4", "4", "-nokshift"])["irreducible"].as_u64(),
        Some(8)
    );
    // every irreducible count is at most the whole mesh
    assert!(mesh["irreducible"].as_u64() <= mesh["points"].as_u64());

    // the cubic lattice takes no unequal divisions; no mesh named is an error too
    let (ok, _, errors) = run(&["-numk", "0", "8", "8", "4"]);
    assert!(!ok && errors.contains("equal divisions"), "{errors}");
    let (ok, _, errors) = run(&[]);
    assert!(!ok && errors.contains("-numk"), "{errors}");
    let _ = std::fs::remove_dir_all(&work);
}
