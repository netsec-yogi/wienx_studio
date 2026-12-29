//! The optics chain on silicon against optic, joint and kram of WIEN2k 24.1 (validation/golden/optic_si: the
//! files of the original after its cycle with 200 k-points, and what its three programs wrote with the
//! templates), and the static dielectric tensor that `wienx epsilon` makes from the same density.

use serde_json::json;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn golden() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden/optic_si")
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

fn done(dir: &Path, args: &[&str]) -> String {
    let run = wienx(dir, args);
    assert!(
        run.status.success(),
        "{args:?}: {}{}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );
    String::from_utf8_lossy(&run.stdout).into_owned()
}

fn with_files(name: &str, extensions: &[&str]) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("wienx-optics-test-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    for extension in extensions {
        std::fs::copy(
            golden().join(format!("si.{extension}")),
            dir.join(format!("si.{extension}")),
        )
        .unwrap();
    }
    dir
}

/// The numbers of the lines that are no comments.
fn rows(text: &str) -> Vec<Vec<f64>> {
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| l.split_whitespace().map(|w| w.parse().unwrap()).collect())
        .collect()
}

/// The products of `case.symmat`: (3X, 2I4, 9E13.6) below the heads of the k-points.
fn products(text: &str) -> Vec<f64> {
    text.lines()
        .skip(1)
        .filter(|l| !l.contains("KP:") && !l.trim().is_empty())
        .flat_map(|l| {
            (0..(l.len() - 11) / 13)
                .map(|i| l[11 + 13 * i..24 + 13 * i].trim().parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        })
        .collect()
}

#[test]
fn matrix_elements_and_dielectric_function_are_those_of_the_original() {
    let original = |extension: &str| std::fs::read_to_string(golden().join(format!("si.{extension}"))).unwrap();
    // optic, with what the original leaves out left out
    let dir = with_files("optic", &["struct", "in1", "vsp", "vector", "inop"]);
    done(&dir, &["optic", "si", "-as-wien2k"]);
    let (ours, theirs) = (
        products(&std::fs::read_to_string(dir.join("si.symmat")).unwrap()),
        products(&original("symmat")),
    );
    assert_eq!(ours.len(), theirs.len());
    let worst = ours.iter().zip(&theirs).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    assert!(worst <= 1e-5, "case.symmat differs by {worst}");
    let _ = std::fs::remove_dir_all(&dir);
    // joint on the files of the original: pi is a single precision number there (5.6e-8)
    let dir = with_files("joint", &["struct", "injoint", "symmat", "weight", "kgen"]);
    done(&dir, &["joint", "si"]);
    let (ours, theirs) = (
        rows(&std::fs::read_to_string(dir.join("si.joint")).unwrap()),
        rows(&original("joint")),
    );
    assert_eq!(ours.len(), theirs.len());
    let largest = theirs.iter().map(|r| r[1].abs()).fold(0.0, f64::max);
    for (a, b) in ours.iter().zip(&theirs) {
        assert_eq!(a[0], b[0], "the energies differ");
        assert!(
            (a[1] - b[1]).abs() <= 2e-7 * largest && (a[2] - b[2]).abs() <= 2e-7 * largest,
            "{a:?} {b:?}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
    // kram on case.joint of the original: the same file, but for blanks at the ends of the lines
    let dir = with_files("kram", &["inkram", "joint"]);
    let said = done(&dir, &["kram", "si"]);
    let trimmed = |text: &str| text.lines().map(str::trim_end).collect::<Vec<_>>().join("\n");
    assert_eq!(
        trimmed(&std::fs::read_to_string(dir.join("si.epsilon")).unwrap()),
        trimmed(&original("epsilon"))
    );
    assert!(said.contains("static limit of Re_eps_xx without broadening"), "{said}");
    // the template of case.inkram with its Drude term switched on has one plasma frequency for two columns
    std::fs::write(dir.join("si.inkram"), "  0.1\n  0.0\n  1\n 12.60\n  0.20\n").unwrap();
    let refused = wienx(&dir, &["kram", "si"]);
    let message = String::from_utf8_lossy(&refused.stderr).to_string();
    assert!(
        !refused.status.success() && message.contains("a plasma frequency and a damping for each of the 2 columns"),
        "{message}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn the_static_dielectric_tensor_of_silicon() {
    let dir = with_files(
        "epsilon",
        &["struct", "in1", "in2", "vsp", "vns", "clmsum", "klist", "kgen"],
    );
    let said = done(&dir, &["epsilon", "si", "-k", "200", "-de", "2.0"]);
    let found: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("si.epsilon0.json")).unwrap()).unwrap();
    let at = |i: usize, j: usize| found["tensor"][i][j].as_f64().unwrap();
    // cubic: one number, nothing off the diagonal; with so few k-points it is far from converged, and the
    // number is the one of this mesh
    assert!(
        (at(0, 0) - at(1, 1)).abs() < 1e-8 && (at(0, 0) - at(2, 2)).abs() < 1e-8,
        "{found}"
    );
    assert!(
        at(0, 1).abs() < 1e-8 && at(0, 2).abs() < 1e-8 && at(1, 2).abs() < 1e-8,
        "{found}"
    );
    assert!((at(0, 0) - 14.7).abs() < 0.3, "{found}");
    assert_eq!(found["kpoints"], 200);
    assert_eq!(found["spins"][0]["full_bands"], 4);
    assert_eq!(found["valence_electrons"], 8.0);
    let counted = found["sum_rule_electrons"].as_f64().unwrap();
    assert!(counted > 6.0 && counted < 8.0, "{counted}");
    assert!(said.contains("independent particles"), "{said}");
    // the files of the cycle are put back
    for extension in ["in1", "klist", "kgen"] {
        assert_eq!(
            std::fs::read(dir.join(format!("si.{extension}"))).unwrap(),
            std::fs::read(golden().join(format!("si.{extension}"))).unwrap(),
            "si.{extension}"
        );
    }
    // the transitions on a mesh three times finer, with the bands and matrix elements between the k-points from
    // k.p: lapw1, lapw2, optic and joint on that mesh of 15 x 15 x 15 have 12.889 (and 14.66 on the 200 k-points)
    let said = done(&dir, &["epsilon", "si", "-k", "200", "-de", "2.0", "-finer", "3"]);
    let finer: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("si.epsilon0.json")).unwrap()).unwrap();
    let value = finer["tensor"][0][0].as_f64().unwrap();
    assert!((value - 12.889).abs() < 0.03, "{value}");
    assert!((value - finer["tensor"][2][2].as_f64().unwrap()).abs() < 1e-8);
    let mesh = &finer["transitions_mesh"];
    assert_eq!(mesh["refinement"], 3);
    assert_eq!(mesh["divisions"], serde_json::json!([15, 15, 15]));
    assert_eq!(
        (&mesh["kpoints"], &mesh["irreducible_kpoints"]),
        (&serde_json::json!(3375), &serde_json::json!(120))
    );
    assert_eq!(
        (&finer["kpoints"], &finer["irreducible_kpoints"]),
        (&serde_json::json!(200), &serde_json::json!(10))
    );
    // five k-points along a reciprocal vector are few for all bands up to 2 Ry: said
    let rms = mesh["rms_difference_at_neighbours_ry"].as_f64().unwrap();
    assert!(rms > 0.007 && rms < 0.012, "{rms}");
    assert_eq!(mesh["neighbours_met"], false);
    assert!(
        said.contains("summed on 3375 k-points") && said.contains("take more k-points"),
        "{said}"
    );
    let gap = finer["gap_ry"].as_f64().unwrap();
    assert!((gap - 0.04242).abs() < 2e-4, "{gap}");
    assert!(found["transitions_mesh"].is_null());
    for extension in ["in1", "klist", "kgen"] {
        assert_eq!(
            std::fs::read(dir.join(format!("si.{extension}"))).unwrap(),
            std::fs::read(golden().join(format!("si.{extension}"))).unwrap(),
            "si.{extension} after -finer"
        );
    }
    // options that do not exist, and settings out of range
    for (args, word) in [
        (
            vec!["epsilon", "si", "-finer", "16"],
            "-finer needs a whole number from 1 to 15",
        ),
        (vec!["epsilon", "si", "-k", "5"], "from 10 to 1000000"),
        (vec!["epsilon", "si", "-de", "0.1"], "0.5 to 50"),
        (vec!["epsilon", "si", "-so"], "does not know the option"),
    ] {
        let out = wienx(&dir, &args);
        let message = String::from_utf8_lossy(&out.stderr).to_string();
        assert!(!out.status.success() && message.contains(word), "{word}: {message}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn the_optical_spectra_of_silicon() {
    let dir = with_files(
        "spectra",
        &["struct", "in1", "in2", "vsp", "vns", "clmsum", "klist", "kgen"],
    );
    let said = done(&dir, &["optics", "si", "-numk", "200", "-de", "2.0", "-gamma", "0.05"]);
    assert!(
        said.contains("si.optics.json holds the spectra up to 27.21 eV"),
        "{said}"
    );
    let found: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("si.optics.json")).unwrap()).unwrap();
    assert!(
        found["approximation"]
            .as_str()
            .unwrap()
            .contains("independent particles"),
        "{found}"
    );
    // cubic: one component stands for the three, and nothing off the diagonal is written
    let components = found["components"].as_array().unwrap();
    assert_eq!(components.len(), 1, "{}", found["components"]);
    let only = &components[0];
    assert_eq!(
        (&only["label"], &only["diagonal"]),
        (&json!("xx = yy = zz"), &json!(true))
    );
    let energies: Vec<f64> = found["energies_ev"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| e.as_f64().unwrap())
        .collect();
    let of = |key: &str| -> Vec<f64> {
        only[key]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_f64().unwrap())
            .collect()
    };
    for key in [
        "epsilon_re",
        "epsilon_im",
        "conductivity",
        "absorption",
        "loss",
        "refractive_index",
        "extinction",
        "reflectivity",
    ] {
        assert_eq!(of(key).len(), energies.len(), "{key}");
    }
    // what the file says about itself
    assert_eq!(
        (&found["kpoints"], &found["metal"], &found["intraband"]),
        (&json!(200), &json!(false), &json!(false))
    );
    assert_eq!(
        (&found["broadening_ev"], &found["shift_ev"]),
        (&json!(0.05), &json!(0.0))
    );
    let complete = found["complete_up_to_ev"].as_f64().unwrap();
    assert!(
        (complete - 2.0 * 13.605_698).abs() < 1e-3 && energies.last().unwrap() <= &(complete + 1e-9),
        "{complete}"
    );
    // the static value is the one wienx epsilon finds on the same mesh (the test above: 14.7 within 0.3)
    let fixed = only["static"].as_f64().unwrap();
    assert!((fixed - 14.7).abs() < 0.3, "{fixed}");
    // the curves are those of the file of kram, row by row: energy, Re, Im of the first column
    let table = rows(&std::fs::read_to_string(dir.join("si.epsilon")).unwrap());
    let (re, im) = (of("epsilon_re"), of("epsilon_im"));
    for (i, energy) in energies.iter().enumerate() {
        let row = &table[i];
        assert!((row[0] - energy).abs() < 1e-5, "{row:?} {energy}");
        assert!(
            (row[1] - re[i]).abs() < 1e-5 * re[i].abs().max(1.0),
            "{row:?} {}",
            re[i]
        );
        assert!(
            (row[2] - im[i]).abs() < 1e-5 * im[i].abs().max(1.0),
            "{row:?} {}",
            im[i]
        );
    }
    // n and k are the root of epsilon, the reflectivity that of normal incidence, the loss -Im 1/epsilon
    let (n, k, r, loss) = (of("refractive_index"), of("extinction"), of("reflectivity"), of("loss"));
    for i in (0..energies.len()).step_by(17) {
        assert!(
            (n[i] * n[i] - k[i] * k[i] - re[i]).abs() < 1e-8 * re[i].abs().max(1.0),
            "n, k at {i}"
        );
        assert!(
            (2.0 * n[i] * k[i] - im[i]).abs() < 1e-8 * im[i].abs().max(1.0),
            "n, k at {i}"
        );
        let normal = ((n[i] - 1.0).powi(2) + k[i] * k[i]) / ((n[i] + 1.0).powi(2) + k[i] * k[i]);
        assert!((r[i] - normal).abs() < 1e-10, "reflectivity at {i}");
        assert!(
            (loss[i] - im[i] / (re[i] * re[i] + im[i] * im[i])).abs() < 1e-10,
            "loss at {i}"
        );
    }
    // the files of the cycle are put back
    for extension in ["in1", "klist", "kgen"] {
        assert_eq!(
            std::fs::read(dir.join(format!("si.{extension}"))).unwrap(),
            std::fs::read(golden().join(format!("si.{extension}"))).unwrap(),
            "si.{extension}"
        );
    }
    // a shift moves the absorption edge up, and no static value is given with it
    done(&dir, &["optics", "si", "-numk", "200", "-de", "2.0", "-shift", "1.0"]);
    let shifted: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("si.optics.json")).unwrap()).unwrap();
    assert_eq!(
        (&shifted["shift_ev"], &shifted["components"][0]["static"]),
        (&json!(1.0), &serde_json::Value::Null)
    );
    // what is refused: no k-points, values out of range, options that do not exist
    for (args, word) in [
        (vec!["optics", "si"], "optics needs -numk N"),
        (vec!["optics", "si", "-numk", "5"], "from 10 to 1000000"),
        (vec!["optics", "si", "-numk", "200", "-gamma", "9"], "from 0 to 5"),
        (vec!["optics", "si", "-numk", "200", "-shift", "-1"], "from 0 to 20"),
        (vec!["optics", "si", "-numk", "200", "-so"], "does not know the option"),
        (
            vec!["optics", "si", "-numk", "200", "-drude", "0.1"],
            "no band is filled in part",
        ),
        (vec!["calculate", "si", "-post"], "-post needs -bands, -dos or -optics"),
        (vec!["calculate", "si", "-post", "-optics"], "optics needs -numk N"),
        (
            vec!["calculate", "si", "-scf", "-so", "-optics", "-numk", "200"],
            "does not go with spin-orbit",
        ),
        (
            vec!["calculate", "si", "-phonons", "2,2,2", "-optics", "-numk", "200"],
            "-bands, -dos or -optics",
        ),
    ] {
        let out = wienx(&dir, &args);
        let message = String::from_utf8_lossy(&out.stderr).to_string();
        assert!(!out.status.success() && message.contains(word), "{word}: {message}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// The rows of a file that are numbers throughout.
fn numbers(text: &str) -> Vec<Vec<f64>> {
    text.lines()
        .filter_map(|l| {
            l.split_whitespace()
                .map(|w| w.parse::<f64>().ok())
                .collect::<Option<Vec<f64>>>()
        })
        .filter(|row| !row.is_empty())
        .collect()
}

/// Largest difference of two tables, value by value, relative to the larger of the two (or one).
fn apart(a: &[Vec<f64>], b: &[Vec<f64>]) -> f64 {
    assert_eq!(a.len(), b.len(), "rows");
    a.iter()
        .zip(b)
        .flat_map(|(r, q)| {
            assert_eq!(r.len(), q.len(), "columns");
            r.iter()
                .zip(q)
                .map(|(x, y)| (x - y).abs() / x.abs().max(y.abs()).max(1.0))
        })
        .fold(0.0, f64::max)
}

/// Nickel, spin up, on the files of the original (validation/golden/optic_ni: case.mat_diag, case.weight and
/// case.kgen after its cycle with 500 k-points, case.joint of its switch 4, and what joint with switch 7 and
/// kram with a Drude term wrote).
#[test]
fn the_plasma_frequency_and_the_drude_term_of_nickel() {
    let golden = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden/optic_ni");
    let original = |name: &str| std::fs::read_to_string(golden.join(format!("ni.{name}"))).unwrap();
    let dir = std::env::temp_dir().join(format!("wienx-optics-test-drude-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    for name in ["struct", "kgen", "weightup", "mat_diagup", "injoint", "inkram"] {
        std::fs::copy(golden.join(format!("ni.{name}")), dir.join(format!("ni.{name}"))).unwrap();
    }
    let ours = |name: &str| std::fs::read_to_string(dir.join(format!("ni.{name}"))).unwrap();
    let trimmed = |text: &str| text.lines().map(str::trim_end).collect::<Vec<_>>().join("\n");

    // joint with switch 7: the plasma frequency of the original, its band analysis and its Drude curves
    let said = done(&dir, &["joint", "ni", "-up", "-as-wien2k"]);
    assert!(said.contains("5.3216      5.3216"), "{said}");
    assert!(
        said.contains("BAND:    9     0.22375732E+00     0.22375732E+00"),
        "{said}"
    );
    assert!(original("outputjointup").contains("5.3216      5.3216"));
    // six digits are printed, and pi is a single precision number in the original
    let curves = apart(&numbers(&ours("jointup")), &numbers(&original("jointup_drude")));
    assert!(curves < 2e-5, "Drude curves {curves}");
    let conductivity = apart(&numbers(&ours("sigma_intraup")), &numbers(&original("sigma_intraup")));
    assert!(
        conductivity < 2e-5,
        "conductivity as the original writes it {conductivity}"
    );
    // without the switch the conductivity is the one of the formula: in eV the original's is too large by the
    // square of the Rydberg in eV, and kram, which is right, gives the same Drude term 3.74e4 1/(Ohm cm)
    done(&dir, &["joint", "ni", "-up"]);
    let (right, theirs) = (numbers(&ours("sigma_intraup")), numbers(&original("sigma_intraup")));
    assert!(
        (theirs[0][1] / right[0][1] - 13.605_698_f64.powi(2)).abs() < 0.02,
        "{}",
        theirs[0][1] / right[0][1]
    );
    assert!((right[0][1] / 3.740e4 - 1.0).abs() < 2e-3, "{}", right[0][1]);
    // the loss function of both is the same
    assert!((right[5][3] - theirs[5][3]).abs() < 1e-9);

    // kram with that Drude term on the transitions between the bands: as the original, file by file
    std::fs::copy(golden.join("ni.jointup"), dir.join("ni.jointup")).unwrap();
    done(&dir, &["kram", "ni", "-up", "-as-wien2k"]);
    for name in ["epsilonup", "sigmakup", "absorpup", "reflectivityup"] {
        assert_eq!(trimmed(&ours(name)), trimmed(&original(name)), "ni.{name}");
    }
    assert!(ours("epsilonup").contains("# Intraband contributions added: w_p=   5.322   5.322"));
    // without the switch only the absorption coefficient differs: the original leaves the Drude term out of it
    done(&dir, &["kram", "ni", "-up"]);
    for name in ["epsilonup", "sigmakup", "reflectivityup"] {
        assert_eq!(trimmed(&ours(name)), trimmed(&original(name)), "ni.{name}");
    }
    let (with, without) = (numbers(&ours("absorpup")), numbers(&original("absorpup")));
    assert!(with[0][3] > 100.0 * without[0][3], "{} {}", with[0][3], without[0][3]);
    // it is the one that follows from the dielectric function of the file: (4 pi / lambda) k, in 1e4/cm
    let epsilon = numbers(&ours("epsilonup"));
    let (w, re, im) = (epsilon[0][0], epsilon[0][1], epsilon[0][2]);
    let k = (0.5 * ((re * re + im * im).sqrt() - re)).sqrt();
    let expected = 2.0 * w * k / 1.973_27e-5 * 1e-4;
    assert!((with[0][3] / expected - 1.0).abs() < 1e-3, "{} {expected}", with[0][3]);

    // what is refused
    std::fs::write(dir.join("ni.inkram"), "  0.1\n  0.0\n  1\n 5.3216\n 0.1\n").unwrap();
    for (args, word) in [
        (
            vec!["kram", "ni", "-up"],
            "a plasma frequency and a damping for each of the 2 columns",
        ),
        (vec!["optics", "ni", "-numk", "200", "-drude", "0"], "from 0.001 to 5"),
    ] {
        let out = wienx(&dir, &args);
        let message = String::from_utf8_lossy(&out.stderr).to_string();
        assert!(!out.status.success() && message.contains(word), "{word}: {message}");
    }
    std::fs::write(
        dir.join("ni.injoint"),
        "    1  9999 9999\n   0.0000    0.00100   0.2000\neV\n     7\n     2\n",
    )
    .unwrap();
    let out = wienx(&dir, &["joint", "ni", "-up"]);
    let message = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(
        !out.status.success() && message.contains("the damping of the Drude term"),
        "{message}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// Aluminium on 300 k-points (16 irreducible ones, six along each reciprocal vector), from the potential of a
/// converged calculation of WIEN2k 24.1 (validation/golden/optic_al). On that mesh the plasma frequency is
/// 10.35 eV; on 30000 k-points it is 12.36 eV and still rising, with the finer mesh of k.p 12.47 eV from 1000
/// and from 5000 k-points (validation/compare_optic.py, SCIENTIFIC_VALIDATION.md).
#[test]
fn the_plasma_frequency_of_aluminium_on_the_finer_mesh() {
    let golden = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/golden/optic_al");
    let dir = std::env::temp_dir().join(format!("wienx-optics-al-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    for name in ["struct", "in1", "in2", "vsp", "vns", "clmsum"] {
        std::fs::copy(golden.join(format!("al.{name}")), dir.join(format!("al.{name}"))).unwrap();
    }
    let found = |options: &[&str]| -> (serde_json::Value, String) {
        let mut args = vec!["optics", "al", "-numk", "300", "-de", "2"];
        args.extend_from_slice(options);
        let said = done(&dir, &args);
        let text = std::fs::read_to_string(dir.join("al.optics.json")).unwrap();
        (serde_json::from_str(&text).unwrap(), said)
    };
    let plasma = |all: &serde_json::Value| all["components"][0]["plasma_frequency_ev"].as_f64().unwrap();
    let squared = |all: &serde_json::Value, key: &str| all["spins"][0][key][0].as_f64().unwrap();

    // on the k-points themselves: what joint with switch 6 has
    let (plain, _) = found(&["-refine", "1"]);
    assert!(plain["plasma_frequency_mesh"].is_null());
    assert!((plasma(&plain) - 10.350).abs() < 0.005, "{}", plasma(&plain));
    let as_joint = squared(&plain, "plasma_frequency_squared_as_joint_ev2");
    assert!((as_joint - plasma(&plain).powi(2)).abs() < 1e-6 * as_joint);

    // as fine as needed, without being asked
    let (finer, said) = found(&[]);
    let mesh = &finer["plasma_frequency_mesh"];
    assert_eq!(mesh["refinement"], 15);
    assert_eq!(mesh["divisions"], serde_json::json!([90, 90, 90]));
    assert_eq!(mesh["kpoints"], 729_000);
    assert!((plasma(&finer) - 12.47).abs() < 0.19, "{}", plasma(&finer));
    assert!((squared(&finer, "plasma_frequency_squared_on_the_mesh_ev2") - as_joint).abs() < 1e-9 * as_joint);
    assert!((squared(&finer, "plasma_frequency_squared_as_joint_ev2") - as_joint).abs() < 1e-9 * as_joint);
    // six k-points along a reciprocal vector are few: the bands of k.p miss the neighbours by more than wanted,
    // and that is said
    let rms = mesh["rms_difference_at_neighbours_ry"].as_f64().unwrap();
    assert!(rms > 0.002 && rms < 0.01, "{rms}");
    assert_eq!(mesh["neighbours_met"], false);
    assert!(
        said.contains("from k.p") && said.contains("take more k-points"),
        "{said}"
    );
    // the Fermi energy of the finer mesh is that of the bands there
    let fermi = mesh["fermi_ry"].as_f64().unwrap();
    assert!((fermi - 0.4964).abs() < 0.002, "{fermi}");
    // the files of the dense mesh are gone again
    assert!(!dir.join("al.klist").exists() && !dir.join("al.vector").exists());

    // the Drude term takes the plasma frequency of the finer mesh
    let (drude, _) = found(&["-drude", "0.1"]);
    assert!((plasma(&drude) - plasma(&finer)).abs() < 1e-9);
    assert_eq!(drude["intraband"], true);

    let refused = wienx(&dir, &["optics", "al", "-numk", "300", "-refine", "16"]);
    assert!(!refused.status.success());
    assert!(String::from_utf8_lossy(&refused.stderr).contains("-refine needs a whole number from 1 to 15"));
    let _ = std::fs::remove_dir_all(&dir);
}
