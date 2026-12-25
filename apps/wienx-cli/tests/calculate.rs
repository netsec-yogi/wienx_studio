//! `wienx calculate` on silicon with a coarse k-mesh: the calculation runs from the struct file to a
//! converged energy, and the record of events tells its course.

use std::path::PathBuf;
use std::process::Command;

#[test]
fn silicon_from_the_struct_file_with_a_record_of_events() {
    let source = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/reference/si/si.struct");
    let work = std::env::temp_dir().join(format!("wienx-calculate-test-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&work);
    std::fs::create_dir_all(&work).unwrap();
    std::fs::copy(source, work.join("c.struct")).unwrap();
    let run = Command::new(env!("CARGO_BIN_EXE_wienx"))
        .args([
            "calculate",
            "c",
            "-events",
            "events.jsonl",
            "-init",
            "-numk",
            "10",
            "-scf",
            "-ec",
            "0.001",
            "-i",
            "20",
        ])
        .current_dir(&work)
        .output()
        .unwrap();
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let text = std::fs::read_to_string(work.join("events.jsonl")).unwrap();
    let events: Vec<&str> = text.lines().collect();
    assert!(events[0].contains(r#""event":"stage""#) && events[0].contains(r#""stage":"init""#));
    // after the initialisation, what the cycle is expected to hold: lapw0 with its mesh of 108 points a side
    assert!(
        events[1].contains(r#""event":"estimate""#)
            && events[1].contains(r#""largest":"lapw0""#)
            && events[1].contains(r#""mesh":[108,108,108]"#)
            && events[1].contains(r#""complex":false"#),
        "{}",
        events[1]
    );
    assert!(events[2].contains(r#""stage":"scf""#));
    let iterations: Vec<&&str> = events.iter().filter(|e| e.contains(r#""event":"iteration""#)).collect();
    // 7 iterations and this energy with WIEN2k's own choices for a mesh of 10 points (2 in the wedge)
    assert_eq!(iterations.len(), 7);
    assert!(
        iterations[6].contains(r#""energy":"-1159.95529945""#),
        "{}",
        iterations[6]
    );
    assert!(
        iterations[6].contains(r#""energy_converged":true"#) && iterations[6].contains(r#""charge_converged":null"#)
    );
    let finished = |e: &&&str| e.contains(r#""name":"lapw1""#) && e.contains(r#""state":"finished""#);
    assert_eq!(events.iter().filter(finished).count(), 7);
    let end = events.last().unwrap();
    assert!(
        end.contains(r#""result":"converged""#) && end.contains(r#""gap_ev":"0.603""#),
        "{end}"
    );
    // an option that the initialisation refuses ends the record with the reason
    let run = Command::new(env!("CARGO_BIN_EXE_wienx"))
        .args(["calculate", "c", "-events", "refused.jsonl", "-init", "-prec", "2"])
        .current_dir(&work)
        .output()
        .unwrap();
    assert_eq!(run.status.code(), Some(2));
    let text = std::fs::read_to_string(work.join("refused.jsonl")).unwrap();
    assert!(text.lines().last().unwrap().contains(r#""result":"failed""#), "{text}");
    std::fs::remove_dir_all(&work).unwrap();
}
