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
            "-bands",
            "-points",
            "30",
            "-dos",
            "-smooth",
            "0.1",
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
    // the band structure follows the converged cycle, before the end is recorded; the files of the k-mesh stay
    let n = events.len();
    assert!(events[n - 5].contains(r#""stage":"bands""#), "{}", events[n - 5]);
    assert!(events[n - 4].contains(r#""event":"bands""#), "{}", events[n - 4]);
    // then the densities of states, from the eigenvectors of the k-mesh that the band structure put back
    assert!(events[n - 3].contains(r#""stage":"dos""#), "{}", events[n - 3]);
    assert!(events[n - 2].contains(r#""event":"dos""#), "{}", events[n - 2]);
    let dos = std::fs::read_to_string(work.join("c.dos.json")).unwrap();
    assert!(dos.contains(r#""part":"total""#) && dos.contains(r#""density_unit":"states/eV""#));
    assert!(work.join("c.qtl").exists() && work.join("c.dos1ev").exists() && work.join("c.clmval").exists());
    let plot = std::fs::read_to_string(work.join("c.bands.json")).unwrap();
    assert!(plot.contains(r#""label":"GAMMA""#) && plot.contains(r#""unit":"eV""#));
    assert!(work.join("c.energy").exists() && work.join("c.vector").exists() && work.join("c.spaghetti_ene").exists());
    let end = events.last().unwrap();
    assert!(
        end.contains(r#""result":"converged""#) && end.contains(r#""gap_ev":"0.603""#),
        "{end}"
    );
    // an option that the initialisation refuses ends the record with the reason
    let run = Command::new(env!("CARGO_BIN_EXE_wienx"))
        .args(["calculate", "c", "-events", "refused.jsonl", "-init", "-nodstart"])
        .current_dir(&work)
        .output()
        .unwrap();
    assert_eq!(run.status.code(), Some(2));
    let text = std::fs::read_to_string(work.join("refused.jsonl")).unwrap();
    assert!(text.lines().last().unwrap().contains(r#""result":"failed""#), "{text}");
    // a path that cannot be made is refused after the initialisation, before the cycle
    let run = Command::new(env!("CARGO_BIN_EXE_wienx"))
        .args(["calculate", "c", "-events", "path.jsonl", "-init", "-numk", "10"])
        .args(["-scf", "-i", "1", "-bands", "-corners", "GAMMA 0 0 0"])
        .current_dir(&work)
        .output()
        .unwrap();
    assert_eq!(run.status.code(), Some(2));
    let text = std::fs::read_to_string(work.join("path.jsonl")).unwrap();
    assert!(!text.contains(r#""stage":"scf""#), "{text}");
    let last = text.lines().last().unwrap();
    assert!(
        last.contains(r#""result":"failed""#) && last.contains("the band structure: "),
        "{text}"
    );
    std::fs::remove_dir_all(&work).unwrap();
}
