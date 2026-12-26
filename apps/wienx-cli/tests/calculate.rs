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
    // later, for the calculation that has converged: other bands and densities of states, nothing else. A run
    // that was ended from outside had left the eigenvectors of the k-mesh set aside; they come back first.
    let vectors = std::fs::read(work.join("c.vector")).unwrap();
    let energies = std::fs::read(work.join("c.energy")).unwrap();
    std::fs::rename(work.join("c.vector"), work.join("c.vector.of_the_mesh")).unwrap();
    std::fs::write(work.join("c.vector"), "what the ended run had begun to write").unwrap();
    let post = |options: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_wienx"))
            .args(["calculate", "c", "-events", "events.jsonl", "-post"])
            .args(options)
            .current_dir(&work)
            .output()
            .unwrap()
    };
    let run = post(&[
        "-bands", "-points", "20", "-atom", "1", "-part", "p", "-dos", "-numk", "50",
    ]);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let text = std::fs::read_to_string(work.join("events.jsonl")).unwrap();
    let events: Vec<&str> = text.lines().collect();
    let n = events.len();
    assert!(
        events[n - 6].contains(r#""event":"post""#) && events[n - 6].contains(r#""state":"started""#),
        "{text}"
    );
    assert!(events[n - 5].contains(r#""stage":"bands""#) && events[n - 3].contains(r#""stage":"dos""#));
    assert!(events[n - 1].contains(r#""event":"post""#) && events[n - 1].contains(r#""state":"finished""#));
    // the cycle was not touched: no further iteration, one end, and the files of its k-mesh as they were
    assert_eq!(
        events.iter().filter(|e| e.contains(r#""event":"iteration""#)).count(),
        7
    );
    assert_eq!(events.iter().filter(|e| e.contains(r#""event":"end""#)).count(), 1);
    assert!(std::fs::read(work.join("c.vector")).unwrap() == vectors);
    assert!(std::fs::read(work.join("c.energy")).unwrap() == energies);
    let left: Vec<String> = std::fs::read_dir(&work)
        .unwrap()
        .flatten()
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|name| name.ends_with(".of_the_mesh"))
        .collect();
    assert!(left.is_empty(), "{left:?}");
    let plot = std::fs::read_to_string(work.join("c.bands.json")).unwrap();
    assert!(
        plot.contains(r#""weight":{"atoms":[1]"#),
        "{}",
        &plot[..300.min(plot.len())]
    );
    let dos = std::fs::read_to_string(work.join("c.dos.json")).unwrap();
    assert!(dos.contains(r#""own_mesh":true"#));
    // what cannot be made leaves its reason in the record, and the end of the cycle stays the last end
    let run = post(&["-bands", "-corners", "GAMMA 0 0 0"]);
    assert_eq!(run.status.code(), Some(2));
    let text = std::fs::read_to_string(work.join("events.jsonl")).unwrap();
    let last = text.lines().last().unwrap();
    assert!(
        last.contains(r#""state":"failed""#) && last.contains(r#""message":"the band structure: every piece"#),
        "{last}"
    );
    assert_eq!(text.lines().filter(|e| e.contains(r#""event":"end""#)).count(), 1);
    // densities of states alone, as a job without a band structure asks for them
    let run = post(&["-dos", "-smooth", "0.1"]);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    assert_eq!(post(&[]).status.code(), Some(2));
    assert_eq!(post(&["-scf", "-i", "1"]).status.code(), Some(2));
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
    // a whole calculation with densities of states and no band structure: -dos follows the options of the cycle
    let run = Command::new(env!("CARGO_BIN_EXE_wienx"))
        .args(["calculate", "c", "-events", "dos.jsonl", "-init", "-numk", "10"])
        .args(["-scf", "-ec", "0.001", "-dos", "-smooth", "0.1"])
        .current_dir(&work)
        .output()
        .unwrap();
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let text = std::fs::read_to_string(work.join("dos.jsonl")).unwrap();
    assert!(
        text.contains(r#""event":"dos""#) && !text.contains(r#""stage":"bands""#),
        "{text}"
    );
    std::fs::remove_dir_all(&work).unwrap();
}
