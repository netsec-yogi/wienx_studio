//! The job manager with a stand-in for the engine: a shell script that behaves as the options of the
//! cycle tell it. No physics is involved; what is tested is the life of a job.

use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};
use wienx_jobs::{admit, exceeded, floor, Engine, Held, Manager, Post, Request, State};

/// Called as `engine calculate case -events FILE -init ... -scf WHAT`: writes two iterations and ends as
/// `WHAT` says (`ok`, `unconverged`, `fail`, `slow`).
const SCRIPT: &str = r#"#!/bin/sh
events=$4
what=$(echo "$@" | sed 's/.*-scf //')
echo "started in $(pwd) with $OMP_NUM_THREADS threads, blocks above $MALLOC_MMAP_THRESHOLD_ bytes from the system"
case "$*" in *" -post "*)
  echo "after the calculation: $*"
  echo '{"event":"post","state":"started"}' >> "$events"
  case "$*" in *"-corners nowhere"*)
    echo '{"event":"post","state":"failed","message":"the band structure: no such path"}' >> "$events"; exit 2;;
  esac
  case "$*" in *"-numk 999"*) sleep 30;; esac
  echo '{"event":"stage","stage":"dos"}' >> "$events"
  echo "a plot" > case.dos.json
  echo '{"event":"post","state":"finished"}' >> "$events"
  exit 0;;
esac
case "$*" in *" -continue "*)
  echo "continuing"
  echo '{"event":"continued","iterations_before":2,"initialisation":"kept"}' >> "$events"
  echo '{"event":"stage","stage":"scf"}' >> "$events"
  echo '{"event":"iteration","number":3,"energy":"-1.61","distance":"0.001"}' >> "$events"
  echo '{"event":"end","result":"converged","energy":"-1.61"}' >> "$events"
  exit 0;;
esac
test -s case.struct || { echo "no struct file" >&2; exit 2; }
echo '{"event":"stage","stage":"init"}' >> "$events"
echo '{"event":"stage","stage":"scf"}' >> "$events"
case "$*" in *" -positions bfgs -fmax 1.5 -fix 2 -init "*)
  echo "positions: $*"
  echo '{"event":"geometry","state":"started","number":1,"of":40,"displacement":0.0}' >> "$events"
  echo '{"event":"iteration","number":1,"energy":"-1.5","distance":"0.1","geometry":1,"largest_force":30.5,"total_forces":true}' >> "$events"
  echo '{"event":"geometry","state":"finished","number":1,"of":40,"energy":-1.5,"largest_force":30.5,"converged":false}' >> "$events"
  echo '{"event":"geometry","state":"started","number":2,"of":40,"displacement":0.1}' >> "$events"
  echo '{"event":"continued","iterations_before":1}' >> "$events"
  echo '{"event":"geometry","state":"started","number":2,"of":40,"displacement":0.1}' >> "$events"
  echo '{"event":"geometry","state":"finished","number":2,"of":40,"energy":-1.6,"largest_force":0.5,"converged":true}' >> "$events"
  echo '{"event":"relaxation","converged":true,"geometries":2,"method":"bfgs","largest_force":0.5}' >> "$events";;
esac
case "$*" in *" -volumes -3,0,3,6 -eos 3 -init "*)
  echo "a series of volumes: $*"
  echo '{"event":"volume","state":"started","number":1,"of":4,"change_percent":-3.0,"refinement":false}' >> "$events"
  echo '{"event":"iteration","number":1,"energy":"-1.5","distance":"0.1","volume":1}' >> "$events"
  echo '{"event":"volume","state":"finished","number":1,"of":4,"change_percent":-3.0,"refinement":false,"volume":262.1,"energy":-1.5}' >> "$events"
  echo '{"event":"volume","state":"started","number":2,"of":4,"change_percent":0.0,"refinement":false}' >> "$events"
  echo '{"event":"eos","order":3,"volume":270.0,"final":false}' >> "$events"
  echo '{"event":"eos","order":3,"volume":271.0,"final":true}' >> "$events"
  echo '{"event":"end","result":"converged","energy":"-1.5"}' >> "$events"; exit 0;;
esac
echo '{"event":"cycle","number":1,"left":2}' >> "$events"
echo '{"event":"program","name":"lapw0","state":"started"}' >> "$events"
case "$what" in busy) n=0; while [ $n -lt 400000 ]; do n=$((n+1)); done;; esac
case "$what" in claims)
  echo '{"event":"estimate","memory_bytes":524288000,"largest":"lapw0"}' >> "$events"
  n=0; while [ ! -e .stop ] && [ $n -lt 300 ]; do sleep 0.1; n=$((n+1)); done
  rm -f .stop
  echo '{"event":"iteration","number":1,"energy":"-1.5","distance":"0.1"}' >> "$events"
  echo '{"event":"end","result":"stopped","energy":"-1.5"}' >> "$events"; exit 1;;
esac
case "$what" in steady) echo '{"event":"iteration","number":1,"energy":"-1.4","distance":"0.2"}' >> "$events"; sleep 30;; esac
case "$what" in slow) sleep 30;; esac
case "$what" in hog)
  x=$(head -c 40000000 /dev/zero | tr '\0' a)
  echo '{"event":"iteration","number":1,"energy":"-1.4","distance":"0.2"}' >> "$events";;
esac
case "$what" in patient|hog)
  n=0; while [ ! -e .stop ] && [ $n -lt 300 ]; do sleep 0.1; n=$((n+1)); done
  test -e .stop || exit 4
  rm .stop
  echo '{"event":"iteration","number":1,"energy":"-1.5","distance":"0.1"}' >> "$events"
  echo '{"event":"end","result":"stopped","energy":"-1.5"}' >> "$events"; exit 1;;
esac
echo '{"event":"program","name":"lapw0","state":"finished","seconds":0.1}' >> "$events"
echo '{"event":"iteration","number":1,"energy":"-1.5","distance":"0.1"}' >> "$events"
echo '{"event":"iteration","number":2,"energy":"-1.6","distance":"0.01"}' >> "$events"
echo "result" > case.scf
case "$what" in
  fail) echo '{"event":"end","result":"failed","message":"the sphere is too large"}' >> "$events"; echo "error line" >&2; exit 2;;
  crash) echo "something broke" >&2; exit 3;;
  unconverged) echo '{"event":"end","result":"not_converged","energy":"-1.6"}' >> "$events"; exit 1;;
  *) echo '{"event":"end","result":"converged","energy":"-1.6"}' >> "$events"; exit 0;;
esac
"#;

/// The stand-in engine, written once for all tests of this file before any of them starts a process: a
/// script that is written while another thread starts a process cannot be executed ("text file busy").
fn engine_script() -> std::path::PathBuf {
    static SCRIPT_FILE: std::sync::OnceLock<std::path::PathBuf> = std::sync::OnceLock::new();
    SCRIPT_FILE
        .get_or_init(|| {
            let path = std::env::temp_dir().join(format!("wienx-jobs-engine-{}.sh", std::process::id()));
            std::fs::write(&path, SCRIPT).unwrap();
            std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o755)).unwrap();
            path
        })
        .clone()
}

struct Fixture {
    dir: PathBuf,
}

impl Fixture {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("wienx-jobs-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        engine_script();
        Self { dir }
    }
    fn manager(&self, limit: usize) -> Manager {
        let engine = Engine {
            program: engine_script(),
            arguments: Vec::new(),
        };
        Manager::open(&self.dir.join("jobs"), Some(engine), limit).unwrap()
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

fn request(name: &str, what: &str) -> Request {
    Request {
        project_id: "p1".into(),
        name: name.into(),
        struct_file: "a struct file\n".into(),
        init_options: vec!["-numk".into(), "10".into()],
        scf_options: vec![what.into()],
        settings: None,
        find_symmetry: false,
        symmetry_tolerance: None,
        spin_operation: None,
        from_structure: false,
        set_radii: false,
        threads: Some(3),
        bands_options: None,
        dos_options: None,
        optics_options: None,
        volume_options: None,
        position_options: None,
        hubbard_options: None,
        phonon_options: None,
    }
}

fn wait(manager: &Manager, id: &str, wanted: impl Fn(State) -> bool) -> State {
    let start = Instant::now();
    loop {
        let state = manager.get(id).unwrap().state;
        if wanted(state) {
            return state;
        }
        assert!(start.elapsed() < Duration::from_secs(20), "job {id} stays {state:?}");
        std::thread::sleep(Duration::from_millis(20));
    }
}

fn alive(pid: u32) -> bool {
    // a process that was killed and not yet collected is a zombie: state Z in its stat line
    match std::fs::read_to_string(format!("/proc/{pid}/stat")) {
        Ok(stat) => !stat.rsplit(')').next().unwrap_or("").trim_start().starts_with('Z'),
        Err(_) => false,
    }
}

#[test]
fn an_optimization_of_positions_reaches_the_engine_and_its_record_is_read() {
    let f = Fixture::new("positions");
    let m = f.manager(1);
    let options = ["-positions", "bfgs", "-fmax", "1.5", "-fix", "2"];
    let asked = Request {
        position_options: Some(options.iter().map(|o| (*o).to_string()).collect()),
        ..request("relax", "ok")
    };
    let job = m.submit(&asked).unwrap();
    assert_eq!(wait(&m, &job.id, State::is_final), State::Completed);
    assert!(m
        .log(&job.id, 10_000)
        .unwrap()
        .contains("-positions bfgs -fmax 1.5 -fix 2 -init -numk 10 -scf ok"));
    assert_eq!(
        m.get(&job.id).unwrap().position_options.as_deref().map(<[String]>::len),
        Some(6)
    );
    let p = m.progress(&job.id).unwrap();
    // of every geometry the last word, also of one that was begun twice
    let geometries: Vec<(u64, &str)> = p
        .geometries
        .iter()
        .map(|g| (g["number"].as_u64().unwrap(), g["state"].as_str().unwrap()))
        .collect();
    assert_eq!(geometries, [(1, "finished"), (2, "finished")]);
    assert_eq!(p.geometries[1]["largest_force"], 0.5);
    assert_eq!(p.relaxation.unwrap()["geometries"], 2);
    assert_eq!(p.iterations[0]["geometry"], 1);
    // another job has neither
    let plain = m.submit(&request("plain", "ok")).unwrap();
    wait(&m, &plain.id, State::is_final);
    let p = m.progress(&plain.id).unwrap();
    assert!(p.geometries.is_empty() && p.relaxation.is_none() && m.get(&plain.id).unwrap().position_options.is_none());
}

#[test]
fn a_series_of_volumes_reaches_the_engine_and_its_record_is_read() {
    let f = Fixture::new("volumes");
    let m = f.manager(1);
    let options = ["-volumes", "-3,0,3,6", "-eos", "3"];
    let asked = Request {
        volume_options: Some(options.iter().map(|o| (*o).to_string()).collect()),
        ..request("series", "ok")
    };
    let job = m.submit(&asked).unwrap();
    assert_eq!(wait(&m, &job.id, State::is_final), State::Completed);
    // the options stand before those of the initialisation, and the manifest keeps them
    assert!(m
        .log(&job.id, 10_000)
        .unwrap()
        .contains("-volumes -3,0,3,6 -eos 3 -init -numk 10 -scf ok"));
    assert_eq!(
        m.get(&job.id).unwrap().volume_options.as_deref().map(<[String]>::len),
        Some(4)
    );
    let p = m.progress(&job.id).unwrap();
    // of every volume the last word: the first has finished, the second only begun; of the fits the last
    let volumes: Vec<(u64, &str)> = p
        .volumes
        .iter()
        .map(|v| (v["number"].as_u64().unwrap(), v["state"].as_str().unwrap()))
        .collect();
    assert_eq!(volumes, [(1, "finished"), (2, "started")]);
    assert_eq!(p.volumes[0]["volume"], 262.1);
    assert_eq!(p.eos.unwrap()["volume"], 271.0);
    assert_eq!(p.iterations[0]["volume"], 1);
    // another job has neither
    let plain = m.submit(&request("plain", "ok")).unwrap();
    wait(&m, &plain.id, State::is_final);
    let p = m.progress(&plain.id).unwrap();
    assert!(p.volumes.is_empty() && p.eos.is_none() && m.get(&plain.id).unwrap().volume_options.is_none());
}

#[test]
fn a_job_runs_in_its_own_directory_and_its_record_is_read() {
    let f = Fixture::new("run");
    let m = f.manager(1);
    let job = m.submit(&request("first", "ok")).unwrap();
    assert_eq!(wait(&m, &job.id, State::is_final), State::Completed);
    let done = m.get(&job.id).unwrap();
    assert_eq!((done.exit_code, done.pid, done.message.as_str()), (Some(0), None, ""));
    assert!(done.started_at.is_some() && done.finished_at.is_some());
    assert!(done.elapsed_seconds().is_some_and(|t| (0.0..20.0).contains(&t)));
    let p = m.progress(&job.id).unwrap();
    assert_eq!(
        (p.stage.as_deref(), p.cycle, p.program, p.iterations.len()),
        (Some("scf"), Some(1), None, 2)
    );
    assert_eq!(p.iterations[1]["energy"], "-1.6");
    assert_eq!(p.end.unwrap()["result"], "converged");
    let log = m.log(&job.id, 10_000).unwrap();
    let case = m.case_dir(&job.id).unwrap();
    assert!(
        log.contains(&format!(
            "started in {} with 3 threads, blocks above 1048576 bytes from the system",
            case.canonicalize().unwrap().display()
        )),
        "{log}"
    );
    let names: Vec<String> = m.files(&job.id).unwrap().into_iter().map(|e| e.name).collect();
    assert_eq!(names, ["case.scf", "case.struct"]);
    assert_eq!(m.file(&job.id, "case.struct", 100).unwrap(), "a struct file\n");
    assert!(m.file(&job.id, "../job.json", 100).is_err());
    assert!(m.file(&job.id, "missing", 100).is_err());
    // the manifest on disk is what another start of the application reads
    drop(m);
    let again = f.manager(1);
    assert_eq!(again.get(&job.id).unwrap().state, State::Completed);
    assert_eq!(again.list().len(), 1);
    again.delete(&job.id).unwrap();
    assert!(again.get(&job.id).is_err() && !Path::new(&case).exists());
}

#[test]
fn the_end_of_the_engine_decides_the_state() {
    let f = Fixture::new("ends");
    let m = f.manager(4);
    let unconverged = m.submit(&request("a", "unconverged")).unwrap();
    let failed = m.submit(&request("b", "fail")).unwrap();
    let crashed = m.submit(&request("c", "crash")).unwrap();
    let ended = wait(&m, &unconverged.id, State::is_final);
    assert_eq!(ended, State::Completed, "{:?}", m.get(&unconverged.id));
    assert_eq!(m.get(&unconverged.id).unwrap().exit_code, Some(1));
    assert_eq!(
        m.progress(&unconverged.id).unwrap().end.unwrap()["result"],
        "not_converged"
    );
    assert_eq!(wait(&m, &failed.id, State::is_final), State::Failed);
    assert_eq!(m.get(&failed.id).unwrap().message, "the sphere is too large");
    assert_eq!(wait(&m, &crashed.id, State::is_final), State::Failed);
    let crashed = m.get(&crashed.id).unwrap();
    assert_eq!(
        (crashed.message.as_str(), crashed.exit_code),
        ("something broke", Some(3))
    );
}

#[test]
fn jobs_wait_for_a_free_place_and_can_be_cancelled() {
    let f = Fixture::new("queue");
    let m = f.manager(1);
    let slow = m.submit(&request("slow", "slow")).unwrap();
    let second = m.submit(&request("second", "ok")).unwrap();
    let third = m.submit(&request("third", "ok")).unwrap();
    assert_eq!(wait(&m, &slow.id, |s| s == State::Running), State::Running);
    assert_eq!(m.get(&second.id).unwrap().state, State::Queued);
    assert_eq!(
        m.progress(&slow.id).unwrap().program.as_deref().unwrap_or("lapw0"),
        "lapw0"
    );
    assert!(m.delete(&slow.id).is_err(), "a running job must not be deleted");
    // a queued job leaves the queue without ever running
    assert_eq!(m.cancel(&third.id).unwrap().state, State::Cancelled);
    assert!(m.get(&third.id).unwrap().started_at.is_none());
    assert!(m.get(&third.id).unwrap().elapsed_seconds().is_none());
    // a running job: its process ends, and the next one starts
    let pid = m.get(&slow.id).unwrap().pid.unwrap();
    assert_eq!(m.cancel(&slow.id).unwrap().state, State::Cancelled);
    assert!(!alive(pid));
    assert!(m.cancel(&slow.id).is_err(), "a job that has ended cannot be cancelled");
    assert_eq!(wait(&m, &second.id, State::is_final), State::Completed);
    assert!(
        m.files(&slow.id).unwrap().iter().any(|e| e.name == "case.struct"),
        "the files of a cancelled job stay"
    );
    let names: Vec<String> = m.list().into_iter().map(|j| j.name).collect();
    assert_eq!(names, ["third", "second", "slow"]);
}

#[test]
fn jobs_do_not_outlive_the_application() {
    let f = Fixture::new("close");
    let m = f.manager(1);
    let running = m.submit(&request("running", "slow")).unwrap();
    let queued = m.submit(&request("queued", "ok")).unwrap();
    wait(&m, &running.id, |s| s == State::Running);
    let pid = m.get(&running.id).unwrap().pid.unwrap();
    drop(m);
    assert!(!alive(pid));
    let m = f.manager(1);
    for id in [&running.id, &queued.id] {
        let job = m.get(id).unwrap();
        assert_eq!(job.state, State::Interrupted);
        assert!(job.message.contains("the application ended"));
    }
    // nothing starts by itself after a restart
    std::thread::sleep(Duration::from_millis(300));
    assert_eq!(m.get(&queued.id).unwrap().state, State::Interrupted);
}

#[test]
fn a_manifest_left_as_running_is_recorded_as_interrupted() {
    let f = Fixture::new("orphan");
    let m = f.manager(1);
    let job = m.submit(&request("left", "ok")).unwrap();
    wait(&m, &job.id, State::is_final);
    drop(m);
    // as after a power failure: the manifest says running, the process is gone
    let manifest = f.dir.join("jobs").join(&job.id).join("job.json");
    let text = std::fs::read_to_string(&manifest)
        .unwrap()
        .replace("\"completed\"", "\"running\"");
    std::fs::write(&manifest, text.replace("\"pid\": null", "\"pid\": 4194000")).unwrap();
    let m = f.manager(1);
    assert_eq!(m.get(&job.id).unwrap().state, State::Interrupted);
    assert_eq!(m.get(&job.id).unwrap().pid, None);
}

#[test]
fn requests_are_checked_and_nothing_runs_without_an_engine() {
    let f = Fixture::new("checks");
    let m = f.manager(1);
    assert!(m.submit(&request("  ", "ok")).is_err());
    assert!(m
        .submit(&Request {
            struct_file: " \n".into(),
            ..request("x", "ok")
        })
        .is_err());
    assert!(m
        .submit(&Request {
            threads: Some(0),
            ..request("x", "ok")
        })
        .is_err());
    assert!(m.get("nothing").is_err() && m.cancel("nothing").is_err() && m.delete("nothing").is_err());
    assert!(m.list().is_empty());
    let without = Manager::open(&f.dir.join("other"), None, 1).unwrap();
    assert!(!without.has_engine());
    assert!(without
        .submit(&request("x", "ok"))
        .unwrap_err()
        .to_string()
        .contains("no engine"));
    // an engine that cannot be started fails the job with the reason
    let missing = Engine {
        program: f.dir.join("not-there"),
        arguments: Vec::new(),
    };
    let broken = Manager::open(&f.dir.join("broken"), Some(missing), 1).unwrap();
    let job = broken.submit(&request("x", "ok")).unwrap();
    assert_eq!(job.state, State::Failed);
    assert!(job.message.contains("not-there"), "{}", job.message);
}

#[test]
fn a_job_that_ended_before_its_time_is_continued() {
    let fixture = Fixture::new("continue");
    let manager = fixture.manager(1);
    // one that used its iterations without converging, one that is cancelled while it runs
    let unconverged = manager.submit(&request("a", "unconverged")).unwrap();
    wait(&manager, &unconverged.id, State::is_final);
    let first = manager.get(&unconverged.id).unwrap();
    assert_eq!((first.state, first.exit_code), (State::Completed, Some(1)));
    assert!(first.can_continue());
    let again = manager.continue_job(&unconverged.id).unwrap();
    assert_eq!(again.continued, 1);
    assert!(again.finished_at.is_none() && again.message.is_empty());
    wait(&manager, &unconverged.id, State::is_final);
    let done = manager.get(&unconverged.id).unwrap();
    assert_eq!((done.state, done.exit_code), (State::Completed, Some(0)));
    // the record goes on: three iterations, and the end is that of the last run
    let progress = manager.progress(&unconverged.id).unwrap();
    assert_eq!(progress.iterations.len(), 3);
    assert_eq!(progress.end.unwrap()["result"], "converged");
    // the log keeps what the first run wrote
    let log = manager.log(&unconverged.id, 10_000).unwrap();
    assert!(
        log.matches("started in").count() == 2 && log.contains("continuing"),
        "{log}"
    );
    // a calculation that converged has nothing to continue
    assert!(!done.can_continue());
    assert!(manager.continue_job(&unconverged.id).is_err());

    let slow = manager.submit(&request("b", "slow")).unwrap();
    wait(&manager, &slow.id, |s| s == State::Running);
    assert!(
        manager.continue_job(&slow.id).is_err(),
        "a running job cannot be continued"
    );
    assert_eq!(manager.cancel(&slow.id).unwrap().state, State::Cancelled);
    manager.continue_job(&slow.id).unwrap();
    assert_eq!(wait(&manager, &slow.id, State::is_final), State::Completed);
    assert!(manager.continue_job("no-such-job").is_err());
}

#[test]
fn a_calculation_that_converged_is_given_more_to_do_and_stays_completed() {
    let fixture = Fixture::new("post");
    let manager = fixture.manager(1);
    let dos = |options: &[&str]| Post {
        bands_options: None,
        dos_options: Some(options.iter().map(|o| (*o).to_string()).collect()),
        optics_options: None,
    };
    let job = manager.submit(&request("a", "ok")).unwrap();
    wait(&manager, &job.id, State::is_final);
    assert!(manager.get(&job.id).unwrap().can_post_process());
    // densities of states afterwards: through the queue once more, with the engine started for that alone
    let asked = manager.post_process(&job.id, dos(&["-smooth", "0.1"])).unwrap();
    assert!(!asked.state.is_final() && asked.post.is_some() && !asked.can_post_process());
    wait(&manager, &job.id, State::is_final);
    let done = manager.get(&job.id).unwrap();
    assert_eq!(
        (done.state, done.exit_code, done.message.as_str()),
        (State::Completed, Some(0), "")
    );
    assert_eq!((done.post.clone(), done.post_runs, done.continued), (None, 1, 0));
    assert_eq!(done.dos_options, Some(vec!["-smooth".to_string(), "0.1".into()]));
    assert!(!done.can_continue() && done.can_post_process());
    let log = manager.log(&job.id, 10_000).unwrap();
    assert!(
        log.contains("started in")
            && log.contains("after the calculation: calculate case -events ../events.jsonl -post -dos -smooth 0.1"),
        "{log}"
    );
    // the record of the cycle is what it was
    let progress = manager.progress(&job.id).unwrap();
    assert_eq!(progress.iterations.len(), 2);
    assert_eq!(progress.end.unwrap()["result"], "converged");
    assert_eq!(manager.file(&job.id, "case.dos.json", 100).unwrap(), "a plot\n");

    // what the engine refuses leaves the job completed, with the reason; the options of before stay
    let bands = Post {
        bands_options: Some(vec!["-corners".into(), "nowhere".into()]),
        dos_options: None,
        optics_options: None,
    };
    manager.post_process(&job.id, bands).unwrap();
    wait(&manager, &job.id, State::is_final);
    let refused = manager.get(&job.id).unwrap();
    assert_eq!((refused.state, refused.exit_code), (State::Completed, Some(0)));
    assert_eq!(
        refused.message,
        "after the calculation had ended, the band structure was not made: the band structure: no such path"
    );
    assert_eq!((refused.bands_options.clone(), refused.post_runs), (None, 2));
    assert!(refused.can_post_process() && !refused.can_continue());

    // while it runs: not twice, no stop after an iteration; cancelled, the job is completed as before
    manager.post_process(&job.id, dos(&["-numk", "999"])).unwrap();
    wait(&manager, &job.id, |s| s == State::Running);
    assert!(manager.post_process(&job.id, dos(&[])).is_err());
    assert!(manager.stop(&job.id).is_err());
    let cancelled = manager.cancel(&job.id).unwrap();
    assert_eq!((cancelled.state, cancelled.exit_code), (State::Completed, Some(0)));
    assert_eq!(cancelled.message, "the densities of states were cancelled");
    assert_eq!(cancelled.dos_options, Some(vec!["-smooth".to_string(), "0.1".into()]));

    // the application ends while it runs: the next one finds the calculation completed
    manager.post_process(&job.id, dos(&["-numk", "999"])).unwrap();
    wait(&manager, &job.id, |s| s == State::Running);
    drop(manager);
    let manager = fixture.manager(1);
    let found = manager.get(&job.id).unwrap();
    assert_eq!((found.state, found.exit_code), (State::Completed, Some(0)));
    assert_eq!(
        found.message,
        "the densities of states were not made: the application ended first"
    );
    assert!(found.post.is_none() && found.can_post_process());

    // only for a calculation that converged, and only with something to do
    let open = manager.submit(&request("b", "unconverged")).unwrap();
    wait(&manager, &open.id, State::is_final);
    assert!(manager.post_process(&open.id, dos(&[])).is_err());
    let nothing = Post {
        bands_options: None,
        dos_options: None,
        optics_options: None,
    };
    assert!(manager.post_process(&job.id, nothing).is_err());
    assert!(manager.post_process("no-such-job", dos(&[])).is_err());
}

#[test]
fn a_job_interrupted_by_the_end_of_the_application_is_continued_by_the_next() {
    let fixture = Fixture::new("continue-interrupted");
    let id = {
        let manager = fixture.manager(1);
        let job = manager.submit(&request("a", "slow")).unwrap();
        wait(&manager, &job.id, |s| s == State::Running);
        job.id
    };
    let manager = fixture.manager(1);
    let found = manager.get(&id).unwrap();
    assert_eq!(found.state, State::Interrupted);
    assert!(found.can_continue());
    manager.continue_job(&id).unwrap();
    wait(&manager, &id, State::is_final);
    let done = manager.get(&id).unwrap();
    assert_eq!((done.state, done.continued), (State::Completed, 1));
    assert!(done.message.is_empty());
}

#[test]
fn a_running_job_is_asked_to_stop_and_ends_by_itself() {
    let fixture = Fixture::new("stop");
    let manager = fixture.manager(1);
    let job = manager.submit(&request("a", "patient")).unwrap();
    let waiting = manager.submit(&request("b", "ok")).unwrap();
    wait(&manager, &job.id, |s| s == State::Running);
    let asked = manager.stop(&job.id).unwrap();
    assert!(asked.stop_requested && asked.state == State::Running);
    // the engine ends by itself: completed, not converged, and it can go on
    assert_eq!(wait(&manager, &job.id, State::is_final), State::Completed);
    let ended = manager.get(&job.id).unwrap();
    assert_eq!((ended.exit_code, ended.stop_requested), (Some(1), false));
    assert!(ended.can_continue());
    assert_eq!(manager.progress(&job.id).unwrap().end.unwrap()["result"], "stopped");
    assert!(manager.stop(&job.id).is_err(), "nothing to stop any more");
    // a queued job that is asked to stop leaves the queue
    let slow = manager.submit(&request("c", "slow")).unwrap();
    let queued = manager.submit(&request("d", "ok")).unwrap();
    wait(&manager, &waiting.id, State::is_final);
    wait(&manager, &slow.id, |s| s == State::Running);
    assert_eq!(manager.stop(&queued.id).unwrap().state, State::Cancelled);
    // a request that the engine never read does not stop the continued job
    manager.stop(&slow.id).unwrap();
    manager.cancel(&slow.id).unwrap();
    assert!(manager.case_dir(&slow.id).unwrap().join(".stop").exists());
    manager.continue_job(&slow.id).unwrap();
    assert_eq!(wait(&manager, &slow.id, State::is_final), State::Completed);
    assert!(!manager.case_dir(&slow.id).unwrap().join(".stop").exists());
}

#[test]
fn several_jobs_run_at_the_same_time_when_the_limit_allows() {
    let fixture = Fixture::new("several");
    let manager = fixture.manager(2);
    let ids: Vec<String> = (0..3)
        .map(|i| manager.submit(&request(&format!("j{i}"), "steady")).unwrap().id)
        .collect();
    // (a job starts beside another one once that has finished an iteration: see the memory check)
    wait(&manager, &ids[0], |s| s == State::Running);
    wait(&manager, &ids[1], |s| s == State::Running);
    assert_eq!(manager.get(&ids[2]).unwrap().state, State::Queued);
    // a larger limit starts the waiting job at once
    manager.set_limit(3);
    assert_eq!(manager.limit(), 3);
    wait(&manager, &ids[2], |s| s == State::Running);
    // a smaller one leaves running jobs alone and holds back new ones
    manager.set_limit(1);
    let late = manager.submit(&request("late", "ok")).unwrap();
    manager.cancel(&ids[0]).unwrap();
    manager.cancel(&ids[1]).unwrap();
    assert_eq!(manager.get(&ids[2]).unwrap().state, State::Running);
    assert_eq!(manager.get(&late.id).unwrap().state, State::Queued);
    manager.cancel(&ids[2]).unwrap();
    assert_eq!(wait(&manager, &late.id, State::is_final), State::Completed);
}

#[test]
fn what_the_process_of_a_job_used_is_measured_and_added_up_when_it_is_continued() {
    let fixture = Fixture::new("usage");
    let manager = fixture.manager(1);
    // while it runs: memory and threads of the process are there
    let slow = manager.submit(&request("a", "slow")).unwrap();
    let start = Instant::now();
    let live = loop {
        let job = manager.get(&slow.id).unwrap();
        if let Some(usage) = job.usage {
            break usage;
        }
        assert!(start.elapsed() < Duration::from_secs(10), "no measurement arrives");
        std::thread::sleep(Duration::from_millis(20));
    };
    assert!(live.memory_bytes.unwrap() > 0 && live.peak_memory_bytes >= live.memory_bytes.unwrap());
    assert_eq!(live.live_threads, Some(1));
    // after its end the figures of the running process are gone, the totals stay
    let cancelled = manager.cancel(&slow.id).unwrap();
    let after = cancelled.usage.clone().unwrap();
    assert_eq!((after.memory_bytes, after.live_threads), (None, None));
    assert!(after.peak_memory_bytes >= live.peak_memory_bytes);
    let first_run = cancelled.elapsed_seconds().unwrap();

    // a process that computes: its processor time is that of its whole life, and it is counted on
    let busy = manager.submit(&request("b", "busy")).unwrap();
    wait(&manager, &busy.id, State::is_final);
    let done = manager.get(&busy.id).unwrap();
    let used = done.usage.clone().unwrap();
    assert!(used.cpu_seconds > 0.05, "{used:?}");
    assert!(
        used.cpu_seconds <= done.elapsed_seconds().unwrap() + 0.2,
        "{used:?} in {:?} s",
        done.elapsed_seconds()
    );

    manager.continue_job(&slow.id).unwrap();
    wait(&manager, &slow.id, State::is_final);
    let again = manager.get(&slow.id).unwrap();
    let total = again.usage.clone().unwrap();
    assert_eq!(total.cpu_seconds_earlier, after.cpu_seconds);
    assert!(total.cpu_seconds >= after.cpu_seconds && total.peak_memory_bytes >= after.peak_memory_bytes);
    assert!(
        again.elapsed_seconds().unwrap() >= first_run,
        "the time of the first run is counted"
    );
    // the manifest keeps it
    drop(manager);
    let reopened = fixture.manager(1);
    assert_eq!(reopened.get(&busy.id).unwrap().usage.unwrap(), used);
}

const MIB: u64 = 1 << 20;
const GIB: u64 = 1 << 30;

#[test]
fn the_rules_of_the_memory_check() {
    let held = |now: u64, peak: u64, settled| Held {
        now: now * MIB,
        peak: peak * MIB,
        settled,
    };
    let (plenty, total) = (64 * GIB, 128 * GIB);
    assert_eq!(floor(total), total / 50);
    assert_eq!(floor(GIB), 256 * MIB);
    // nothing runs: a job always starts, whatever it needs; alone it is the guard that judges it
    assert!(admit(Some(900 * GIB), &[], Some(GIB), 0, total).is_ok());
    // beside a job whose memory is not known yet, none starts
    let young = [held(100, 100, false)];
    assert!(admit(Some(MIB), &young, None, plenty, total)
        .unwrap_err()
        .contains("after its initialisation"));
    // known need against the limit: peaks of the running jobs count, not what they hold at the moment
    let running = [held(100, 400, true), held(300, 300, true)];
    assert!(admit(Some(300 * MIB), &running, Some(1000 * MIB), plenty, total).is_ok());
    let refused = admit(Some(301 * MIB), &running, Some(1000 * MIB), plenty, total).unwrap_err();
    assert!(
        refused.contains("301 MiB (known from its earlier run) beside 700 MiB")
            && refused.contains("limit of 1000 MiB"),
        "{refused}"
    );
    // unknown need: the largest running job is the guess
    assert!(admit(None, &running, Some(1100 * MIB), plenty, total).is_ok());
    assert!(admit(None, &running, Some(1099 * MIB), plenty, total)
        .unwrap_err()
        .contains("400 MiB (taken from the largest running"));
    // against the machine: what is available, less what running jobs may grow back to, less the floor
    let small = 8 * GIB; // floor 256 MiB
    let free = (256 + 300 + 500) * MIB; // floor, growth of the first job (400 - 100), and 500 MiB
    assert!(admit(Some(500 * MIB), &running, None, free, small).is_ok());
    let refused = admit(Some(501 * MIB), &running, None, free, small).unwrap_err();
    assert!(
        refused.contains("501 MiB") && refused.contains("500 MiB free on this machine"),
        "{refused}"
    );

    // the guard: what the jobs hold now against the limit; the machine only when several jobs run
    // (the limit is also compared with what the jobs are expected to hold: see below)
    assert!(exceeded(&running, Some(399 * MIB), plenty, total)
        .unwrap()
        .contains("used 400 MiB, the memory limit is 399 MiB"));
    assert!(exceeded(&running, None, 255 * MIB, small)
        .unwrap()
        .contains("only 255 MiB"));
    // (at the floor, what the jobs are still expected to take decides: see below)
    assert_eq!(
        exceeded(&running[..1], None, 0, small),
        None,
        "a job alone is left to the machine"
    );
    // what is foreseen, while several run: the expected figures (700 MiB here) against the limit, and what
    // the jobs are still expected to take (300 MiB) against what the machine has free above its floor
    assert!(exceeded(&running, Some(699 * MIB), plenty, total)
        .unwrap()
        .contains("expected to hold 700 MiB, the memory limit is 699 MiB"));
    assert_eq!(exceeded(&running, Some(700 * MIB), plenty, total), None);
    assert!(exceeded(&running, None, (256 + 299) * MIB, small)
        .unwrap()
        .contains("expected to take 300 MiB more, 299 MiB are free"));
    assert_eq!(exceeded(&running, None, (256 + 300) * MIB, small), None);
    assert_eq!(
        exceeded(&running[..1], Some(399 * MIB), plenty, total),
        None,
        "alone, only what it holds counts"
    );
    assert!(
        exceeded(&running[..1], Some(99 * MIB), plenty, total).is_some(),
        "but not beyond the limit"
    );
}

fn measured(manager: &Manager, id: &str) -> u64 {
    let start = Instant::now();
    loop {
        let job = manager.get(id).unwrap();
        let held = job.usage.and_then(|u| u.memory_bytes).unwrap_or(0);
        if held > 30 * MIB && manager.progress(id).unwrap().settled {
            return held;
        }
        assert!(
            start.elapsed() < Duration::from_secs(20),
            "the job does not take its memory: {held}"
        );
        std::thread::sleep(Duration::from_millis(50));
    }
}

#[test]
fn a_job_waits_for_memory_and_one_too_many_is_put_back_in_the_queue() {
    let fixture = Fixture::new("memory");
    let manager = fixture.manager(2);
    manager.set_memory_probe(|| (64 * GIB, 128 * GIB));
    // one job that holds about 40 MB, and a limit that has room for one such job but not for two
    let first = manager.submit(&request("first", "hog")).unwrap();
    let holds = measured(&manager, &first.id);
    manager.set_memory_limit(Some(holds + holds / 2));
    let second = manager.submit(&request("second", "hog")).unwrap();
    let start = Instant::now();
    let waiting = loop {
        let job = manager.get(&second.id).unwrap();
        if !job.message.is_empty() {
            break job;
        }
        assert!(start.elapsed() < Duration::from_secs(10), "no reason is given");
        std::thread::sleep(Duration::from_millis(20));
    };
    assert_eq!(waiting.state, State::Queued);
    assert!(
        waiting.message.starts_with("waits for memory:") && waiting.message.contains("taken from the largest running"),
        "{}",
        waiting.message
    );
    // with the limit lifted it starts within the half second of the next look
    manager.set_memory_limit(None);
    wait(&manager, &second.id, |s| s == State::Running);
    assert!(manager.get(&second.id).unwrap().message.is_empty());
    measured(&manager, &second.id);
    // a limit while both run, with room for the larger of them and not for both: the one started last is
    // ended and waits, the other goes on (the readings are taken when the shells have come to rest)
    std::thread::sleep(Duration::from_millis(1200));
    let larger = measured(&manager, &first.id).max(measured(&manager, &second.id));
    manager.set_memory_limit(Some(larger + 5 * MIB));
    let start = Instant::now();
    let displaced = loop {
        let job = manager.get(&second.id).unwrap();
        if job.displaced == 1 {
            break job;
        }
        assert!(start.elapsed() < Duration::from_secs(10), "the guard does nothing");
        std::thread::sleep(Duration::from_millis(20));
    };
    assert_eq!((displaced.state, displaced.continued), (State::Queued, 1));
    // why it was put back is replaced at once by why it waits now: its need is known and does not fit
    assert!(
        displaced.message.contains("memory limit is") || displaced.message.contains("known from its earlier run"),
        "{}",
        displaced.message
    );
    assert!(displaced.usage.as_ref().unwrap().peak_memory_bytes > 30 * MIB);
    assert_eq!(manager.get(&first.id).unwrap().state, State::Running);
    // now its need is known, and it still does not fit beside the first
    std::thread::sleep(Duration::from_millis(700));
    let still = manager.get(&second.id).unwrap();
    assert_eq!(still.state, State::Queued);
    assert!(
        still.message.contains("known from its earlier run"),
        "{}",
        still.message
    );
    // the first ends: the place and the memory are free, and the displaced job is continued
    manager.stop(&first.id).unwrap();
    assert_eq!(wait(&manager, &first.id, State::is_final), State::Completed);
    assert_eq!(wait(&manager, &second.id, State::is_final), State::Completed);
    let done = manager.get(&second.id).unwrap();
    assert!(done.message.is_empty() && done.displaced == 1);
    assert!(manager.log(&second.id, 10_000).unwrap().contains("continuing"));

    // a job that is over the limit all by itself cannot be helped by waiting: it fails and says why
    manager.set_memory_limit(Some(10 * MIB));
    let alone = manager.submit(&request("alone", "hog")).unwrap();
    assert_eq!(wait(&manager, &alone.id, State::is_final), State::Failed);
    let failed = manager.get(&alone.id).unwrap();
    assert!(
        failed.message.contains("does not fit into the limit") && failed.message.contains("memory limit is 10 MiB"),
        "{}",
        failed.message
    );
}

#[test]
fn a_job_waits_while_the_machine_has_too_little_memory_left() {
    let fixture = Fixture::new("machine-memory");
    let manager = fixture.manager(2);
    let free = std::sync::Arc::new(std::sync::atomic::AtomicU64::new(64 * GIB));
    let read = std::sync::Arc::clone(&free);
    manager.set_memory_probe(move || (read.load(std::sync::atomic::Ordering::SeqCst), 8 * GIB));
    let first = manager.submit(&request("first", "hog")).unwrap();
    measured(&manager, &first.id);
    // 256 MiB is the floor of this machine; with 10 MiB more a job of 40 MB does not fit
    free.store(266 * MIB, std::sync::atomic::Ordering::SeqCst);
    let second = manager.submit(&request("second", "ok")).unwrap();
    let start = Instant::now();
    loop {
        let job = manager.get(&second.id).unwrap();
        if job.message.contains("free on this machine") {
            assert_eq!(job.state, State::Queued);
            break;
        }
        assert!(start.elapsed() < Duration::from_secs(10), "{job:?}");
        std::thread::sleep(Duration::from_millis(20));
    }
    free.store(64 * GIB, std::sync::atomic::Ordering::SeqCst);
    assert_eq!(wait(&manager, &second.id, State::is_final), State::Completed);
    manager.stop(&first.id).unwrap();
    wait(&manager, &first.id, State::is_final);
}

#[test]
fn the_estimate_of_the_engine_decides_before_the_memory_is_taken() {
    let fixture = Fixture::new("estimate");
    let manager = fixture.manager(2);
    manager.set_memory_probe(|| (64 * GIB, 128 * GIB));
    manager.set_memory_limit(Some(600 * MIB));
    // the stand-in says after its "initialisation" that it will hold 500 MiB (it never does)
    let first = manager.submit(&request("first", "claims")).unwrap();
    let start = Instant::now();
    while manager.progress(&first.id).unwrap().estimated_memory_bytes != Some(500 * MIB) {
        assert!(start.elapsed() < Duration::from_secs(10), "no estimate arrives");
        std::thread::sleep(Duration::from_millis(20));
    }
    // a second one is expected to need as much: both do not fit into 600 MiB, although hardly any is held
    let second = manager.submit(&request("second", "claims")).unwrap();
    let message = |id: &str, wanted: &str| {
        let start = Instant::now();
        loop {
            let job = manager.get(id).unwrap();
            if job.message.contains(wanted) {
                return job;
            }
            assert!(
                start.elapsed() < Duration::from_secs(10),
                "{wanted:?} does not come: {job:?}"
            );
            std::thread::sleep(Duration::from_millis(20));
        }
    };
    let waiting = message(
        &second.id,
        "500 MiB (taken from the largest running calculation) beside 500 MiB",
    );
    assert_eq!(waiting.state, State::Queued);
    // without the limit it starts; when the limit is back and its own estimate is there, it is put back
    // before it has taken the memory, and now waits with what is known about it
    manager.set_memory_limit(None);
    wait(&manager, &second.id, |s| s == State::Running);
    let start = Instant::now();
    while manager.progress(&second.id).unwrap().estimated_memory_bytes.is_none() {
        assert!(start.elapsed() < Duration::from_secs(10), "no estimate arrives");
        std::thread::sleep(Duration::from_millis(20));
    }
    manager.set_memory_limit(Some(600 * MIB));
    let back = message(&second.id, "500 MiB (known from its earlier run) beside 500 MiB");
    assert_eq!((back.state, back.displaced), (State::Queued, 1));
    assert!(
        back.usage.is_none_or(|u| u.peak_memory_bytes < 100 * MIB),
        "it was ended for what was foreseen"
    );
    assert_eq!(manager.get(&first.id).unwrap().state, State::Running);
    manager.stop(&first.id).unwrap();
    wait(&manager, &first.id, State::is_final);
    // alone it starts again, whatever it is expected to hold
    assert_eq!(wait(&manager, &second.id, State::is_final), State::Completed);
}
