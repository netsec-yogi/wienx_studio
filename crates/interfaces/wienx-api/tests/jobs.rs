//! The job endpoints against the contract in `API_CONTRACTS.md`, with a stand-in for the engine (a shell
//! script that records two iterations). The real engine behind the same endpoints is exercised by
//! `tools/e2e/run.mjs` and by the tests of `wienx-cli`.

use serde_json::{json, Value};
use std::os::unix::fs::PermissionsExt;
use std::time::{Duration, Instant};
use wienx_api::{App, Engine};

const SCRIPT: &str = r#"#!/bin/sh
events=$5
echo "engine called with: $*"
case "$*" in *" -post "*)
  echo '{"event":"post","state":"started"}' >> "$events"
  echo '{"event":"stage","stage":"dos"}' >> "$events"
  case "$*" in *"-dos"*) echo '{"unit":"eV","own_mesh":true,"spins":[]}' > case.dos.json;; esac
  case "$*" in *"-optics"*) echo '{"energies_ev":[0.1],"components":[],"kpoints":800}' > case.optics.json;; esac
  echo '{"event":"post","state":"finished"}' >> "$events"; exit 0;;
esac
echo '{"event":"stage","stage":"init"}' >> "$events"
echo '{"event":"estimate","memory_bytes":123456789,"largest":"lapw0"}' >> "$events"
echo '{"event":"stage","stage":"scf"}' >> "$events"
echo '{"event":"cycle","number":1,"left":40}' >> "$events"
case "$*" in *"-i 9"*)
  echo '{"event":"iteration","number":1,"energy":"-10.4","distance":"0.2","energy_converged":false,"charge_converged":null}' >> "$events"
  n=0; while [ ! -e .stop ] && [ $n -lt 300 ]; do sleep 0.1; n=$((n+1)); done
  rm -f .stop
  echo '{"event":"iteration","number":2,"energy":"-10.5","distance":"0.1","energy_converged":false,"charge_converged":null}' >> "$events"
  echo '{"event":"end","result":"stopped","energy":"-10.5"}' >> "$events"; exit 1;;
esac
case "$*" in *" -continue "*) echo '{"event":"continued","iterations_before":0,"initialisation":"kept"}' >> "$events";; *"-i 7"*) sleep 30;; esac
echo '{"event":"iteration","number":1,"energy":"-10.5","distance":"0.1","energy_converged":false,"charge_converged":null}' >> "$events"
echo '{"event":"iteration","number":2,"energy":"-10.6","distance":"0.01","energy_converged":true,"charge_converged":null}' >> "$events"
echo ":ENE -10.6" > case.scf
echo '{"event":"end","result":"converged","energy":"-10.6","fermi_energy":"0.3","gap_ev":"0.5"}' >> "$events"
"#;

/// The stand-in engine, written once for all tests of this file before any of them starts a process: a
/// script that is written while another thread starts a process cannot be executed ("text file busy").
fn engine_script() -> std::path::PathBuf {
    static SCRIPT_FILE: std::sync::OnceLock<std::path::PathBuf> = std::sync::OnceLock::new();
    SCRIPT_FILE
        .get_or_init(|| {
            let path = std::env::temp_dir().join(format!("wienx-api-jobs-engine-{}.sh", std::process::id()));
            std::fs::write(&path, SCRIPT).unwrap();
            std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o755)).unwrap();
            path
        })
        .clone()
}

struct Fixture {
    app: App,
    home: std::path::PathBuf,
}

impl Fixture {
    fn new(name: &str, with_engine: bool) -> Self {
        let home = std::env::temp_dir().join(format!("wienx-api-jobs-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&home);
        std::fs::create_dir_all(&home).unwrap();
        let script = engine_script();
        let engine = with_engine.then(|| Engine {
            program: script,
            arguments: vec!["engine".into()],
        });
        Self {
            app: App::open_with_engine(&home, engine).unwrap(),
            home,
        }
    }
    fn call(&self, method: &str, path: &str, body: Value) -> (u16, Value) {
        let r = self.app.handle(method, path, &body);
        (r.status, r.body)
    }
    fn ok(&self, method: &str, path: &str, body: Value) -> Value {
        let (status, body) = self.call(method, path, body);
        assert!(status < 300, "{method} {path}: {status} {body}");
        body
    }
    fn project(&self) -> String {
        self.ok("POST", "/projects", json!({ "name": "Silicon" }))["id"]
            .as_str()
            .unwrap()
            .to_string()
    }
    fn wait(&self, id: &str, state: &str) -> Value {
        let start = Instant::now();
        loop {
            let answer = self.ok("GET", &format!("/jobs/{id}"), Value::Null);
            if answer["job"]["state"] == state {
                return answer;
            }
            assert!(
                start.elapsed() < Duration::from_secs(20),
                "job stays {}",
                answer["job"]["state"]
            );
            std::thread::sleep(Duration::from_millis(20));
        }
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.home);
    }
}

fn silicon() -> String {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../validation/reference/si/si.struct");
    std::fs::read_to_string(path).unwrap()
}

#[test]
fn a_calculation_is_submitted_followed_and_removed() {
    let f = Fixture::new("life", true);
    let project = f.project();
    assert_eq!(f.ok("GET", "/jobs", Value::Null), json!([]));
    let settings =
        json!({ "precision": 0, "kpoints": 100, "functional": "LDA", "energy_limit": "0.001", "max_iterations": 20 });
    let (status, made) = f.call(
        "POST",
        "/jobs",
        json!({ "project_id": project, "name": "first run", "struct_file": silicon(), "settings": settings }),
    );
    assert_eq!(status, 201, "{made}");
    let id = made["job"]["id"].as_str().unwrap().to_string();
    assert_eq!(made["job"]["project_id"], project);
    assert_eq!(
        made["job"]["init_options"],
        json!(["-prec", "0", "-numk", "100", "-vxc", "LDA"])
    );
    assert_eq!(made["job"]["scf_options"], json!(["-ec", "0.001", "-i", "20"]));
    // the settings stay with the calculation as they were given, for another one alike
    assert_eq!(made["job"]["settings"], settings);
    let done = f.wait(&id, "completed");
    assert_eq!(done["result"], "converged");
    assert_eq!(done["job"]["settings"], settings);
    assert_eq!(
        (&done["iterations"], &done["energy"], &done["distance"]),
        (&json!(2), &json!("-10.6"), &json!("0.01"))
    );
    assert_eq!(done["iteration_records"].as_array().unwrap().len(), 2);
    assert_eq!(done["iteration_records"][0]["energy"], "-10.5");
    // what the engine expects to hold, as it said before the cycle
    assert_eq!(done["estimated_memory_bytes"], 123_456_789_u64);
    assert_eq!(done["end"]["gap_ev"], "0.5");
    assert_eq!(done["stage"], "scf");
    // the engine was called with the options, in the directory of the job
    let log = f.ok("GET", &format!("/jobs/{id}/log"), Value::Null);
    let expected = "engine called with: engine calculate case -events ../events.jsonl -init -prec 0 -numk 100 -vxc LDA -scf -ec 0.001 -i 20";
    assert_eq!(log["text"].as_str().unwrap().trim(), expected);
    let files = f.ok("GET", &format!("/jobs/{id}/files"), Value::Null);
    let names: Vec<&str> = files
        .as_array()
        .unwrap()
        .iter()
        .map(|e| e["name"].as_str().unwrap())
        .collect();
    assert_eq!(names, ["case.scf", "case.struct"]);
    let file = f.ok("GET", &format!("/jobs/{id}/files/case.scf"), Value::Null);
    assert_eq!(
        (&file["text"], &file["truncated"], &file["size"]),
        (&json!(":ENE -10.6\n"), &json!(false), &json!(11))
    );
    assert_eq!(f.call("GET", &format!("/jobs/{id}/files/nothing"), Value::Null).0, 404);
    assert_eq!(
        f.ok("GET", &format!("/projects/{project}"), Value::Null)["calculation_count"],
        1
    );
    assert_eq!(f.ok("GET", "/projects", Value::Null)[0]["calculation_count"], 1);
    // lists: all jobs, and those of a project
    assert_eq!(f.ok("GET", "/jobs", Value::Null).as_array().unwrap().len(), 1);
    assert_eq!(
        f.ok("GET", &format!("/projects/{project}/jobs"), Value::Null)[0]["job"]["id"],
        id.as_str()
    );
    let other = f.project();
    assert_eq!(f.ok("GET", &format!("/projects/{other}/jobs"), Value::Null), json!([]));
    assert_eq!(f.call("GET", "/projects/nothing/jobs", Value::Null).0, 404);
    // a finished job cannot be cancelled, but removed
    assert_eq!(f.call("POST", &format!("/jobs/{id}/cancel"), Value::Null).0, 400);
    assert_eq!(
        f.ok("DELETE", &format!("/jobs/{id}"), Value::Null),
        json!({ "deleted": true })
    );
    assert_eq!(f.call("GET", &format!("/jobs/{id}"), Value::Null).0, 404);
    assert!(!f.home.join("jobs").join(&id).exists());
}

#[test]
fn a_running_calculation_is_cancelled_and_the_next_one_starts() {
    let f = Fixture::new("cancel", true);
    let project = f.project();
    let submit = |name: &str, iterations: u32| {
        let body = json!({ "project_id": project, "name": name, "struct_file": silicon(), "settings": { "max_iterations": iterations } });
        f.ok("POST", "/jobs", body)["job"]["id"].as_str().unwrap().to_string()
    };
    let slow = submit("slow", 7);
    let next = submit("next", 5);
    // the record of events follows the start of the process; read it until the first cycle is there
    let start = Instant::now();
    let running = loop {
        let answer = f.wait(&slow, "running");
        if answer["cycle"] == 1 {
            break answer;
        }
        assert!(start.elapsed() < Duration::from_secs(20), "no event arrives");
        std::thread::sleep(Duration::from_millis(20));
    };
    assert_eq!((&running["stage"], &running["result"]), (&json!("scf"), &Value::Null));
    assert_eq!(
        f.ok("GET", &format!("/jobs/{next}"), Value::Null)["job"]["state"],
        "queued"
    );
    assert_eq!(f.call("DELETE", &format!("/jobs/{slow}"), Value::Null).0, 400);
    let cancelled = f.ok("POST", &format!("/jobs/{slow}/cancel"), Value::Null);
    assert_eq!(cancelled["job"]["state"], "cancelled");
    f.wait(&next, "completed");
    // what was cancelled can go on; what converged cannot, and neither can what is not there
    assert_eq!(cancelled["can_continue"], true);
    let again = f.ok("POST", &format!("/jobs/{slow}/continue"), Value::Null);
    assert_eq!(
        (&again["job"]["continued"], &again["job"]["finished_at"]),
        (&json!(1), &Value::Null)
    );
    let done = f.wait(&slow, "completed");
    assert_eq!(
        (&done["result"], &done["iterations"], &done["can_continue"]),
        (&json!("converged"), &json!(2), &json!(false))
    );
    let log = f.ok("GET", &format!("/jobs/{slow}/log"), Value::Null);
    let lines: Vec<&str> = log["text"].as_str().unwrap().lines().collect();
    assert_eq!(lines.len(), 2, "the log of the first run is kept: {lines:?}");
    assert!(
        lines[1].contains("-events ../events.jsonl -continue -init"),
        "{lines:?}"
    );
    assert_eq!(f.call("POST", &format!("/jobs/{slow}/continue"), Value::Null).0, 400);
    assert_eq!(f.call("POST", "/jobs/nothing/continue", Value::Null).0, 404);
    // sphere radii on request: one more word for the engine
    let body =
        json!({ "project_id": project, "name": "radii", "struct_file": silicon(), "settings": { "set_radii": true } });
    let made = f.ok("POST", "/jobs", body);
    assert_eq!(made["job"]["set_radii"], true);
    let id = made["job"]["id"].as_str().unwrap();
    f.wait(id, "completed");
    let log = f.ok("GET", &format!("/jobs/{id}/log"), Value::Null);
    assert_eq!(
        log["text"].as_str().unwrap().trim(),
        "engine called with: engine calculate case -events ../events.jsonl -setrmt -init -scf"
    );
    // a calculation that has converged is given more to do: bands and densities of states, nothing else
    let before = f.ok("GET", &format!("/jobs/{id}"), Value::Null);
    assert_eq!(
        (&before["can_post_process"], &before["post_processing"]),
        (&json!(true), &json!(false))
    );
    assert_eq!(f.call("GET", &format!("/jobs/{id}/dos"), Value::Null).0, 404);
    let path = format!("/jobs/{id}/postprocess");
    let body = json!({ "band_structure": true, "band_weight_atom": 1, "density_of_states": true, "dos_kpoints": 500 });
    let asked = f.ok("POST", &path, body);
    assert_eq!(
        (
            &asked["can_post_process"],
            &asked["post_processing"],
            &asked["can_continue"]
        ),
        (&json!(false), &json!(true), &json!(false))
    );
    assert_ne!(asked["job"]["state"], "completed");
    let after = f.wait(id, "completed");
    assert_eq!(
        (
            &after["result"],
            &after["iterations"],
            &after["energy"],
            &after["stage"]
        ),
        (&json!("converged"), &json!(2), &json!("-10.6"), &json!("dos"))
    );
    assert_eq!(
        (
            &after["can_post_process"],
            &after["post_processing"],
            &after["job"]["message"]
        ),
        (&json!(true), &json!(false), &json!(""))
    );
    assert_eq!(after["job"]["dos_options"], json!(["-numk", "500"]));
    assert_eq!(after["job"]["bands_options"], json!(["-atom", "1", "-part", "total"]));
    assert_eq!(f.ok("GET", &format!("/jobs/{id}/dos"), Value::Null)["own_mesh"], true);
    let log = f.ok("GET", &format!("/jobs/{id}/log"), Value::Null);
    assert_eq!(
        log["text"].as_str().unwrap().lines().last().unwrap(),
        "engine called with: engine calculate case -events ../events.jsonl -post -bands -atom 1 -part total -dos -numk 500"
    );
    // optical spectra the same way: the k-points are not assumed
    assert_eq!(f.call("GET", &format!("/jobs/{id}/optics"), Value::Null).0, 404);
    assert_eq!(f.call("POST", &path, json!({ "optical_spectra": true })).0, 400);
    f.ok(
        "POST",
        &path,
        json!({ "optical_spectra": true, "optics_kpoints": 800, "optics_broadening_ev": 0.05 }),
    );
    let after = f.wait(id, "completed");
    assert_eq!(
        after["job"]["optics_options"],
        json!(["-numk", "800", "-gamma", "0.05"])
    );
    assert_eq!(
        after["job"]["dos_options"],
        json!(["-numk", "500"]),
        "what was made before stays"
    );
    assert_eq!(f.ok("GET", &format!("/jobs/{id}/optics"), Value::Null)["kpoints"], 800);
    let log = f.ok("GET", &format!("/jobs/{id}/log"), Value::Null);
    assert_eq!(
        log["text"].as_str().unwrap().lines().last().unwrap(),
        "engine called with: engine calculate case -events ../events.jsonl -post -optics -numk 800 -gamma 0.05"
    );
    // nothing asked for, something of the calculation itself, no such job, a calculation that did not converge
    assert_eq!(f.call("POST", &path, json!({})).0, 400);
    assert_eq!(
        f.call("POST", &path, json!({ "density_of_states": true, "kpoints": 500 }))
            .0,
        400
    );
    assert_eq!(
        f.call(
            "POST",
            "/jobs/nothing/postprocess",
            json!({ "density_of_states": true })
        )
        .0,
        404
    );
    let body = json!({ "project_id": project, "name": "stopped", "struct_file": silicon(), "settings": { "max_iterations": 7 } });
    let open = f.ok("POST", "/jobs", body)["job"]["id"].as_str().unwrap().to_string();
    f.wait(&open, "running");
    f.ok("POST", &format!("/jobs/{open}/cancel"), Value::Null);
    let refused = f.call(
        "POST",
        &format!("/jobs/{open}/postprocess"),
        json!({ "density_of_states": true }),
    );
    assert_eq!(refused.0, 400, "{}", refused.1);
}

#[test]
fn a_calculation_starts_from_the_structure_of_the_project() {
    let f = Fixture::new("structure", true);
    let project = f.project();
    // a project without a structure has nothing to start from
    let (status, answer) = f.call("POST", "/jobs", json!({ "project_id": project, "name": "x" }));
    assert_eq!(
        (status, answer["error"]["code"].as_str().unwrap()),
        (422, "no_structure")
    );
    // silicon in its conventional cell: 8 atoms
    let import = json!({ "format": "wien2k-struct", "filename": "si.struct", "content": silicon() });
    let structure = f.ok("POST", "/structures/import", import)["structure"].clone();
    assert_eq!(structure["sites"].as_array().unwrap().len(), 8);
    f.ok("PUT", &format!("/projects/{project}/structure"), structure);
    let run = |body: Value| {
        let made = f.ok("POST", "/jobs", body);
        let id = made["job"]["id"].as_str().unwrap().to_string();
        f.wait(&id, "completed");
        let log = f.ok("GET", &format!("/jobs/{id}/log"), Value::Null)["text"]
            .as_str()
            .unwrap()
            .trim()
            .to_string();
        let file = f.ok("GET", &format!("/jobs/{id}/files/case.struct"), Value::Null)["text"]
            .as_str()
            .unwrap()
            .to_string();
        (made, log, file)
    };
    // symmetry and sphere radii are found by the engine: atoms named by their element alone
    let (made, log, file) = run(json!({ "project_id": project, "name": "from the project" }));
    assert_eq!(
        (
            &made["job"]["from_structure"],
            &made["job"]["find_symmetry"],
            &made["job"]["set_radii"]
        ),
        (&json!(true), &json!(true), &json!(true))
    );
    assert_eq!(
        log,
        "engine called with: engine calculate case -events ../events.jsonl -sgroup -setrmt -init -scf"
    );
    assert!(
        file.lines()
            .nth(1)
            .unwrap()
            .starts_with("P   LATTICE,NONEQUIV.ATOMS:  8"),
        "{file}"
    );
    assert_eq!(file.matches("Si         NPT=").count(), 8, "{file}");
    // the cell as it is: every atom keeps a name of its own, the radii are still set
    let as_given = json!({ "project_id": project, "name": "as given", "settings": { "find_symmetry": false } });
    let (made, log, file) = run(as_given);
    assert_eq!(made["job"]["find_symmetry"], false);
    assert_eq!(
        log,
        "engine called with: engine calculate case -events ../events.jsonl -setrmt -init -scf"
    );
    assert!(
        file.contains("Si1        NPT=") && file.contains("Si8        NPT="),
        "{file}"
    );
    // an antiferromagnet: the operation between the spins goes to the engine, the cycle is the one for it
    let afm = json!({ "project_id": project, "name": "afm", "struct_file": silicon(), "settings":
        { "spin_polarized": true, "moments": "ud", "spin_operation": " 0.5, 0.5,0.5 " } });
    let (made, log, _) = run(afm);
    assert_eq!(made["job"]["spin_operation"], "0.5,0.5,0.5");
    assert_eq!(
        log,
        "engine called with: engine calculate case -events ../events.jsonl -afm 0.5,0.5,0.5 -init -sp -moments ud -scf -sp -afm"
    );
    // rounded positions: the tolerance goes to the engine, which makes the structure exact
    let rounded = json!({ "project_id": project, "name": "rounded", "settings": { "symmetry_tolerance": "0.0002" } });
    let (made, log, _) = run(rounded);
    assert_eq!(made["job"]["symmetry_tolerance"], "0.0002");
    assert_eq!(
        log,
        "engine called with: engine calculate case -events ../events.jsonl -exact 0.0002 -setrmt -init -scf"
    );
    // and sgroup for a struct file on request
    let body = json!({ "project_id": project, "name": "file", "struct_file": silicon(), "settings": { "find_symmetry": true } });
    let (made, log, _) = run(body);
    assert_eq!(
        (&made["job"]["from_structure"], &made["job"]["set_radii"]),
        (&json!(false), &json!(false))
    );
    assert_eq!(
        log,
        "engine called with: engine calculate case -events ../events.jsonl -sgroup -init -scf"
    );
}

#[test]
fn requests_that_cannot_run_are_refused() {
    let f = Fixture::new("refuse", true);
    let project = f.project();
    let body = |change: Value| {
        let mut b = json!({ "project_id": project, "name": "x", "struct_file": silicon() });
        for (k, v) in change.as_object().unwrap() {
            b[k] = v.clone();
        }
        b
    };
    let code = |b: Value| {
        let (status, answer) = f.call("POST", "/jobs", b);
        (status, answer["error"]["code"].as_str().unwrap_or("").to_string())
    };
    assert_eq!(
        code(body(json!({ "project_id": "nothing" }))),
        (404, "not_found".into())
    );
    assert_eq!(
        code(body(json!({ "struct_file": "this is not a struct file" }))),
        (422, "invalid_structure".into())
    );
    assert_eq!(code(body(json!({ "name": " " }))), (400, "bad_request".into()));
    assert_eq!(
        code(body(json!({ "settings": { "precision": 4 } }))),
        (400, "bad_request".into())
    );
    assert_eq!(
        code(body(json!({ "settings": { "functional": "HSE" } }))),
        (400, "bad_request".into())
    );
    assert_eq!(
        code(body(json!({ "settings": { "spin": true } }))),
        (400, "bad_request".into())
    );
    assert_eq!(code(json!({ "name": "x" })), (400, "bad_request".into()));
    assert_eq!(
        f.ok("GET", "/jobs", Value::Null),
        json!([]),
        "a refused request leaves no job"
    );
    assert_eq!(f.call("GET", "/jobs/nothing", Value::Null).0, 404);
    assert_eq!(f.call("PUT", "/jobs", Value::Null).0, 405);
    // without an engine the jobs can be read but none is started
    let bare = Fixture::new("bare", false);
    let project = bare.project();
    let (status, answer) = bare.call(
        "POST",
        "/jobs",
        json!({ "project_id": project, "name": "x", "struct_file": silicon() }),
    );
    assert_eq!(
        (status, answer["error"]["code"].as_str().unwrap()),
        (503, "unavailable")
    );
    assert_eq!(bare.ok("GET", "/jobs", Value::Null), json!([]));
}

#[test]
fn a_calculation_is_stopped_after_its_iteration_and_several_run_at_the_same_time() {
    let f = Fixture::new("stop", true);
    let project = f.project();
    let submit = |name: &str, iterations: u32| {
        let body = json!({ "project_id": project, "name": name, "struct_file": silicon(), "settings": { "max_iterations": iterations } });
        f.ok("POST", "/jobs", body)
    };
    // two at the same time: the second does not wait, and the threads are shared out
    let mut settings = f.ok("GET", "/settings", Value::Null);
    assert_eq!(settings["concurrent_jobs"], 1);
    settings["concurrent_jobs"] = json!(2);
    settings["thread_budget"] = json!(6);
    f.ok("PUT", "/settings", settings.clone());
    let first = submit("first", 9);
    let second = submit("second", 9);
    assert_eq!(
        (&first["job"]["threads"], &second["job"]["threads"]),
        (&json!(3), &json!(3))
    );
    let (first, second) = (
        first["job"]["id"].as_str().unwrap(),
        second["job"]["id"].as_str().unwrap(),
    );
    f.wait(first, "running");
    f.wait(second, "running");
    let third = submit("third", 9);
    let third = third["job"]["id"].as_str().unwrap();
    assert_eq!(
        f.ok("GET", &format!("/jobs/{third}"), Value::Null)["job"]["state"],
        "queued"
    );
    // asked to stop: it stays running until the engine has ended by itself, then it can be continued
    let asked = f.ok("POST", &format!("/jobs/{first}/stop"), Value::Null);
    assert_eq!(
        (&asked["job"]["state"], &asked["job"]["stop_requested"]),
        (&json!("running"), &json!(true))
    );
    let ended = f.wait(first, "completed");
    assert_eq!(
        (&ended["result"], &ended["can_continue"], &ended["iterations"]),
        (&json!("stopped"), &json!(true), &json!(2))
    );
    assert_eq!(ended["job"]["stop_requested"], false);
    assert_eq!(f.call("POST", &format!("/jobs/{first}/stop"), Value::Null).0, 400);
    assert_eq!(f.call("POST", "/jobs/nothing/stop", Value::Null).0, 404);
    // its place goes to the one that waited; one at a time again holds back nothing that runs
    f.wait(third, "running");
    settings["concurrent_jobs"] = json!(1);
    f.ok("PUT", "/settings", settings.clone());
    assert_eq!(
        f.ok("GET", &format!("/jobs/{second}"), Value::Null)["job"]["state"],
        "running"
    );
    // a queued job that is asked to stop leaves the queue
    let fourth = submit("fourth", 9);
    let fourth = fourth["job"]["id"].as_str().unwrap();
    assert_eq!(
        f.ok("POST", &format!("/jobs/{fourth}/stop"), Value::Null)["job"]["state"],
        "cancelled"
    );
    for id in [second, third] {
        f.ok("POST", &format!("/jobs/{id}/stop"), Value::Null);
        f.wait(id, "completed");
    }
    settings["concurrent_jobs"] = json!(0);
    assert_eq!(f.call("PUT", "/settings", settings).0, 400);
}
