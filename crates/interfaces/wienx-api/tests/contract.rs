//! The request function against the contract in `API_CONTRACTS.md`.

use serde_json::{json, Value};
use wienx_api::App;

struct Fixture {
    app: App,
    home: std::path::PathBuf,
}

impl Fixture {
    fn new(name: &str) -> Self {
        let home = std::env::temp_dir().join(format!("wienx-api-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&home);
        Self {
            app: App::open(&home).unwrap(),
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
}

impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.home);
    }
}

fn rock_salt() -> Value {
    let h = 0.5;
    let sites: Vec<Value> = [
        ("Na", [0.0, 0.0, 0.0]),
        ("Na", [h, h, 0.0]),
        ("Na", [h, 0.0, h]),
        ("Na", [0.0, h, h]),
        ("Cl", [h, h, h]),
        ("Cl", [0.0, 0.0, h]),
        ("Cl", [0.0, h, 0.0]),
        ("Cl", [h, 0.0, 0.0]),
    ]
    .iter()
    .enumerate()
    .map(|(i, (e, f))| json!({ "label": format!("{e}{i}"), "element": e, "fractional": f }))
    .collect();
    json!({ "name": "NaCl", "lattice": { "vectors": [[5.64, 0.0, 0.0], [0.0, 5.64, 0.0], [0.0, 0.0, 5.64]] }, "sites": sites })
}

#[test]
fn project_life_cycle_with_structure() {
    let f = Fixture::new("life");
    assert_eq!(f.ok("GET", "/projects", Value::Null), json!([]));
    let (status, project) = f.call("POST", "/projects", json!({ "name": "Salt", "material": "NaCl" }));
    assert_eq!(status, 201);
    let id = project["id"].as_str().unwrap();
    assert_eq!(
        (
            project["has_structure"].as_bool(),
            project["calculation_count"].as_u64()
        ),
        (Some(false), Some(0))
    );
    assert_eq!(f.call("GET", &format!("/projects/{id}/structure"), Value::Null).0, 404);

    let saved = f.ok("PUT", &format!("/projects/{id}/structure"), rock_salt());
    assert_eq!(saved["report"]["valid"], true);
    assert_eq!(saved["report"]["summary"]["formula"], "Na4 Cl4");
    let listed = f.ok("GET", &format!("/projects/{id}"), Value::Null);
    assert_eq!(
        (listed["formula"].as_str(), listed["site_count"].as_u64()),
        (Some("Na4 Cl4"), Some(8))
    );
    assert_eq!(
        f.ok("GET", &format!("/projects/{id}/structure"), Value::Null)["structure"],
        rock_salt()
    );

    // A structure with two atoms on one position is refused and the stored one stays.
    let mut broken = rock_salt();
    broken["sites"][1]["fractional"] = json!([0.0, 0.0, 0.0]);
    let (status, body) = f.call("PUT", &format!("/projects/{id}/structure"), broken);
    assert_eq!(
        (status, body["error"]["code"].as_str()),
        (422, Some("invalid_structure"))
    );
    assert_eq!(body["error"]["details"]["issues"][0]["code"], "duplicate_position");
    assert_eq!(
        f.ok("GET", &format!("/projects/{id}/structure"), Value::Null)["structure"],
        rock_salt()
    );

    let renamed = f.ok(
        "PATCH",
        &format!("/projects/{id}"),
        json!({ "name": "Rock salt", "archived": true }),
    );
    assert_eq!(
        (renamed["name"].as_str(), renamed["archived"].as_bool()),
        (Some("Rock salt"), Some(true))
    );
    assert_eq!(
        f.call("PATCH", &format!("/projects/{id}"), json!({ "nmae": "typo" })).0,
        400
    );
    let (status, copy) = f.call("POST", &format!("/projects/{id}/duplicate"), json!({ "name": "Copy" }));
    assert_eq!((status, copy["has_structure"].as_bool()), (201, Some(true)));
    let trashed = f.ok("DELETE", &format!("/projects/{id}"), Value::Null);
    assert!(std::path::Path::new(trashed["trashed_to"].as_str().unwrap())
        .join("structure/structure.json")
        .is_file());
    assert_eq!(f.call("GET", &format!("/projects/{id}"), Value::Null).0, 404);
    assert_eq!(f.ok("GET", "/projects", Value::Null).as_array().unwrap().len(), 1);
}

#[test]
fn structures_are_edited_imported_exported_and_analysed() {
    let f = Fixture::new("structures");
    let empty = f.ok(
        "POST",
        "/structures/new",
        json!({ "name": "new", "cell": { "a": 3.0, "b": 3.0, "c": 5.0, "alpha": 90.0, "beta": 90.0, "gamma": 120.0 } }),
    );
    assert_eq!(empty["report"]["issues"][0]["code"], "empty_structure");
    let one = f.ok("POST", "/structures/edit", json!({ "structure": empty["structure"], "operation": { "type": "add_site", "element": "mg", "fractional": [1.0 / 3.0, 2.0 / 3.0, 0.25] } }));
    let two = f.ok("POST", "/structures/edit", json!({ "structure": one["structure"], "operation": { "type": "add_site", "element": "Mg", "fractional": [2.0 / 3.0, 1.0 / 3.0, 0.75] } }));
    assert_eq!(two["structure"]["sites"][1]["label"], "Mg2");
    assert_eq!(two["report"]["sites"][0]["atomic_number"], 12);
    let symmetry = f.ok("POST", "/structures/symmetry", json!({ "structure": two["structure"] }));
    assert_eq!(
        (symmetry["operation_count"].as_u64(), symmetry["tolerance"].as_f64()),
        (Some(24), Some(1e-4))
    );

    let (status, body) = f.call(
        "POST",
        "/structures/edit",
        json!({ "structure": two["structure"], "operation": { "type": "remove_site", "index": 7 } }),
    );
    assert_eq!((status, body["error"]["code"].as_str()), (400, Some("bad_request")));
    let (status, _) = f.call(
        "POST",
        "/structures/edit",
        json!({ "structure": two["structure"], "operation": { "type": "explode" } }),
    );
    assert_eq!(status, 400);

    let cif = f.ok(
        "POST",
        "/structures/export",
        json!({ "structure": two["structure"], "format": "cif" }),
    );
    assert_eq!(cif["filename"], "new.cif");
    let back = f.ok(
        "POST",
        "/structures/import",
        json!({ "format": "cif", "filename": "new.cif", "content": cif["content"] }),
    );
    assert_eq!(back["structure"]["sites"], two["structure"]["sites"]);
    assert!(back["notes"].as_array().is_some_and(|n| !n.is_empty()));
    assert_eq!(
        f.call(
            "POST",
            "/structures/import",
            json!({ "format": "poscar", "filename": "x", "content": "" })
        )
        .0,
        422
    );
    assert_eq!(
        f.call(
            "POST",
            "/structures/import",
            json!({ "format": "cif", "filename": "x", "content": "nonsense" })
        )
        .0,
        400
    );

    let report = f.ok("POST", "/structures/validate", rock_salt());
    assert!((report["summary"]["density"].as_f64().unwrap() - 2.163).abs() < 0.01);
}

#[test]
fn system_settings_and_unknown_routes() {
    let f = Fixture::new("system");
    let health = f.ok("GET", "/system/health", Value::Null);
    assert_eq!(
        (health["status"].as_str(), health["version"].as_str()),
        (Some("ok"), Some(env!("CARGO_PKG_VERSION")))
    );
    let resources = f.ok("GET", "/system/resources", Value::Null);
    assert!(resources["cpu"]["logical_cores"].as_u64().unwrap() >= 1);
    assert!(resources["usage"]["cpu_percent"].is_null());
    assert!(
        resources["memory"]["available_bytes"].as_u64().unwrap()
            <= resources["memory"]["total_bytes"].as_u64().unwrap()
    );
    assert_eq!(resources["disks"][0]["purpose"], "projects");

    assert_eq!(f.ok("GET", "/system/verification", Value::Null), Value::Null);
    let run = f.ok("POST", "/system/verification/run", Value::Null);
    let tests = run["tests"].as_array().unwrap();
    assert_eq!(tests.len(), 12);
    for t in tests {
        assert_eq!(t["status"], "passed", "{t}");
        assert!(t["measured"].as_f64().unwrap() <= t["tolerance"].as_f64().unwrap());
    }
    assert_eq!(f.ok("GET", "/system/verification", Value::Null), run);

    let mut settings = f.ok("GET", "/settings", Value::Null);
    assert_eq!(
        (settings["theme"].as_str(), settings["onboarding_done"].as_bool()),
        (Some("system"), Some(false))
    );
    settings["theme"] = json!("dark");
    settings["thread_budget"] = json!(4);
    assert_eq!(f.ok("PUT", "/settings", settings.clone()), settings);
    assert_eq!(f.ok("GET", "/settings", Value::Null), settings);
    settings["symmetry_tolerance"] = json!(-1.0);
    assert_eq!(f.call("PUT", "/settings", settings).0, 400);

    assert_eq!(f.ok("GET", "/elements", Value::Null).as_array().unwrap().len(), 118);
    let features = f.ok("GET", "/features", Value::Null);
    assert!(features
        .as_array()
        .unwrap()
        .iter()
        .any(|x| x["id"] == "engine.forces" && x["status"] == "planned"));
    assert_eq!(f.call("GET", "/results", Value::Null).0, 404);
    assert_eq!(f.call("DELETE", "/settings", Value::Null).0, 405);
    assert_eq!(f.call("POST", "/projects", json!("text")).0, 400);
}
