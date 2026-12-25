//! WienX Studio desktop shell.
//!
//! The window shows the interface built in `frontend/dist`. The interface talks to the Rust
//! application through one command, `api_request`, which calls `wienx_api::App::handle`: the same
//! function the HTTP server uses. No network port is opened.

#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use serde_json::Value;
use std::sync::Arc;
use wienx_api::App;

/// Status and body of an answer, as in `API_CONTRACTS.md`.
#[derive(serde::Serialize)]
struct Answer {
    status: u16,
    body: Value,
}

/// The single command of the desktop application.
#[tauri::command]
async fn api_request(
    app: tauri::State<'_, Arc<App>>,
    method: String,
    path: String,
    body: Option<Value>,
) -> Result<Answer, String> {
    let app = app.inner().clone();
    // Requests read and write files and may run numerical checks: keep them off the event loop.
    tauri::async_runtime::spawn_blocking(move || {
        let started = std::time::Instant::now();
        let r = app.handle(&method, &path, &body.unwrap_or(Value::Null));
        tracing::info!(
            status = r.status,
            ms = started.elapsed().as_secs_f64() * 1e3,
            "{method} {path}"
        );
        Answer {
            status: r.status,
            body: r.body,
        }
    })
    .await
    .map_err(|e| format!("the request handler stopped unexpectedly: {e}"))
}

fn logging(data: &std::path::Path) -> Result<(), String> {
    use tracing_subscriber::{fmt, layer::SubscriberExt, util::SubscriberInitExt, EnvFilter, Layer};
    let dir = data.join("logs");
    std::fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let file = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(dir.join("wienx.jsonl"))
        .map_err(|e| format!("{}: {e}", dir.display()))?;
    let level = || EnvFilter::try_from_env("WIENX_LOG").unwrap_or_else(|_| EnvFilter::new("info"));
    tracing_subscriber::registry()
        .with(
            fmt::layer()
                .json()
                .with_writer(std::sync::Mutex::new(file))
                .with_filter(level()),
        )
        .with(fmt::layer().compact().with_writer(std::io::stderr).with_filter(level()))
        .try_init()
        .map_err(|e| e.to_string())
}

/// The engine of calculations is this program itself, started again with `engine` as its first word: every
/// calculation then runs in a process of its own.
fn engine() -> Option<wienx_api::Engine> {
    std::env::current_exe().ok().map(|program| wienx_api::Engine {
        program,
        arguments: vec!["engine".into()],
    })
}

fn main() -> std::process::ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().is_some_and(|a| a == "engine") {
        return wienx_workflow::run(&args[1..]);
    }
    let home = App::default_home();
    let app = match App::open_with_engine(&home, engine())
        .map_err(|e| e.to_string())
        .and_then(|app| logging(&home).map(|()| app))
    {
        Ok(app) => Arc::new(app),
        Err(e) => {
            eprintln!("WienX Studio cannot use its data directory {}: {e}", home.display());
            return std::process::ExitCode::FAILURE;
        }
    };
    tracing::info!(version = wienx_api::VERSION, data = %home.display(), "WienX Studio starting");
    let result = tauri::Builder::default()
        .manage(app)
        .invoke_handler(tauri::generate_handler![api_request])
        .run(tauri::generate_context!());
    match result {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(e) => {
            tracing::error!("the window could not be opened: {e}");
            eprintln!("WienX Studio could not open its window: {e}");
            std::process::ExitCode::FAILURE
        }
    }
}
