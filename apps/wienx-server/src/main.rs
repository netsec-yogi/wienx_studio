//! `wienx-server`: serves the application API on the loopback interface and, if given the built
//! interface, the WienX Studio pages, so that the application can be used from a browser on the
//! same machine. Remote access is not offered: there is no authentication yet.

use axum::{
    body::Bytes,
    extract::{DefaultBodyLimit, Path, State},
    http::{header, HeaderMap, Method, StatusCode},
    response::{IntoResponse, Response},
    routing::any,
    Json, Router,
};
use serde_json::{json, Value};
use std::{net::SocketAddr, path::PathBuf, process::ExitCode, sync::Arc};
use wienx_api::App;

const USAGE: &str = "usage: wienx-server [--bind 127.0.0.1:7878] [--data DIR] [--frontend DIR] [--dev-origin URL]

  --bind ADDR      address to listen on; must be a loopback address (default 127.0.0.1:7878)
  --data DIR       data directory (default $WIENX_HOME or ~/.local/share/wienx)
  --frontend DIR   folder with the built interface (frontend/dist); without it only the API is served
  --dev-origin URL also accept requests from this web origin, for the interface's development
                   server (npm run dev); must be on localhost, for example http://localhost:5173";

struct Options {
    bind: SocketAddr,
    data: PathBuf,
    frontend: Option<PathBuf>,
    dev_origin: Option<String>,
}

fn options(args: &[String]) -> Result<Options, String> {
    let mut o = Options {
        bind: SocketAddr::from(([127, 0, 0, 1], 7878)),
        data: App::default_home(),
        frontend: None,
        dev_origin: None,
    };
    let mut i = 0;
    while i < args.len() {
        let value = args.get(i + 1).ok_or_else(|| format!("{} needs a value", args[i]));
        match args[i].as_str() {
            "--bind" => o.bind = value?.parse().map_err(|e| format!("--bind: {e}"))?,
            "--data" => o.data = PathBuf::from(value?),
            "--frontend" => o.frontend = Some(PathBuf::from(value?)),
            "--dev-origin" => {
                let origin = value?.trim_end_matches('/').to_string();
                let local = ["http://localhost:", "http://127.0.0.1:", "http://[::1]:"]
                    .iter()
                    .any(|p| origin.strip_prefix(p).is_some_and(|port| port.parse::<u16>().is_ok()));
                if !local {
                    return Err(format!(
                        "--dev-origin {origin}: only http origins on localhost with a port are accepted"
                    ));
                }
                o.dev_origin = Some(origin);
            }
            other => return Err(format!("unknown argument {other}")),
        }
        i += 2;
    }
    if !o.bind.ip().is_loopback() {
        return Err(format!(
            "{} is not a loopback address; remote access is not available because there is no authentication yet",
            o.bind.ip()
        ));
    }
    if let Some(dir) = &o.frontend {
        if !dir.join("index.html").is_file() {
            return Err(format!(
                "{} has no index.html; build the interface first (npm run build in frontend/)",
                dir.display()
            ));
        }
    }
    Ok(o)
}

/// A browser page from another site must not be able to drive the API: requests that carry an
/// `Origin` are accepted only if that origin is this server on a loopback name.
fn origin_allowed(headers: &HeaderMap, port: u16, dev_origin: Option<&str>) -> bool {
    match headers.get(header::ORIGIN).map(|v| v.to_str().unwrap_or("")) {
        None => true,
        Some(origin) => {
            dev_origin == Some(origin)
                || ["127.0.0.1", "localhost", "[::1]"]
                    .iter()
                    .any(|host| origin == format!("http://{host}:{port}"))
        }
    }
}

/// What a request handler needs.
#[derive(Clone)]
struct Shared {
    app: Arc<App>,
    port: u16,
    dev_origin: Option<Arc<str>>,
}

async fn api(
    State(shared): State<Shared>,
    method: Method,
    Path(path): Path<String>,
    headers: HeaderMap,
    body: Bytes,
) -> Response {
    let error = |status: StatusCode, message: &str| {
        (
            status,
            Json(json!({ "error": { "code": "bad_request", "message": message, "details": null } })),
        )
            .into_response()
    };
    let app = shared.app;
    if !origin_allowed(&headers, shared.port, shared.dev_origin.as_deref()) {
        return error(
            StatusCode::FORBIDDEN,
            "requests from other web origins are not accepted",
        );
    }
    let body: Value = if body.is_empty() {
        Value::Null
    } else {
        match serde_json::from_slice(&body) {
            Ok(v) => v,
            Err(e) => return error(StatusCode::BAD_REQUEST, &format!("the request body is not JSON: {e}")),
        }
    };
    let started = std::time::Instant::now();
    let line = format!("{method} /{path}");
    // Requests may read and write files and run numerical checks: keep them off the async threads.
    let answer = tokio::task::spawn_blocking(move || app.handle(method.as_str(), &path, &body)).await;
    match answer {
        Ok(r) => {
            tracing::info!(status = r.status, ms = started.elapsed().as_secs_f64() * 1e3, "{line}");
            (
                StatusCode::from_u16(r.status).unwrap_or(StatusCode::INTERNAL_SERVER_ERROR),
                Json(r.body),
            )
                .into_response()
        }
        Err(e) => {
            tracing::error!("{line}: the request handler stopped unexpectedly: {e}");
            (StatusCode::INTERNAL_SERVER_ERROR, Json(json!({ "error": { "code": "internal", "message": "the request handler stopped unexpectedly", "details": null } }))).into_response()
        }
    }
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
    let level = |default: &str| EnvFilter::try_from_env("WIENX_LOG").unwrap_or_else(|_| EnvFilter::new(default));
    tracing_subscriber::registry()
        .with(
            fmt::layer()
                .json()
                .with_writer(std::sync::Mutex::new(file))
                .with_filter(level("info")),
        )
        .with(
            fmt::layer()
                .compact()
                .with_writer(std::io::stderr)
                .with_filter(level("info")),
        )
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

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().is_some_and(|a| a == "engine") {
        return wienx_workflow::run(&args[1..]);
    }
    serve(args)
}

#[tokio::main]
async fn serve(args: Vec<String>) -> ExitCode {
    if args.iter().any(|a| a == "-h" || a == "--help") {
        println!("{USAGE}");
        return ExitCode::SUCCESS;
    }
    let o = match options(&args) {
        Ok(o) => o,
        Err(e) => {
            eprintln!("wienx-server: {e}\n{USAGE}");
            return ExitCode::from(2);
        }
    };
    let app = match App::open_with_engine(&o.data, engine())
        .map_err(|e| e.to_string())
        .and_then(|app| logging(&o.data).map(|()| app))
    {
        Ok(app) => Arc::new(app),
        Err(e) => {
            eprintln!("wienx-server: cannot use data directory {}: {e}", o.data.display());
            return ExitCode::FAILURE;
        }
    };
    let listener = match tokio::net::TcpListener::bind(o.bind).await {
        Ok(l) => l,
        Err(e) => {
            eprintln!("wienx-server: cannot listen on {}: {e}", o.bind);
            return ExitCode::FAILURE;
        }
    };
    let port = listener.local_addr().map_or(o.bind.port(), |a| a.port());
    let mut router = Router::new()
        .route("/api/v1/{*path}", any(api))
        .layer(DefaultBodyLimit::max(wienx_api::IMPORT_LIMIT + (8 << 20)))
        .with_state(Shared {
            app,
            port,
            dev_origin: o.dev_origin.as_deref().map(Arc::from),
        });
    if let Some(dir) = &o.frontend {
        router = router.fallback_service(tower_http::services::ServeDir::new(dir));
    }
    tracing::info!(version = wienx_api::VERSION, data = %o.data.display(), frontend = ?o.frontend, "listening on http://{}:{port}", o.bind.ip());
    let shutdown = async {
        let _ = tokio::signal::ctrl_c().await;
    };
    match axum::serve(listener, router).with_graceful_shutdown(shutdown).await {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            tracing::error!("server stopped: {e}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_loopback_addresses_are_accepted() {
        let args = |s: &str| s.split_whitespace().map(String::from).collect::<Vec<_>>();
        assert!(options(&args("--bind 127.0.0.1:0")).is_ok());
        assert!(options(&args("--bind [::1]:9000")).is_ok());
        assert!(options(&args("--bind 0.0.0.0:7878")).is_err());
        assert!(options(&args("--bind 192.168.1.5:7878")).is_err());
        assert!(options(&args("--frontend /nonexistent")).is_err());
        assert!(options(&args("--bind")).is_err());
        assert!(options(&args("--verbose yes")).is_err());
        assert_eq!(
            options(&args("--dev-origin http://localhost:5173/"))
                .unwrap()
                .dev_origin
                .as_deref(),
            Some("http://localhost:5173")
        );
        assert!(options(&args("--dev-origin https://example.org")).is_err());
        assert!(options(&args("--dev-origin http://localhost.example.org:80")).is_err());
    }

    #[test]
    fn foreign_origins_are_rejected() {
        let with = |origin: &str| {
            let mut h = HeaderMap::new();
            h.insert(header::ORIGIN, origin.parse().unwrap());
            h
        };
        assert!(origin_allowed(&HeaderMap::new(), 7878, None));
        assert!(origin_allowed(&with("http://127.0.0.1:7878"), 7878, None));
        assert!(origin_allowed(&with("http://localhost:7878"), 7878, None));
        assert!(!origin_allowed(&with("http://localhost:5173"), 7878, None));
        assert!(origin_allowed(
            &with("http://localhost:5173"),
            7878,
            Some("http://localhost:5173")
        ));
        assert!(!origin_allowed(
            &with("https://example.org"),
            7878,
            Some("http://localhost:5173")
        ));
        assert!(!origin_allowed(&with("null"), 7878, None));
    }
}
