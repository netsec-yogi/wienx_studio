//! Projects and settings on disk.
//!
//! Layout of the data directory:
//!
//! ```text
//! wienx.sqlite            index of projects (schema version in table `meta`)
//! settings.toml           application settings
//! projects/<name>-<id>/   one folder per project
//!     project.toml        identity and description (human readable)
//!     structure/structure.json    the structure, schema-versioned
//!     structure/structure.sha256  SHA-256 of structure.json
//!     structure/structure.cif     the same structure as CIF, for other programs
//! trash/                  folders of deleted projects
//! ```
//!
//! Files are written to a temporary name, flushed to disk and renamed, so a crash leaves either
//! the old or the new file, never half of one.

mod settings;
mod store;

pub use settings::{Density, ExecutionProfile, Settings, Theme};
pub use store::{Project, Store, Update};

/// Failures of project storage.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// No such project or file.
    #[error("{0} was not found")]
    NotFound(String),
    /// The request is not acceptable.
    #[error("{0}")]
    Invalid(String),
    /// A stored file does not match its recorded checksum or cannot be understood.
    #[error("stored data is damaged: {0}")]
    Damaged(String),
    /// File-system failure.
    #[error("file error at {path}: {source}")]
    Io {
        /// File or directory concerned.
        path: String,
        /// Cause.
        source: std::io::Error,
    },
    /// Database failure.
    #[error("database error: {0}")]
    Database(#[from] rusqlite::Error),
}

/// Result alias using [`Error`].
pub type Result<T> = std::result::Result<T, Error>;

pub(crate) fn io(path: &std::path::Path) -> impl FnOnce(std::io::Error) -> Error + '_ {
    move |source| Error::Io {
        path: path.display().to_string(),
        source,
    }
}

/// Write a file so that it is either complete or absent.
///
/// # Errors
/// On any file-system failure.
pub fn write_atomic(path: &std::path::Path, content: &[u8]) -> Result<()> {
    use std::io::Write;
    let name = path
        .file_name()
        .and_then(|n| n.to_str())
        .ok_or_else(|| Error::Invalid(format!("{} is not a file path", path.display())))?;
    let temporary = path.with_file_name(format!(".{name}.{}.tmp", std::process::id()));
    let result = (|| {
        let mut file = std::fs::File::create(&temporary)?;
        file.write_all(content)?;
        file.sync_all()?;
        std::fs::rename(&temporary, path)
    })();
    if result.is_err() {
        let _ = std::fs::remove_file(&temporary);
    }
    result.map_err(io(path))
}

/// Current time as an RFC 3339 string in UTC.
pub fn now() -> String {
    time::OffsetDateTime::now_utc()
        .format(&time::format_description::well_known::Rfc3339)
        .unwrap_or_else(|_| "1970-01-01T00:00:00Z".into())
}
