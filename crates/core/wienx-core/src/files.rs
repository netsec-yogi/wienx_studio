//! File operations whose errors name the file.
//!
//! An error of the operating system says "Permission denied" or "No such file or directory" and not for
//! which file; a calculation works on some fifty of them. These functions do what those of `std::fs` do
//! and put the name and the operation in front of the reason.

use crate::{Error, Result};
use std::path::Path;

fn named(path: &Path, doing: &str, e: &std::io::Error) -> Error {
    Error::Io(std::io::Error::new(
        e.kind(),
        format!("{}: cannot be {doing}: {e}", path.display()),
    ))
}

/// The contents of a file.
///
/// # Errors
/// If the file cannot be read; the error names it.
pub fn read(path: impl AsRef<Path>) -> Result<Vec<u8>> {
    std::fs::read(&path).map_err(|e| named(path.as_ref(), "read", &e))
}

/// The contents of a file as text.
///
/// # Errors
/// If the file cannot be read or is not UTF-8; the error names it.
pub fn read_to_string(path: impl AsRef<Path>) -> Result<String> {
    std::fs::read_to_string(&path).map_err(|e| named(path.as_ref(), "read", &e))
}

/// Writes a file, replacing what was there.
///
/// # Errors
/// If the file cannot be written; the error names it.
pub fn write(path: impl AsRef<Path>, contents: impl AsRef<[u8]>) -> Result<()> {
    std::fs::write(&path, contents).map_err(|e| named(path.as_ref(), "written", &e))
}

/// Opens a file to append to it, creating it if it is not there.
///
/// # Errors
/// If the file cannot be opened; the error names it.
pub fn append(path: impl AsRef<Path>) -> Result<std::fs::File> {
    std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(&path)
        .map_err(|e| named(path.as_ref(), "written", &e))
}

/// Copies a file.
///
/// # Errors
/// If the copy fails; the error names both files.
pub fn copy(from: impl AsRef<Path>, to: impl AsRef<Path>) -> Result<()> {
    std::fs::copy(&from, &to)
        .map(|_| ())
        .map_err(|e| named(from.as_ref(), &format!("copied to {}", to.as_ref().display()), &e))
}

/// Renames a file.
///
/// # Errors
/// If that fails; the error names both files.
pub fn rename(from: impl AsRef<Path>, to: impl AsRef<Path>) -> Result<()> {
    std::fs::rename(&from, &to).map_err(|e| named(from.as_ref(), &format!("renamed to {}", to.as_ref().display()), &e))
}

/// Removes a file.
///
/// # Errors
/// If that fails; the error names the file.
pub fn remove(path: impl AsRef<Path>) -> Result<()> {
    std::fs::remove_file(&path).map_err(|e| named(path.as_ref(), "removed", &e))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_error_names_the_file_and_what_was_tried() {
        let missing = std::env::temp_dir().join(format!("wienx-core-files-{}/no/such.file", std::process::id()));
        let name = missing.display().to_string();
        for (error, doing) in [
            (read(&missing).unwrap_err(), "cannot be read"),
            (read_to_string(&missing).unwrap_err(), "cannot be read"),
            (write(&missing, "x").unwrap_err(), "cannot be written"),
            (append(&missing).unwrap_err(), "cannot be written"),
            (remove(&missing).unwrap_err(), "cannot be removed"),
            (
                copy(&missing, "elsewhere").unwrap_err(),
                "cannot be copied to elsewhere",
            ),
            (
                rename(&missing, "elsewhere").unwrap_err(),
                "cannot be renamed to elsewhere",
            ),
        ] {
            let text = error.to_string();
            assert!(text.starts_with(&format!("{name}: {doing}: ")), "{text}");
            // the reason of the system is kept, and its kind
            assert!(text.contains("os error"), "{text}");
            assert!(matches!(error, Error::Io(ref e) if e.kind() == std::io::ErrorKind::NotFound));
        }
    }
}
