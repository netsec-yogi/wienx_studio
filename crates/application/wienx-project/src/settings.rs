//! Application settings, stored as TOML.

use crate::{io, write_atomic, Error, Result};
use serde::{Deserialize, Serialize};
use std::path::Path;

/// Colour theme.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
#[allow(missing_docs)]
pub enum Theme {
    #[default]
    System,
    Light,
    Dark,
}

/// Spacing of the interface.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
#[allow(missing_docs)]
pub enum Density {
    #[default]
    Standard,
    Comfortable,
    Compact,
}

/// How much of the machine calculations may use.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
#[allow(missing_docs)]
pub enum ExecutionProfile {
    Safe,
    #[default]
    Balanced,
    Performance,
    Custom,
}

/// The largest number of calculations at the same time that can be set.
pub const MOST_CONCURRENT_JOBS: u32 = 64;

/// All settings. Missing entries of an older file take their defaults.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Settings {
    /// Colour theme.
    pub theme: Theme,
    /// Interface spacing.
    pub density: Density,
    /// Resource policy.
    pub execution_profile: ExecutionProfile,
    /// Largest number of threads, or none for automatic.
    pub thread_budget: Option<u32>,
    /// Largest memory use in bytes, or none for automatic.
    pub memory_limit_bytes: Option<u64>,
    /// How many calculations run at the same time; the threads are shared out between them.
    pub concurrent_jobs: u32,
    /// Tolerance of the symmetry search in ångström.
    pub symmetry_tolerance: f64,
    /// Whether the first-run introduction was completed or skipped.
    pub onboarding_done: bool,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            theme: Theme::default(),
            density: Density::default(),
            execution_profile: ExecutionProfile::default(),
            thread_budget: None,
            memory_limit_bytes: None,
            concurrent_jobs: 1,
            symmetry_tolerance: 1e-4,
            onboarding_done: false,
        }
    }
}

impl Settings {
    /// Check that the values make sense.
    ///
    /// # Errors
    /// With the reason, if they do not.
    pub fn check(&self) -> Result<()> {
        if !(self.symmetry_tolerance.is_finite() && self.symmetry_tolerance > 0.0 && self.symmetry_tolerance <= 1.0) {
            return Err(Error::Invalid(
                "the symmetry tolerance must be greater than 0 and at most 1 Å".into(),
            ));
        }
        if self.thread_budget == Some(0) {
            return Err(Error::Invalid(
                "the thread budget must be at least 1, or empty for automatic".into(),
            ));
        }
        if !(1..=MOST_CONCURRENT_JOBS).contains(&self.concurrent_jobs) {
            return Err(Error::Invalid(format!(
                "the number of calculations at the same time must be 1 to {MOST_CONCURRENT_JOBS}"
            )));
        }
        // a bound against slips of the hand; the smallest calculations hold some 30 MiB
        if self.memory_limit_bytes.is_some_and(|m| m < 16 << 20) {
            return Err(Error::Invalid(
                "the memory limit must be at least 16 MiB, or empty for automatic".into(),
            ));
        }
        Ok(())
    }

    /// Read settings; a missing file gives the defaults.
    ///
    /// # Errors
    /// If the file exists but cannot be read or understood.
    pub fn load(path: &Path) -> Result<Self> {
        match std::fs::read_to_string(path) {
            Ok(text) => toml::from_str(&text).map_err(|e| Error::Damaged(format!("{}: {e}", path.display()))),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(Self::default()),
            Err(e) => Err(io(path)(e)),
        }
    }

    /// Write settings.
    ///
    /// # Errors
    /// If the values are not valid or the file cannot be written.
    pub fn save(&self, path: &Path) -> Result<()> {
        self.check()?;
        let text = toml::to_string_pretty(self).map_err(|e| Error::Invalid(e.to_string()))?;
        write_atomic(path, text.as_bytes())
    }
}
