//! How many threads a program of the engine may use.
//!
//! `OMP_NUM_THREADS` says how many the whole process has (a job of the application gets its share that way);
//! without it all logical cores. When several calculations run inside one process at the same time (the
//! displaced cells of a phonon calculation), each gets its part of that number.

use std::sync::atomic::{AtomicUsize, Ordering};

/// How many calculations share the threads of this process at the moment.
static SHARED_BY: AtomicUsize = AtomicUsize::new(1);

/// The threads of the whole process: `OMP_NUM_THREADS` if it is a number above zero, else the logical cores.
#[must_use]
pub fn of_the_process() -> usize {
    std::env::var("OMP_NUM_THREADS")
        .ok()
        .and_then(|v| v.trim().parse::<usize>().ok())
        .filter(|&t| t > 0)
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, usize::from))
}

/// The threads one calculation may use: those of the process divided by the calculations that share them,
/// at least one. The results of the programs do not depend on this number.
#[must_use]
pub fn available() -> usize {
    (of_the_process() / SHARED_BY.load(Ordering::Relaxed).max(1)).max(1)
}

/// While it lives, `calculations` calculations share the threads of the process.
#[must_use]
pub struct Shared(usize);

/// Says that `calculations` calculations run at the same time from now on, until the value returned is dropped.
pub fn share(calculations: usize) -> Shared {
    Shared(SHARED_BY.swap(calculations.max(1), Ordering::Relaxed))
}

impl Drop for Shared {
    fn drop(&mut self) {
        SHARED_BY.store(self.0, Ordering::Relaxed);
    }
}
