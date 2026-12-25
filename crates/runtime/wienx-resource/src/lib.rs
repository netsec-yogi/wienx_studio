//! Hardware discovery and resource measurement on Linux.
//!
//! Everything is read from `/proc` and `/sys` at the moment of the call; nothing is stored or
//! sent anywhere. The parsers take text so that they can be tested without the machine.

use serde::Serialize;
use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

/// Processor description.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Cpu {
    /// Vendor string, for example `GenuineIntel`.
    pub vendor: String,
    /// Model name.
    pub model: String,
    /// Instruction-set architecture, for example `x86_64`.
    pub architecture: String,
    /// Number of processor packages.
    pub sockets: usize,
    /// Number of cores.
    pub physical_cores: usize,
    /// Number of hardware threads.
    pub logical_cores: usize,
    /// SIMD extensions present, widest last.
    pub simd: Vec<String>,
    /// Clock frequency of the first hardware thread at the time of the call.
    pub frequency_mhz: Option<f64>,
}

/// Memory in bytes.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Memory {
    /// Installed memory.
    pub total_bytes: u64,
    /// Memory the kernel estimates can be given to programs without swapping.
    pub available_bytes: u64,
    /// Swap space.
    pub swap_total_bytes: u64,
    /// Unused swap space.
    pub swap_free_bytes: u64,
    /// Limit set by a control group (container, batch system), if any.
    pub limit_bytes: Option<u64>,
}

/// One NUMA node.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct NumaNode {
    /// Node number.
    pub id: u32,
    /// Hardware threads of the node as a list such as `0-13,28-41`.
    pub cpus: String,
    /// Memory attached to the node.
    pub memory_total_bytes: Option<u64>,
}

/// Space of the file system holding a directory.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Disk {
    /// What the directory is used for.
    pub purpose: String,
    /// The directory.
    pub path: String,
    /// Size of the file system.
    pub total_bytes: u64,
    /// Space available to the current user.
    pub available_bytes: u64,
}

/// A graphics device.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Gpu {
    /// Vendor and device identifier.
    pub name: String,
}

/// A numerical library looked for on the system.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Library {
    /// Library name.
    pub name: String,
    /// Whether a shared library file was found.
    pub found: bool,
    /// Path of the file, or where it was looked for.
    pub detail: String,
}

/// Load at the time of the call.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Usage {
    /// Average utilisation of all hardware threads since the previous call; `None` on the first.
    pub cpu_percent: Option<f64>,
    /// The same per hardware thread; empty on the first call.
    pub per_core_percent: Vec<f64>,
    /// Load averages over 1, 5 and 15 minutes.
    pub load_average: [f64; 3],
    /// Resident memory of this process.
    pub process_rss_bytes: u64,
    /// Threads of this process.
    pub process_threads: u64,
}

/// Parsed `/proc/cpuinfo`.
pub fn parse_cpuinfo(text: &str, architecture: &str) -> Cpu {
    let field = |block: &str, key: &str| -> Option<String> {
        block.lines().find_map(|l| {
            let (k, v) = l.split_once(':')?;
            (k.trim() == key).then(|| v.trim().to_string())
        })
    };
    let blocks: Vec<&str> = text.split("\n\n").filter(|b| b.contains("processor")).collect();
    let first = blocks.first().copied().unwrap_or("");
    let mut cores = BTreeSet::new();
    let mut sockets = BTreeSet::new();
    for b in &blocks {
        let socket = field(b, "physical id").unwrap_or_default();
        if let Some(core) = field(b, "core id") {
            cores.insert((socket.clone(), core));
        }
        sockets.insert(socket);
    }
    let flags = field(first, "flags")
        .or_else(|| field(first, "Features"))
        .unwrap_or_default();
    let has: BTreeSet<&str> = flags.split_whitespace().collect();
    const SIMD: [&str; 13] = [
        "sse2", "sse4_1", "sse4_2", "avx", "fma", "avx2", "avx512f", "avx512dq", "avx512vl", "avx512bw", "neon",
        "asimd", "sve",
    ];
    Cpu {
        vendor: field(first, "vendor_id")
            .or_else(|| field(first, "CPU implementer"))
            .unwrap_or_else(|| "unknown".into()),
        model: field(first, "model name")
            .or_else(|| field(first, "Model"))
            .unwrap_or_else(|| "unknown".into()),
        architecture: architecture.to_string(),
        sockets: sockets.len().max(1),
        // Without topology fields every hardware thread is counted as a core.
        physical_cores: if cores.is_empty() { blocks.len() } else { cores.len() },
        logical_cores: blocks.len(),
        simd: SIMD
            .iter()
            .filter(|f| has.contains(*f))
            .map(|f| (*f).to_string())
            .collect(),
        frequency_mhz: field(first, "cpu MHz").and_then(|v| v.parse().ok()),
    }
}

fn kilobytes(text: &str, key: &str) -> Option<u64> {
    text.lines().find_map(|l| {
        let rest = l.strip_prefix(key)?.trim_start().strip_prefix(':')?;
        rest.split_whitespace().next()?.parse::<u64>().ok().map(|kb| kb * 1024)
    })
}

/// What one process uses, from `/proc/<pid>`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct ProcessUsage {
    /// Processor time of all its threads since it started, user and system, in seconds.
    pub cpu_seconds: f64,
    /// Memory resident now, in bytes.
    pub memory_bytes: u64,
    /// The largest resident memory it has had, in bytes.
    pub peak_memory_bytes: u64,
    /// Threads now.
    pub threads: u64,
}

/// Parsed `/proc/<pid>/stat` and `/proc/<pid>/status`; `ticks` is the number of clock ticks per second in
/// which the kernel counts processor time. `None` if the texts are not what the kernel writes.
pub fn parse_process(stat: &str, status: &str, ticks: u64) -> Option<ProcessUsage> {
    let memory_bytes = kilobytes(status, "VmRSS")?;
    Some(ProcessUsage {
        cpu_seconds: parse_cpu_seconds(stat, ticks)?,
        memory_bytes,
        peak_memory_bytes: kilobytes(status, "VmHWM").unwrap_or(memory_bytes).max(memory_bytes),
        threads: status
            .lines()
            .find_map(|l| l.strip_prefix("Threads:")?.trim().parse().ok())
            .unwrap_or(1),
    })
}

/// Processor time (user and system, all threads) from `/proc/<pid>/stat`, in seconds.
pub fn parse_cpu_seconds(stat: &str, ticks: u64) -> Option<f64> {
    // the name of the program stands in parentheses and may contain anything; the numbers follow it
    let numbers: Vec<&str> = stat.rsplit_once(')')?.1.split_whitespace().collect();
    // counted from the state of the process: user time is the 12th field, system time the 13th
    let time = |at: usize| numbers.get(at)?.parse::<u64>().ok();
    Some((time(11)? + time(12)?) as f64 / ticks.max(1) as f64)
}

/// Processor time of a process so far. Unlike its memory it can still be read when the process has ended
/// and was not yet waited for: then it is the time of its whole life.
#[must_use]
pub fn process_cpu_seconds(pid: u32) -> Option<f64> {
    parse_cpu_seconds(
        &read(format!("/proc/{pid}/stat"))?,
        rustix::param::clock_ticks_per_second(),
    )
}

/// What the process with this identifier uses now; `None` if it does not exist (any more) or cannot be read.
#[must_use]
pub fn process(pid: u32) -> Option<ProcessUsage> {
    let stat = read(format!("/proc/{pid}/stat"))?;
    let status = read(format!("/proc/{pid}/status"))?;
    parse_process(&stat, &status, rustix::param::clock_ticks_per_second())
}

/// Parsed `/proc/meminfo`; `limit` is the content of the control-group limit file, if one exists.
pub fn parse_meminfo(text: &str, limit: Option<&str>) -> Memory {
    let total = kilobytes(text, "MemTotal").unwrap_or(0);
    Memory {
        total_bytes: total,
        available_bytes: kilobytes(text, "MemAvailable").unwrap_or(0),
        swap_total_bytes: kilobytes(text, "SwapTotal").unwrap_or(0),
        swap_free_bytes: kilobytes(text, "SwapFree").unwrap_or(0),
        // "max" or a number beyond the installed memory means no limit.
        limit_bytes: limit.and_then(|l| l.trim().parse::<u64>().ok()).filter(|&l| l < total),
    }
}

/// Busy and total jiffies per line of `/proc/stat`: the aggregate first, then each thread.
pub fn parse_stat(text: &str) -> Vec<(u64, u64)> {
    text.lines()
        .filter(|l| l.starts_with("cpu"))
        .map(|l| {
            let v: Vec<u64> = l.split_whitespace().skip(1).filter_map(|x| x.parse().ok()).collect();
            // user nice system idle iowait irq softirq steal; guest times are already in user.
            let total: u64 = v.iter().take(8).sum();
            let idle = v.get(3).copied().unwrap_or(0) + v.get(4).copied().unwrap_or(0);
            (total - idle, total)
        })
        .collect()
}

/// Space of the file system that holds `path` (or its nearest existing parent).
pub fn disk(purpose: &str, path: &Path) -> Option<Disk> {
    let existing = path.ancestors().find(|p| p.exists())?;
    let stat = rustix::fs::statvfs(existing).ok()?;
    Some(Disk {
        purpose: purpose.to_string(),
        path: path.display().to_string(),
        total_bytes: stat.f_blocks * stat.f_frsize,
        available_bytes: stat.f_bavail * stat.f_frsize,
    })
}

fn read(path: impl AsRef<Path>) -> Option<String> {
    std::fs::read_to_string(path).ok()
}

fn entries(dir: &str) -> Vec<PathBuf> {
    let mut v: Vec<PathBuf> = std::fs::read_dir(dir)
        .map(|d| d.filter_map(|e| e.ok().map(|e| e.path())).collect())
        .unwrap_or_default();
    v.sort();
    v
}

/// Processor of this machine.
pub fn cpu() -> Cpu {
    parse_cpuinfo(&read("/proc/cpuinfo").unwrap_or_default(), std::env::consts::ARCH)
}

/// Memory of this machine.
pub fn memory() -> Memory {
    let limit = read("/sys/fs/cgroup/memory.max").or_else(|| read("/sys/fs/cgroup/memory/memory.limit_in_bytes"));
    parse_meminfo(&read("/proc/meminfo").unwrap_or_default(), limit.as_deref())
}

/// NUMA nodes of this machine; empty if the kernel does not expose them.
pub fn numa() -> Vec<NumaNode> {
    entries("/sys/devices/system/node")
        .into_iter()
        .filter_map(|p| {
            let id: u32 = p.file_name()?.to_str()?.strip_prefix("node")?.parse().ok()?;
            let memory = read(p.join("meminfo")).and_then(|t| {
                t.lines().find_map(|l| {
                    let rest = l.split_once("MemTotal:")?.1;
                    rest.split_whitespace().next()?.parse::<u64>().ok().map(|kb| kb * 1024)
                })
            });
            Some(NumaNode {
                id,
                cpus: read(p.join("cpulist"))?.trim().to_string(),
                memory_total_bytes: memory,
            })
        })
        .collect()
}

/// Graphics devices listed by the kernel.
pub fn gpus() -> Vec<Gpu> {
    let mut found = Vec::new();
    for card in entries("/sys/class/drm") {
        let name = card
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or_default()
            .to_string();
        if !name.starts_with("card") || name.contains('-') {
            continue;
        }
        let id = |file: &str| read(card.join("device").join(file)).map(|t| t.trim().to_string());
        if let (Some(vendor), Some(device)) = (id("vendor"), id("device")) {
            let maker = match vendor.as_str() {
                "0x10de" => "NVIDIA",
                "0x1002" => "AMD",
                "0x8086" => "Intel",
                "0x1234" | "0x1af4" | "0x1b36" | "0x15ad" => "Virtual display adapter,",
                other => other,
            };
            found.push(Gpu {
                name: format!("{maker} device {device}"),
            });
        }
    }
    found
}

/// Numerical libraries looked for in the usual library directories.
pub fn libraries() -> Vec<Library> {
    const DIRECTORIES: [&str; 5] = [
        "/usr/lib/x86_64-linux-gnu",
        "/usr/lib/aarch64-linux-gnu",
        "/usr/lib64",
        "/usr/lib",
        "/usr/local/lib",
    ];
    const WANTED: [(&str, &str); 6] = [
        ("OpenBLAS", "libopenblas"),
        ("LAPACK", "liblapack"),
        ("BLIS", "libblis"),
        ("Intel oneMKL", "libmkl_rt"),
        ("FFTW 3", "libfftw3"),
        ("HDF5", "libhdf5"),
    ];
    WANTED
        .iter()
        .map(|(name, stem)| {
            let hit = DIRECTORIES.iter().flat_map(|d| entries(d)).find(|p| {
                p.file_name()
                    .and_then(|n| n.to_str())
                    .is_some_and(|n| n.starts_with(stem) && n.contains(".so"))
            });
            Library {
                name: (*name).to_string(),
                found: hit.is_some(),
                detail: hit.map_or_else(
                    || format!("no {stem}*.so in {}", DIRECTORIES.join(", ")),
                    |p| p.display().to_string(),
                ),
            }
        })
        .collect()
}

/// Measures processor utilisation between successive calls.
#[derive(Debug, Default)]
pub struct Monitor {
    previous: Mutex<Vec<(u64, u64)>>,
}

impl Monitor {
    /// New monitor; its first measurement has no utilisation.
    pub fn new() -> Self {
        Self::default()
    }

    /// Utilisation from two samples of [`parse_stat`], in percent: aggregate and per thread.
    pub fn utilisation(before: &[(u64, u64)], now: &[(u64, u64)]) -> (Option<f64>, Vec<f64>) {
        let percent = |a: &(u64, u64), b: &(u64, u64)| -> Option<f64> {
            let total = b.1.checked_sub(a.1).filter(|&t| t > 0)?;
            Some(100.0 * b.0.saturating_sub(a.0) as f64 / total as f64)
        };
        if before.is_empty() || before.len() != now.len() {
            return (None, Vec::new());
        }
        (
            percent(&before[0], &now[0]),
            before
                .iter()
                .zip(now)
                .skip(1)
                .map(|(a, b)| percent(a, b).unwrap_or(0.0))
                .collect(),
        )
    }

    /// Measure now.
    pub fn usage(&self) -> Usage {
        let now = parse_stat(&read("/proc/stat").unwrap_or_default());
        let (cpu_percent, per_core_percent) = match self.previous.lock() {
            Ok(mut previous) => {
                let result = Self::utilisation(&previous, &now);
                *previous = now;
                result
            }
            Err(_) => (None, Vec::new()),
        };
        let load: Vec<f64> = read("/proc/loadavg")
            .unwrap_or_default()
            .split_whitespace()
            .take(3)
            .filter_map(|x| x.parse().ok())
            .collect();
        let status = read("/proc/self/status").unwrap_or_default();
        Usage {
            cpu_percent,
            per_core_percent,
            load_average: [0, 1, 2].map(|i| load.get(i).copied().unwrap_or(0.0)),
            process_rss_bytes: kilobytes(&status, "VmRSS").unwrap_or(0),
            process_threads: status
                .lines()
                .find_map(|l| l.strip_prefix("Threads:")?.trim().parse().ok())
                .unwrap_or(0),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const CPUINFO: &str = "processor\t: 0\nvendor_id\t: GenuineIntel\nmodel name\t: Test CPU @ 2.00GHz\ncpu MHz\t\t: 2000.5\nphysical id\t: 0\ncore id\t\t: 0\nflags\t\t: fpu sse2 avx avx2 fma\n\nprocessor\t: 1\nvendor_id\t: GenuineIntel\nphysical id\t: 0\ncore id\t\t: 0\nflags\t\t: fpu\n\nprocessor\t: 2\nphysical id\t: 1\ncore id\t\t: 0\n\nprocessor\t: 3\nphysical id\t: 1\ncore id\t\t: 0\n";

    #[test]
    fn hyperthreads_and_sockets_are_told_apart() {
        let c = parse_cpuinfo(CPUINFO, "x86_64");
        assert_eq!((c.sockets, c.physical_cores, c.logical_cores), (2, 2, 4));
        assert_eq!(c.simd, ["sse2", "avx", "fma", "avx2"]);
        assert_eq!(
            (c.vendor.as_str(), c.model.as_str(), c.frequency_mhz),
            ("GenuineIntel", "Test CPU @ 2.00GHz", Some(2000.5))
        );
        let bare = parse_cpuinfo("processor : 0\n\nprocessor : 1\n", "riscv64");
        assert_eq!(
            (
                bare.sockets,
                bare.physical_cores,
                bare.logical_cores,
                bare.model.as_str()
            ),
            (1, 2, 2, "unknown")
        );
    }

    #[test]
    fn available_memory_is_not_total_memory() {
        let text = "MemTotal:       16000000 kB\nMemFree:          100000 kB\nMemAvailable:    9000000 kB\nSwapTotal:       2000000 kB\nSwapFree:        1500000 kB\n";
        let m = parse_meminfo(text, Some("max\n"));
        assert_eq!(
            (m.total_bytes, m.available_bytes, m.swap_free_bytes, m.limit_bytes),
            (16_000_000 * 1024, 9_000_000 * 1024, 1_500_000 * 1024, None)
        );
        assert_eq!(
            parse_meminfo(text, Some("4294967296\n")).limit_bytes,
            Some(4_294_967_296)
        );
        assert_eq!(parse_meminfo(text, Some("9223372036854771712\n")).limit_bytes, None);
    }

    #[test]
    fn utilisation_is_the_busy_share_of_the_interval() {
        let a = parse_stat(
            "cpu  100 0 100 800 0 0 0 0 0 0\ncpu0 50 0 50 400 0 0 0 0 0 0\ncpu1 50 0 50 400 0 0 0 0 0 0\nintr 5\n",
        );
        let b = parse_stat(
            "cpu  250 0 150 1000 0 0 0 0 0 0\ncpu0 150 0 100 450 0 0 0 0 0 0\ncpu1 100 0 50 550 0 0 0 0 0 0\n",
        );
        let (all, each) = Monitor::utilisation(&a, &b);
        assert_eq!(all, Some(50.0));
        assert_eq!(each, [75.0, 25.0]);
        assert_eq!(Monitor::utilisation(&[], &b), (None, vec![]));
    }

    #[test]
    fn this_machine_is_described() {
        let c = cpu();
        assert!(c.logical_cores >= 1 && c.physical_cores >= 1 && c.physical_cores <= c.logical_cores);
        let m = memory();
        assert!(m.total_bytes > 0 && m.available_bytes <= m.total_bytes);
        let d = disk("test", Path::new("/tmp/does/not/exist")).unwrap();
        assert!(d.total_bytes >= d.available_bytes && d.total_bytes > 0);
        let monitor = Monitor::new();
        assert!(monitor.usage().cpu_percent.is_none());
        let second = monitor.usage();
        assert!(second.process_rss_bytes > 0 && second.process_threads >= 1);
        assert_eq!(libraries().len(), 6);
    }

    #[test]
    fn the_use_of_a_process_is_read_from_its_stat_and_status() {
        // a program name with blanks and parentheses must not shift the fields
        let stat = "4242 (my (odd) name) R 1 4242 4242 0 -1 4194304 900 0 0 0 1234 66 0 0 20 0 3 0 100 1000000 500 18446744073709551615";
        let status = "Name:\tx\nVmHWM:\t   2048 kB\nVmRSS:\t   1024 kB\nThreads:\t3\n";
        let usage = parse_process(stat, status, 100).unwrap();
        assert_eq!(usage.cpu_seconds, 13.0);
        assert_eq!(
            (usage.memory_bytes, usage.peak_memory_bytes, usage.threads),
            (1024 << 10, 2048 << 10, 3)
        );
        // a process that has ended has no memory lines; a text that is not a stat line gives nothing
        assert!(parse_process(stat, "Name:\tx\n", 100).is_none());
        assert!(parse_process("nothing", status, 100).is_none());
        // this process exists, has used memory and has at least one thread
        let own = process(std::process::id()).unwrap();
        assert!(own.memory_bytes > 0 && own.peak_memory_bytes >= own.memory_bytes && own.threads >= 1);
        assert!(process(u32::MAX).is_none());
    }
}
