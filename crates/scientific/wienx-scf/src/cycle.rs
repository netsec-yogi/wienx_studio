//! The loop over the programs, as `run_lapw` runs it for a calculation without spin polarization and
//! `runsp_lapw` for a spin-polarized one.
//!
//! One iteration: `lapw0` (potential from the density), `lapw1` (eigenvalues and eigenvectors), `lapw2`
//! (valence density), `lcore` (core density), `mixer` (density for the next iteration, total energy). Between
//! the programs the script keeps files: the potentials and the density of the iteration before get the ending
//! `_old`, and the lines that the programs print for the record (`case.scf0`, `scf1`, `scf2`, `scfc`, `scfm`)
//! are added to `case.scf`, from which the convergence tests read. All of that is done here; the programs are
//! reached through [`Programs`]. After `lapw2` the Fermi energy is worked into the first line of the input of
//! `lapw1`, as the script `x` does ([`crate::in1`]).
//!
//! In a spin-polarized calculation ([`Settings::spin_polarized`]) `lapw1`, `lapw2` and `lcore` run for spin up
//! and then for spin down; the files kept and recorded are those of both spins (`case.vspup`, `case.vspdn`,
//! ..., `case.clmsum`, `case.clmup`, `case.clmdn`; `case.scf1up`, `scf1dn`, `scf2up`, `scf2dn`, `scfcup`,
//! `scfcdn`), and the Fermi energy for the input of `lapw1` is that of `case.scf2up`, as in the original.
//!
//! Differences from the script, on purpose: `case.scfso`, `case.scf1s` and `case.scf2s` are not added to
//! `case.scf`, because this cycle does not produce them and a file left by an earlier calculation would end up
//! in the record; the labels at the start of `case.scf` and the day file name WienX; times are in UTC.

use crate::convergence::{self, Test};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::Path;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};
use wienx_core::{Error, Result};

/// A program of the cycle.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Step {
    /// Potential from the density.
    Lapw0,
    /// Eigenvalues and eigenvectors.
    Lapw1,
    /// Valence density.
    Lapw2,
    /// Core states and their density.
    Lcore,
    /// The core densities of all atoms superposed (`dstart -lcore`), for a case with the file `.lcore`: core
    /// charge that leaves its sphere is then kept, in the other spheres and between them.
    CoreSuperposition,
    /// Density for the next iteration and total energy.
    Mixer,
}

impl Step {
    /// The name of the program in WIEN2k.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Step::Lapw0 => "lapw0",
            Step::Lapw1 => "lapw1",
            Step::Lapw2 => "lapw2",
            Step::Lcore => "lcore",
            Step::CoreSuperposition => "dstart",
            Step::Mixer => "mixer",
        }
    }
}

/// One of the two spins of a spin-polarized calculation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Spin {
    /// Spin up (`-up`).
    Up,
    /// Spin down (`-dn`).
    Down,
}

impl Spin {
    /// The ending that the files of this spin carry, `up` or `dn`.
    #[must_use]
    pub fn ending(self) -> &'static str {
        match self {
            Spin::Up => "up",
            Spin::Down => "dn",
        }
    }
}

/// What runs the programs.
pub trait Programs {
    /// Runs one program on the files of `case` (a path without ending); `complex` selects the version for
    /// structures without inversion symmetry, where there are two. `spin` is given in a spin-polarized
    /// calculation to the programs that run once for each spin (`lapw1`, `lapw2`, `lcore`, and `dstart` for the
    /// superposed core densities).
    ///
    /// # Errors
    /// Whatever stops the program; the cycle ends with that error.
    fn run(&mut self, step: Step, case: &str, complex: bool, spin: Option<Spin>) -> Result<()>;
}

/// The limits and the length of a run. The default is that of `run_lapw`: energy within 0.0001 Ry, no test of
/// the charge, 40 iterations.
#[derive(Clone, Debug)]
pub struct Settings {
    /// Limit for the total energy in Ry (`-ec`), as text; `None`: not tested.
    pub energy: Option<String>,
    /// Limit for the charge distance in electrons (`-cc`), as text; `None`: not tested.
    pub charge: Option<String>,
    /// The largest number of iterations (`-i`).
    pub iterations: u32,
    /// The command line, for the record in `case.scf`.
    pub command: String,
    /// Name and version of the program that runs the cycle, for the record.
    pub version: String,
    /// True for a spin-polarized calculation (the cycle of `runsp_lapw`).
    pub spin_polarized: bool,
}

impl Default for Settings {
    fn default() -> Self {
        Settings {
            energy: Some("0.0001".into()),
            charge: None,
            iterations: 40,
            command: String::new(),
            version: String::new(),
            spin_polarized: false,
        }
    }
}

impl Settings {
    /// The settings that the options `-ec` and `-cc` of `run_lapw` give: with a limit for the charge only, the
    /// energy is not tested; with neither, the energy is tested with 0.0001 Ry.
    #[must_use]
    pub fn with_limits(energy: Option<String>, charge: Option<String>) -> Self {
        let energy = match (&energy, &charge) {
            (None, None) => Some("0.0001".into()),
            _ => energy,
        };
        Settings {
            energy,
            charge,
            ..Settings::default()
        }
    }
}

/// One finished iteration.
#[derive(Clone, Debug)]
pub struct Iteration {
    /// Counted from one within this run.
    pub number: u32,
    /// The total energy in Ry as printed in `case.scf`.
    pub energy: Option<String>,
    /// The charge distance as printed in `case.scf`.
    pub distance: Option<String>,
    /// The test of the energy after this iteration (with the limit 0 if it is not asked for).
    pub energy_test: Test,
    /// The test of the charge distance after this iteration (with the limit 0 if it is not asked for).
    pub charge_test: Test,
    /// Time taken by each program.
    pub times: Vec<(Step, Duration)>,
}

/// How a run ended.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum End {
    /// All tests that were asked for are met.
    Converged,
    /// A file `.stop` was found next to the case after an iteration; it has been removed.
    Stopped,
    /// The iterations are used up and the energy has not settled.
    EnergyNotConverged,
    /// The iterations are used up and the charge distance is above its limit.
    ChargeNotConverged,
}

/// What a run reports while it goes on.
#[derive(Debug)]
pub enum Event<'a> {
    /// An iteration begins; `left` counts it.
    Cycle {
        /// Counted from one within this run.
        number: u32,
        /// Iterations that the run may still take.
        left: u32,
    },
    /// A program starts; in a spin-polarized cycle the programs that run once for each spin name it.
    Started(Step, Option<Spin>),
    /// A program has ended without error after this time.
    Finished(Step, Option<Spin>, Duration),
    /// An iteration is complete and tested.
    Iteration(&'a Iteration),
}

/// The record of a run.
#[derive(Debug)]
pub struct Summary {
    /// All iterations of this run in order.
    pub iterations: Vec<Iteration>,
    /// Why the run ended.
    pub end: End,
}

/// Date and time in UTC from the system clock, `2026-12-25 03:10:22`.
fn now() -> String {
    let seconds = SystemTime::now().duration_since(UNIX_EPOCH).map_or(0, |d| d.as_secs());
    let (days, rest) = (seconds / 86_400, seconds % 86_400);
    // Days since 1970-01-01 to a date of the Gregorian calendar (the era of 400 years starts on 1 March).
    let z = days + 719_468;
    let (era, day_of_era) = (z / 146_097, z % 146_097);
    let year_of_era = (day_of_era - day_of_era / 1460 + day_of_era / 36_524 - day_of_era / 146_096) / 365;
    let day_of_year = day_of_era - (365 * year_of_era + year_of_era / 4 - year_of_era / 100);
    let m = (5 * day_of_year + 2) / 153;
    let day = day_of_year - (153 * m + 2) / 5 + 1;
    let month = if m < 10 { m + 3 } else { m - 9 };
    let year = year_of_era + era * 400 + u64::from(month <= 2);
    format!(
        "{year:04}-{month:02}-{day:02} {:02}:{:02}:{:02}",
        rest / 3600,
        rest % 3600 / 60,
        rest % 60
    )
}

fn append(path: &str, text: &str) -> Result<()> {
    let mut file = wienx_core::files::append(path)?;
    file.write_all(text.as_bytes())?;
    Ok(())
}

fn present(path: &str) -> bool {
    std::fs::metadata(path).is_ok_and(|m| m.is_file() && m.len() > 0)
}

/// Copies `case.name` to `case.name_old` if it exists.
fn keep(case: &str, name: &str) -> Result<()> {
    let from = format!("{case}.{name}");
    if Path::new(&from).exists() {
        wienx_core::files::copy(&from, format!("{from}_old"))?;
    }
    Ok(())
}

struct Run<'a> {
    case: &'a str,
    complex: bool,
    dayfile: String,
    spin_polarized: bool,
    programs: &'a mut dyn Programs,
    observe: &'a mut dyn FnMut(&Event),
    times: Vec<(Step, Duration)>,
}

impl Run<'_> {
    fn step(&mut self, step: Step) -> Result<()> {
        self.step_of(step, None)
    }

    /// The programs that run for each spin: once, or for spin up and then for spin down.
    fn each_spin(&mut self, step: Step) -> Result<()> {
        if self.spin_polarized {
            self.step_of(step, Some(Spin::Up))?;
            self.step_of(step, Some(Spin::Down))
        } else {
            self.step_of(step, None)
        }
    }

    fn step_of(&mut self, step: Step, spin: Option<Spin>) -> Result<()> {
        (self.observe)(&Event::Started(step, spin));
        let mut version = String::new();
        if step == Step::CoreSuperposition {
            version.push_str(" -lcore");
        }
        if let Some(spin) = spin {
            let _ = write!(version, " -{}", spin.ending());
        }
        if self.complex && matches!(step, Step::Lapw1 | Step::Lapw2) {
            version.push_str(" -c");
        }
        append(
            &self.dayfile,
            &format!(">   {}{version}\t({} UTC) ", step.name(), now()),
        )?;
        let start = Instant::now();
        let done = self.programs.run(step, self.case, self.complex, spin);
        let time = start.elapsed();
        if let Err(e) = done {
            append(&self.dayfile, &format!("\n\n>   stop error: {e}\n"))?;
            return Err(e);
        }
        append(&self.dayfile, &format!("{:.3} s\n", time.as_secs_f64()))?;
        self.times.push((step, time));
        (self.observe)(&Event::Finished(step, spin, time));
        Ok(())
    }
}

/// Runs the cycle on the files of `case` (a path without ending) until the tests of `settings` are met or its
/// iterations are used up. Adds to `case.scf` and writes `case.dayfile`.
///
/// # Errors
/// If there is no density to start from (`case.clmsum`, or `case.clmsum_old` in its place), if a limit is not a
/// decimal number, if a program fails, or if a file cannot be read or written.
pub fn run(
    case: &str,
    settings: &Settings,
    programs: &mut dyn Programs,
    observe: &mut dyn FnMut(&Event),
) -> Result<Summary> {
    for limit in [&settings.energy, &settings.charge].into_iter().flatten() {
        convergence::Decimal::parse(limit)?;
    }
    if settings.iterations == 0 {
        return Err(Error::Invalid("the number of iterations must be at least one".into()));
    }
    let path = Path::new(case);
    let name = path
        .file_name()
        .map_or_else(|| case.to_string(), |n| n.to_string_lossy().into_owned());
    let directory = match path.parent() {
        Some(p) if !p.as_os_str().is_empty() => p.to_path_buf(),
        _ => Path::new(".").to_path_buf(),
    };
    let place = std::fs::canonicalize(&directory)
        .map_err(|e| Error::Invalid(format!("the directory {}: {e}", directory.display())))?;
    let (scf, dayfile) = (format!("{case}.scf"), format!("{case}.dayfile"));

    let mut head = format!("\nCalculating {name} in {}\n", place.display());
    let _ = writeln!(head, "using {}", settings.version);
    wienx_core::files::write(&dayfile, head)?;
    let mut label = format!("\n:LABEL1: Calculations in {}\n", place.display());
    let _ = writeln!(label, ":LABEL2: at {} UTC", now());
    let _ = writeln!(label, ":LABEL3: using {}\n", settings.version);
    let _ = writeln!(label, ":LABEL4: using the command: {}\n", settings.command);
    append(&scf, &label)?;

    // lapw0 needs a density; after an interrupted run only the copy may be there.
    let density = format!("{case}.clmsum");
    if !Path::new(&density).exists() {
        let old = format!("{density}_old");
        if !Path::new(&old).exists() {
            let why = format!("no {name}.clmsum(_old) file found, which is necessary for lapw0");
            append(&dayfile, &format!("{why}\n"))?;
            return Err(Error::Invalid(why));
        }
        wienx_core::files::copy(&old, &density)?;
    }
    let complex = present(&format!("{case}.in1c"));
    let stop = directory.join(".stop");
    let superposed_core = directory.join(".lcore").exists();

    let mut left = settings.iterations;
    append(
        &dayfile,
        &format!("\n\n    start \t({} UTC) with lapw0 ({left} to go)\n", now()),
    )?;
    let mut run = Run {
        case,
        complex,
        spin_polarized: settings.spin_polarized,
        dayfile: dayfile.clone(),
        programs,
        observe,
        times: Vec::new(),
    };
    // The files of one spin or of both, by their endings.
    let polarized = settings.spin_polarized;
    let (potentials, parts, densities, up): (&[&str], &[&str], &[&str], &str) = if polarized {
        (
            &["vspup", "vspdn", "vnsup", "vnsdn", "r2v", "r2vdn"],
            &["scf0", "scf1up", "scf1dn", "scf2up", "scf2dn", "scfcup", "scfcdn"],
            &["clmsum", "clmup", "clmdn"],
            "up",
        )
    } else {
        (
            &["vsp", "vns", "r2v"],
            &["scf0", "scf1", "scf2", "scfc"],
            &["clmsum"],
            "",
        )
    };
    let mut iterations: Vec<Iteration> = Vec::new();
    let end = loop {
        let number = iterations.len() as u32 + 1;
        (run.observe)(&Event::Cycle { number, left });
        append(
            &dayfile,
            &format!("\n    cycle {number} \t({} UTC) \t({left} to go)\n\n", now()),
        )?;
        for name in potentials {
            keep(case, name)?;
        }
        run.step(Step::Lapw0)?;
        run.each_spin(Step::Lapw1)?;
        run.each_spin(Step::Lapw2)?;
        // What the script x does after lapw2: the Fermi energy goes into the input of lapw1.
        let input = if complex {
            format!("{case}.in1c")
        } else {
            format!("{case}.in1")
        };
        let printed = std::fs::read_to_string(format!("{case}.scf2{up}")).unwrap_or_default();
        if let Some(new) = crate::in1::update(&wienx_core::files::read_to_string(&input)?, &printed)? {
            // old or new, never a part: the file lives on into the next iteration and into a run continued
            let beside = format!("{input}.writing");
            wienx_core::files::write(&beside, new)?;
            wienx_core::files::rename(&beside, &input)?;
        }
        if present(&format!("{case}.inc")) {
            run.each_spin(Step::Lcore)?;
            if superposed_core {
                // As run_lapw: the mixer then takes the core density from case.clmsc, with its parts outside
                // the spheres of their atoms, and case.clmcor must not be added a second time.
                run.each_spin(Step::CoreSuperposition)?;
                let spins: &[&str] = if polarized { &["up", "dn"] } else { &[""] };
                for spin in spins {
                    let core = format!("{case}.clmcor{spin}");
                    if present(&core) {
                        wienx_core::files::remove(&core)?;
                    }
                }
                let density = wienx_core::files::read_to_string(format!("{case}.clmsc{up}"))?;
                let mut note = String::from(
                    ":LCORE   core superposition due to .lcore file
         First and last fourier coefficient of PW \
                     representation:
",
                );
                for line in density
                    .lines()
                    .filter(|l| l.contains(" 0    0    0"))
                    .chain(density.lines().last())
                {
                    note.push_str(line);
                    note.push('\n');
                }
                append(&format!("{case}.scfc{up}"), &note)?;
            }
        }
        for part in parts {
            if let Ok(text) = std::fs::read(format!("{case}.{part}")) {
                let mut file = wienx_core::files::append(&scf)?;
                file.write_all(&text)?;
            }
        }
        for name in densities {
            keep(case, name)?;
        }
        run.step(Step::Mixer)?;
        append(&scf, &wienx_core::files::read_to_string(format!("{case}.scfm"))?)?;

        // The tests read the whole record, also what earlier runs left in it, as the original does.
        let record = String::from_utf8_lossy(&wienx_core::files::read(&scf)?).into_owned();
        let energy_test = convergence::energy(&record, settings.energy.as_deref().unwrap_or("0"))?;
        let charge_test = convergence::charge(&record, settings.charge.as_deref().unwrap_or("0.0000"))?;
        let energy_done = settings.energy.is_none() || energy_test.converged;
        let charge_done = settings.charge.is_none() || charge_test.converged;
        let mut lines = format!(":ENERGY convergence:  {}\n", energy_test.words());
        let _ = writeln!(lines, ":CHARGE convergence:  {}", charge_test.words());
        let (e, c) = (u8::from(energy_done), u8::from(charge_done));
        let _ = writeln!(lines, "ec cc fc and str_conv {e} {c} 1 1");
        append(&dayfile, &lines)?;
        iterations.push(Iteration {
            number,
            energy: energy_test.last.clone(),
            distance: charge_test.last.clone(),
            energy_test,
            charge_test,
            times: std::mem::take(&mut run.times),
        });
        (run.observe)(&Event::Iteration(&iterations[iterations.len() - 1]));
        left -= 1;

        if stop.exists() {
            wienx_core::files::remove(&stop)?;
            append(&dayfile, "\n>   stop due to .stop file\n")?;
            break End::Stopped;
        }
        if energy_done && charge_done {
            break End::Converged;
        }
        if left == 0 {
            let (end, what) = if energy_done {
                (End::ChargeNotConverged, "charge")
            } else {
                (End::EnergyNotConverged, "energy")
            };
            append(&dayfile, &format!("\n>   {what} in SCF NOT CONVERGED\n"))?;
            break end;
        }
    };
    if end != End::Stopped {
        append(&dayfile, "\n>   stop\n")?;
    }
    Ok(Summary { iterations, end })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_clock_gives_a_date() {
        let text = now();
        assert_eq!(text.len(), 19);
        assert!(text[..4].parse::<u32>().unwrap() >= 2026, "{text}");
        let month: u32 = text[5..7].parse().unwrap();
        let day: u32 = text[8..10].parse().unwrap();
        assert!((1..=12).contains(&month) && (1..=31).contains(&day), "{text}");
    }

    #[test]
    fn limits_follow_the_options_of_the_original() {
        assert_eq!(Settings::with_limits(None, None).energy.as_deref(), Some("0.0001"));
        let s = Settings::with_limits(None, Some("0.001".into()));
        assert!(s.energy.is_none() && s.charge.is_some());
        let s = Settings::with_limits(Some("0.00001".into()), Some("0.001".into()));
        assert!(s.energy.is_some() && s.charge.is_some());
    }
}
