//! A whole calculation as one command: initialisation and cycle, with a record of events for whoever
//! watches the run from outside.

use crate::{init, programs};
use serde_json::{json, Value};
use std::io::Write;
use std::time::{SystemTime, UNIX_EPOCH};
use wienx_core::{Error, Result};
use wienx_scf::cycle::{End, Event, Spin};

/// The file of events: one JSON object per line, written out at once.
struct Record(Option<std::fs::File>);

impl Record {
    fn open(path: Option<&str>) -> Result<Self> {
        let file = match path {
            Some(p) => Some(wienx_core::files::append(p)?),
            None => None,
        };
        Ok(Self(file))
    }

    /// Adds the time (seconds since 1970, UTC) and writes the line. A record that cannot be written does not
    /// stop the calculation; it is reported once on the error stream.
    fn add(&mut self, mut event: Value) {
        let Some(file) = &mut self.0 else { return };
        let time = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map_or(0.0, |d| d.as_secs_f64());
        event["time"] = json!((time * 1000.0).round() / 1000.0);
        if let Err(e) = writeln!(file, "{event}").and_then(|()| file.flush()) {
            eprintln!("the record of events cannot be written: {e}");
            self.0 = None;
        }
    }
}

/// The last word of the last line of `case.scf` that contains `label`.
fn last(case: &str, label: &str) -> Option<String> {
    let scf = std::fs::read_to_string(format!("{case}.scf")).ok()?;
    let line = scf.lines().rev().find(|l| l.contains(label))?;
    line.split_whitespace().last().map(str::to_string)
}

/// The event of a program, with `"spin": "up"` or `"dn"` if the program runs for one spin.
fn of_spin(mut event: Value, spin: Option<Spin>) -> Value {
    if let Some(spin) = spin {
        event["spin"] = json!(spin.ending());
    }
    event
}

/// The spin moment of the cell in Bohr magnetons from the `:MMTOT` line of the last iteration in `case.scf`,
/// as printed there; none without spin polarization, or if both spins hold the same density.
fn moment(case: &str) -> Option<String> {
    let scf = std::fs::read_to_string(format!("{case}.scf")).ok()?;
    let line = scf
        .lines()
        .rev()
        .take_while(|l| !l.starts_with(":ITE"))
        .find(|l| l.starts_with(":MMTOT"))?;
    line.split_whitespace().last().map(str::to_string)
}

/// The band gap in eV from the last `:GAP` line of `case.scf`, as printed there; of a spin-polarized
/// calculation the gap of all states (`:GAP (global)`), not that of one spin.
fn gap(case: &str) -> Option<String> {
    let scf = std::fs::read_to_string(format!("{case}.scf")).ok()?;
    let line = scf
        .lines()
        .rev()
        .find(|l| l.starts_with(":GAP") && !l.starts_with(":GAP (this spin)"))?;
    let words: Vec<&str> = line.split_whitespace().collect();
    let at = words.iter().position(|w| *w == "eV")?;
    words.get(at.checked_sub(1)?).map(|w| (*w).to_string())
}

/// `wienx calculate CASE [-events FILE] [-sgroup | -exact T] [-setrmt] [-init OPTIONS...] [-scf OPTIONS...]
/// [-bands OPTIONS...] [-dos OPTIONS...]`: with `-sgroup`
/// first the struct file that `wienx sgroup` writes (conventional cell, equivalent atoms), with `-setrmt` the
/// sphere radii as `wienx setrmt` chooses them (the file given is kept as `CASE.struct_given`), then
/// `wienx init` with its options, then `wienx scf` with its options, in the current directory.
///
/// With `-afm OPERATION` the calculation is that of an antiferromagnet whose spin down follows from spin up
/// by a symmetry operation: after the initialisation (which has to be spin-polarized, with moments up and
/// down) `wienx afminput` writes the rules from the operation, and the cycle is `wienx scf -afm`. The operation
/// is one word: a translation `X,Y,Z`, three rows `R R R T; R R R T; R R R T`, or `auto` for the operation
/// that `wienx afminput -find` finds.
///
/// With `-bands` the band structure follows a cycle that converged, as `wienx bands` with these options
/// makes it; whether its path can be made is tested right after the initialisation. With `-dos` the densities
/// of states follow, as `wienx dos` with these options makes them.
///
/// With `-post` nothing but `-bands` and `-dos` is done, for a calculation in this directory that has
/// converged before.
///
/// With `-continue` a calculation that was ended before its time goes on, as a user of WIEN2k continues by
/// starting `run_lapw` again: if the initialisation had finished (the file `.initialised` says so) it is not
/// repeated, and the cycle starts from the density of the last finished iteration, with a new history of the
/// mixer and with as many iterations to go as `-i` says. If it had not finished, everything starts again
/// from the struct file given (`CASE.struct_given`).
pub fn calculate(case: &str, options: &[&str]) -> Result<bool> {
    let mut events = None;
    let (mut go_on, mut post) = (false, false);
    let (mut find_symmetry, mut set_radii) = (false, false);
    let mut exact: Option<&str> = None;
    let mut between: Option<&str> = None;
    let (mut for_init, mut for_scf): (Vec<&str>, Vec<&str>) = (Vec::new(), Vec::new());
    let mut for_bands: Option<Vec<&str>> = None;
    let mut for_dos: Option<Vec<&str>> = None;
    let mut target = 0;
    let mut words = options.iter();
    while let Some(word) = words.next() {
        match (*word, target) {
            ("-events", 0) => {
                events = Some(
                    *words
                        .next()
                        .ok_or_else(|| Error::Invalid("-events needs a file name".into()))?,
                );
            }
            ("-continue", 0) => go_on = true,
            ("-post", 0) => post = true,
            ("-sgroup", 0) => find_symmetry = true,
            ("-exact", 0) => {
                // -exact T: as -sgroup, with positions and cell made exact for the group found with tolerance T
                let Some(tolerance) = words.next().filter(|t| t.parse::<f64>().is_ok_and(|t| t > 0.0)) else {
                    return Err(Error::Invalid("-exact needs a tolerance such as 0.0002".into()));
                };
                (find_symmetry, exact) = (true, Some(*tolerance));
            }
            ("-setrmt", 0) => set_radii = true,
            ("-afm", 0) => {
                between = Some(*words.next().ok_or_else(|| {
                    Error::Invalid("-afm needs the operation between the spins, such as 0.5,0.5,0.5".into())
                })?);
            }
            ("-init", 0) => target = 1,
            ("-scf", 0 | 1) => target = 2,
            ("-bands", 0..=2) => {
                target = 3;
                for_bands = Some(Vec::new());
            }
            // also right after the options of the cycle, without a band structure before it
            ("-dos", 0..=3) => {
                target = 4;
                for_dos = Some(Vec::new());
            }
            (other, 0) => return Err(Error::Invalid(format!("unknown option {other} of calculate"))),
            (other, 1) => for_init.push(other),
            (other, 2) => for_scf.push(other),
            (other, 3) => for_bands.get_or_insert_with(Vec::new).push(other),
            (other, _) => for_dos.get_or_insert_with(Vec::new).push(other),
        }
    }
    // what an earlier run recorded: its iterations are counted on, and its start of the cycle tells that the
    // initialisation was done (for calculations begun before the file .initialised was written)
    let before = events.and_then(|p| std::fs::read_to_string(p).ok()).unwrap_or_default();
    let earlier = if go_on {
        Earlier {
            iterations: before.lines().filter(|l| l.contains(r#""event":"iteration""#)).count() as u32,
            reached_cycle: before.lines().any(|l| l.contains(r#""stage":"scf""#)),
            ended_by_itself: before.lines().rfind(|l| !l.trim().is_empty()).is_some_and(|l| {
                l.contains(r#""event":"end""#)
                    && (l.contains(r#""result":"stopped""#) || l.contains(r#""result":"not_converged""#))
            }),
        }
    } else {
        Earlier::default()
    };
    if let Some(options) = &for_dos {
        crate::dos::check(options).map_err(|e| Error::Invalid(format!("the densities of states: {e}")))?;
    }
    if between.is_some() {
        if post {
            return Err(Error::Invalid("-post does not go with -afm".into()));
        }
        if !for_scf.contains(&"-afm") {
            for_scf.push("-afm");
        }
    }
    if post {
        return after(
            case,
            events,
            for_bands.as_deref(),
            for_dos.as_deref(),
            go_on || target == 1 || target == 2,
        );
    }
    let mut record = Record::open(events)?;
    let mut outcome = stages(
        case,
        go_on.then_some(earlier),
        (find_symmetry, exact, set_radii),
        (&for_init, between),
        (&for_scf, for_bands.as_deref()),
        &mut record,
    );
    // the band structure of the converged calculation, if asked for
    if let (Ok(End::Converged), Some(options)) = (&outcome, &for_bands) {
        record.add(json!({ "event": "stage", "stage": "bands" }));
        let started = std::time::Instant::now();
        match crate::bands::bands(case, options) {
            Ok(_) => record.add(json!({ "event": "bands", "seconds": started.elapsed().as_secs_f64() })),
            Err(e) => outcome = Err(Error::Invalid(format!("the band structure: {e}"))),
        }
    }
    // and its densities of states
    if let (Ok(End::Converged), Some(options)) = (&outcome, &for_dos) {
        record.add(json!({ "event": "stage", "stage": "dos" }));
        let started = std::time::Instant::now();
        match crate::dos::dos(case, options) {
            Ok(_) => record.add(json!({ "event": "dos", "seconds": started.elapsed().as_secs_f64() })),
            Err(e) => outcome = Err(Error::Invalid(format!("the densities of states: {e}"))),
        }
    }
    match &outcome {
        Ok(end) => {
            let result = match end {
                End::Converged => "converged",
                End::Stopped => "stopped",
                End::EnergyNotConverged | End::ChargeNotConverged => "not_converged",
            };
            record.add(json!({ "event": "end", "result": result, "energy": last(case, ":ENE"),
                "fermi_energy": last(case, ":FER"), "gap_ev": gap(case), "moment": moment(case) }));
        }
        Err(e) => record.add(json!({ "event": "end", "result": "failed", "message": e.to_string() })),
    }
    outcome.map(|end| end == End::Converged)
}

/// `calculate -post`: only what follows the cycle, for a calculation that has converged. Nothing of the
/// calculation itself is touched: no initialisation, no iteration. The record of events gets the stages and a
/// `post` event at the beginning and at the end; the `end` event of the cycle stays the last word about the
/// calculation.
fn after(
    case: &str,
    events: Option<&str>,
    for_bands: Option<&[&str]>,
    for_dos: Option<&[&str]>,
    more: bool,
) -> Result<bool> {
    if more {
        return Err(Error::Invalid(
            "-post makes only the band structure and the densities of states: do not give -continue, -init or -scf"
                .into(),
        ));
    }
    if for_bands.is_none() && for_dos.is_none() {
        return Err(Error::Invalid("-post needs -bands or -dos".into()));
    }
    let mut record = Record::open(events)?;
    record.add(json!({ "event": "post", "state": "started", "bands": for_bands.is_some(), "dos": for_dos.is_some() }));
    let outcome = (|| {
        if !std::path::Path::new(&format!("{case}.scf")).exists() {
            return Err(Error::Invalid(format!(
                "{case} holds no calculation that ran its cycle: -post follows a calculation that converged"
            )));
        }
        // both are tested before either runs
        if let Some(options) = for_bands {
            crate::bands::check(case, options)
                .map_err(|e| Error::Invalid(format!("the band structure: {}", plain(&e))))?;
        }
        if let Some(options) = for_bands {
            record.add(json!({ "event": "stage", "stage": "bands" }));
            let started = std::time::Instant::now();
            crate::bands::bands(case, options)
                .map_err(|e| Error::Invalid(format!("the band structure: {}", plain(&e))))?;
            record.add(json!({ "event": "bands", "seconds": started.elapsed().as_secs_f64() }));
        }
        if let Some(options) = for_dos {
            record.add(json!({ "event": "stage", "stage": "dos" }));
            let started = std::time::Instant::now();
            crate::dos::dos(case, options)
                .map_err(|e| Error::Invalid(format!("the densities of states: {}", plain(&e))))?;
            record.add(json!({ "event": "dos", "seconds": started.elapsed().as_secs_f64() }));
        }
        Ok(true)
    })();
    match &outcome {
        Ok(_) => record.add(json!({ "event": "post", "state": "finished" })),
        Err(e) => record.add(json!({ "event": "post", "state": "failed", "message": plain(e) })),
    }
    outcome
}

/// The message of an error without the words that say its kind: what a job shows as its reason.
fn plain(e: &Error) -> String {
    match e {
        Error::Invalid(message) => message.clone(),
        other => other.to_string(),
    }
}

/// What a run that is continued left in the record of events.
#[derive(Clone, Copy, Default)]
struct Earlier {
    iterations: u32,
    reached_cycle: bool,
    /// The cycle ended after a whole iteration (asked to stop, or out of iterations): the history of the
    /// mixer is complete and is kept, as `run_lapw -NI` keeps it.
    ended_by_itself: bool,
}

/// The file that says that the initialisation has finished, in the directory of the case.
fn initialised(case: &str) -> std::path::PathBuf {
    let directory = std::path::Path::new(case).parent().unwrap_or(std::path::Path::new(""));
    directory.join(".initialised")
}

fn stages(
    case: &str,
    earlier: Option<Earlier>,
    (find_symmetry, exact, set_radii): (bool, Option<&str>, bool),
    (for_init, between): (&[&str], Option<&str>),
    (for_scf, for_bands): (&[&str], Option<&[&str]>),
    record: &mut Record,
) -> Result<End> {
    let (given, structure) = (format!("{case}.struct_given"), format!("{case}.struct"));
    let done = earlier.is_some_and(|e| e.reached_cycle || initialised(case).exists());
    if let Some(e) = earlier {
        record.add(json!({ "event": "continued", "iterations_before": e.iterations,
            "initialisation": if done { "kept" } else { "repeated" },
            "mixer_history": if done && e.ended_by_itself { "kept" } else { "new" } }));
    }
    if !done {
        record.add(json!({ "event": "stage", "stage": "init" }));
        let _ = std::fs::remove_file(initialised(case));
        if earlier.is_some() && std::path::Path::new(&given).exists() {
            // the steps before had changed the struct file: back to the one that was given
            programs::replace(&structure, &wienx_core::files::read(&given)?)?;
        } else {
            programs::replace(&given, &wienx_core::files::read(&structure)?)?;
        }
        prepare(case, (find_symmetry, exact, set_radii), for_init)?;
        if let Some(operation) = between {
            // the rules of the antiferromagnet, for the struct file as the initialisation left it
            let _ = std::fs::remove_file(format!("{case}.inclmcopy"));
            let options: Vec<&str> = match operation {
                "auto" => vec!["-find"],
                rows if rows.contains(';') => vec!["-op", rows],
                translation => vec!["-shift", translation],
            };
            programs::afminput(case, &options)
                .map_err(|e| Error::Invalid(format!("the operation between the spins: {}", plain(&e))))?;
            // the operation that the rules are made for: the one given, or the one found
            let used = std::fs::read_to_string(format!("{case}.inclmcopy"))
                .ok()
                .and_then(|text| text.parse::<wienx_density::spin_copy::Rules>().ok())
                .map(|rules| json!({ "rotation": rules.rotation, "translation": rules.translation }));
            record.add(json!({ "event": "afminput", "operation": operation, "used": used }));
        }
        wienx_core::files::write(initialised(case), "")?;
    }
    // a path that cannot be made is refused now and not after the cycle
    if let Some(options) = for_bands {
        crate::bands::check(case, options).map_err(|e| Error::Invalid(format!("the band structure: {e}")))?;
    }
    // what the cycle will hold, for the memory check of the job manager; a calculation does not depend on it
    match crate::estimate::memory(case) {
        Ok(e) => record.add(json!({ "event": "estimate", "memory_bytes": e.bytes, "largest": e.programs.iter().max_by_key(|p| p.1).map(|p| p.0),
            "mesh": e.mesh, "matrix_size": e.matrix, "complex": e.complex, "k_points": e.k_points, "eigenvalues_assumed": e.eigenvalues,
            "k_points_at_once": e.together, "spin_polarized": e.spin_polarized })),
        Err(e) => eprintln!("no estimate of the memory: {e}"),
    }
    record.add(json!({ "event": "stage", "stage": "scf" }));
    let before = earlier.map_or(0, |e| e.iterations);
    // As run_lapw: the charge is tested only if -cc is given, the energy unless only -cc is given.
    let charge_tested = for_scf.contains(&"-cc");
    let energy_tested = for_scf.contains(&"-ec") || !charge_tested;
    let mut report = |event: &Event| {
        match event {
        Event::Cycle { number, left } => record.add(json!({ "event": "cycle", "number": before + number, "left": left })),
        Event::Started(step, spin) => {
            record.add(of_spin(json!({ "event": "program", "name": step.name(), "state": "started" }), *spin));
        }
        Event::Finished(step, spin, time) => record.add(of_spin(
            json!({ "event": "program", "name": step.name(), "state": "finished", "seconds": time.as_secs_f64() }),
            *spin,
        )),
        Event::Iteration(i) => record.add(json!({
            "event": "iteration", "number": before + i.number, "energy": i.energy, "distance": i.distance,
            "fermi_energy": last(case, ":FER"), "moment": moment(case),
            "energy_converged": energy_tested.then_some(i.energy_test.converged), "energy_change": i.energy_test.difference,
            "charge_converged": charge_tested.then_some(i.charge_test.converged),
            "seconds": i.times.iter().map(|(_, t)| t.as_secs_f64()).sum::<f64>(),
        })),
    }
    };
    let mut for_scf = for_scf.to_vec();
    if done && earlier.is_some_and(|e| e.ended_by_itself) && !for_scf.contains(&"-NI") {
        for_scf.push("-NI");
    }
    Ok(programs::scf_reporting(case, &for_scf, &mut report)?.end)
}

/// The struct file with the symmetry `sgroup` finds, as by hand: `x sgroup; cp case.struct_sgroup case.struct`.
/// With `exact` (a tolerance) positions and cell are made exact for the group found with it.
pub(crate) fn symmetrise(case: &str, exact: Option<&str>) -> Result<()> {
    let options: Vec<&str> = exact.map(|t| vec!["-tol", t, "-exact"]).unwrap_or_default();
    programs::sgroup(case, &options).map_err(|e| {
        let e = match e {
            Error::Invalid(message) => message,
            other => other.to_string(),
        };
        Error::Invalid(format!(
            "the symmetry of the structure was not found (sgroup: {e}); lattice parameters or positions \
             may be rounded too coarsely for its tolerance of 0.00001"
        ))
    })?;
    wienx_core::files::copy(format!("{case}.struct_sgroup"), format!("{case}.struct"))?;
    Ok(())
}

/// Everything before the cycle: symmetry and sphere radii if asked for, and the initialisation.
fn prepare(case: &str, (find_symmetry, exact, set_radii): (bool, Option<&str>, bool), for_init: &[&str]) -> Result<()> {
    if find_symmetry {
        symmetrise(case, exact)?;
    }
    if set_radii {
        // as by hand: setrmt_lapw case; cp case.struct_setrmt case.struct
        programs::setrmt(case, &[])?;
        wienx_core::files::copy(format!("{case}.struct_setrmt"), format!("{case}.struct"))?;
    }
    if !init::init(case, for_init)? {
        return Err(Error::Invalid("the initialisation did not finish".into()));
    }
    Ok(())
}
