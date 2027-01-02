//! A whole calculation as one command: initialisation and cycle, with a record of events for whoever
//! watches the run from outside.

use crate::hubbard::Hubbard;
use crate::phonons::{self, Phonons, Unit};
use crate::positions::{self, Frame, Geometry, Relaxation};
use crate::volume::{self, Axis, Point, Series, Vary};
use crate::{init, polarization, programs};
use serde_json::{json, Value};
use std::io::Write;
use std::sync::atomic::{AtomicBool, AtomicU32, AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::{SystemTime, UNIX_EPOCH};
use wienx_core::{Error, Result};
use wienx_scf::cycle::{End, Event, Spin};
use wienx_scf::eos::{Fit, Order};

/// Bohr radius in angstrom (CODATA 2018), as `nn` and `x eosfit` of WIEN2k use it.
const BOHR: f64 = wienx_core::constants::legacy::BOHR_ANGSTROM;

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
        // one write for the whole line: several threads may add to the same file
        if let Err(e) = file
            .write_all(format!("{event}\n").as_bytes())
            .and_then(|()| file.flush())
        {
            eprintln!("the record of events cannot be written: {e}");
            self.0 = None;
        }
    }
}

impl Record {
    /// The same record for another thread: lines added through either end up in the one file.
    fn share(&self) -> Self {
        Self(self.0.as_ref().and_then(|file| file.try_clone().ok()))
    }
}

/// The most displaced cells that are calculated at the same time.
const MOST_AT_ONCE: usize = 16;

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
    let mut for_optics: Option<Vec<&str>> = None;
    let (mut volumes, mut eos_order, mut refinements, mut volume_tolerance) = (None, None, None, None);
    let (mut ratios, mut ratio_tolerance) = (None, None);
    let mut axis = Axis::C;
    let (mut method, mut threshold, mut steps, mut largest_step, mut fixed) = (None, None, None, None, None);
    let mut layer = None;
    let (mut shells, mut double_counting) = (None, None);
    let (mut cells, mut displacement, mut q_mesh, mut highest_temperature) = (None, None, None, None);
    let (mut born_mesh, mut dielectric) = (None, None);
    let (mut dielectric_points, mut dielectric_above) = (None, None);
    let (mut raman_points, mut raman_above, mut raman_finer) = (None, None, None);
    let mut at_once = None;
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
            ("-volumes" | "-eos" | "-refine" | "-vtol" | "-coa" | "-boa" | "-ctol", 0) => {
                let value = words
                    .next()
                    .ok_or_else(|| Error::Invalid(format!("{word} needs a value")))?;
                match *word {
                    "-volumes" => volumes = Some(*value),
                    "-eos" => eos_order = Some(*value),
                    "-refine" => refinements = Some(*value),
                    "-coa" | "-boa" => {
                        if ratios.is_some() {
                            return Err(Error::Invalid(
                                "-coa and -boa: one ratio is varied in a series, the other stays".into(),
                            ));
                        }
                        ratios = Some(*value);
                        axis = if *word == "-boa" { Axis::B } else { Axis::C };
                    }
                    "-ctol" => ratio_tolerance = Some(*value),
                    _ => volume_tolerance = Some(*value),
                }
            }
            ("-positions" | "-fmax" | "-steps" | "-maxstep" | "-fix" | "-fixz", 0) => {
                let value = words
                    .next()
                    .ok_or_else(|| Error::Invalid(format!("{word} needs a value")))?;
                match *word {
                    "-positions" => method = Some(*value),
                    "-fmax" => threshold = Some(*value),
                    "-steps" => steps = Some(*value),
                    "-maxstep" => largest_step = Some(*value),
                    "-fix" => fixed = Some(*value),
                    _ => layer = Some(*value),
                }
            }
            ("-hubbard" | "-dc", 0) => {
                let value = words
                    .next()
                    .ok_or_else(|| Error::Invalid(format!("{word} needs a value")))?;
                match *word {
                    "-hubbard" => shells = Some(*value),
                    _ => double_counting = Some(*value),
                }
            }
            (
                "-phonons" | "-displacement" | "-qmesh" | "-tmax" | "-born" | "-epsilon" | "-epsilon-k" | "-epsilon-de"
                | "-raman" | "-raman-de" | "-raman-finer" | "-at-once",
                0,
            ) => {
                let value = words
                    .next()
                    .ok_or_else(|| Error::Invalid(format!("{word} needs a value")))?;
                match *word {
                    "-phonons" => cells = Some(*value),
                    "-displacement" => displacement = Some(*value),
                    "-qmesh" => q_mesh = Some(*value),
                    "-born" => born_mesh = Some(*value),
                    "-epsilon" => dielectric = Some(*value),
                    "-epsilon-k" => dielectric_points = Some(*value),
                    "-epsilon-de" => dielectric_above = Some(*value),
                    "-raman" => raman_points = Some(*value),
                    "-raman-de" => raman_above = Some(*value),
                    "-raman-finer" => raman_finer = Some(*value),
                    "-at-once" => at_once = Some(*value),
                    _ => highest_temperature = Some(*value),
                }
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
            // and after either, or alone
            ("-optics", 0..=4) => {
                target = 5;
                for_optics = Some(Vec::new());
            }
            (other, 0) => return Err(Error::Invalid(format!("unknown option {other} of calculate"))),
            (other, 1) => for_init.push(other),
            (other, 2) => for_scf.push(other),
            (other, 3) => for_bands.get_or_insert_with(Vec::new).push(other),
            (other, 4) => for_dos.get_or_insert_with(Vec::new).push(other),
            (other, _) => for_optics.get_or_insert_with(Vec::new).push(other),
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
    if let Some(options) = &for_optics {
        crate::optics::check(options).map_err(|e| Error::Invalid(format!("the optical spectra: {}", plain(&e))))?;
        if for_scf.contains(&"-so") {
            return Err(Error::Invalid(
                "-optics does not go with spin-orbit coupling: the matrix elements between spinors are not available"
                    .into(),
            ));
        }
    }
    if volumes.is_some() && ratios.is_some() && axis == Axis::B {
        return Err(Error::Invalid(
            "-volumes does not go with -boa: every volume at every ratio is available for c/a with b = a only \
             (x optimize, choice 8)"
                .into(),
        ));
    }
    let series = match (volumes, ratios) {
        (Some(volumes), Some(ratios)) if eos_order.is_none() => Some(Series::of_both(
            volumes,
            ratios,
            refinements,
            volume_tolerance,
            ratio_tolerance,
        )?),
        (Some(_), Some(_)) => {
            return Err(Error::Invalid(
                "-eos does not go with -volumes and -coa together: the energies of the grid are fitted with a \
                 harmonic surface in a and c, not with an equation of state"
                    .into(),
            ));
        }
        (Some(changes), None) if ratio_tolerance.is_none() => {
            Some(Series::new(changes, eos_order, refinements, volume_tolerance)?)
        }
        (None, Some(changes)) if eos_order.or(volume_tolerance).is_none() => {
            Some(Series::of_ratio(axis, changes, refinements, ratio_tolerance)?)
        }
        (None, None)
            if eos_order
                .or(refinements)
                .or(volume_tolerance)
                .or(ratio_tolerance)
                .is_none() =>
        {
            None
        }
        _ => {
            return Err(Error::Invalid(
                "-eos and -vtol belong to -volumes, -ctol to -coa and -boa, -refine to either".into(),
            ));
        }
    };
    if series.is_some() && (post || between.is_some()) {
        return Err(Error::Invalid(
            "-volumes and -coa do not go with -post, and not yet with -afm (the series is not validated for it)".into(),
        ));
    }
    let relaxation = match method {
        Some(method) => Some(Relaxation::new(method, threshold, steps, largest_step, fixed, layer)?),
        None if threshold.or(steps).or(largest_step).or(fixed).or(layer).is_some() => {
            return Err(Error::Invalid(
                "-fmax, -steps, -maxstep, -fix and -fixz belong to -positions".into(),
            ));
        }
        None => None,
    };
    if relaxation.is_some() && (post || between.is_some() || for_scf.contains(&"-fsm")) {
        return Err(Error::Invalid(
            "-positions does not go with -post, and not yet with -afm or a fixed spin moment (the forces are not \
             validated for them)"
                .into(),
        ));
    }
    // Hubbard U: the cycle, the band structure and the densities of states get the orbital potential
    let hubbard = match shells {
        Some(shells) => Some(Hubbard::new(shells, double_counting)?),
        None if double_counting.is_some() => return Err(Error::Invalid("-dc belongs to -hubbard".into())),
        None => None,
    };
    if hubbard.is_some() {
        if !for_init.contains(&"-sp") && !go_on && !post {
            return Err(Error::Invalid(
                "Hubbard U needs a spin-polarized calculation (-init -sp): the orbital potential is made for each \
                 spin from the density matrices of both"
                    .into(),
            ));
        }
        let unvalidated = [
            (
                between.is_some() || for_scf.contains(&"-afm"),
                "the cycle of an antiferromagnet (-afm)",
            ),
            (for_scf.contains(&"-fsm"), "a fixed spin moment"),
            (for_scf.contains(&"-so"), "spin-orbit coupling"),
        ];
        if let Some((_, what)) = unvalidated.iter().find(|u| u.0) {
            return Err(Error::Invalid(format!(
                "Hubbard U does not go with {what} yet: that part of the orbital potential is not migrated"
            )));
        }
        for_scf.push("-orb");
        for options in [&mut for_bands, &mut for_dos, &mut for_optics].into_iter().flatten() {
            options.push("-orb");
        }
    }
    // phonons: a cycle with forces for every displaced supercell that Phonopy asks for
    let phonons = match cells {
        Some(cells) => {
            let mut settings = Phonons::new(cells, displacement, q_mesh, highest_temperature)?;
            if let Some(text) = at_once {
                settings.at_once = text
                    .parse::<usize>()
                    .ok()
                    .filter(|n| (1..=MOST_AT_ONCE).contains(n))
                    .ok_or_else(|| {
                        Error::Invalid(format!(
                            "-at-once needs the number of displaced cells calculated at the same time, 1 to \
                             {MOST_AT_ONCE}, got '{text}'"
                        ))
                    })?;
            }
            settings.born = match (born_mesh, dielectric) {
                (Some(mesh), dielectric) => Some(phonons::Born::new(
                    mesh,
                    dielectric,
                    (dielectric_points, dielectric_above),
                )?),
                (None, _) if dielectric.or(dielectric_points).or(dielectric_above).is_some() => {
                    return Err(Error::Invalid(
                        "-epsilon belongs to -born: the splitting of the longitudinal modes needs the Born \
                         effective charges as well"
                            .into(),
                    ));
                }
                (None, _) => None,
            };
            settings.raman = match raman_points {
                Some(points) => Some(phonons::Raman::new(points, raman_above, raman_finer)?),
                None if raman_above.or(raman_finer).is_some() => {
                    return Err(Error::Invalid(
                        "-raman-de and -raman-finer belong to -raman N, the k-points of the dielectric tensor of \
                         every displaced cell"
                            .into(),
                    ));
                }
                None => None,
            };
            Some(settings)
        }
        None if displacement
            .or(q_mesh)
            .or(highest_temperature)
            .or(born_mesh)
            .or(dielectric)
            .or(dielectric_points)
            .or(dielectric_above)
            .or(raman_points)
            .or(raman_above)
            .or(raman_finer)
            .is_some() =>
        {
            return Err(Error::Invalid(
                "-displacement, -qmesh, -tmax, -born, -epsilon and -raman belong to -phonons".into(),
            ));
        }
        None => None,
    };
    if phonons.is_some() {
        let not_with = [
            (post, "-post"),
            (series.is_some(), "-volumes or -coa"),
            (
                relaxation.is_some(),
                "-positions (optimize the positions first, then calculate the phonons of the result)",
            ),
            (
                hubbard.as_ref().is_some_and(Hubbard::by_number),
                "a shell of -hubbard named by the number of an atom (the inequivalent atoms of a displaced \
                 supercell are not those of the cell: name the element, such as Ni:d:8.0)",
            ),
            (
                between.is_some() || for_scf.contains(&"-afm"),
                "-afm (the forces are not validated for it)",
            ),
            (
                for_scf.contains(&"-fsm"),
                "a fixed spin moment (the forces are not validated for it)",
            ),
            (
                for_init.contains(&"-moments"),
                "-moments (the atoms of a supercell are not those of the unit cell)",
            ),
            (
                for_bands.is_some() || for_dos.is_some() || for_optics.is_some(),
                "-bands, -dos or -optics (the case is left as a displaced supercell)",
            ),
            (
                born_mesh.is_some() && for_scf.contains(&"-so"),
                "-born together with spin-orbit coupling (the Berry phase is not made for spinors)",
            ),
            (
                raman_points.is_some() && for_scf.contains(&"-so"),
                "-raman together with spin-orbit coupling (the matrix elements are not made for spinors)",
            ),
        ];
        if let Some((_, what)) = not_with.iter().find(|n| n.0) {
            return Err(Error::Invalid(format!("-phonons does not go with {what}")));
        }
        // before anything is calculated: without Phonopy there is no calculation
        phonons::find().map_err(Error::Invalid)?;
    }
    // the volumes an earlier run of the series finished, and the geometries of an optimization of positions
    let finished: Vec<Point> = match &series {
        Some(series) if go_on => volumes_in(&before, series.vary, series.axis),
        _ => Vec::new(),
    };
    let geometries = if go_on { before.clone() } else { String::new() };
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
            for_optics.as_deref(),
            go_on || target == 1 || target == 2,
        );
    }
    let mut record = Record::open(events)?;
    let mut outcome = stages(
        case,
        go_on.then_some(earlier),
        (find_symmetry, exact, set_radii),
        (
            &for_init,
            between,
            hubbard.as_ref(),
            phonons.as_ref().map(|p| (p, geometries.as_str())),
        ),
        (&for_scf, for_bands.as_deref()),
        (
            series.as_ref().map(|s| (s, finished)),
            relaxation.as_ref().map(|r| (r, geometries.as_str())),
        ),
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
    // and its optical spectra
    if let (Ok(End::Converged), Some(options)) = (&outcome, &for_optics) {
        record.add(json!({ "event": "stage", "stage": "optics" }));
        let started = std::time::Instant::now();
        match crate::optics::optics(case, options) {
            Ok(_) => record.add(json!({ "event": "optics", "seconds": started.elapsed().as_secs_f64() })),
            Err(e) => outcome = Err(Error::Invalid(format!("the optical spectra: {}", plain(&e)))),
        }
    }
    match &outcome {
        Ok(end) => {
            let result = match end {
                End::Converged => "converged",
                End::Stopped => "stopped",
                End::EnergyNotConverged | End::ChargeNotConverged | End::ForceNotConverged => "not_converged",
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
    for_optics: Option<&[&str]>,
    more: bool,
) -> Result<bool> {
    if more {
        return Err(Error::Invalid(
            "-post makes only the band structure, the densities of states and the optical spectra: do not give \
             -continue, -init or -scf"
                .into(),
        ));
    }
    if for_bands.is_none() && for_dos.is_none() && for_optics.is_none() {
        return Err(Error::Invalid("-post needs -bands, -dos or -optics".into()));
    }
    let mut record = Record::open(events)?;
    record.add(
        json!({ "event": "post", "state": "started", "bands": for_bands.is_some(), "dos": for_dos.is_some(),
        "optics": for_optics.is_some() }),
    );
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
        if let Some(options) = for_optics {
            record.add(json!({ "event": "stage", "stage": "optics" }));
            let started = std::time::Instant::now();
            crate::optics::optics(case, options)
                .map_err(|e| Error::Invalid(format!("the optical spectra: {}", plain(&e))))?;
            record.add(json!({ "event": "optics", "seconds": started.elapsed().as_secs_f64() }));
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

/// What the cycle is part of: a series of volumes with the volumes an earlier run finished, and an
/// optimization of the positions with the record of an earlier run.
/// The options of the initialisation, the operation of an antiferromagnet, Hubbard U, and the settings of a
/// phonon calculation with the record of the run before.
type Wishes<'a> = (
    &'a [&'a str],
    Option<&'a str>,
    Option<&'a Hubbard>,
    Option<(&'a Phonons, &'a str)>,
);
type Planned<'a> = (Option<(&'a Series, Vec<Point>)>, Option<(&'a Relaxation, &'a str)>);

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
    (for_init, between, hubbard, phonons): Wishes<'_>,
    (for_scf, for_bands): (&[&str], Option<&[&str]>),
    (series, relaxation): Planned<'_>,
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
        if let Some(found) = crate::spheres::asked(case, for_init)? {
            record.add(found);
        }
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
        if phonons.is_some() {
            // the unit cell as the initialisation left it, with its spheres: every supercell is made from it
            wienx_core::files::copy(&structure, format!("{case}_unit.struct"))?;
        }
        wienx_core::files::write(initialised(case), "")?;
    }
    // the inputs of the orbital potential, for the atoms as the initialisation left them; written again when
    // a calculation goes on, so that it goes on with the settings it is given
    if let Some((settings, earlier_record)) = phonons {
        // with phonons the inputs of the orbital potential are written for every displaced supercell
        let before = earlier.map_or(0, |e| e.iterations);
        return displaced_cells(
            case,
            settings,
            (for_init, hubbard),
            for_scf,
            before,
            earlier_record,
            record,
        );
    }
    if let Some(hubbard) = hubbard {
        record.add(hubbard.prepare(case)?);
    }
    // a path that cannot be made is refused now and not after the cycle
    if let Some(options) = for_bands {
        crate::bands::check(case, options).map_err(|e| Error::Invalid(format!("the band structure: {e}")))?;
    }
    // the template of a series of volumes is the struct file as the initialisation left it: made right after
    // it, and kept when a series goes on (case.struct is then the file of one of its volumes)
    let template = match &series {
        Some((series, _)) => {
            let template = volume::template(case, !done)?.0;
            if series.vary != Vary::Volume {
                volume::ratio_allowed(&template, series.axis, series.vary == Vary::Both)?;
            }
            Some(template)
        }
        None => None,
    };
    // what the cycle will hold, for the memory check of the job manager; a calculation does not depend on it.
    // For a series of volumes: at its largest volume, where the basis is largest
    let largest = series
        .as_ref()
        .filter(|(s, _)| s.vary != Vary::Ratio)
        .and_then(|(s, _)| s.changes.iter().copied().max_by(f64::total_cmp))
        .filter(|change| *change > 0.0);
    let estimate = match (&template, largest) {
        (Some(initial), Some(change)) => {
            let now = wienx_core::files::read(&structure)?;
            programs::replace(&structure, &volume::bytewise(&volume::scaled(initial, change)?))?;
            let estimate = crate::estimate::memory(case);
            programs::replace(&structure, &now)?;
            estimate
        }
        _ => crate::estimate::memory(case),
    };
    match estimate {
        Ok(e) => record.add(json!({ "event": "estimate", "memory_bytes": e.bytes, "largest": e.programs.iter().max_by_key(|p| p.1).map(|p| p.0),
            "mesh": e.mesh, "matrix_size": e.matrix, "complex": e.complex, "k_points": e.k_points, "eigenvalues_assumed": e.eigenvalues,
            "k_points_at_once": e.together, "spin_polarized": e.spin_polarized })),
        Err(e) => eprintln!("no estimate of the memory: {e}"),
    }
    record.add(json!({ "event": "stage", "stage": "scf" }));
    let before = earlier.map_or(0, |e| e.iterations);
    if let (Some((series, finished)), Some(initial)) = (series, template) {
        return volumes(case, series, &initial, finished, relaxation, for_scf, before, record);
    }
    let mut for_scf = for_scf.to_vec();
    if done && earlier.is_some_and(|e| e.ended_by_itself) && !for_scf.contains(&"-NI") {
        for_scf.push("-NI");
    }
    if let Some((relaxation, earlier_record)) = relaxation {
        let finished = geometries_in(earlier_record, None);
        return Ok(relax(case, relaxation, finished, &for_scf, before, None, record)?.0);
    }
    Ok(cycle(case, &for_scf, before, (None, None), record)?.0)
}

/// The cycle, with its events in the record: the end, and the number of iterations it ran. `before` iterations
/// were recorded earlier and are counted on; `of` are the number of the volume of a series and the number of
/// the geometry of an optimization of positions.
fn cycle(
    case: &str,
    for_scf: &[&str],
    before: u32,
    of: (Option<usize>, Option<usize>),
    record: &mut Record,
) -> Result<(End, u32)> {
    labelled(case, for_scf, before, (of.0, of.1, None), record)
}

/// The cycle, its iterations marked with the volume, the geometry and the displacement they belong to.
fn labelled(
    case: &str,
    for_scf: &[&str],
    before: u32,
    of: (Option<usize>, Option<usize>, Option<usize>),
    record: &mut Record,
) -> Result<(End, u32)> {
    counted(case, for_scf, (before, None), of, record)
}

/// As [`labelled`]; with a counter the iterations are numbered by it and not from `before`, for cycles that
/// run at the same time and whose iterations follow each other in the record as they end.
fn counted(
    case: &str,
    for_scf: &[&str],
    (before, counter): (u32, Option<&AtomicU32>),
    of: (Option<usize>, Option<usize>, Option<usize>),
    record: &mut Record,
) -> Result<(End, u32)> {
    // As run_lapw: the charge and the forces are tested only if -cc and -fc are given, the energy unless only
    // they are given.
    let charge_tested = for_scf.contains(&"-cc");
    let force_tested = for_scf.contains(&"-fc");
    let energy_tested = for_scf.contains(&"-ec") || !(charge_tested || force_tested);
    let mut ran = 0;
    let mut report = |event: &Event| match event {
        Event::Cycle { number, left } => {
            let number = counter.map_or(before + number, |c| c.load(Ordering::SeqCst) + 1);
            record.add(json!({ "event": "cycle", "number": number, "left": left }));
        }
        Event::Started(step, spin) => {
            record.add(of_spin(
                json!({ "event": "program", "name": step.name(), "state": "started" }),
                *spin,
            ));
        }
        Event::Finished(step, spin, time) => record.add(of_spin(
            json!({ "event": "program", "name": step.name(), "state": "finished", "seconds": time.as_secs_f64() }),
            *spin,
        )),
        Event::Iteration(i) => {
            ran = i.number;
            let number = counter.map_or(before + i.number, |c| c.fetch_add(1, Ordering::SeqCst) + 1);
            let mut event = json!({
                "event": "iteration", "number": number, "energy": i.energy, "distance": i.distance,
                "fermi_energy": last(case, ":FER"), "moment": moment(case),
                "energy_converged": energy_tested.then_some(i.energy_test.converged), "energy_change": i.energy_test.difference,
                "charge_converged": charge_tested.then_some(i.charge_test.converged),
                "seconds": i.times.iter().map(|(_, t)| t.as_secs_f64()).sum::<f64>(),
            });
            if let Some(volume) = of.0 {
                event["volume"] = json!(volume);
            }
            if let Some(geometry) = of.1 {
                event["geometry"] = json!(geometry);
            }
            if let Some(displacement) = of.2 {
                event["displacement"] = json!(displacement);
            }
            if !i.forces.is_empty() {
                // per inequivalent atom, in its local coordinates: |F| and the components, mRy/bohr
                let forces: Vec<Value> = i
                    .forces
                    .iter()
                    .map(|f| json!({ "atom": f.atom, "magnitude": f.local[0], "local": f.local[1..], "lattice": f.lattice }))
                    .collect();
                event["forces"] = json!(forces);
                event["total_forces"] = json!(i.forces.iter().all(|f| f.total));
                event["largest_force"] = json!(i.forces.iter().map(|f| f.local[0]).fold(0.0f64, f64::max));
            }
            if force_tested {
                event["force_converged"] = json!(i.force_test.as_ref().map(|t| t.converged));
            }
            record.add(event);
        }
    };
    let end = programs::scf_reporting(case, for_scf, &mut report)?.end;
    Ok((end, ran))
}

/// The geometries that the record of events names as finished, in their order; with `volume` those of that
/// volume of a series, and only if the volume itself is not finished.
fn geometries_in(record: &str, volume: Option<usize>) -> Vec<Geometry> {
    let events: Vec<Value> = record
        .lines()
        .filter_map(|line| serde_json::from_str::<Value>(line).ok())
        .collect();
    let of_volume = |e: &Value| match volume {
        Some(number) => e["volume"] == json!(number),
        None => e["volume"].is_null(),
    };
    if events
        .iter()
        .any(|e| volume.is_some() && e["event"] == "volume" && e["state"] == "finished" && e["number"] == json!(volume))
    {
        return Vec::new();
    }
    let triples = |v: &Value| -> Option<Vec<[f64; 3]>> {
        v.as_array()?
            .iter()
            .map(|row| {
                let row = row.as_array()?;
                Some([row.first()?.as_f64()?, row.get(1)?.as_f64()?, row.get(2)?.as_f64()?])
            })
            .collect()
    };
    events
        .iter()
        .filter(|e| e["event"] == "geometry" && e["state"] == "finished" && of_volume(e))
        .filter_map(|e| {
            Some(Geometry {
                positions: triples(&e["positions"])?,
                forces: triples(&e["forces"])?,
                energy: e["energy"].as_f64()?,
            })
        })
        .collect()
}

/// The optimization of the atomic positions of `-positions`: a cycle with total forces for every geometry
/// (`wienx scf -fc`), then the step of the method, until the largest force on a free atom is below the
/// threshold or the geometries are used up. From the second geometry on the density starts from the atoms
/// (`x dstart`, as `min_lapw -noex` of WIEN2k). The struct file the optimization starts from is kept as
/// `CASE_start.struct`, the record of every cycle in `CASE.scf_geometries`, a table in `CASE.outputmin`.
///
/// With `finished` (the geometries an earlier run recorded) the optimization goes on behind them; a geometry
/// that was cut off starts again from the atoms. Returns the end and the number of iterations that ran.
fn relax(
    case: &str,
    relaxation: &Relaxation,
    finished: Vec<Geometry>,
    for_scf: &[&str],
    before: u32,
    volume: Option<usize>,
    record: &mut Record,
) -> Result<(End, u32)> {
    let structure = format!("{case}.struct");
    let initial = positions::start(case, finished.is_empty())?;
    let parsed: wienx_crystal::Structure = initial
        .parse()
        .map_err(|e| Error::Invalid(format!("{case}_start.struct: {e}")))?;
    let frame = Frame::new(&parsed)?;
    let relaxation = &relaxation.resolved(&frame);
    if let Some(atom) = relaxation.fixed.iter().find(|a| **a >= frame.sets()) {
        return Err(Error::Invalid(format!(
            "-fix names atom {}, the structure has {} inequivalent atoms",
            atom + 1,
            frame.sets()
        )));
    }
    if relaxation.fixed.len() == frame.sets() {
        return Err(Error::Invalid(
            "-fix and -fixz hold every atom: nothing is left to optimize".into(),
        ));
    }
    let mut history = finished;
    if history
        .iter()
        .any(|g| g.positions.len() != frame.sets() || g.forces.len() != frame.sets())
    {
        return Err(Error::Invalid(
            "the geometries of the earlier run do not belong to this structure".into(),
        ));
    }
    let filled = |ending: &str| std::fs::metadata(format!("{case}.{ending}")).is_ok_and(|m| m.len() > 0);
    let spin_polarized = filled("clmup") && filled("clmdn");
    // the cycle of a geometry ends with total forces
    let limit = relaxation.cycle_limit();
    let mut for_scf = for_scf.to_vec();
    if !for_scf.contains(&"-fc") {
        if !for_scf.contains(&"-ec") && !for_scf.contains(&"-cc") {
            for_scf.extend(["-ec", "0.0001"]);
        }
        for_scf.extend(["-fc", &limit]);
    }
    let label = |mut event: Value| {
        if let Some(volume) = volume {
            event["volume"] = json!(volume);
        }
        event
    };
    let summary = |history: &[Geometry], converged: bool| {
        let (first, last) = (&history[0], &history[history.len() - 1]);
        let force = positions::largest_force(&frame.driving(&last.forces, &relaxation.fixed), &relaxation.fixed);
        let [net, net_size, net_large] = frame.net_force_fields(&last.forces, relaxation);
        json!({ "event": "relaxation", "converged": converged, "geometries": history.len(), "method": relaxation.method.name(),
            "threshold": relaxation.threshold, "threshold_ev_angstrom": relaxation.threshold * positions::EV_ANGSTROM_PER_MRY_BOHR,
            "largest_force": force, "largest_force_ev_angstrom": force * positions::EV_ANGSTROM_PER_MRY_BOHR,
            "energy": last.energy, "energy_change": last.energy - first.energy,
            "fixed": relaxation.fixed.iter().map(|a| a + 1).collect::<Vec<_>>(),
            "net_force": net, "net_force_size": net_size, "net_force_large": net_large,
            "positions": frame.all_positions(&last.positions) })
    };
    // judged by the forces that are followed: less their mean over all atoms if no atom is held
    let below = |g: &Geometry| {
        positions::largest_force(&frame.driving(&g.forces, &relaxation.fixed), &relaxation.fixed) < relaxation.threshold
    };
    let (mut iterations, mut ran_here) = (before, 0);
    loop {
        // an earlier run may have ended at the goal, or with its geometries used up
        if let Some(last) = history.last() {
            if below(last) || history.len() >= relaxation.steps {
                let converged = below(last);
                record.add(label(summary(&history, converged)));
                programs::replace(
                    &format!("{case}.outputmin"),
                    positions::report(relaxation, &frame, &history, converged).as_bytes(),
                )?;
                return Ok((
                    if converged {
                        End::Converged
                    } else {
                        End::ForceNotConverged
                    },
                    ran_here,
                ));
            }
        }
        let number = history.len() + 1;
        let (first, moved_by) = if history.is_empty() {
            (frame.first_positions(), 0.0)
        } else {
            // the step of the method, shortened as long as spheres would overlap
            let mut scale = 1.0;
            loop {
                let (first, farthest) = frame.next(relaxation, &history, scale)?;
                let text = positions::moved(&initial, &frame.all_positions(&first))?;
                programs::replace(&structure, &volume::bytewise(&text))?;
                let touching = programs::overlaps(&structure)?;
                let Some((i, j, d)) = touching.first() else {
                    break (first, farthest);
                };
                scale /= 2.0;
                if scale < 1.0 / 64.0 {
                    return Err(Error::Invalid(format!(
                        "geometry {number}: the spheres of atoms {} and {} would overlap (distance {d:.5} bohr) even \
                         with a step of a few thousandths of a bohr: the optimization needs smaller spheres from \
                         the start (initialisation with -red)",
                        i + 1,
                        j + 1
                    )));
                }
            }
        };
        record.add(label(
            json!({ "event": "geometry", "state": "started", "number": number, "of": relaxation.steps,
                "displacement": moved_by }),
        ));
        if !history.is_empty() {
            // the starting density of the new positions; the record of the cycle before is kept in one file
            programs::dstart(case, &[])?;
            if spin_polarized {
                for spin in ["-up", "-dn"] {
                    programs::dstart(case, &[spin])?;
                }
            }
            if let Ok(text) = std::fs::read(format!("{case}.scf")) {
                let mut kept = wienx_core::files::append(format!("{case}.scf_geometries"))?;
                kept.write_all(&text)?;
            }
            let _ = std::fs::remove_file(format!("{case}.scf"));
            for_scf.retain(|o| *o != "-NI");
        }
        let (end, ran) = cycle(case, &for_scf, iterations, (volume, Some(number)), record)?;
        iterations += ran;
        ran_here += ran;
        if end != End::Converged {
            return Ok((end, ran_here));
        }
        let printed =
            wienx_scf::convergence::printed_forces(&wienx_core::files::read_to_string(format!("{case}.scfm"))?);
        let local: Vec<[f64; 3]> = (1..=frame.sets())
            .filter_map(|atom| printed.iter().find(|f| f.atom == atom && f.total))
            .map(|f| [f.local[1], f.local[2], f.local[3]])
            .collect();
        if local.len() != frame.sets() {
            return Err(Error::Invalid(format!(
                "geometry {number}: the cycle ended without a total force for every atom (see {case}.scfm)"
            )));
        }
        let energy = last(case, ":ENE")
            .and_then(|w| w.parse::<f64>().ok())
            .ok_or_else(|| Error::Invalid(format!("{case}.scf has no :ENE line with a number after the cycle")))?;
        let geometry = Geometry {
            positions: first,
            forces: frame.global(&local),
            energy,
        };
        let force = positions::largest_force(&frame.driving(&geometry.forces, &relaxation.fixed), &relaxation.fixed);
        let [net, net_size, net_large] = frame.net_force_fields(&geometry.forces, relaxation);
        record.add(label(
            json!({ "event": "geometry", "state": "finished", "number": number, "of": relaxation.steps,
                "energy": energy, "energy_text": last(case, ":ENE"), "displacement": moved_by,
                "positions": geometry.positions, "forces": geometry.forces,
                "largest_force": force, "largest_force_ev_angstrom": force * positions::EV_ANGSTROM_PER_MRY_BOHR,
                "net_force": net, "net_force_size": net_size, "net_force_large": net_large,
                "converged": force < relaxation.threshold }),
        ));
        history.push(geometry);
        programs::replace(
            &format!("{case}.outputmin"),
            positions::report(relaxation, &frame, &history, below(&history[history.len() - 1])).as_bytes(),
        )?;
    }
}

/// Makes `case` the displaced cell `displaced` of a phonon calculation, initialised: its struct file is kept as
/// `name.struct`, what belongs to the cell before is removed, and the inputs of the orbital potential are
/// written for its atoms.
#[allow(clippy::too_many_arguments)]
fn start_cell(
    case: &str,
    name: &str,
    displaced: &wienx_crystal::Structure,
    started: Value,
    options: &[&str],
    hubbard: Option<&Hubbard>,
    distance: f64,
    record: &mut Record,
) -> Result<()> {
    let number = started["number"].clone();
    programs::replace(&format!("{name}.struct"), displaced.to_struct_file()?.as_bytes())?;
    if let Some((i, j, d)) = programs::overlaps(&format!("{name}.struct"))?.first() {
        return Err(Error::Invalid(format!(
            "displacement {number}: the spheres of atoms {} and {} overlap (distance {d:.5} bohr): the atoms are \
             moved by {distance} angstrom, so the spheres must leave that room (initialisation with -red, such as \
             -red 3)",
            i + 1,
            j + 1,
        )));
    }
    record.add(started);
    wienx_core::files::copy(format!("{name}.struct"), format!("{case}.struct"))?;
    // what belongs to the cell before: the record of its cycle, the history of the mixer, and the free
    // atoms, which the initialisation keeps when it finds them
    for ending in [
        "scf",
        "broyd1",
        "broyd2",
        "scf_geometries",
        "inst",
        "struct_nn",
        "struct_st",
        // and its density matrices and orbital potentials: the inequivalent atoms are other ones
        "dmatup",
        "dmatdn",
        "dmatup_old",
        "dmatdn_old",
        "vorbup",
        "vorbdn",
        "inorb",
        "indm",
        "indmc",
    ] {
        let _ = std::fs::remove_file(format!("{case}.{ending}"));
    }
    if !init::init(case, options)? {
        return Err(Error::Invalid(format!(
            "displacement {number}: the initialisation of the displaced cell did not finish"
        )));
    }
    if let Some(hubbard) = hubbard {
        // the shells of the elements named, on the inequivalent atoms of this cell; kept beside its struct file
        let mut told = hubbard.prepare(case)?;
        told["displacement"] = number;
        record.add(told);
        for ending in ["inorb", "indm"] {
            wienx_core::files::copy(format!("{case}.{ending}"), format!("{name}.{ending}"))?;
        }
    }
    Ok(())
}

/// What the Born effective charges are made from: the displaced unit cells that Phonopy names, with the
/// symmetry that carries a tensor from an independent atom to its images.
struct BornCells {
    /// The answer of Phonopy: `displacements`, `images`, `lattice`.
    asked: Value,
}

impl BornCells {
    fn cells(&self) -> &[Value] {
        self.asked["displacements"].as_array().map_or(&[], Vec::as_slice)
    }
}

/// The displaced unit cells of the Born effective charges (`-born`) and of the Raman activities (`-raman`),
/// numbered after the `first` displaced supercells of the phonons: each is initialised and converged like
/// those; for the Raman activities its dielectric tensor of the electrons is calculated, for the charges the
/// states of a regular mesh over the whole zone give its Berry phases. Returns how the last cycle ended and, if
/// all are there, what was found in every cell in the order of Phonopy: `phases` (as `Polarization::kept`) and
/// `dielectric` (as `optics::static_dielectric`), null where it was not asked for.
#[allow(clippy::too_many_arguments)]
fn born_cells(
    case: &str,
    settings: &Phonons,
    (born, raman): (Option<&phonons::Born>, Option<&phonons::Raman>),
    unit: &Unit,
    wanted: &BornCells,
    (for_init, hubbard): (&[&str], Option<&Hubbard>),
    for_scf: &[&str],
    (first, all_cells): (usize, usize),
    iterations: &mut u32,
    earlier: &str,
    record: &mut Record,
) -> Result<(End, Vec<Value>)> {
    let garbled = || Error::Invalid("the answer of Phonopy to the cells of the Born charges cannot be read".into());
    let atoms = unit.atoms.len();
    let own: Vec<usize> = (0..atoms).collect();
    let finished = phonons::born_finished_in(earlier);
    let options = phonons::supercell_options(for_init, [1, 1, 1], unit.centring());
    let options: Vec<&str> = options.iter().map(String::as_str).collect();
    // the cycle of these cells needs no forces, and a density that is converged
    let mut for_cycle: Vec<&str> = Vec::new();
    let mut words = for_scf.iter();
    while let Some(word) = words.next() {
        if *word == "-fc" {
            words.next();
        } else {
            for_cycle.push(word);
        }
    }
    if !for_cycle.contains(&"-cc") {
        for_cycle.extend(["-cc", "0.0001"]);
    }
    let kind = if born.is_some() { "born" } else { "raman" };
    // finished before, with everything that is asked for now
    let complete = |found: &Value| {
        (born.is_none() || found["phases"].is_object()) && (raman.is_none() || found["dielectric"]["tensor"].is_array())
    };
    let mut phases: Vec<Option<Value>> = (0..wanted.cells().len())
        .map(|index| {
            finished
                .iter()
                .rfind(|f| f.0 == first + index + 1 && complete(&f.1))
                .map(|done| done.1.clone())
        })
        .collect();
    // one cell: its cycle and what is made from it, on the files of `inside` (the case, or the same name in a
    // directory of its own)
    let one = |number: usize,
               inside: &str,
               numbering: Numbering<'_>,
               estimate: Option<usize>,
               record: &mut Record|
     -> Result<(End, u32, Option<Value>)> {
        let cell = &wanted.cells()[number - first - 1];
        let positions: Vec<[f64; 3]> = serde_json::from_value(cell["positions"].clone()).map_err(|_| garbled())?;
        let equivalent: Vec<usize> = serde_json::from_value(cell["equivalent"].clone()).map_err(|_| garbled())?;
        if positions.len() != atoms {
            return Err(garbled());
        }
        let displaced = unit.displaced([1, 1, 1], &own, &positions, &equivalent, number)?;
        let name = format!("{case}_displacement_{number:03}");
        let started = json!({ "event": "displacement", "state": "started", "number": number, "of": all_cells,
            "kind": kind, "atom": cell["atom"].as_u64().map(|a| a + 1), "vector_angstrom": cell["vector"],
            "inequivalent_atoms": displaced.sites.len(), "atoms": atoms,
            "space_group": cell["space_group"], "operations": cell["operations"] });
        start_cell(
            inside,
            &name,
            &displaced,
            started,
            &options,
            hubbard,
            settings.distance,
            record,
        )?;
        if let Some(together) = estimate {
            estimate_of_cells(inside, together, record);
        }
        let (end, ran) = counted(inside, &for_cycle, numbering, (None, None, Some(number)), record)?;
        if end != End::Converged {
            return Ok((end, ran, None));
        }
        wienx_core::files::copy(format!("{inside}.scf"), format!("{name}.scf"))?;
        let energy = last(inside, ":ENE");
        // the dielectric tensor of the electrons of this cell, in the axes of the vectors given to Phonopy
        let dielectric = match raman {
            Some(raman) => {
                record.add(json!({ "event": "stage", "stage": "dielectric", "displacement": number }));
                crate::optics::static_dielectric(
                    inside,
                    &raman.asked,
                    raman.finer,
                    hubbard.is_some(),
                    Some(&unit.vectors),
                )
                .map_err(|e| {
                    Error::Invalid(format!(
                        "displacement {number}: the dielectric tensor of the electrons: {e}"
                    ))
                })?
            }
            None => Value::Null,
        };
        let (kept, total) = match born {
            Some(born) => {
                // the states of the whole zone on a regular mesh, in the potential of the cycle
                record.add(json!({ "event": "stage", "stage": "berry", "displacement": number }));
                let divisions = born.mesh.map(|n| n.to_string());
                let mut for_mesh = vec!["-fbz", "-div"];
                for_mesh.extend(divisions.iter().map(String::as_str));
                programs::kgen(inside, &for_mesh)?;
                let filled =
                    |extension: &str| std::fs::metadata(format!("{inside}.{extension}")).is_ok_and(|m| m.len() > 0);
                let complex = filled("in1c");
                let spins: &[&str] = if filled("clmup") && filled("clmdn") {
                    &["up", "dn"]
                } else {
                    &[""]
                };
                for spin in spins {
                    let mut for_states: Vec<String> = Vec::new();
                    if complex {
                        for_states.push("-c".into());
                    }
                    if !spin.is_empty() {
                        for_states.push(format!("-{spin}"));
                    }
                    if hubbard.is_some() {
                        for_states.push("-orb".into());
                    }
                    programs::lapw1(inside, &for_states.iter().map(String::as_str).collect::<Vec<_>>())?;
                }
                let found =
                    polarization::compute(inside, complex, spins, born.mesh, polarization::Expansion::default())
                        .map_err(|e| Error::Invalid(format!("displacement {number}: {e}")))?;
                // the phases are along the reciprocal vectors of the cell of the cycle: it has to be the cell of Phonopy
                let products = unit.products();
                let same = (0..3).all(|i| {
                    (0..3).all(|j| {
                        let ours: f64 = (0..3)
                            .map(|k| found.cell.vectors[i][k] * found.cell.vectors[j][k])
                            .sum();
                        (ours - products[i][j]).abs() < 1e-6 * products[i][i].max(products[j][j])
                    })
                });
                if !same {
                    return Err(Error::Invalid(format!(
                    "displacement {number}: the primitive vectors of the displaced cell are not the vectors that the \
                     positions of the unit cell refer to; the Born effective charges are not available for this lattice"
                )));
                }
                let kept = found.kept();
                (kept, json!(found.total()))
            }
            None => (Value::Null, Value::Null),
        };
        record.add(
            json!({ "event": "displacement", "state": "finished", "number": number, "of": all_cells, "kind": kind,
            "energy": energy, "occupied_bands": kept["bands"], "phase": total,
            "largest_spread": kept["spread"], "phases": kept, "dielectric": dielectric }),
        );
        let kept = json!({ "phases": kept, "dielectric": dielectric });
        Ok((End::Converged, ran, Some(kept)))
    };
    let pending: Vec<usize> = (0..phases.len())
        .filter(|index| phases[*index].is_none())
        .map(|index| first + index + 1)
        .collect();
    let workers = settings.at_once.min(pending.len());
    if workers > 1 {
        let (end, found) = cells_at_once(
            case,
            pending,
            workers,
            iterations,
            record,
            |number, inside, numbering, estimate, record| {
                let (end, _, kept) = one(number, inside, numbering, estimate, record)?;
                Ok((end, kept))
            },
        )?;
        for (number, kept) in found {
            phases[number - first - 1] = Some(kept);
        }
        if end != End::Converged {
            return Ok((end, phases.into_iter().flatten().collect()));
        }
    } else {
        for number in pending {
            let (end, ran, kept) = one(number, case, (*iterations, None), None, record)?;
            *iterations += ran;
            match kept {
                Some(kept) if end == End::Converged => phases[number - first - 1] = Some(kept),
                _ => return Ok((end, phases.into_iter().flatten().collect())),
            }
        }
    }
    let phases: Vec<Value> = phases.into_iter().flatten().collect();
    Ok((End::Converged, phases))
}

/// The unit cell without a displacement, numbered last (`-epsilon calculated`): it is initialised and converged
/// like the cells of the Born charges, then `optics::static_dielectric` gives the dielectric tensor of the
/// electrons in the axes of the vectors given to Phonopy. Returns how the cycle ended and the tensor with what
/// it was made from, if it is there.
#[allow(clippy::too_many_arguments)]
fn dielectric_cell(
    case: &str,
    settings: &Phonons,
    asked: &crate::optics::Asked,
    unit: &Unit,
    (for_init, hubbard): (&[&str], Option<&Hubbard>),
    for_scf: &[&str],
    number: usize,
    iterations: &mut u32,
    earlier: &str,
    record: &mut Record,
) -> Result<(End, Option<Value>)> {
    if let Some(done) = phonons::dielectric_finished_in(earlier) {
        return Ok((End::Converged, Some(done)));
    }
    let options = phonons::supercell_options(for_init, [1, 1, 1], unit.centring());
    let options: Vec<&str> = options.iter().map(String::as_str).collect();
    // no forces, and a density that is converged
    let mut for_cycle: Vec<&str> = Vec::new();
    let mut words = for_scf.iter();
    while let Some(word) = words.next() {
        if *word == "-fc" {
            words.next();
        } else {
            for_cycle.push(word);
        }
    }
    if !for_cycle.contains(&"-cc") {
        for_cycle.extend(["-cc", "0.0001"]);
    }
    let name = format!("{case}_displacement_{number:03}");
    let atoms = unit.atoms.len();
    let started = json!({ "event": "displacement", "state": "started", "number": number, "of": number,
        "kind": "dielectric", "inequivalent_atoms": unit.structure.sites.len(), "atoms": atoms,
        "kpoints": asked.kpoints, "above_fermi_ry": asked.above });
    start_cell(
        case,
        &name,
        &unit.structure,
        started,
        &options,
        hubbard,
        settings.distance,
        record,
    )?;
    let (end, ran) = labelled(case, &for_cycle, *iterations, (None, None, Some(number)), record)?;
    *iterations += ran;
    if end != End::Converged {
        return Ok((end, None));
    }
    wienx_core::files::copy(format!("{case}.scf"), format!("{name}.scf"))?;
    record.add(json!({ "event": "stage", "stage": "dielectric", "displacement": number }));
    let found = crate::optics::static_dielectric(case, asked, None, hubbard.is_some(), Some(&unit.vectors))
        .map_err(|e| Error::Invalid(format!("the dielectric tensor of the electrons: {e}")))?;
    record.add(
        json!({ "event": "displacement", "state": "finished", "number": number, "of": number, "kind": "dielectric",
        "energy": last(case, ":ENE"), "dielectric": found }),
    );
    Ok((End::Converged, Some(found)))
}

/// The Born effective charges of all atoms of the unit cell from the phases of the displaced cells: for every
/// atom moved, the changes of the polarization between its cells forth and back give its tensor with the
/// operations of its site; the tensors of the other atoms follow by symmetry. With them the sum over the
/// atoms, which the acoustic sum rule wants to be zero.
fn born_charges(unit: &Unit, wanted: &BornCells, born: &phonons::Born, phases: &[Value]) -> Result<Value> {
    type M3 = [[f64; 3]; 3];
    let garbled = || Error::Invalid("the answer of Phonopy to the cells of the Born charges cannot be read".into());
    let cells = wanted.cells();
    let lattice: M3 = serde_json::from_value(wanted.asked["lattice"].clone()).map_err(|_| garbled())?;
    let moved: Vec<(usize, [f64; 3])> = cells
        .iter()
        .map(|c| {
            Some((
                usize::try_from(c["atom"].as_u64()?).ok()?,
                serde_json::from_value(c["vector"].clone()).ok()?,
            ))
        })
        .collect::<Option<_>>()
        .ok_or_else(garbled)?;
    let tpi = 2.0 * std::f64::consts::PI;
    let mut independent: Vec<(usize, M3)> = Vec::new();
    let mut largest_change = 0.0f64;
    for (index, (atom, _)) in moved.iter().enumerate() {
        if independent.iter().any(|i| i.0 == *atom) {
            continue;
        }
        let mut measured = Vec::new();
        for (forth, (_, u)) in moved.iter().enumerate().filter(|m| m.1 .0 == *atom) {
            // its partner moves the atom back
            let Some(back) = moved
                .iter()
                .position(|(a, v)| a == atom && (0..3).all(|d| (v[d] + u[d]).abs() < 1e-9))
            else {
                return Err(Error::Invalid(
                    "a displacement for the Born charges has no partner in the opposite direction".into(),
                ));
            };
            if back < forth {
                continue;
            }
            let change = polarization::change(&phases[forth]["phases"], &phases[back]["phases"])?;
            largest_change = change.iter().fold(largest_change, |l, c| l.max(c.abs()));
            // the change of the dipole of the cell over e, angstrom: phases over 2π times the vectors of the cell
            let dipole: [f64; 3] = std::array::from_fn(|k| (0..3).map(|i| change[i] / tpi * lattice[i][k]).sum());
            measured.push((u.map(|x| 2.0 * x), dipole));
        }
        let rotations: Vec<M3> =
            serde_json::from_value(cells[index]["site_rotations"].clone()).map_err(|_| garbled())?;
        independent.push((
            *atom,
            wienx_electronic_structure::berry::effective_charge(&measured, &rotations)?,
        ));
    }
    let images = wanted.asked["images"].as_array().ok_or_else(garbled)?;
    let mut charges: Vec<M3> = Vec::with_capacity(images.len());
    for image in images {
        let of = usize::try_from(image["of"].as_u64().ok_or_else(garbled)?).map_err(|_| garbled())?;
        let r: M3 = serde_json::from_value(image["rotation"].clone()).map_err(|_| garbled())?;
        let z = independent.iter().find(|i| i.0 == of).ok_or_else(garbled)?.1;
        charges.push(std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                (0..3)
                    .flat_map(|k| (0..3).map(move |l| (k, l)))
                    .map(|(k, l)| r[i][k] * z[k][l] * r[j][l])
                    .sum()
            })
        }));
    }
    if charges.len() != unit.atoms.len() {
        return Err(garbled());
    }
    let count = charges.len() as f64;
    let mean: M3 =
        std::array::from_fn(|i| std::array::from_fn(|j| charges.iter().map(|z| z[i][j]).sum::<f64>() / count));
    let largest_mean = mean.iter().flatten().fold(0.0f64, |l, x| l.max(x.abs()));
    Ok(json!({
        "mesh": born.mesh,
        "cells": cells.len(),
        "atoms": charges.iter().zip(&unit.atoms).enumerate().map(|(n, (z, atom))| json!({
            "atom": n + 1, "name": unit.structure.sites[atom.0].name.trim(), "inequivalent_atom": atom.0 + 1,
            "position": atom.1, "charge": z })).collect::<Vec<_>>(),
        "independent_atoms": independent.iter().map(|i| i.0 + 1).collect::<Vec<_>>(),
        // the mean over the atoms of what should add up to zero, and its largest element
        "sum_rule": { "mean": mean, "largest": largest_mean },
        "largest_phase_change": largest_change,
        "axes": "Cartesian, those of the vectors given to Phonopy",
    }))
}

/// The derivatives of the polarizability of the cell with respect to the positions of all atoms of the unit cell,
/// `dα_ab/du_c` with `α = Ω (ε − 1)/4π`, from the dielectric tensors of the displaced cells: for every atom
/// moved, the changes of the tensor between its cells forth and back give the derivative with the operations of
/// its site; those of the other atoms follow by symmetry. With them the mean over the atoms, which the
/// invariance against a translation wants to be zero.
fn raman_derivatives(unit: &Unit, wanted: &BornCells, raman: &phonons::Raman, found: &[Value]) -> Result<Value> {
    type M3 = [[f64; 3]; 3];
    let garbled = || Error::Invalid("the answer of Phonopy to the displaced unit cells cannot be read".into());
    let unreadable = || Error::Invalid("the dielectric tensor of a displaced cell cannot be read".into());
    let cells = wanted.cells();
    let lattice: M3 = serde_json::from_value(wanted.asked["lattice"].clone()).map_err(|_| garbled())?;
    let volume = (lattice[0][0] * (lattice[1][1] * lattice[2][2] - lattice[1][2] * lattice[2][1])
        - lattice[0][1] * (lattice[1][0] * lattice[2][2] - lattice[1][2] * lattice[2][0])
        + lattice[0][2] * (lattice[1][0] * lattice[2][1] - lattice[1][1] * lattice[2][0]))
        .abs();
    let moved: Vec<(usize, [f64; 3])> = cells
        .iter()
        .map(|c| {
            Some((
                usize::try_from(c["atom"].as_u64()?).ok()?,
                serde_json::from_value(c["vector"].clone()).ok()?,
            ))
        })
        .collect::<Option<_>>()
        .ok_or_else(garbled)?;
    let tensors: Vec<M3> = found
        .iter()
        .map(|f| serde_json::from_value(f["dielectric"]["tensor"].clone()).map_err(|_| unreadable()))
        .collect::<Result<_>>()?;
    if tensors.len() != moved.len() {
        return Err(unreadable());
    }
    let to_polarizability = volume / (4.0 * std::f64::consts::PI);
    let mut independent: Vec<(usize, [M3; 3])> = Vec::new();
    let mut largest_change = 0.0f64;
    for (index, (atom, _)) in moved.iter().enumerate() {
        if independent.iter().any(|i| i.0 == *atom) {
            continue;
        }
        let mut measured = Vec::new();
        for (forth, (_, u)) in moved.iter().enumerate().filter(|m| m.1 .0 == *atom) {
            let Some(back) = moved
                .iter()
                .position(|(a, v)| a == atom && (0..3).all(|d| (v[d] + u[d]).abs() < 1e-9))
            else {
                return Err(Error::Invalid(
                    "a displacement for the Raman activities has no partner in the opposite direction".into(),
                ));
            };
            if back < forth {
                continue;
            }
            let change: M3 =
                std::array::from_fn(|a| std::array::from_fn(|b| tensors[forth][a][b] - tensors[back][a][b]));
            largest_change = change.iter().flatten().fold(largest_change, |l, c| l.max(c.abs()));
            measured.push((u.map(|x| 2.0 * x), change));
        }
        let rotations: Vec<M3> =
            serde_json::from_value(cells[index]["site_rotations"].clone()).map_err(|_| garbled())?;
        let derivative = wienx_electronic_structure::dielectric::derivative_by_position(&measured, &rotations)?;
        independent.push((
            *atom,
            derivative.map(|m| m.map(|row| row.map(|x| x * to_polarizability))),
        ));
    }
    let images = wanted.asked["images"].as_array().ok_or_else(garbled)?;
    let mut all: Vec<[M3; 3]> = Vec::with_capacity(images.len());
    for image in images {
        let of = usize::try_from(image["of"].as_u64().ok_or_else(garbled)?).map_err(|_| garbled())?;
        let r: M3 = serde_json::from_value(image["rotation"].clone()).map_err(|_| garbled())?;
        let t = independent.iter().find(|i| i.0 == of).ok_or_else(garbled)?.1;
        let mut turned = [[[0.0; 3]; 3]; 3];
        for (i, j, k) in (0..27).map(|n| (n / 9, n / 3 % 3, n % 3)) {
            for (a, b, c) in (0..27).map(|n| (n / 9, n / 3 % 3, n % 3)) {
                turned[i][j][k] += r[i][a] * r[j][b] * r[k][c] * t[a][b][c];
            }
        }
        all.push(turned);
    }
    if all.len() != unit.atoms.len() {
        return Err(garbled());
    }
    let count = all.len() as f64;
    let mean: [M3; 3] = std::array::from_fn(|i| {
        std::array::from_fn(|j| std::array::from_fn(|k| all.iter().map(|t| t[i][j][k]).sum::<f64>() / count))
    });
    let largest_mean = mean.iter().flatten().flatten().fold(0.0f64, |l, x| l.max(x.abs()));
    let largest = all
        .iter()
        .flatten()
        .flatten()
        .flatten()
        .fold(0.0f64, |l, x| l.max(x.abs()));
    let gaps: Vec<f64> = found
        .iter()
        .filter_map(|f| f["dielectric"]["gap_ry"].as_f64())
        .collect();
    Ok(json!({
        "kpoints": raman.asked.kpoints, "above_fermi_ry": raman.asked.above, "finer": raman.finer,
        "transitions_mesh": found.first().map_or(Value::Null, |f| f["dielectric"]["transitions_mesh"].clone()),
        "cells": cells.len(),
        "volume_angstrom3": volume,
        // [a][b][c]: the polarizability component ab for a displacement along c
        "atoms": all.iter().zip(&unit.atoms).enumerate().map(|(n, (t, atom))| json!({
            "atom": n + 1, "name": unit.structure.sites[atom.0].name.trim(), "inequivalent_atom": atom.0 + 1,
            "position": atom.1, "derivative": t })).collect::<Vec<_>>(),
        "independent_atoms": independent.iter().map(|i| i.0 + 1).collect::<Vec<_>>(),
        "sum_rule": { "mean": mean, "largest": largest_mean, "largest_derivative": largest },
        "largest_change_of_dielectric": largest_change,
        "smallest_gap_ry": gaps.iter().copied().fold(f64::INFINITY, f64::min),
        "units": "angstrom^2",
        "axes": "Cartesian, those of the vectors given to Phonopy",
        "approximation": "the dielectric tensor of the electrons at zero frequency, independent particles in the \
                          bands of the functional (no local fields, no excitons), differentiated by finite \
                          displacements: Raman scattering far from resonance",
    }))
}

/// How the iterations of a cycle are numbered: from a number before them, or by a counter that cycles running
/// at the same time share.
type Numbering<'a> = (u32, Option<&'a AtomicU32>);

/// The forces on all atoms of a supercell, eV/Å, in the order of Phonopy.
type Forces = Vec<[f64; 3]>;

/// What every displaced supercell of a phonon calculation is calculated with.
struct CellJob<'a> {
    unit: &'a Unit,
    settings: &'a Phonons,
    /// The atom of the unit cell that every atom of the supercell is an image of.
    unit_atom: &'a [usize],
    /// All displaced cells of the calculation, with those of the Born charges and the dielectric tensor.
    all_cells: usize,
    /// The options of the initialisation of a supercell.
    options: &'a [&'a str],
    hubbard: Option<&'a Hubbard>,
    for_scf: &'a [&'a str],
}

impl CellJob<'_> {
    /// One displaced supercell: its struct file, its initialisation and its cycle, in the files of `case`
    /// (the case itself, or the same name in a directory of its own); what is kept of it (its struct file,
    /// its scf file) stands beside `home`, the case of the calculation. Returns how the cycle ended, its
    /// iterations and, if it converged, the forces on all atoms of the supercell in eV/Å and the order of
    /// Phonopy. `estimate`: record what the cycles will hold, times this many cells at the same time.
    fn run(
        &self,
        home: &str,
        case: &str,
        (number, cell): (usize, &Value),
        numbering: Numbering<'_>,
        estimate: Option<usize>,
        record: &mut Record,
    ) -> Result<(End, u32, Option<Forces>)> {
        let garbled = || Error::Invalid("the answer of Phonopy to the displacements cannot be read".into());
        let (unit, settings) = (self.unit, self.settings);
        let atoms = self.unit_atom.len();
        let positions: Vec<[f64; 3]> = serde_json::from_value(cell["positions"].clone()).map_err(|_| garbled())?;
        let equivalent: Vec<usize> = serde_json::from_value(cell["equivalent"].clone()).map_err(|_| garbled())?;
        let displaced = unit.displaced(settings.supercell, self.unit_atom, &positions, &equivalent, number)?;
        let name = format!("{home}_displacement_{number:03}");
        let started = json!({ "event": "displacement", "state": "started", "number": number, "of": self.all_cells,
            "atom": cell["atom"].as_u64().map(|a| a + 1), "vector_angstrom": cell["vector"],
            "inequivalent_atoms": displaced.sites.len(), "atoms": atoms,
            "space_group": cell["space_group"], "operations": cell["operations"] });
        start_cell(
            case,
            &name,
            &displaced,
            started,
            self.options,
            self.hubbard,
            settings.distance,
            record,
        )?;
        if let Some(together) = estimate {
            estimate_of_cells(case, together, record);
        }
        let (end, ran) = counted(case, self.for_scf, numbering, (None, None, Some(number)), record)?;
        if end != End::Converged {
            return Ok((end, ran, None));
        }
        let structure = format!("{case}.struct");
        let calculated: wienx_crystal::Structure = wienx_core::files::read_to_string(&structure)?
            .parse()
            .map_err(|e| Error::Invalid(format!("{structure}: {e}")))?;
        let printed =
            wienx_scf::convergence::printed_forces(&wienx_core::files::read_to_string(format!("{case}.scfm"))?);
        let local: Vec<[f64; 3]> = (1..=calculated.sites.len())
            .filter_map(|atom| printed.iter().find(|f| f.atom == atom && f.total))
            .map(|f| [f.local[1], f.local[2], f.local[3]])
            .collect();
        if local.len() != calculated.sites.len() {
            return Err(Error::Invalid(format!(
                "displacement {number}: the cycle ended without a total force for every atom (see {case}.scfm)"
            )));
        }
        let forces = unit.forces(settings.supercell, &calculated, &local, &positions)?;
        let size = |f: &[f64; 3]| (f[0] * f[0] + f[1] * f[1] + f[2] * f[2]).sqrt();
        let mean: [f64; 3] = std::array::from_fn(|d| forces.iter().map(|f| f[d]).sum::<f64>() / atoms as f64);
        wienx_core::files::copy(format!("{case}.scf"), format!("{name}.scf"))?;
        record.add(
            json!({ "event": "displacement", "state": "finished", "number": number, "of": self.all_cells,
            "energy": last(case, ":ENE"), "forces": forces,
            "largest_force_ev_angstrom": forces.iter().map(size).fold(0.0f64, f64::max),
            "drift_ev_angstrom": size(&mean) }),
        );
        Ok((End::Converged, ran, Some(forces)))
    }
}

/// Counts a worker until it ends, however it ends.
struct Alive<'a>(&'a AtomicUsize);

impl Drop for Alive<'_> {
    fn drop(&mut self) {
        self.0.fetch_sub(1, Ordering::SeqCst);
    }
}

/// Records what the cycles of `together` cells like the one of `case` hold at the same time, for the memory
/// check of the job manager.
fn estimate_of_cells(case: &str, together: usize, record: &mut Record) {
    if let Ok(e) = crate::estimate::memory(case) {
        record.add(json!({ "event": "estimate", "memory_bytes": e.bytes * together as u64, "largest": e.programs.iter().max_by_key(|p| p.1).map(|p| p.0),
            "mesh": e.mesh, "matrix_size": e.matrix, "complex": e.complex, "k_points": e.k_points, "eigenvalues_assumed": e.eigenvalues,
            "k_points_at_once": e.together, "spin_polarized": e.spin_polarized, "cells_at_once": together }));
    }
}

/// The displaced cells with the numbers `pending`, each calculated by `run` (number, case to work on,
/// numbering of its iterations, whether to record the memory estimate, record), `workers` of them at the same time: each in a directory
/// `displacement_NNN` next to the case, with the name of the case, so that no file is shared; the threads of
/// the process are divided among them. The directory of a cell that converged is removed (its struct and scf
/// file are kept beside the case, as for cells calculated one after the other); that of a cell that failed
/// stays. A cell that does not converge or fails lets the cells that run finish and no new one start. The
/// file `.stop` next to the case ends every running cell after its iteration. Returns how it ended and the
/// forces of the cells that converged.
fn cells_at_once<T: Send>(
    case: &str,
    pending: Vec<usize>,
    workers: usize,
    iterations: &mut u32,
    record: &mut Record,
    run: impl Fn(usize, &str, Numbering<'_>, Option<usize>, &mut Record) -> Result<(End, Option<T>)> + Sync,
) -> Result<(End, Vec<(usize, T)>)> {
    let name = std::path::Path::new(case)
        .file_name()
        .map_or_else(|| case.to_string(), |n| n.to_string_lossy().into_owned());
    record.add(
        json!({ "event": "cells_at_once", "cells": workers, "pending": pending.len(),
        "threads_each": wienx_core::threads::of_the_process() / workers.max(1) }),
    );
    let _shared = wienx_core::threads::share(workers);
    let counter = AtomicU32::new(*iterations);
    let queue = Mutex::new(pending.into_iter());
    let halted = AtomicBool::new(false);
    let estimated = AtomicBool::new(false);
    let alive = AtomicUsize::new(workers);
    let running: Mutex<Vec<std::path::PathBuf>> = Mutex::new(Vec::new());
    let found: Mutex<Vec<(usize, T)>> = Mutex::new(Vec::new());
    // the first cell that did not converge, or the first error (which counts more)
    let ended: Mutex<Option<Result<End>>> = Mutex::new(None);
    let locked = || Error::Invalid("a displaced cell ended abnormally".into());
    let stop = programs::beside(case, ".stop");
    let mut stopped = false;
    std::thread::scope(|scope| {
        for _ in 0..workers {
            let mut record = record.share();
            let (queue, halted, estimated, alive) = (&queue, &halted, &estimated, &alive);
            let (running, found, ended, counter, name, run) = (&running, &found, &ended, &counter, &name, &run);
            scope.spawn(move || {
                let _alive = Alive(alive);
                loop {
                    if halted.load(Ordering::SeqCst) {
                        break;
                    }
                    let Some(number) = queue.lock().ok().and_then(|mut q| q.next()) else {
                        break;
                    };
                    let directory = programs::beside(case, &format!("displacement_{number:03}"));
                    let mut one = || -> Result<(End, Option<T>)> {
                        let _ = std::fs::remove_dir_all(&directory);
                        std::fs::create_dir_all(&directory)
                            .map_err(|e| Error::Invalid(format!("the directory {}: {e}", directory.display())))?;
                        let inside = directory.join(name).to_string_lossy().into_owned();
                        let estimate = (!estimated.swap(true, Ordering::SeqCst)).then_some(workers);
                        run(number, &inside, (0, Some(counter)), estimate, &mut record)
                    };
                    if let Ok(mut list) = running.lock() {
                        list.push(directory.clone());
                    }
                    let done = one();
                    if let Ok(mut list) = running.lock() {
                        list.retain(|d| d != &directory);
                    }
                    match done {
                        Ok((End::Converged, Some(result))) => {
                            if let Ok(mut all) = found.lock() {
                                all.push((number, result));
                            }
                            let _ = std::fs::remove_dir_all(&directory);
                        }
                        Ok((end, _)) => {
                            halted.store(true, Ordering::SeqCst);
                            if let Ok(mut first) = ended.lock() {
                                first.get_or_insert(Ok(end));
                            }
                        }
                        Err(e) => {
                            halted.store(true, Ordering::SeqCst);
                            if let Ok(mut first) = ended.lock() {
                                if !matches!(*first, Some(Err(_))) {
                                    *first = Some(Err(e));
                                }
                            }
                        }
                    }
                }
            });
        }
        // on this thread: the file .stop of the calculation is passed on to every cell that runs
        while alive.load(Ordering::SeqCst) > 0 {
            if stop.exists() {
                stopped = true;
                halted.store(true, Ordering::SeqCst);
                for directory in running.lock().map(|list| list.clone()).unwrap_or_default() {
                    let _ = std::fs::write(directory.join(".stop"), "");
                }
            }
            std::thread::sleep(std::time::Duration::from_millis(200));
        }
    });
    *iterations = counter.load(Ordering::SeqCst);
    let found = found.into_inner().map_err(|_| locked())?;
    if stopped {
        let _ = std::fs::remove_file(&stop);
    }
    match ended.into_inner().map_err(|_| locked())? {
        Some(Err(e)) => Err(e),
        Some(Ok(end)) => Ok((end, found)),
        None if stopped => Ok((End::Stopped, found)),
        None => Ok((End::Converged, found)),
    }
}

/// The volumes that the record of events names as finished, in the order of their calculation.
/// A phonon calculation (`-phonons`): Phonopy names the displaced supercells of the unit cell
/// (`case_unit.struct`, as the initialisation left it); each becomes `case.struct` with the atoms grouped that
/// its symmetry makes equivalent, is initialised and runs a cycle that ends with total forces; from the forces
/// on all atoms Phonopy makes force constants, dispersion, density of states and thermal properties, which
/// are written to `case.phonons.json`. Displacements that an earlier run finished are not calculated again.
#[allow(clippy::too_many_lines)]
fn displaced_cells(
    case: &str,
    settings: &Phonons,
    (for_init, hubbard): (&[&str], Option<&Hubbard>),
    for_scf: &[&str],
    before: u32,
    earlier: &str,
    record: &mut Record,
) -> Result<End> {
    let found = phonons::find().map_err(Error::Invalid)?;
    let unit_text = wienx_core::files::read_to_string(format!("{case}_unit.struct"))?;
    let unit = Unit::new(&unit_text)?;
    let asked = phonons::ask(&found, "displacements", &unit.request(settings))?;
    let garbled = || Error::Invalid("the answer of Phonopy to the displacements cannot be read".into());
    let unit_atom: Vec<usize> =
        serde_json::from_value(asked["supercell"]["unit_atom"].clone()).map_err(|_| garbled())?;
    let cells = asked["displacements"].as_array().ok_or_else(garbled)?;
    let atoms = unit_atom.len();
    // the displaced unit cells of the Born effective charges are counted after those of the phonons
    // (those of the Raman activities are the same cells)
    let born = if settings.born.is_some() || settings.raman.is_some() {
        Some(BornCells {
            asked: phonons::ask(&found, "born", &unit.born_request(settings))?,
        })
    } else {
        None
    };
    let born_count = born.as_ref().map_or(0, |b| b.cells().len());
    // one more cell if the dielectric tensor of the electrons is calculated: the unit cell as it is
    let optics = settings.born.as_ref().and_then(|b| b.calculated.as_ref());
    let all_cells = cells.len() + born_count + usize::from(optics.is_some());
    record.add(
        json!({ "event": "phonopy", "version": found.version, "python": found.python,
        "versions": asked["versions"],
        "space_group": asked["space_group"], "supercell": settings.supercell, "atoms": atoms,
        "primitive_atoms": asked["primitive_atoms"], "displacements": all_cells,
        "for_forces": cells.len(), "for_born_charges": born_count,
        "unit_cells_for": { "born_charges": settings.born.is_some(), "raman": settings.raman.is_some() },
        "raman_kpoints": settings.raman.as_ref().map(|r| r.asked.kpoints),
        "for_dielectric": usize::from(optics.is_some()),
        "born_mesh": settings.born.as_ref().map(|b| b.mesh),
        "distance_angstrom": settings.distance }),
    );
    let mut finished = phonons::finished_in(earlier, atoms);
    let options = phonons::supercell_options(for_init, settings.supercell, unit.centring());
    let options: Vec<&str> = options.iter().map(String::as_str).collect();
    // the cycle of a displaced cell ends with total forces
    let mut for_scf = for_scf.to_vec();
    for_scf.retain(|o| *o != "-NI");
    if !for_scf.contains(&"-fc") {
        if !for_scf.contains(&"-ec") && !for_scf.contains(&"-cc") {
            for_scf.extend(["-ec", "0.00001"]);
        }
        for_scf.extend(["-fc", "0.1"]);
    }
    let mut iterations = before;
    let job = CellJob {
        unit: &unit,
        settings,
        unit_atom: &unit_atom,
        all_cells,
        options: &options,
        hubbard,
        for_scf: &for_scf,
    };
    let pending: Vec<usize> = (1..=cells.len())
        .filter(|number| !finished.iter().any(|f| f.0 == *number))
        .collect();
    let workers = settings.at_once.min(pending.len());
    if workers > 1 {
        let (end, found) = cells_at_once(
            case,
            pending,
            workers,
            &mut iterations,
            record,
            |number, inside, numbering, estimate, record| {
                let (end, _, forces) =
                    job.run(case, inside, (number, &cells[number - 1]), numbering, estimate, record)?;
                Ok((end, forces))
            },
        )?;
        finished.extend(found);
        if end != End::Converged {
            return Ok(end);
        }
    } else {
        let mut estimated = false;
        for number in pending {
            let estimate = (!estimated).then_some(1);
            estimated = true;
            let (end, ran, forces) = job.run(
                case,
                case,
                (number, &cells[number - 1]),
                (iterations, None),
                estimate,
                record,
            )?;
            iterations += ran;
            match forces {
                Some(forces) if end == End::Converged => finished.push((number, forces)),
                _ => return Ok(end),
            }
        }
    }
    // the Born effective charges: Berry phases of the unit cell with an atom moved forth and back
    let (charges, raman) = match &born {
        Some(wanted) => {
            let (end, phases) = born_cells(
                case,
                settings,
                (settings.born.as_ref(), settings.raman.as_ref()),
                &unit,
                wanted,
                (for_init, hubbard),
                &for_scf,
                (cells.len(), all_cells),
                &mut iterations,
                earlier,
                record,
            )?;
            if end != End::Converged {
                return Ok(end);
            }
            let charges = match &settings.born {
                Some(born_settings) => {
                    let charges = born_charges(&unit, wanted, born_settings, &phases)?;
                    record.add(json!({ "event": "born_charges", "charges": charges,
                        "dielectric": born_settings.dielectric }));
                    Some(charges)
                }
                None => None,
            };
            let raman = match &settings.raman {
                Some(raman_settings) => {
                    let derivatives = raman_derivatives(&unit, wanted, raman_settings, &phases)?;
                    record.add(json!({ "event": "raman_derivatives", "derivatives": derivatives }));
                    Some(derivatives)
                }
                None => None,
            };
            (charges, raman)
        }
        None => (None, None),
    };
    // the dielectric tensor of the electrons, if it is to be calculated: the unit cell without a displacement
    let calculated = match optics {
        Some(asked) => {
            let (end, found) = dielectric_cell(
                case,
                settings,
                asked,
                &unit,
                (for_init, hubbard),
                &for_scf,
                all_cells,
                &mut iterations,
                earlier,
                record,
            )?;
            match found {
                Some(found) => Some(found),
                None => return Ok(end),
            }
        }
        None => None,
    };
    let dielectric: Option<[[f64; 3]; 3]> = match &calculated {
        Some(found) => Some(
            serde_json::from_value(found["tensor"].clone())
                .map_err(|_| Error::Invalid("the calculated dielectric tensor cannot be read".into()))?,
        ),
        None => settings.born.as_ref().and_then(|b| b.dielectric),
    };
    // everything else is lattice dynamics: Phonopy
    record.add(json!({ "event": "stage", "stage": "phonons" }));
    finished.sort_by_key(|f| f.0);
    let path = unit.path(&unit_text, 51)?;
    let mut request = json!({ "task": "results", "forces": finished.iter().map(|f| &f.1).collect::<Vec<_>>(),
        "path": path, "mesh": settings.mesh,
        "temperatures": { "from": 0.0, "to": settings.highest_temperature, "step": 10.0 } });
    if let Some(charges) = &charges {
        // the charges of all atoms of the unit cell give the infrared intensities; the splitting of the
        // longitudinal modes also needs what the user gave for the electrons (null without it)
        request["born"] = json!({
            "charges": charges["atoms"].as_array().into_iter().flatten().map(|a| a["charge"].clone()).collect::<Vec<_>>(),
            "dielectric": dielectric });
    }
    if let Some(raman) = &raman {
        request["raman"] = json!({
            "derivatives": raman["atoms"].as_array().into_iter().flatten().map(|a| a["derivative"].clone()).collect::<Vec<_>>() });
    }
    let answer = phonons::ask(&found, "results", &request)?;
    let lines = answer["bands"].as_array().cloned().unwrap_or_default();
    let on_path = lines
        .iter()
        .filter_map(|l| l["frequencies"].as_array())
        .flatten()
        .filter_map(Value::as_array)
        .flatten()
        .filter_map(Value::as_f64);
    let lowest = on_path
        .chain(answer["mesh"]["lowest"].as_f64())
        .chain(
            answer["gamma"]["frequencies"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(Value::as_f64),
        )
        .fold(f64::INFINITY, f64::min);
    let imaginary = lowest < phonons::IMAGINARY_BELOW;
    let all = json!({
        "phonopy": found.version, "versions": answer["versions"], "thermal_cutoff_thz": answer["thermal_cutoff"],
        "supercell": settings.supercell, "atoms": atoms, "displacements": cells.len(),
        "distance_angstrom": settings.distance, "primitive_atoms": answer["primitive_atoms"],
        "units": { "frequency": "THz", "cm_per_thz": phonons::CM_PER_THZ, "free_energy": "kJ/mol", "entropy": "J/(K mol)",
            "heat_capacity": "J/(K mol)", "per": "primitive cell" },
        "dispersion": if lines.is_empty() { Value::Null } else { phonons::dispersion(&lines) },
        "dos": answer["dos"], "thermal": answer["thermal"], "mesh": answer["mesh"], "gamma": answer["gamma"],
        "lowest": lowest, "highest": answer["mesh"]["highest"], "imaginary": imaginary,
        "imaginary_below": phonons::IMAGINARY_BELOW,
        "drift_ev_angstrom": answer["drift"],
        // the charges, if they were asked for; the longitudinal modes are split only with the dielectric
        // tensor of the electrons, which is given or calculated (independent particles)
        "born_charges": charges.clone().unwrap_or(Value::Bool(false)),
        "dielectric": dielectric, "dielectric_given": dielectric.is_some() && calculated.is_none(),
        "dielectric_calculated": calculated.clone().unwrap_or(Value::Bool(false)),
        "lo_to": answer["lo_to"],
        "raman": raman.clone().unwrap_or(Value::Bool(false)),
        // what a spectrum needs: infrared intensities come with the Born charges, Raman activities with the
        // dielectric tensors of the displaced unit cells
        "intensities": { "infrared": !answer["gamma"]["infrared"].is_null(), "raman": !answer["gamma"]["raman"].is_null() },
    });
    programs::replace(&format!("{case}.phonons.json"), format!("{all}\n").as_bytes())?;
    record.add(
        json!({ "event": "phonons", "displacements": cells.len(), "atoms": atoms,
        "lowest_thz": lowest, "highest_thz": answer["mesh"]["highest"], "imaginary": imaginary,
        "dispersion": !lines.is_empty(), "born_charges": charges.is_some(), "lo_to": !answer["lo_to"].is_null(),
        "infrared_intensities": !answer["gamma"]["infrared"].is_null(),
        "raman_activities": !answer["gamma"]["raman"].is_null(),
        "dielectric_calculated": calculated.is_some() }),
    );
    println!("phonons: {case}.phonons.json holds dispersion, density of states and thermal properties; FORCE_SETS and phonopy_params.yaml are for Phonopy");
    Ok(End::Converged)
}

fn volumes_in(record: &str, vary: Vary, axis: Axis) -> Vec<Point> {
    record
        .lines()
        .filter_map(|line| serde_json::from_str::<Value>(line).ok())
        .filter(|e| e["event"] == "volume" && e["state"] == "finished")
        // a series of the other kind in the record is not this one
        .filter(|e| e["vary"].as_str().unwrap_or("volume") == vary.word())
        // nor is a series of the other ratio (a record from before b/a names none: c/a)
        .filter(|e| vary != Vary::Ratio || e["axis"].as_str().unwrap_or("c/a") == axis.label())
        .filter_map(|e| {
            let plane = match vary {
                Vary::Both => Some([
                    e["ratio_change_percent"].as_f64()?,
                    e["lattice"][0].as_f64()?,
                    e["lattice"][2].as_f64()?,
                ]),
                _ => None,
            };
            Some(Point {
                change: e["change_percent"].as_f64()?,
                volume: e["volume"].as_f64()?,
                energy: e["energy"].as_f64()?,
                plane,
            })
        })
        .collect()
}

/// The event of a fit: its parameters, the points with their distance from the curve and their pressure, and
/// the curve itself at 61 volumes from a tenth of the width below the smallest volume to a tenth above the
/// largest, so that whoever draws it needs no formula.
fn eos_event(points: &[Point], fit: &Fit, series: &Series, initial: [f64; 3], last: bool) -> Value {
    let reference = volume::reference(points);
    let scale = (fit.volume / reference).cbrt();
    let lattice = initial.map(|a| a * scale);
    let (low, high) = points
        .iter()
        .fold((f64::MAX, f64::MIN), |(l, h), p| (l.min(p.volume), h.max(p.volume)));
    let (from, width) = (low - 0.1 * (high - low), 1.2 * (high - low));
    let curve: Vec<[f64; 2]> = (0..=60)
        .map(|n| from + width * f64::from(n) / 60.0)
        .map(|v| [v, fit.energy_at(v)])
        .collect();
    let table: Vec<Value> = points
        .iter()
        .map(|p| {
            json!({ "change_percent": p.change, "volume": p.volume, "energy": p.energy,
                "difference": fit.energy_at(p.volume) - p.energy, "pressure_gpa": fit.pressure_at(p.volume) })
        })
        .collect();
    json!({ "event": "eos", "order": if fit.order == Order::Third { 3 } else { 2 },
        "volume": fit.volume, "energy": fit.energy, "bulk_modulus_gpa": fit.bulk_modulus, "derivative": fit.derivative,
        "residual": fit.residual, "largest_difference": fit.largest, "bracketed": fit.bracketed,
        "change_percent": (fit.volume / reference - 1.0) * 100.0,
        "lattice": lattice, "lattice_angstrom": lattice.map(|a| a * BOHR), "volume_angstrom3": fit.volume * BOHR.powi(3),
        "settled": series.settled(points, fit), "tolerance_percent": series.tolerance, "final": last,
        "points": table, "curve": curve })
}

/// The event of the surface fitted to a grid of volumes and ratios: its parameters, the minimum in the terms
/// of the series with the lattice parameters there, the points with their distance from the surface, and the
/// surface itself on 25 by 25 changes of volume and ratio, from a tenth of the width below the smallest of
/// each to a tenth above the largest, so that whoever draws it needs no formula.
fn surface_event(points: &[Point], fit: &wienx_scf::surface::Fit, series: &Series, last: bool) -> Value {
    let minimum = volume::Minimum::of(points, fit);
    let reference = volume::grid_reference(points).unwrap_or([1.0; 3]);
    let axis = |of: &dyn Fn(&Point) -> f64| -> Vec<f64> {
        let (low, high) = points
            .iter()
            .fold((f64::MAX, f64::MIN), |(l, h), p| (l.min(of(p)), h.max(of(p))));
        let (from, width) = (low - 0.1 * (high - low), 1.2 * (high - low));
        (0..25).map(|n| from + width * f64::from(n) / 24.0).collect()
    };
    let (volumes, ratios) = (axis(&|p| p.change), axis(&|p| p.plane.map_or(0.0, |x| x[0])));
    // one row for every change of c/a, along it the changes of the volume
    let energies: Vec<Vec<f64>> = ratios
        .iter()
        .map(|r| {
            volumes
                .iter()
                .map(|v| {
                    let (a, c) = volume::grid_lattice(reference, *v, *r);
                    fit.energy_at(a, c)
                })
                .collect()
        })
        .collect();
    let table: Vec<Value> = points
        .iter()
        .filter_map(|p| p.plane.map(|x| (p, x)))
        .map(|(p, [r, a, c])| {
            json!({ "change_percent": p.change, "ratio_change_percent": r, "lattice": [a, a, c], "ratio": c / a,
                "volume": p.volume, "energy": p.energy, "difference": fit.energy_at(a, c) - p.energy })
        })
        .collect();
    let found = minimum.is_some();
    json!({ "event": "surface", "stationary_energy": fit.energy, "stationary_lattice": [fit.a, fit.a, fit.c],
        "curvatures": fit.curvatures, "eigenvalues": fit.eigenvalues,
        "sigma": fit.sigma, "largest_difference": fit.largest, "overdetermined": fit.overdetermined,
        "minimum": found,
        "energy": found.then_some(fit.energy),
        "lattice": found.then_some([fit.a, fit.a, fit.c]),
        "lattice_angstrom": found.then_some([fit.a * BOHR, fit.a * BOHR, fit.c * BOHR]),
        "volume": minimum.map(|m| m.volume), "volume_angstrom3": minimum.map(|m| m.volume * BOHR.powi(3)),
        "ratio": minimum.map(|m| m.ratio),
        "change_percent": minimum.map(|m| m.volume_change), "ratio_change_percent": minimum.map(|m| m.ratio_change),
        "bracketed": minimum.is_some_and(|m| Series::surface_bracketed(points, &m)),
        "settled": minimum.is_some_and(|m| series.surface_settled(points, &m)),
        "tolerance_percent": series.tolerance, "ratio_tolerance_percent": series.ratio_tolerance, "final": last,
        "points": table,
        "grid": { "changes_percent": volumes, "ratio_changes_percent": ratios, "energies": energies } })
}

/// The event of the fit of a series of ratios: the polynomial, its minimum with the lattice parameters there,
/// the points with their distance from the curve, and the curve itself at 61 changes from a tenth of the
/// width below the smallest to a tenth above the largest.
fn shape_event(
    points: &[Point],
    fit: &wienx_scf::shape::Fit,
    series: &Series,
    initial: ([f64; 3], f64),
    last: bool,
) -> Value {
    let (lattice, ratio) = initial;
    let (low, high) = points
        .iter()
        .fold((f64::MAX, f64::MIN), |(l, h), p| (l.min(p.change), h.max(p.change)));
    let (from, width) = (low - 0.1 * (high - low), 1.2 * (high - low));
    let curve: Vec<[f64; 2]> = (0..=60)
        .map(|n| from + width * f64::from(n) / 60.0)
        .map(|x| [x, fit.energy_at(x)])
        .collect();
    let table: Vec<Value> = points
        .iter()
        .map(|p| {
            json!({ "change_percent": p.change, "ratio": ratio * (1.0 + p.change / 100.0), "volume": p.volume,
                "energy": p.energy, "difference": fit.energy_at(p.change) - p.energy })
        })
        .collect();
    let at_minimum = fit
        .minimum
        .map(|(change, _)| volume::ratio_lattice(lattice, series.axis, change));
    // what stays beside the volume: b = a (choice 2 of x optimize) or the other ratio (choices 3 and 4)
    let constant = volume::kept(lattice, series.axis);
    json!({ "event": "shape", "axis": series.axis.label(), "constant": constant, "degree": fit.degree, "coefficients": fit.plain_coefficients(),
        "change_percent": fit.minimum.map(|m| m.0), "energy": fit.minimum.map(|m| m.1),
        "ratio": fit.minimum.map(|m| ratio * (1.0 + m.0 / 100.0)), "initial_ratio": ratio,
        "residual": fit.residual, "largest_difference": fit.largest, "overdetermined": fit.overdetermined,
        "bracketed": fit.bracketed,
        "lattice": at_minimum, "lattice_angstrom": at_minimum.map(|l| l.map(|a| a * BOHR)),
        "settled": series.ratio_settled(points, fit), "tolerance_percent": series.tolerance, "final": last,
        "points": table, "curve": curve })
}

/// The series of volumes of `-volumes`, as `optimize.job` of WIEN2k runs it with a new starting density for
/// every volume (`x dstart`, the alternative that the script names to its extrapolation of the density):
/// the struct file of the volume becomes `case.struct`, the density starts from the atoms, the cycle runs,
/// and `case.scf` and the densities are kept under the name of the volume. Everything else stays as the
/// initialisation made it for the volume given: sphere radii, k-mesh, plane-wave limits and the mesh of
/// the Fourier transform, as in the original. After the series the Birch-Murnaghan form is fitted and,
/// if refinements are allowed, the volume of its minimum is calculated too; the case is left at the volume
/// calculated last. A cycle that does not converge ends the series: its energy cannot be fitted.
///
/// With `finished` (the volumes an earlier run recorded) the series goes on behind them; a volume that was
/// cut off starts again from the atoms.
#[allow(clippy::too_many_arguments)]
fn volumes(
    case: &str,
    series: &Series,
    initial: &str,
    finished: Vec<Point>,
    relaxation: Option<(&Relaxation, &str)>,
    for_scf: &[&str],
    before: u32,
    record: &mut Record,
) -> Result<End> {
    let structure = format!("{case}.struct");
    let lattice = volume::lattice(initial)?;
    let filled = |ending: &str| std::fs::metadata(format!("{case}.{ending}")).is_ok_and(|m| m.len() > 0);
    let spin_polarized = filled("clmup") && filled("clmdn");
    let ratio = series.vary == Vary::Ratio;
    let grid = series.vary == Vary::Both;
    let place = |point: (f64, f64)| -> Result<String> {
        let name = series.name_of(case, point);
        programs::replace(
            &format!("{name}.struct"),
            &volume::bytewise(&series.changed(initial, point)?),
        )?;
        if let Some((i, j, d)) = programs::overlaps(&format!("{name}.struct"))?.first() {
            let (what, all) = match series.vary {
                Vary::Volume => (format!("the volume changed by {} per cent", point.0), "volumes"),
                Vary::Ratio => (
                    format!("the ratio {} changed by {} per cent", series.axis.label(), point.0),
                    "ratios",
                ),
                Vary::Both => (
                    format!("the volume changed by {} and c/a by {} per cent", point.0, point.1),
                    "volumes and ratios",
                ),
            };
            return Err(Error::Invalid(format!(
                "with {what} the spheres of atoms {} and {} overlap (distance {d:.5} \
                 bohr): the series needs smaller spheres from the start (initialisation with -red), the same for \
                 all {all}",
                i + 1,
                j + 1
            )));
        }
        Ok(name)
    };
    // the smallest volume is tested before anything runs; of a series of ratios both ends, where the cell
    // is shortest along c and shortest in the plane; of a grid the smallest volume at both ends of the ratios
    let ends = |all: &[f64]| {
        (
            all.iter().copied().fold(f64::MAX, f64::min),
            all.iter().copied().fold(f64::MIN, f64::max),
        )
    };
    let (smallest, largest) = ends(&series.changes);
    match series.vary {
        Vary::Volume => {
            place((smallest, 0.0))?;
        }
        Vary::Ratio => {
            place((smallest, 0.0))?;
            place((largest, 0.0))?;
        }
        Vary::Both => {
            let (low, high) = ends(&series.ratios);
            place((smallest, low))?;
            place((smallest, high))?;
        }
    }
    let initial_ratio = if ratio {
        Some(volume::ratio(initial, series.axis)?)
    } else {
        None
    };
    let axis = ratio.then(|| series.axis.label());
    let ratio_of = |change: f64| initial_ratio.map(|r| r * (1.0 + change / 100.0));
    let vary = series.vary.word();
    let size = series.size();
    let mut points = finished;
    let mut iterations = before;
    let mut for_scf = for_scf.to_vec();
    for_scf.retain(|o| *o != "-NI");
    while let Some((change, ratio_change)) = series.next_point(&points)? {
        let (number, refinement) = (points.len() + 1, points.len() >= size);
        let name = place((change, ratio_change))?;
        // of a grid: the lattice parameters of the struct file of the point, which the surface is fitted in
        let plane = if grid {
            let [a, _, c] = volume::lattice(&volume::read_bytewise(&format!("{name}.struct"))?)?;
            Some([ratio_change, a, c])
        } else {
            None
        };
        let on_grid = plane.map(|[r, a, c]| (r, [a, a, c], c / a));
        let mut started = json!({ "event": "volume", "state": "started", "number": number, "of": size,
            "change_percent": change, "refinement": refinement, "vary": vary, "ratio": ratio_of(change),
            "axis": axis });
        if let Some((r, lattice, ratio)) = on_grid {
            started["ratio_change_percent"] = json!(r);
            started["lattice"] = json!(lattice);
            started["ratio"] = json!(ratio);
        }
        record.add(started);
        wienx_core::files::copy(format!("{name}.struct"), &structure)?;
        // the starting density of this volume, and a file of the cycle that holds this volume only
        programs::dstart(case, &[])?;
        if spin_polarized {
            for spin in ["-up", "-dn"] {
                programs::dstart(case, &[spin])?;
            }
        }
        let _ = std::fs::remove_file(format!("{case}.scf"));
        // with -positions the energy of a volume is that of its optimized positions, which start for every
        // volume from those of the struct file given
        let (end, ran) = match relaxation {
            Some((relaxation, earlier_record)) => {
                let finished = geometries_in(earlier_record, Some(number));
                relax(case, relaxation, finished, &for_scf, iterations, Some(number), record)?
            }
            None => cycle(case, &for_scf, iterations, (Some(number), None), record)?,
        };
        iterations += ran;
        if end != End::Converged {
            return Ok(end);
        }
        let number_of = |label: &str| {
            last(case, label)
                .and_then(|w| w.parse::<f64>().ok())
                .ok_or_else(|| Error::Invalid(format!("{case}.scf has no {label} line with a number after the cycle")))
        };
        let point = Point {
            change,
            volume: number_of(":VOL")?,
            energy: number_of(":ENE")?,
            plane,
        };
        for ending in ["scf", "clmsum", "clmup", "clmdn"] {
            if filled(ending) {
                wienx_core::files::copy(format!("{case}.{ending}"), format!("{name}.{ending}"))?;
            }
        }
        if relaxation.is_some() {
            // the positions this energy belongs to; NAME.struct stays the file of the series, with those given
            wienx_core::files::copy(&structure, format!("{name}_relaxed.struct"))?;
        }
        points.push(point);
        let mut ended = json!({ "event": "volume", "state": "finished", "number": number, "of": size,
            "change_percent": change, "refinement": refinement, "volume": point.volume, "energy": point.energy,
            "energy_text": last(case, ":ENE"), "vary": vary, "ratio": ratio_of(change), "axis": axis });
        if let Some((r, lattice, ratio)) = on_grid {
            ended["ratio_change_percent"] = json!(r);
            ended["lattice"] = json!(lattice);
            ended["ratio"] = json!(ratio);
        }
        record.add(ended);
        if grid {
            // the input of eosfit6, and the surface as soon as the grid is through
            let (energies, parameters) = volume::surface_files(&points);
            programs::replace(&format!("{case}.ene"), energies.as_bytes())?;
            programs::replace(&format!("{case}.latparam"), parameters.as_bytes())?;
            if points.len() >= size {
                let fit = volume::surface_fit(&points)?;
                let more = series.next_point(&points)?.is_some();
                record.add(surface_event(&points, &fit, series, !more));
                programs::replace(
                    &format!("{case}.outputvc"),
                    volume::surface_report(&points, &fit).as_bytes(),
                )?;
            }
            continue;
        }
        if let Some(initial_ratio) = initial_ratio {
            // the fit so far, as soon as the series is through
            if points.len() >= series.changes.len() {
                let fit = volume::ratio_fit(&points)?;
                let more = series.next(&points)?.is_some();
                record.add(shape_event(&points, &fit, series, (lattice, initial_ratio), !more));
                let text = volume::ratio_report(&points, &fit, series.axis, (lattice, initial_ratio));
                programs::replace(&format!("{case}.output{}", series.axis.tag()), text.as_bytes())?;
            }
            continue;
        }
        programs::replace(&format!("{case}.vol"), volume::vol_file(&points).as_bytes())?;
        // the fit so far, as soon as there are points enough for it
        if points.len() >= series.changes.len() {
            let fit = volume::fit(&points, series.order)?;
            let more = series.next(&points)?.is_some();
            record.add(eos_event(&points, &fit, series, lattice, !more));
            let text = volume::report(&points, &fit, Some((lattice, volume::reference(&points))));
            programs::replace(&format!("{case}.outputeos"), text.as_bytes())?;
        }
    }
    if points.len() < size {
        return Err(Error::Invalid("the series ended before its last point".into()));
    }
    Ok(End::Converged)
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
