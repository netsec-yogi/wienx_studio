//! The first step of a history of the multisecant schemes (`qmix9.f` without memory: the labels 119 and 1000
//! of the source): a straight step with a small factor, and the state that the next iteration starts from.

use super::blas::nrm2k;
use super::pack::Layout;
use super::state::{write_step, Histories, Main, Scalars};
use super::trust::{first_factor, metrics, step_allowed, Bounds, Control};
use std::fmt::Write as _;
use wienx_core::fortran::{fixed_or_stars, scientific};
use wienx_core::{Error, Result};

/// The regularization that the header shows (`Diag_Base`).
pub const REGULARIZATION: f64 = 2e-4;
/// The lowest greed (`dmixbase`), unless the input changes it.
pub const LOWEST_GREED: f64 = 1e-3;
/// The greed of a restart from a converged density (`ReBase`).
const RESTART_GREED: f64 = 0.05;
/// The step length allowed at the start, as a fraction of the residual (`BLim`).
const STEP_LIMIT: f64 = 0.125;

/// What the step needs besides the vectors.
#[derive(Clone, Copy, Debug)]
pub struct Setting {
    /// The mixing factor of `case.inm` (`qmx_input`).
    pub factor: f64,
    /// The largest number of memories (`nmax`).
    pub memories: usize,
    /// The charge distance as the main program hands it over: the largest of `:DIS`, a third of the largest
    /// distance of one atom, and the root mean square over the atoms with a half.
    pub distance: f64,
    /// The largest distance of one atom (`qelmax`).
    pub largest: f64,
    /// Whether the cell holds d or f elements (`HaveDF`).
    pub transition: bool,
    /// `|Z - NEC1| + |Z - NEC2|`: how far the charges of the new and the old density are from the nuclei's.
    pub charge_error: f64,
    /// Number of atoms in the cell.
    pub atoms_in_cell: u32,
    /// The call before left the file `.Restart`: this call goes on with the restart from a converged density.
    pub restart: bool,
    /// The step bound that the file `.BLim` gives for this call, if the file exists.
    pub step_limit: Option<f64>,
}

/// The result of a step.
#[derive(Clone, Debug)]
pub struct Step {
    /// The new position, packed.
    pub position: Vec<f64>,
    /// The factor used (`:MIX` shows it as greed).
    pub greed: f64,
    /// The lines for `case.scfm`, from the header to the `:DIR` lines.
    pub text: String,
    /// `case.broyd1` without the flag for the pseudo-charge compensation, which the caller sets.
    pub main: Main,
    /// `case.broyd2`.
    pub histories: Histories,
    /// `case.broyd2001`.
    pub first_file: Vec<u8>,
    /// True if the step was a restart from a converged density: the original then leaves the files `.BLim`
    /// (with `0.1D0`) and `.Restart` for its next call.
    pub restart: bool,
}

/// The header that every call prints, for the standard mode and the scheme named; `restart` if the call before
/// left the mark of a restart.
#[must_use]
pub fn header(scheme_line: &str, memories: usize, restart: bool) -> String {
    let stars = "******************************************************";
    let mut w = String::from(" \n");
    let _ = writeln!(w, "{stars}");
    w.push_str("* Multisecant Mixing Release 10.8.9                  *\n");
    w.push_str("* Standard Mode with step bound                      *\n");
    let _ = writeln!(w, "{scheme_line}");
    if restart {
        w.push_str("* Restart from converged density                     *\n");
    }
    let _ = writeln!(
        w,
        "* Regularization      {}                     *",
        scientific(REGULARIZATION, 10, 3)
    );
    let _ = writeln!(
        w,
        "* Minimum Greed       {}                     *",
        scientific(LOWEST_GREED, 10, 3)
    );
    let _ = writeln!(w, "* Max Number of Memory Steps {memories:4}                    *");
    let _ = writeln!(w, "{stars}");
    w.push_str(" \n");
    w
}

/// The lines `:FULLRMS/Atom`, `:PLANE:` and `:CHARG:`.
#[must_use]
pub fn residual_lines(layout: &Layout, position: &[f64], residual: &[f64], atoms_in_cell: u32) -> String {
    let raw = nrm2k(residual);
    let [tplane, splane, tcharge, scharge] = layout.norms(position, residual);
    let mut w = String::new();
    let _ = writeln!(
        w,
        "\n:FULLRMS/Atom {}",
        fixed_or_stars(raw / f64::from(atoms_in_cell).sqrt(), 14, 10)
    );
    let mut line = |label: &str, total: f64, part: f64| {
        let _ = writeln!(
            w,
            "{label}{} DISTAN {} %{}",
            fixed_or_stars(total, 11, 5),
            scientific(part, 10, 2),
            scientific(part * 100.0 / total, 10, 2)
        );
    };
    line(":PLANE:  PW /ATOM ", tplane, splane);
    line(":CHARG:  CLM/ATOM ", tcharge, scharge);
    w
}

/// The line `:MVORD` about the entries of the density matrices in the vector, if there are any: their number,
/// the norm of their residual divided by that number, and its share of the norm of the matrices in percent.
#[must_use]
pub fn matrix_line(layout: &Layout, position: &[f64], residual: &[f64]) -> String {
    if layout.matrices == 0 {
        return String::new();
    }
    let part = layout.length..layout.length + layout.matrices;
    let (moved, all) = (
        super::blas::nrm2(&residual[part.clone()]),
        super::blas::nrm2(&position[part]),
    );
    format!(
        ":MVORD  NDM {:5} L1 {} % {}\n",
        layout.matrices,
        scientific(moved / layout.matrices as f64, 14, 6),
        scientific(100.0 * (moved / all), 12, 4)
    )
}

/// The version mark of the history: without and with density matrices.
#[must_use]
pub fn version(layout: &Layout) -> [u8; 4] {
    if layout.matrices > 0 {
        *b"VER9"
    } else {
        *b"MUL9"
    }
}

/// The first step from the packed position and residual; `in1` is `case.in1` (or `case.in1c`), whose first line
/// the original reads at this point.
///
/// # Errors
/// If the options are not the template's, or if no factor above 1e-6 gives a step within the bounds.
pub fn step(
    layout: &Layout,
    position: &[f64],
    residual: &[f64],
    setting: &Setting,
    waves: usize,
    in1: &str,
) -> Result<Step> {
    if setting.factor >= 1.0 || setting.factor <= 0.05 || setting.memories < 4 || (setting.factor - 0.2).abs() >= 1e-5 {
        return Err(Error::Invalid(
            "multisecant mixing: only the mixing factor 0.20 of the template and at least 4 memories are available"
                .into(),
        ));
    }
    // A density this close to the old one: the history starts in the restart mode.
    let mut restart = setting.restart || setting.distance < if setting.transition { 0.025 } else { 0.05 };
    let scheme = "* Multisecant MSR1 Algorithm                         *";
    let mut w = header(scheme, setting.memories.min(20), setting.restart);
    if restart {
        w.push_str(":NOTE :  Forcing a restart\n");
    }
    // What the packing routine says about the first line of case.in1.
    if let (_, Some(message)) = super::elin::read(in1.lines().next().unwrap_or("")) {
        let _ = writeln!(w, "{message}");
    }
    w.push_str(&matrix_line(layout, position, residual));
    w.push_str(&residual_lines(layout, position, residual, setting.atoms_in_cell));
    let raw = nrm2k(residual);
    let limit = if setting.transition { 0.1 } else { STEP_LIMIT };
    // The histories as the original prints them before the step: the greed shown is its start value 0.35.
    let magnitude = 0.035 * raw;
    w.push_str("\nStep History\n");
    w.push_str("        Dmix         Dmixt        Red     Pred      Step      Lambda    MagAbs    Beta\n");
    let _ = write!(w, "{:3}{}{}", 1, scientific(0.35, 13, 4), scientific(0.35, 13, 4));
    for v in [1.0, 1.0, limit, 1.0, magnitude, 1.0] {
        w.push_str(&scientific(v, 10, 2));
    }
    w.push('\n');
    w.push_str(":NOTE :  :INFO: Pratt in use\n");

    let bound = first_factor(
        setting.factor,
        setting.distance,
        setting.largest,
        setting.transition,
        LOWEST_GREED,
    )
    .min(100.0);
    let mut greed = bound.min(if setting.transition { 0.025 } else { 0.035 });
    if setting.charge_error > 0.5 {
        greed = (greed / 3.0).min(0.01);
        restart = false;
    }
    if restart {
        greed = bound.min(RESTART_GREED);
        if setting.transition {
            greed *= 0.5;
        }
        greed = greed.min(0.05);
    }
    greed = greed.max(LOWEST_GREED);
    let start_limit = limit;
    let limit = limit.max(greed);
    let control = Control {
        fast: false,
        test_length: true,
        standard: true,
        length: limit,
        full: raw,
    };
    let mut bounds = Bounds::start(setting.atoms_in_cell);
    let mut used = greed;
    while step_allowed(layout, &control, &bounds, residual, used).is_some() {
        used /= 1.05;
        if used < 1e-6 {
            return Err(Error::Invalid("multisecant mixing: no feasible Pratt step".into()));
        }
    }
    let new: Vec<f64> = position.iter().zip(residual).map(|(p, f)| p + used * f).collect();
    let start = bounds;
    bounds.after_step(layout, &new, position);
    let _ = write!(
        w,
        ":TRUST:  Step{} Charge{} (e) CTO{} (e) PW{} (e)",
        scientific(limit, 9, 1),
        scientific(bounds.sphere, 9, 1),
        scientific(bounds.total, 9, 1),
        scientific(bounds.plane, 9, 1)
    );
    if layout.matrices > 0 {
        // the bound of the density matrices starts as that of the plane waves
        let _ = write!(w, " DM{}", scientific(start.plane, 9, 1));
    }
    w.push('\n');
    w.push_str(&metrics(layout, position, residual, &new, greed, "PRATT"));

    let scalars = Scalars {
        greed,
        iteration: 1,
        waves: waves as i32,
        version: version(layout),
        beta: 1.0,
        trust_factor: 1.0,
        predicted: 1.0,
        flags: [false; 4],
        bounds: [
            bounds.sphere,
            bounds.total,
            bounds.plane,
            bounds.total_mean,
            bounds.plane_mean,
            start.plane,
            bounds.sphere_mean,
            1.0,
            1.0,
        ],
        predictions: [0.035, 1.0, 0.1, 0.025, start.total, start.sphere, start.plane],
        residual: raw,
        memories: 1,
    };
    let two = |a: f64, b: f64| vec![a, b];
    let histories = Histories([
        two(0.35, greed),
        two(0.35, greed),
        two(1.0, 1.0),
        two(1.0, 1.0),
        two(start_limit, start_limit),
        two(1.0, 1.0),
        two(magnitude, magnitude),
        two(1.0, 1.0),
    ]);
    Ok(Step {
        position: new,
        greed: used,
        text: w,
        main: Main {
            scalars,
            unpredicted: residual.to_vec(),
            predicted_step: vec![0.0; residual.len()],
        },
        histories,
        first_file: write_step(position, residual),
        restart,
    })
}
