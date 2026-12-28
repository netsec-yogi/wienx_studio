//! A step of the multisecant scheme MSR1 with a history (`qmix9.f` after its first call, with `ReNorm`,
//! `GenMat`, `EstSLam`, `ModeSwitch`, `SetDiag`, `HistBound`, `LimitDMIX8n`, `BLimTrust`, `Prediction`,
//! `MSEC8`, `TrustStep` and the routines they call), for a calculation without spin polarization, density
//! matrices and moving atoms, in the standard mode and without the user's control files.
//!
//! The vectors are treated in the order of operations of the original. The small matrices of the size of the
//! memory go through [`super::dense`], where the original calls LAPACK: from there on results agree with the
//! original's to rounding, not bit for bit.

use super::blas::{add_columns, add_products, axpy, dotk, nrm2, nrm2k, scal};
use super::dense::{eigenvalues, singular_values, svd, Matrix};
use super::first::{header, matrix_line, residual_lines, version, Setting, LOWEST_GREED, REGULARIZATION};
use super::pack::Layout;
use super::potential::Potentials;
use super::state::{read_step, write_step, Histories, Main, Scalars};
use super::trust::{change, metrics, step_allowed, Bounds, Control};
use std::fmt::Write as _;
use wienx_core::fortran::{fixed_or_stars, list_real, scientific};
use wienx_core::{Error, Result};

/// The factor by which bounds may change from one step to the next (`BChange`).
const CHANGE: f64 = 2.0;
/// Weight of the last value in the running means (`RunX1`).
const RUN: f64 = 0.5;
/// A rise of the residual by this factor makes the step suspect (`TolError`).
const TOLERANCE: f64 = 5.0 / 3.0;
/// A rise by this factor has the step rejected (`TolReject`).
const REJECT: f64 = 3.0;
/// The potential may jump by this much between two iterations (`PotTol`).
const POTENTIAL: f64 = 0.35;
/// The lowest step bound (`BLimLow`) and the highest (`BHardLim`).
const STEP_LOW: f64 = 1e-3;
const STEP_HIGH: f64 = 100.0;
/// Files of earlier steps are kept this many iterations (`nmaxx`).
const KEPT: usize = 21;

/// The state that the last call left.
pub struct Past<'a> {
    /// `case.broyd1`.
    pub main: &'a Main,
    /// `case.broyd2`.
    pub histories: &'a Histories,
    /// The file of a step (`case.broyd2NNN`), if it exists.
    pub step: &'a dyn Fn(usize) -> Option<Vec<u8>>,
}

/// The result of a step.
#[derive(Clone, Debug)]
pub struct Step {
    /// The new position, packed.
    pub position: Vec<f64>,
    /// The greed that the line `:MIX` shows.
    pub greed: f64,
    /// The lines for `case.scfm`, from the header to the `:DIR` lines.
    pub text: String,
    /// The line `:MIX`.
    pub mix_line: String,
    /// `case.broyd1`.
    pub main: Main,
    /// `case.broyd2`.
    pub histories: Histories,
    /// The file of this iteration, if it is kept: its number and contents.
    pub file: Option<(usize, Vec<u8>)>,
    /// The number of the file that is no longer needed.
    pub delete: Option<usize>,
    /// The first line of `case.in1`, as the original rewrites it.
    pub in1_line: String,
}

/// `RunAve`: a running mean over the entries that are set (not negative).
fn run_mean(values: &[f64], weight: f64) -> f64 {
    let mut result = None;
    for &v in values {
        if v > -1e-6 {
            result = Some(match result {
                Some(r) => r * weight + v * (1.0 - weight),
                None => v,
            });
        }
    }
    result.unwrap_or(-1.0)
}

/// `SVDinv`: the inverse with the singular values s replaced by s / (s^2 + d^2).
fn filtered_inverse(p: &Matrix, d: f64) -> Matrix {
    let n = p.n;
    let f = svd(p);
    let d2 = d * d;
    let weights: Vec<f64> = f.values.iter().map(|s| s / (s * s + d2)).collect();
    let mut inverse = Matrix::zeros(n);
    for j in 0..n {
        for l in 0..n {
            let t = weights[l] * f.u[(j, l)];
            for i in 0..n {
                inverse[(i, j)] += f.v[(i, l)] * t;
            }
        }
    }
    inverse
}

/// The matrices of scalar products of the memories (`GenMat`): `Y'Y`, `S'S` and `sy(k, j) = S_k . Y_j`.
fn products(y: &[Vec<f64>], s: &[Vec<f64>]) -> (Matrix, Matrix, Matrix) {
    let m = y.len();
    let (mut yy, mut ss, mut sy) = (Matrix::zeros(m), Matrix::zeros(m), Matrix::zeros(m));
    for j in 0..m {
        for k in 0..=j {
            yy[(k, j)] = dotk(&y[j], &y[k]);
            yy[(j, k)] = yy[(k, j)];
            ss[(k, j)] = dotk(&s[j], &s[k]);
            ss[(j, k)] = ss[(k, j)];
        }
        for k in 0..m {
            sy[(k, j)] = dotk(&y[j], &s[k]);
        }
    }
    (yy, ss, sy)
}

/// `IsPositive`: zero if `yy + x sy`, scaled to a unit diagonal, has no eigenvalue that is negative or far from
/// real; else a measure of the violation.
fn violation(x: f64, sy: &Matrix, yy: &Matrix) -> Result<f64> {
    let m = yy.n;
    let b = Matrix::from_fn(m, |i, j| yy[(i, j)] + sy[(i, j)] * x);
    let w: Vec<f64> = (0..m)
        .map(|j| {
            let t = b[(j, j)].abs();
            if t > 1e-16 {
                1.0 / t.sqrt()
            } else {
                0.0
            }
        })
        .collect();
    let a = Matrix::from_fn(m, |k, j| b[(k, j)] * w[j] * w[k]);
    let e = eigenvalues(&a)?;
    let imaginary = e.iter().map(|v| v.1).fold(f64::NEG_INFINITY, f64::max);
    if imaginary > 0.1 {
        return Ok(imaginary);
    }
    let lowest = e.iter().map(|v| v.0).fold(f64::INFINITY, f64::min);
    Ok(if lowest < -1e-13 { lowest.abs() } else { 0.0 })
}

/// `ModeBracket`: the largest weight of `sy` up to `highest` that keeps `yy + x sy` positive.
fn bracket(highest: f64, sy: &Matrix, yy: &Matrix) -> Result<f64> {
    let golden = 0.618_033_99_f64;
    let rest = 1.0 - golden;
    let steps = 12;
    let (mut good, mut best, mut bad) = (0.0_f64, 0.0_f64, highest);
    let mut all = true;
    for j in 1..=steps {
        let d = highest * f64::from(j) / f64::from(steps);
        if violation(d, sy, yy)? < 1e-11 {
            best = d;
            good = d;
        } else {
            bad = d;
            all = false;
            break;
        }
    }
    if all && (good - highest).abs() < 1e-5 {
        best = highest;
    } else {
        for _ in 0..300 {
            let d = golden * good + rest * bad;
            if violation(d, sy, yy)? > 2e-12 {
                bad = d;
            } else {
                good = d;
                best = d;
            }
            if (bad - good).abs() < 1e-11 {
                break;
            }
        }
    }
    Ok(best.max(0.0).min(highest))
}

/// What the routines share about the memories.
struct Memory {
    y: Vec<Vec<f64>>,
    s: Vec<Vec<f64>>,
    yy: Matrix,
    ss: Matrix,
    sy: Matrix,
    /// Weight of `S` (`SLambda`); the weight of `Y` (`YLambda`) is one.
    lambda: f64,
}

impl Memory {
    fn count(&self) -> usize {
        self.y.len()
    }

    /// `EvalBVect`: the part of `v` that the memories explain, in terms of `Y`.
    fn explained(&self, v: &[f64]) -> Vec<f64> {
        let m = self.count();
        // ys(j, k) = sy(k, j).
        let mut inverse = Matrix::from_fn(m, |i, j| self.sy[(j, i)] + self.lambda * self.ss[(i, j)]);
        if m > 1 {
            let largest = singular_values(&inverse).into_iter().fold(f64::NEG_INFINITY, f64::max);
            inverse = filtered_inverse(&inverse, largest * REGULARIZATION);
        } else {
            inverse[(0, 0)] = 1.0 / inverse[(0, 0)];
        }
        let mut sv = vec![0.0; m];
        add_products(1.0, &self.y, v, &mut sv);
        add_products(self.lambda, &self.s, v, &mut sv);
        let projection = inverse.apply(&sv);
        let mut out = vec![0.0; v.len()];
        add_columns(1.0, &self.y, &projection, &mut out);
        out
    }

    /// `LMMSR1N`: the step of the memories with the damping `d`, and its weights.
    fn damped(&self, projection: &[f64], d: f64, beta: f64) -> (Vec<f64>, Vec<f64>) {
        let m = self.count();
        let mut weights = if m == 1 {
            vec![projection[0] / (1.0 + d)]
        } else {
            let a = Matrix::from_fn(m, |i, j| self.yy[(i, j)] + d * self.ss[(i, j)]);
            let inverse = filtered_inverse(&a, 1e-10);
            inverse.apply_transposed(&self.yy.apply_transposed(projection))
        };
        for v in &mut weights {
            *v *= beta;
        }
        let mut step = vec![0.0; self.s[0].len()];
        add_columns(1.0, &self.s, &weights, &mut step);
        (step, weights)
    }
}

/// `TSet`: a bound follows its prediction and its running mean, within a factor of its last value.
fn follow(value: &mut f64, mean: &mut f64, predicted: &mut f64, lowest: f64, stiffer: bool) -> Result<()> {
    if *value < -1e-6 {
        if *mean > -1e-6 {
            *value = *mean;
        } else if *predicted > -1e-5 {
            *value = *predicted;
        } else {
            return Err(Error::Invalid(
                "multisecant mixing: a bound of the stored state is not set".into(),
            ));
        }
    } else {
        if *predicted < -1e-5 {
            *predicted = *value;
        }
        if *mean < -1e-5 {
            *mean = *value;
        }
    }
    let entry = *value;
    *value = *predicted * RUN + (1.0 - RUN) * *mean;
    if *value > CHANGE * entry {
        *value = CHANGE * entry;
    } else if *value < entry / CHANGE {
        *value = entry / CHANGE;
    }
    if stiffer {
        *value = value.min(entry);
    }
    *value = value.max(lowest).min(1e10);
    *mean = *value * RUN + (1.0 - RUN) * *mean;
    Ok(())
}

fn logical(v: bool) -> &'static str {
    if v {
        " T"
    } else {
        " F"
    }
}

fn trust_line(w: &mut String, length: f64, sphere: f64, total: f64, plane: f64, matrices: Option<f64>) {
    let _ = write!(
        w,
        ":TRUST:  Step{} Charge{} (e) CTO{} (e) PW{} (e)",
        scientific(length, 9, 1),
        scientific(sphere, 9, 1),
        scientific(total, 9, 1),
        scientific(plane, 9, 1)
    );
    if let Some(matrices) = matrices {
        let _ = write!(w, " DM{}", scientific(matrices, 9, 1));
    }
    w.push('\n');
}

/// The first line of `case.in1` as `UnPackValues9` rewrites it.
fn in1_line(first: &str, value: f64, old: f64) -> String {
    let head: String = first.chars().chain(std::iter::repeat(' ')).take(10).collect();
    format!(
        "{head}{} Old {}",
        fixed_or_stars(value, 19, 15),
        fixed_or_stars(old, 22, 15)
    )
}

/// `case.in1` with the first line rewritten; the other lines lose blanks at their end and what stands beyond
/// column 180, as in the original.
#[must_use]
pub fn rewrite_in1(text: &str, first: &str) -> String {
    let mut out = String::from(first);
    out.push('\n');
    for line in text.lines().skip(1).take(9998) {
        let cut: String = line.chars().take(180).collect();
        out.push_str(cut.trim_end_matches(' '));
        out.push('\n');
    }
    out
}

/// A step from the packed position and residual and the stored state.
///
/// # Errors
/// If the stored state does not fit the calculation, a file of an earlier step cannot be read, the options
/// are not the template's, or no step within the bounds is found.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
pub fn step(
    layout: &Layout,
    position: &[f64],
    residual: &[f64],
    setting: &Setting,
    waves: usize,
    in1: &str,
    past: &Past,
    potentials: &Potentials,
) -> Result<Step> {
    let invalid = |text: &str| Error::Invalid(format!("multisecant mixing: {text}"));
    if setting.factor >= 1.0 || setting.factor <= 0.05 || setting.memories < 4 || (setting.factor - 0.2).abs() >= 1e-5 {
        return Err(invalid(
            "only the mixing factor 0.20 of the template and at least 4 memories are available",
        ));
    }
    let stored = &past.main.scalars;
    if stored.version != version(layout) {
        return Err(invalid(
            "case.broyd1 was written for another kind of calculation; remove the case.broyd* files",
        ));
    }
    if stored.waves as usize != waves {
        return Err(invalid(
            "the number of plane waves differs from that of the stored history; remove the case.broyd* files",
        ));
    }
    let length = position.len();
    if past.main.unpredicted.len() != length || past.main.predicted_step.len() != length {
        return Err(invalid(
            "the vectors of case.broyd1 do not have the length of the density; remove the case.broyd* files",
        ));
    }
    let limit = setting.memories.min(KEPT - 1);
    let (mut p, mut f) = (position.to_vec(), residual.to_vec());

    // The stored scalars. The third record is read in another order than it is written, as in the original:
    // the mean of the plane-wave bound and the value kept for density matrices change places at every call.
    let greed_last = stored.greed;
    let mut beta = stored.beta;
    let mut trust_factor;
    let reduction_before = stored.predicted;
    let [_, was_rejected, mut back, compensated] = stored.flags;
    let [mut sphere, mut total, mut plane, mut total_mean, mut matrices, mut plane_mean, mut sphere_mean, scale1, scale2] =
        stored.bounds;
    // the bound on the change of the density matrices, shown and followed only if there are any
    let with_matrices = layout.matrices > 0;
    let [mut greed_predicted, mut beta_predicted, mut length_predicted, atoms_predicted, mut total_predicted, mut sphere_predicted, mut plane_predicted] =
        stored.predictions;
    let mut lowest_greed = LOWEST_GREED;
    let mut trust_reduction = 1.0_f64;

    let mut w = header(
        "* Multisecant MSR1 Algorithm                         *",
        limit,
        setting.restart,
    );
    if setting.restart {
        w.push_str(":NOTE :  Forcing a restart\n");
    }
    let first_line = in1.lines().next().unwrap_or("");
    let (fermi, message) = super::elin::read(first_line);
    if let Some(message) = message {
        let _ = writeln!(w, "{message}");
    }
    w.push_str(&matrix_line(layout, &p, &f));
    let mut raw = nrm2k(&f);
    if stored.iteration > 1 && !setting.restart {
        if let Some(factor) = potentials.control(POTENTIAL, &mut w) {
            trust_reduction = (trust_reduction * factor).max(0.25);
        }
    }
    w.push_str(&residual_lines(layout, &p, &f, setting.atoms_in_cell));

    // How many memories, and which files hold them.
    let raw_before = stored.residual;
    let mut memories_last = stored.memories as usize;
    let mut iteration = stored.iteration as usize + 1;
    let mut all = (limit + 1).min(iteration);
    if memories_last < all || (memories_last == all && raw > TOLERANCE * raw_before) {
        memories_last += 1;
    } else if memories_last > all && raw < raw_before {
        memories_last -= 1;
    }
    all = memories_last.min(iteration);
    let mut skip = iteration.saturating_sub(all);
    while (past.step)(skip + 1).is_none() && all > 1 {
        all -= 1;
        skip += 1;
    }
    let count = all - 1;
    if count == 0 {
        return Err(invalid(
            "the file of the last step (case.broyd2NNN) is missing; remove the case.broyd* files",
        ));
    }
    let mut unpredicted = past.main.unpredicted.clone();
    let mut predicted_step = past.main.predicted_step.clone();
    let (mut s, mut y) = (Vec::with_capacity(count), Vec::with_capacity(count));
    for n in 1..=count {
        let bytes = (past.step)(skip + n).ok_or_else(|| invalid("a file of an earlier step is missing"))?;
        let (position, minus_residual) = read_step(&bytes)?;
        if position.len() != length || minus_residual.len() != length {
            return Err(invalid(
                "a file of an earlier step does not have the length of the density",
            ));
        }
        s.push(position);
        y.push(minus_residual);
    }
    let fraction = raw / raw_before;
    let mut stiffer = was_rejected;

    // A residual that rose much: step back, or reject the last step.
    let mut reject = false;
    let mut straight = false;
    if fraction > TOLERANCE && (setting.restart || setting.step_limit.is_some()) {
        return Err(Error::Invalid(
            "the residual rose much in the step after a restart from a converged density; this case is not migrated"
                .into(),
        ));
    }
    if fraction > TOLERANCE {
        stiffer = true;
        if fraction > REJECT && (was_rejected || back) {
            back = true;
            straight = true;
            trust_reduction = (trust_reduction * 0.35).max(0.25);
        } else if fraction > REJECT && iteration > 2 {
            reject = true;
            back = false;
            raw = raw_before;
        } else if back {
            back = false;
        } else {
            back = true;
            raw = raw_before;
        }
    } else {
        back = false;
    }
    let _ = writeln!(
        w,
        ":INFOF Fractnow,Tolerror,TolReject,qtot{}{}{}{}{}{}{}",
        fixed_or_stars(fraction, 10, 3),
        fixed_or_stars(TOLERANCE, 10, 3),
        fixed_or_stars(REJECT, 10, 3),
        fixed_or_stars(setting.distance, 10, 3),
        logical(stiffer),
        logical(reject),
        logical(back)
    );
    let mut file = Some((skip + count + 1, write_step(&p, &f)));
    let mut step = vec![0.0; length];
    let mut reduction = 1.0_f64;
    let mut info = [0.0, fraction, reduction_before, 0.0];
    let mut greed = greed_last;
    let mut used;
    let mut mode = "      ";
    let mut scheme = "MSEC3";
    if reject {
        file = None;
        let gradient = reduction_before - 1.0;
        let curvature = fraction - reduction_before;
        let part = (-gradient / (2.0 * curvature)).clamp(0.1, 0.5);
        reduction = 1.0 + gradient * part + 0.5 * curvature * part * part;
        info[3] = reduction;
        let last = count - 1;
        for k in 0..length {
            step[k] = (p[k] - s[last][k]) * part;
            f[k] = -y[last][k];
        }
        p.clone_from(&s[last]);
        info[0] = greed;
        mode = "BackTr";
        scheme = "BACK ";
    } else if back {
        let last = count - 1;
        std::mem::swap(&mut s[last], &mut p);
        for k in 0..length {
            let t = -y[last][k];
            y[last][k] = -f[k];
            f[k] = t;
        }
        mode = "BackTr";
    }
    for n in 0..count {
        axpy(-1.0, &p, &mut s[n]);
        axpy(1.0, &f, &mut y[n]);
    }
    let delete = (iteration >= KEPT).then(|| iteration - KEPT + 1);

    // The histories: one entry per iteration and one for this step.
    let entries = iteration;
    let mut step_limit = length_predicted;
    let mut lists: [Vec<f64>; 8] = [
        vec![greed_last; entries + 1],
        vec![greed_last; entries + 1],
        vec![1.0; entries + 1],
        vec![1.0; entries + 1],
        vec![step_limit; entries + 1],
        vec![1.0; entries + 1],
        vec![0.035 * nrm2k(&f); entries + 1],
        vec![1.0; entries + 1],
    ];
    for (list, kept) in lists.iter_mut().zip(&past.histories.0) {
        if kept.len() < entries {
            break;
        }
        list[..entries].copy_from_slice(&kept[..entries]);
    }
    let [mut greeds, mut trust_greeds, mut reductions, mut predictions, mut limits, mut lambdas, mut magnitudes, mut betas] =
        lists;
    let now = entries;
    let before = entries - 1;
    greeds[before] = greed_last;
    predictions[before] = reduction_before;
    w.push_str("\nStep History\n");
    w.push_str("        Dmix         Dmixt        Red     Pred      Step      Lambda    MagAbs    Beta\n");
    for j in (entries + 1).saturating_sub(all).max(1)..=entries {
        let _ = write!(
            w,
            "{j:3}{}{}",
            scientific(greeds[j - 1], 13, 4),
            scientific(trust_greeds[j - 1], 13, 4)
        );
        for list in [&reductions, &predictions, &limits, &lambdas, &magnitudes, &betas] {
            w.push_str(&scientific(list[j - 1], 10, 2));
        }
        w.push('\n');
    }
    let mut lambda = if entries > 1 { lambdas[before] } else { 1.0 };
    if lambda < 1e-3 {
        lambda = 1.0;
    }
    step_limit = limits[before];
    let full = nrm2k(&f);
    let direction_line = |w: &mut String, info: &[f64; 4], count: usize, beta: f64| {
        if limit < 10 {
            let _ = write!(w, ":DIRM :  MEMORY {count:2}/{limit:1}  RED ");
        } else {
            let _ = write!(w, ":DIRM :  MEMORY {count:2}/{limit:2} RED ");
        }
        let _ = write!(
            w,
            "{} PRED {} NEXT {}",
            fixed_or_stars(info[1], 5, 2),
            fixed_or_stars(info[2], 5, 2),
            fixed_or_stars(info[3], 5, 2)
        );
        if (beta - 1.0).abs() > 1e-6 {
            let _ = writeln!(w, " BETA {}", fixed_or_stars(beta, 5, 2));
        } else {
            w.push('\n');
        }
    };
    let control = |length: f64| Control {
        fast: false,
        test_length: true,
        standard: true,
        length,
        full,
    };
    let no_bounds = Bounds::start(setting.atoms_in_cell);
    let mut limited = false;
    let mut regularization = REGULARIZATION;
    let mut mode_name = "MSR";
    let mut use_trust = true;

    if reject {
        // The rejected step is left out; a part of the step before it is taken again.
        iteration -= 1;
        let new_limit = nrm2(&step) / full;
        let mut change_factor = 1.0;
        if step_limit / CHANGE > new_limit {
            change_factor = 1.0 / CHANGE;
            step_limit /= CHANGE;
        } else if step_limit > new_limit {
            change_factor = new_limit / step_limit;
            step_limit = new_limit;
        }
        if step_limit > 0.25 {
            change_factor = (change_factor * 0.25 / step_limit).max(0.25);
            step_limit = 0.25;
        }
        length_predicted = step_limit;
        total *= change_factor;
        if with_matrices {
            matrices *= change_factor;
        }
        plane *= change_factor;
        sphere *= change_factor;
        trust_line(
            &mut w,
            step_limit,
            sphere,
            total,
            plane,
            with_matrices.then_some(matrices),
        );
        limits[now] = step_limit.min(limits[before]);
        limits[before] = limits[now];
        magnitudes[before] = limits[before] * full;
        magnitudes[now] = magnitudes[before];
        direction_line(&mut w, &info, count, beta);
        trust_factor = 1.0;
        while step_allowed(layout, &control(step_limit), &no_bounds, &step, trust_factor).is_some() {
            limited = true;
            trust_factor /= 1.05;
            if trust_factor < 1e-6 {
                return Err(invalid("no feasible Pratt step"));
            }
        }
        if trust_factor < 1.0 {
            scal(trust_factor, &mut step);
        }
        axpy(1.0, &p, &mut step);
        used = greed;
    } else {
        if entries <= 2 {
            stiffer = false;
        }
        // ReNorm: every difference of residuals gets the length one.
        let mut scales = vec![1.0; count];
        for n in 0..count {
            let t = 1.0 / nrm2k(&y[n]);
            scales[n] /= t;
            scal(t, &mut y[n]);
            scal(t, &mut s[n]);
        }
        let full_now = full;
        let (yy, ss, sy) = products(&y, &s);
        let _ = writeln!(w, ":NOTE :  Number of Memory Steps {count:4} Skipping {skip:4}");

        // EstSLam: an estimate of the weight of S.
        lambda = 1.0;
        if count > 1 {
            let mut t = vec![0.0; count];
            add_products(1.0, &y, &f, &mut t);
            let t1 = nrm2(&t);
            let mut t = vec![0.0; count];
            add_products(1.0, &s, &f, &mut t);
            let t2 = nrm2(&t);
            let (syy, sys, sss) = (yy.frobenius(), sy.frobenius(), ss.frobenius());
            lambda = ((t1 / t2).sqrt() + (syy / sys).sqrt() + (syy / sss).sqrt()) / 3.0;
            w.push_str(":INFOSL ,t1/t2,syy/sys,sqrt(syy/sss)");
            for v in [t1, t2, t1 / t2, syy, sys, syy / sys, syy, sss, syy / sss] {
                w.push_str(&fixed_or_stars(v, 10, 3));
            }
            w.push('\n');
        }
        // ModeSwitch.
        mode_name = "MSD";
        if count < 2 {
            lambda = lambda.max(1.0);
            lambdas[now] = lambda;
        } else {
            lambdas[now] = lambda;
            lambda = run_mean(&lambdas, RUN);
            let highest = lambda.max(1.0);
            lambda = bracket(highest, &sy, &yy)?.max(0.0);
            let (sum_s, sum_y): (f64, f64) = (ss.diagonal().sum(), yy.diagonal().sum());
            let ratio = sum_s * lambda * lambda / sum_y;
            mode_name = if ratio > 1.0 {
                "MSE"
            } else if lambda < 1.0 {
                "MSD"
            } else {
                "MSR"
            };
        }
        // SetDiag: a second scaling, and the regularization from the largest singular value.
        for j in 0..count {
            let t2 = (yy[(j, j)] + lambda * sy[(j, j)]).abs();
            let t3 = t2.sqrt();
            let t1 = t3 / (t2 + 1e-16);
            scales[j] *= t3;
            scal(t1, &mut y[j]);
            scal(t1, &mut s[j]);
        }
        let (yy, ss, sy) = products(&y, &s);
        let weighted = Matrix::from_fn(count, |i, j| yy[(i, j)] + sy[(i, j)] * lambda);
        regularization = REGULARIZATION * singular_values(&weighted).into_iter().fold(f64::NEG_INFINITY, f64::max);
        if with_matrices {
            // how much of every memory is density and how much density matrix
            w.push_str("\nDecomposed Diagonal  YY                            SS\n");
            w.push_str("MEM:        DENS       ORB              ALL        DENS        ORB\n");
            let part = layout.length..layout.length + layout.matrices;
            for j in 0..count {
                let of_s = nrm2(&s[j][part.clone()]).powi(2);
                let of_y = nrm2(&y[j][part.clone()]).powi(2);
                let (all_y, all_s) = (yy[(j, j)], ss[(j, j)]);
                let _ = writeln!(
                    w,
                    "{:3}  {}{}   {}{}{}",
                    j + 1,
                    fixed_or_stars(all_y - of_y, 12, 6),
                    fixed_or_stars(of_y, 12, 6),
                    fixed_or_stars(all_s, 12, 6),
                    fixed_or_stars((all_s - of_s) / all_s, 12, 6),
                    fixed_or_stars(of_s / all_s, 12, 6)
                );
            }
        }
        let memory = Memory {
            y,
            s,
            yy,
            ss,
            sy,
            lambda,
        };

        // HistBound: what greed, weight of the memories and step length the last step should have had.
        if count == 1 {
            let (a, b) = if compensated {
                (&memory.y[0][layout.plane..], &memory.s[0][layout.plane..])
            } else {
                (&memory.y[0][..], &memory.s[0][..])
            };
            let (syt, yyt) = (dotk(a, b), nrm2k(a).powi(2));
            greed_predicted = (syt / yyt).abs().min(setting.factor);
            lowest_greed = greed_predicted.min(lowest_greed);
            let _ = writeln!(w, "{}{}", list_real(greed_last), list_real(greed_predicted));
            greed_predicted = (greed_last * 3.0).min(greed_predicted);
        } else {
            let explained = memory.explained(&unpredicted);
            greed_predicted = dotk(&explained, &unpredicted).abs() / nrm2k(&explained).powi(2);
        }
        let mut old: Vec<f64> = if back {
            f.clone()
        } else {
            let (last, scale) = (&memory.y[count - 1], scales[count - 1]);
            f.iter().zip(last).map(|(a, b)| a - b * scale).collect()
        };
        let full_old = nrm2k(&old);
        if count > 1 {
            for (a, b) in old.iter_mut().zip(&unpredicted) {
                *a -= b;
            }
            let explained = memory.explained(&predicted_step);
            beta_predicted = dotk(&explained, &old).abs() / nrm2k(&explained).powi(2);
        } else {
            beta_predicted = 1.0;
        }
        let weight = beta_predicted.min(1.0);
        let estimate: Vec<f64> = predicted_step
            .iter()
            .zip(&unpredicted)
            .map(|(sp, yu)| sp * weight + yu * greed_predicted)
            .collect();
        length_predicted = nrm2k(&estimate);
        let c = change(layout, &estimate);
        (total_predicted, plane_predicted, sphere_predicted) = (c.total, c.plane, c.sphere);
        let _ = writeln!(
            w,
            "\n:PREDicted Charge, CTotal, PW Trust{}{}{}",
            scientific(sphere_predicted, 11, 2),
            scientific(total_predicted, 11, 2),
            scientific(plane_predicted, 11, 2)
        );
        length_predicted = length_predicted * 0.5 * (1.0 / full_old + 1.0 / full_now);
        if count > 1 {
            greed_predicted = greed_predicted * 0.5 * (1.0 + full_old / full_now);
        } else {
            length_predicted = (2.0 * greed_predicted).min(0.25).min(length_predicted);
        }
        let _ = writeln!(
            w,
            ":PREDicted DMix, Beta, BLim        {}{}{}",
            scientific(greed_predicted, 11, 2),
            scientific(beta_predicted, 11, 2),
            scientific(length_predicted, 11, 2)
        );

        // LimitDMIX8n: the eigenvalues for the user, the projection on the memories, greed and weight.
        let m = count;
        let of_sy = eigenvalues(&memory.sy)?;
        let mut of_yy: Vec<f64> = eigenvalues(&memory.yy)?.iter().map(|v| v.0).collect();
        let mut of_ss: Vec<f64> = eigenvalues(&memory.ss)?.iter().map(|v| v.0).collect();
        let weighted = Matrix::from_fn(m, |i, j| memory.yy[(i, j)] + memory.sy[(i, j)] * lambda);
        let of_both = eigenvalues(&weighted)?;
        let _ = writeln!(
            w,
            "\nEigenvalues, unscaled except for SY+YY with Slambda={} Ylambda={}",
            fixed_or_stars(lambda, 10, 5),
            fixed_or_stars(1.0, 10, 5)
        );
        w.push_str("   #     SY Real       SY Imag         SS            YY        SY+YY Real     SY+YY Imag\n");
        of_yy.sort_by(|a, b| b.total_cmp(a));
        of_ss.sort_by(|a, b| b.total_cmp(a));
        let mut order: Vec<usize> = (0..m).collect();
        order.sort_by(|&a, &b| of_both[a].0.total_cmp(&of_both[b].0));
        let (mut largest, mut at) = (1e-12_f64, None);
        for j in 0..m {
            let jj = order[m - 1 - j];
            let _ = write!(w, "{:4}", j + 1);
            for v in [of_sy[j].0, of_sy[j].1, of_ss[j], of_yy[j], of_both[jj].0, of_both[jj].1] {
                w.push_str(&scientific(v, 14, 5));
            }
            w.push('\n');
            if of_both[j].1.abs() > largest {
                at = Some(j);
                largest = of_both[j].1.abs();
            }
        }
        if let Some(j) = at {
            let _ = writeln!(
                w,
                ":SImag Max {}{}",
                scientific(of_both[j].0, 14, 4),
                scientific(of_both[j].1, 14, 4)
            );
        }
        w.push('\n');
        // FprojmemR1m: the weights of the memories that explain the residual, and what they leave.
        let mut ytf = vec![0.0; m];
        add_products(1.0, &memory.y, &f, &mut ytf);
        let projection: Vec<f64> = if m > 1 {
            let of_products = singular_values(&memory.yy);
            add_products(lambda, &memory.s, &f, &mut ytf);
            let d = svd(&weighted);
            let mut rotated = d.u.apply_transposed(&ytf);
            let d2 = regularization * regularization;
            let filter = |v: f64| v / (v * v + d2);
            let (mut rank, mut rank_products) = (0.0, 0.0);
            for j in 0..m {
                rotated[j] *= filter(d.values[j]);
            }
            let projection = d.v.apply(&rotated);
            for j in 0..m {
                let weight = filter(d.values[j]) * d.values[j];
                let _ = writeln!(
                    w,
                    ":SING : Singular value {}  Weight {}  Projection {}",
                    scientific(d.values[j], 10, 3),
                    scientific(weight, 10, 3),
                    scientific(rotated[j], 10, 3)
                );
                rank += weight;
                rank_products += of_products[j] * filter(of_products[j]);
            }
            let (digits, gap) = if m < 10 { (1, " ") } else { (2, "") };
            let _ = writeln!(
                w,
                "\n:RANK :  ACTIVE {}/{m:digits$} {gap}= {} % ; YY RANK {}/{m:digits$} {gap}= {} %",
                fixed_or_stars(rank, 6, 2),
                fixed_or_stars(rank / m as f64 * 100.0, 6, 2),
                fixed_or_stars(rank_products, 6, 2),
                fixed_or_stars(rank_products / m as f64 * 100.0, 6, 2)
            );
            projection
        } else {
            vec![ytf[0] / memory.yy[(0, 0)]]
        };
        let defined = nrm2k(&f);
        step.clone_from(&f);
        add_columns(-1.0, &memory.y, &projection, &mut step);
        let left = nrm2k(&step);
        let product = dotk(&step, &f);
        unpredicted.clone_from(&step);
        predictions[before] = reduction_before;
        reductions[before] = fraction;
        let greed_entry = greed_last;
        let highest = (setting.factor * 1.0 / 0.2).max(0.1);
        greed = greed_last;
        if greed_predicted > -0.0001 {
            greed = greed_predicted;
        } else {
            greed /= 1.5;
            greed_predicted = greed;
        }
        greeds[now] = greed;
        if m > 1 {
            greed = run_mean(&greeds, RUN);
            if greed > greed_entry {
                greed = greed.min(greed_entry * CHANGE);
            } else if greed < greed_entry {
                greed = greed.max(greed_entry / CHANGE);
            }
        } else {
            let v = greed.min(highest).max(lowest_greed);
            greeds.fill(v);
        }
        if stiffer {
            greed = greed_last.min(greed);
        }
        greed = highest.min(greed).max(lowest_greed);
        greeds[now] = greed;
        let beta_entry = beta;
        beta_predicted += 0.1;
        let candidate = beta_predicted * 0.75 + beta * 0.25;
        if candidate < beta {
            beta = 0.10_f64.max(candidate).max(beta / CHANGE);
        } else if candidate > beta {
            beta = 1.0_f64.min(candidate).min(beta * CHANGE);
        }
        if stiffer {
            beta = beta_entry.min(beta);
        }
        if (beta - 1.0).abs() > 1e-3 {
            let _ = writeln!(w, ":DLIM :  Beta Active{}", scientific(beta, 11, 3));
        }
        let rest = 1.0 - beta;
        let squared = rest * rest * defined * defined + 2.0 * beta * rest * product + beta * beta * left * left;
        reduction = squared.sqrt() / defined;
        info[2] = reduction_before;
        info[3] = reduction;
        predictions[now] = reduction;
        betas[now] = beta;

        // BLimTrust: the bound on the length of the step, and the bounds on the charges moved.
        let limit_entry = if limits[before] < -1e-5 { 1.0 } else { limits[before] };
        greeds[now] = greed;
        if length_predicted > 1e-4 {
            step_limit = length_predicted.max(STEP_LOW);
        } else if fraction < 1.0 {
            step_limit = limits[before];
        } else {
            step_limit = limits[before] / fraction;
        }
        step_limit = step_limit.max(STEP_LOW);
        limits[now] = step_limit;
        magnitudes[now] = step_limit * full_now;
        let by_magnitude = run_mean(&magnitudes, RUN) / full_now;
        let by_limit = run_mean(&limits, RUN);
        step_limit = (0.5 * (by_limit + by_magnitude)).clamp(STEP_LOW, STEP_HIGH);
        if stiffer && limit_entry > 1e-6 {
            let scaled = limit_entry * full_old / full_now;
            step_limit = limit_entry.min(scaled).min(step_limit).min(by_limit).min(by_magnitude);
        }
        let scaled = limit_entry * full_old / full_now;
        let limit_entry = limit_entry.max(scaled);
        if step_limit > limit_entry * CHANGE {
            step_limit = limit_entry * CHANGE;
        }
        if step_limit < limit_entry / CHANGE {
            step_limit = limit_entry / CHANGE;
        }
        step_limit *= trust_reduction;
        greed *= trust_reduction;
        for (sp, yu) in predicted_step.iter_mut().zip(&unpredicted) {
            *sp = yu * greed + beta * *sp;
        }
        let c = change(layout, &predicted_step);
        (total_predicted, plane_predicted, sphere_predicted) = (c.total, c.plane, c.sphere);
        follow(&mut total, &mut total_mean, &mut total_predicted, 1e-5, stiffer)?;
        follow(&mut plane, &mut plane_mean, &mut plane_predicted, 1e-5, stiffer)?;
        follow(&mut sphere, &mut sphere_mean, &mut sphere_predicted, 1e-5, stiffer)?;
        if with_matrices {
            // the bound starts from the mean that was stored; the mean it leads to is not kept
            let (mut mean, mut predicted) = (matrices, c.matrices);
            follow(&mut matrices, &mut mean, &mut predicted, 1e-5, stiffer)?;
        }
        if let Some(given) = setting.step_limit {
            step_limit = given;
        }
        trust_line(
            &mut w,
            step_limit,
            sphere,
            total,
            plane,
            with_matrices.then_some(matrices),
        );
        limits[now] = step_limit;
        magnitudes[now] = step_limit * full_now;

        // Prediction: the reduction of the residual that the step promises.
        let predict = |weights: &[f64], factor: f64| {
            let mut left = f.clone();
            add_columns(-factor, &memory.y, weights, &mut left);
            nrm2k(&left) / full_now
        };
        reduction = predict(&projection, beta);
        info[3] = reduction;
        predictions[now] = reduction;
        // MSEC8: the step.
        scal(greed, &mut step);
        predicted_step.fill(0.0);
        add_columns(1.0, &memory.s, &projection, &mut predicted_step);
        axpy(beta, &predicted_step, &mut step);
        scheme = "MSR1 ";

        // TrustStep: if the step is too long, the part of the memories is damped until it fits.
        let golden = 2.0 / (1.0 + 5.0_f64.sqrt());
        let rest = 1.0 - golden;
        trust_factor = 1.0;
        let mut trust_greed = greed;
        if mode != "BackTr" {
            mode = "Newton";
        }
        let allowed = |v: &[f64]| step_allowed(layout, &control(step_limit), &no_bounds, v, 1.0).is_none();
        if !allowed(&step) {
            limited = true;
            let full_step = step.clone();
            let mut of_memories = vec![0.0; length];
            add_columns(beta, &memory.s, &projection, &mut of_memories);
            let predicted_length = nrm2k(&of_memories);
            let mut trial = |d: f64, step: &mut Vec<f64>| {
                let (damped, weights) = memory.damped(&projection, d, beta);
                *step = damped;
                trust_greed = (greed * (nrm2(step) / predicted_length)).max(1e-8);
                axpy(trust_greed, &unpredicted, step);
                weights
            };
            let (mut increment, mut tries, mut d, mut bad) = (0.25_f64, 0, 0.0_f64, 0.0_f64);
            let mut good;
            loop {
                increment *= 1.1;
                d += increment;
                tries += 1;
                trial(d, &mut step);
                if allowed(&step) {
                    good = d;
                    break;
                }
                bad = d;
                if tries > 200 {
                    return Err(invalid(
                        "no step within the trust region was found; the original falls back to a straight step \
                         here, which is not available yet",
                    ));
                }
            }
            loop {
                d = good * golden + rest * bad;
                tries += 1;
                trial(d, &mut step);
                if allowed(&step) {
                    good = d;
                } else {
                    bad = d;
                }
                increment = (good - bad).abs();
                d = good;
                if increment < 1e-14_f64.max(d * 1e-14) || tries > 300 {
                    break;
                }
            }
            let weights = trial(d, &mut step);
            reduction = predict(&weights, 1.0);
            info[3] = reduction;
            predictions[now] = reduction;
            let _ = writeln!(
                w,
                ":DTRUS:  Lambda {} Increment {} Iterations {tries:5} DMIX {}",
                scientific(d, 11, 3),
                scientific(increment, 11, 3),
                scientific(trust_greed, 11, 3)
            );
            trust_factor = nrm2(&step) / nrm2(&full_step);
            mode = if mode == "BackTr" { "LMBack" } else { "LMStep" };
            if trust_factor < 1e-6 {
                return Err(invalid("no feasible step small enough, check RMT and model"));
            }
        }
        direction_line(&mut w, &info, count, beta);
        if limited {
            w.push_str(":NOTE :  Limited by Atoms F by Step T\n\n");
        }
        if trust_factor < 1e-3 {
            w.push_str(":WARNING, small trust region step, could be a problem\n");
        }
        info[0] = nrm2k(&step) / nrm2k(&f);
        axpy(1.0, &p, &mut step);
        used = greed;
        trust_greeds[now] = trust_greed;
    }

    if straight {
        // A second failure in a row: a straight step from the position before.
        back = false;
        w.push_str(":NOTE :  :INFO: Pratt in use\n");
        if setting.charge_error > 0.5 {
            greed = (greed / 3.0).min(0.01);
        }
        greed = greed.max(lowest_greed);
        scheme = "PRATT";
        use_trust = false;
        used = greed;
        step_limit = step_limit.max(greed);
        if step_limit < 1e-5 {
            step_limit = greed * 1.5;
        }
        while step_allowed(layout, &control(step_limit), &no_bounds, &f, used).is_some() {
            limited = true;
            used /= 1.05;
            if used < 1e-6 {
                return Err(invalid("no feasible Pratt step"));
            }
        }
        step.clone_from(&p);
        axpy(used, &f, &mut step);
        let mut means = Bounds {
            total,
            plane,
            sphere,
            total_mean,
            plane_mean,
            sphere_mean,
        };
        means.after_step(layout, &step, &p);
        (total_mean, plane_mean, sphere_mean) = (means.total_mean, means.plane_mean, means.sphere_mean);
        if with_matrices && matrices < -1e-3 {
            matrices = plane;
        }
        trust_line(
            &mut w,
            step_limit,
            sphere,
            total,
            plane,
            with_matrices.then_some(matrices),
        );
        info[0] = greed;
    }
    let new = step;
    w.push_str(&metrics(layout, &p, &f, &new, greed, scheme));
    greeds[now] = greed;
    if reject {
        // The greed of a damped step is not set on this way; the original then stores the greed.
        trust_greeds[now] = greed;
    }
    predictions[now] = reduction;
    for i in (0..now).rev() {
        for list in [
            &mut greeds,
            &mut trust_greeds,
            &mut reductions,
            &mut predictions,
            &mut lambdas,
            &mut magnitudes,
            &mut betas,
        ] {
            if list[i] < 0.0 {
                list[i] = list[i + 1];
            }
        }
        if limits[i] < 0.0 {
            limits[i] = if limits[i + 1] > 0.0 {
                limits[i + 1]
            } else {
                magnitudes[i] / full
            };
        }
    }
    lambdas[now] = lambda;
    let histories = Histories([
        greeds,
        trust_greeds,
        reductions,
        predictions,
        limits,
        lambdas,
        magnitudes,
        betas,
    ]);

    let name: String = if use_trust && !scheme.starts_with("PRA") && !scheme.starts_with("BAC") {
        format!("{mode_name}{}", &scheme[3..])
    } else {
        scheme.to_string()
    };
    let limit_text = if limited {
        " Step           "
    } else {
        "                "
    };
    let greed_shown = if use_trust { greed } else { used };
    let mix_line = if use_trust {
        format!(
            ":MIX  :  {name:5}  REGULARIZATION: {} GREED:{}  {mode}{}{}{limit_text}",
            scientific(regularization, 9, 2),
            fixed_or_stars(greed_shown, 8, 5),
            fixed_or_stars(trust_factor, 5, 2),
            fixed_or_stars(info[0], 8, 4)
        )
    } else {
        format!(
            ":MIX  :  {name:5}  REGULARIZATION: {} GREED:{} {limit_text}",
            scientific(regularization, 9, 2),
            fixed_or_stars(greed_shown, 8, 5)
        )
    };
    let scalars = Scalars {
        greed,
        iteration: iteration as i32,
        waves: waves as i32,
        version: version(layout),
        beta,
        trust_factor,
        predicted: reduction,
        flags: [false, reject, back, false],
        bounds: [
            sphere,
            total,
            plane,
            total_mean,
            plane_mean,
            matrices,
            sphere_mean,
            scale1,
            scale2,
        ],
        predictions: [
            greed_predicted,
            beta_predicted,
            length_predicted,
            atoms_predicted,
            total_predicted,
            sphere_predicted,
            plane_predicted,
        ],
        residual: raw,
        memories: memories_last as i32,
    };
    let value = if fraction > TOLERANCE { fermi.old } else { fermi.current };
    Ok(Step {
        position: new,
        greed: greed_shown,
        text: w,
        mix_line,
        main: Main {
            scalars,
            unpredicted,
            predicted_step,
        },
        histories,
        file,
        delete,
        in1_line: in1_line(first_line, value, fermi.old),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn running_mean_and_bound() {
        assert_eq!(run_mean(&[-1.0, 2.0, -1.0, 4.0], 0.5), 3.0);
        assert_eq!(run_mean(&[-1.0], 0.5), -1.0);
        assert_eq!(run_mean(&[1.0, 2.0, 4.0], 0.25), (1.0 * 0.25 + 2.0 * 0.75) * 0.25 + 3.0);
        // A bound that is not set takes the mean; one that is set moves at most by a factor of two.
        let (mut value, mut mean, mut predicted) = (-1.0, 0.3, 0.1);
        follow(&mut value, &mut mean, &mut predicted, 1e-5, false).expect("set");
        assert_eq!((value, mean), (0.2, 0.25));
        let (mut value, mut mean, mut predicted) = (0.1, 1.0, 1.0);
        follow(&mut value, &mut mean, &mut predicted, 1e-5, false).expect("set");
        assert_eq!((value, mean), (0.2, 0.6));
        let (mut value, mut mean, mut predicted) = (0.1, 1.0, 1.0);
        follow(&mut value, &mut mean, &mut predicted, 1e-5, true).expect("set");
        assert_eq!(value, 0.1);
        let (mut value, mut mean, mut predicted) = (-1.0, -1.0, -1.0);
        assert!(follow(&mut value, &mut mean, &mut predicted, 1e-5, false).is_err());
    }

    #[test]
    fn filtered_inverse_is_the_inverse_without_filter() {
        let a = Matrix::from_fn(3, |i, j| [[4.0, 1.0, 0.0], [1.0, 3.0, 1.0], [0.5, 1.0, 2.0]][i][j]);
        let unit = a.times(&filtered_inverse(&a, 0.0));
        for i in 0..3 {
            for j in 0..3 {
                assert!((unit[(i, j)] - f64::from(u8::from(i == j))).abs() < 1e-14);
            }
        }
        // With a filter far above the singular values nothing is left.
        assert!(filtered_inverse(&a, 1e8).frobenius() < 1e-14);
    }

    #[test]
    fn bracket_finds_where_the_matrix_stops_being_positive() {
        // yy + x sy = [[1, x], [x, 1]] after scaling: positive up to x = 1.
        let yy = Matrix::from_fn(2, |i, j| f64::from(u8::from(i == j)));
        let sy = Matrix::from_fn(2, |i, j| f64::from(u8::from(i != j)));
        assert_eq!(bracket(0.5, &sy, &yy).expect("converges"), 0.5);
        let x = bracket(3.0, &sy, &yy).expect("converges");
        assert!((x - 1.0).abs() < 1e-9, "{x}");
    }

    #[test]
    fn first_line_of_in1() {
        let line = in1_line(
            "WFFIL  EF=.36945094834813285033 Old 0.3791107438444 0.36",
            0.369_450_948_348_132_85,
            0.379_110_743_844_4,
        );
        assert_eq!(line, "WFFIL  EF=  0.369450948348133 Old      0.379110743844400");
        let text = "first\n 7.00     10   6   ELPA   \nK-VECTORS FROM UNIT:4\n";
        assert_eq!(
            rewrite_in1(text, &line),
            format!("{line}\n 7.00     10   6   ELPA\nK-VECTORS FROM UNIT:4\n")
        );
    }
}
