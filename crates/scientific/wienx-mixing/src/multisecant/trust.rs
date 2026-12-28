//! Measures and bounds of a step: `WhatTrust`, `SphereC`, `PostTrust`, `StepOK`, `stepbound8`, `WriteMetrics`,
//! for a calculation without moving atoms.

use super::blas::nrm2;
use super::pack::{sqrt_four_pi, Layout};
use std::fmt::Write as _;
use wienx_core::fortran::{fixed_or_stars, scientific};

/// What a step changes, in electrons (`WhatTrust`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Change {
    /// Sum over all atoms of the charge moved in their spheres (`CTO_step`).
    pub total: f64,
    /// The largest change of the low plane waves (`PW_step`).
    pub plane: f64,
    /// The largest charge moved in one sphere (`Chg_step`).
    pub sphere: f64,
    /// The sum of the absolute changes of the entries of the density matrices (`DM_Step`).
    pub matrices: f64,
}

/// The change that `step` (a difference of packed vectors) makes.
#[must_use]
pub fn change(layout: &Layout, step: &[f64]) -> Change {
    let scales = layout.low_wave_scales();
    let mut plane = if layout.spins == 2 { 0.0 } else { f64::NEG_INFINITY };
    if layout.spins == 2 {
        // Both spins count with the sum of their absolute changes.
        let down = &step[layout.plane / 2..];
        for ((s, t), w) in step.iter().zip(down).zip(scales) {
            plane = plane.max((s.abs() + t.abs()) * w);
        }
    } else {
        for (s, w) in step.iter().zip(scales) {
            plane = plane.max((s * w).abs());
        }
    }
    let pi4 = sqrt_four_pi();
    let plane = plane * (layout.plane_scale / (pi4 * pi4));
    let mut at = layout.plane;
    let mut moved = vec![0.0_f64; layout.spheres.len()];
    for spin in 0..layout.spins {
        for (sphere, total) in layout.spheres.iter().zip(&mut moved) {
            let w = sphere.charge_weights();
            let mut most = 0.0_f64;
            for _ in 0..sphere.harmonics {
                let mut t = 0.0;
                for j in 0..sphere.points {
                    t += step[at + j].abs() * w[j];
                }
                at += sphere.points;
                most = most.max(t);
            }
            if spin == 0 {
                *total = most;
            } else {
                *total += most;
            }
        }
    }
    let (mut largest, mut sum) = (-1.0_f64, 0.0_f64);
    for (sphere, moved) in layout.spheres.iter().zip(&moved) {
        largest = largest.max(moved.abs());
        sum += moved * f64::from(sphere.multiplicity);
    }
    Change {
        total: sum.abs(),
        plane,
        sphere: largest.abs(),
        matrices: step
            .get(layout.length..layout.length + layout.matrices)
            .map_or(0.0, |part| part.iter().fold(0.0, |sum, v| sum + v.abs())),
    }
}

/// The bounds on a step and their running means (`CTO`, `PW`, `Chg` and the `_ave` values of the original).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bounds {
    /// Bound on [`Change::total`].
    pub total: f64,
    /// Bound on [`Change::plane`].
    pub plane: f64,
    /// Bound on [`Change::sphere`].
    pub sphere: f64,
    /// Running mean of the total change of the steps taken; negative: none yet.
    pub total_mean: f64,
    /// Running mean of the plane-wave change.
    pub plane_mean: f64,
    /// Running mean of the largest sphere change.
    pub sphere_mean: f64,
}

impl Bounds {
    /// The starting values (`GetOpts` on its first call): they grow with the number of atoms in the cell.
    #[must_use]
    pub fn start(atoms_in_cell: u32) -> Self {
        let n = f64::from(atoms_in_cell);
        let (plane, total, sphere) = ((0.115 + 0.0115 * n).max(0.2), (0.0375 * n).max(0.2), 0.0325);
        Bounds {
            total,
            plane,
            sphere,
            total_mean: total,
            plane_mean: plane,
            sphere_mean: sphere,
        }
    }

    /// `PostTrust`: the means take in the step from `position` to `new`.
    pub fn after_step(&mut self, layout: &Layout, new: &[f64], position: &[f64]) {
        let step: Vec<f64> = new.iter().zip(position).map(|(a, b)| a - b).collect();
        let c = change(layout, &step);
        let mean = |old: f64, now: f64| if old > 1e-8 { 0.5 * (old + now) } else { now };
        self.total_mean = mean(self.total_mean, c.total);
        self.plane_mean = mean(self.plane_mean, c.plane);
        self.sphere_mean = mean(self.sphere_mean, c.sphere);
    }
}

/// Which bound stopped a step.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Limit {
    /// The length of the step (`StepLimit`).
    Step,
    /// The total charge moved in the spheres (`CTOLimit`).
    Total,
    /// The change of the low plane waves (`PWLimit`).
    Plane,
    /// The charge moved in one sphere (`CharLimit`).
    Sphere,
}

/// The mode of the step control: `Standard` tests the length only.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Control {
    /// `FastMode`: no test at all.
    pub fast: bool,
    /// `DoStepL` (off with the option `NOTR`).
    pub test_length: bool,
    /// `Standard`.
    pub standard: bool,
    /// `BLim`: the length allowed, as a fraction of the full residual.
    pub length: f64,
    /// `FullPratt`: the norm of the full residual.
    pub full: f64,
}

/// `StepOK`: whether `factor` times `step` stays within the bounds; if not, the bound that it breaks.
#[must_use]
pub fn step_allowed(layout: &Layout, control: &Control, bounds: &Bounds, step: &[f64], factor: f64) -> Option<Limit> {
    if control.fast || !control.test_length {
        return None;
    }
    if nrm2(step) * factor > control.length * control.full {
        return Some(Limit::Step);
    }
    if control.standard {
        return None;
    }
    let c = change(layout, step);
    if c.plane * factor > bounds.plane {
        Some(Limit::Plane)
    } else if c.total * factor > bounds.total {
        Some(Limit::Total)
    } else if c.sphere * factor > bounds.sphere {
        Some(Limit::Sphere)
    } else {
        None
    }
}

/// `stepbound8`: the mixing factor of a first, straight step, from the factor of the input, the charge distance
/// and the lower bound `base` (`dmixbase`). `transition` marks cells with d or f elements, `largest` is
/// `qelmax`.
#[must_use]
pub fn first_factor(input: f64, distance: f64, largest: f64, transition: bool, base: f64) -> f64 {
    let slope = 2.25;
    let floor = if transition { 0.05 } else { 0.1 };
    let mut limit = slope * distance.max(largest);
    if transition {
        limit *= 1.1;
    }
    let mut reduction = floor + (-limit).exp();
    reduction *= if transition { 0.25 } else { 0.5 };
    let q = input.max(0.05) * reduction;
    base.max(q).min(input).min(0.05)
}

fn angle(dot: f64) -> f64 {
    if dot > 1.0 {
        0.0
    } else if dot < -1.0 {
        180.0
    } else {
        dot.acos() * 90.0 / 1.0_f64.asin()
    }
}

/// `WriteMetrics`: the lines `:DIRP`, `:DIRQ`, `:DIRT` that compare the step taken (`new` minus `position`)
/// with the straight step `factor` times `residual`, for the plane waves, the spheres and both.
#[must_use]
pub fn metrics(layout: &Layout, position: &[f64], residual: &[f64], new: &[f64], factor: f64, scheme: &str) -> String {
    let part = |range: std::ops::Range<usize>| {
        let (mut dot, mut step, mut straight) = (0.0_f64, 0.0_f64, 0.0_f64);
        for k in range {
            let s = residual[k] * factor;
            let b = new[k] - position[k];
            dot += s * b;
            step += b * b;
            straight += s * s;
        }
        (dot, step, straight)
    };
    let (dot_p, step_p, straight_p) = part(0..layout.plane);
    let (dot_q, step_q, straight_q) = part(layout.plane..layout.length);
    let angle_p = angle(dot_p / (step_p * straight_p).sqrt());
    // the entries of the density matrices, if there are any
    let of_matrices = (layout.matrices > 0).then(|| part(layout.length..layout.length + layout.matrices));
    let (dot_d, step_d, straight_d) = of_matrices.unwrap_or((0.0, 0.0, 0.0));
    let (dot, step, straight) = if of_matrices.is_some() {
        (
            dot_p + dot_q + dot_d,
            (step_p + step_q + step_d).sqrt(),
            (straight_p + straight_q + straight_d).sqrt(),
        )
    } else {
        (
            dot_p + dot_q,
            (step_p + step_q).sqrt(),
            (straight_p + straight_q).sqrt(),
        )
    };
    let (q_step, q_straight, q_angle) = if straight_q > 1e-16 {
        let (b, p) = (step_q.sqrt(), straight_q.sqrt());
        (b, p, angle(dot_q / (b * p)))
    } else {
        (0.0, 0.0, 0.0)
    };
    let name: String = scheme.trim_end().chars().take(4).collect();
    let mut out = String::new();
    let mut line = |tag: &str, a: f64, b: f64, c: f64| {
        let _ = writeln!(
            out,
            ":DIR{tag} : |{name}|={} |PRATT|={} ANGLE={} DEGREES",
            scientific(a, 10, 3),
            scientific(b, 10, 3),
            fixed_or_stars(c, 6, 1)
        );
    };
    if of_matrices.is_some() {
        let (b, p) = (step_d.sqrt(), straight_d.sqrt());
        line("D", b, p / factor, angle(dot_d / (b * p)));
    }
    line("P", step_p.sqrt(), straight_p.sqrt() / factor, angle_p);
    line("Q", q_step, q_straight / factor, q_angle);
    line("T", step, straight / factor, angle(dot / (step * straight)));
    out
}

#[cfg(test)]
mod tests {
    use super::super::pack::Sphere;
    use super::*;

    fn layout() -> Layout {
        let vectors = [[0, 0, 0], [1, 1, 1], [2, 0, 0]];
        let sphere = Sphere {
            multiplicity: 2,
            r0: 1e-4,
            dx: 0.02,
            points: 12,
            harmonics: 2,
        };
        let size = |_: [i32; 3]| 8;
        let length = |g: [i32; 3]| 0.05 * f64::from(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        Layout::new(true, 1, &vectors, &size, &length, 100.0, vec![sphere])
    }

    #[test]
    fn first_factor_follows_the_charge_distance() {
        // No distance: reduction (0.1 + 1) / 2 = 0.55, so 0.2 * 0.55 = 0.11, cut to 0.05.
        assert_eq!(first_factor(0.2, 0.0, 0.0, false, 1e-3), 0.05);
        // A large distance: 0.2 * (0.1 + exp(-4.5)) / 2.
        let q = first_factor(0.2, 2.0, 0.0, false, 1e-3);
        assert!((q - 0.2 * (0.1 + (-4.5_f64).exp()) * 0.5).abs() < 1e-17, "{q}");
        // d and f elements: smaller; never below the base, never above the input.
        assert!(first_factor(0.2, 2.0, 0.0, true, 1e-3) < q);
        assert_eq!(first_factor(0.2, 50.0, 0.0, true, 5e-3), 5e-3);
        assert_eq!(first_factor(0.01, 0.0, 0.0, false, 1e-3), 0.01);
        assert_eq!(first_factor(0.2, 0.0, 2.0, false, 1e-3), q);
    }

    #[test]
    fn change_measures_plane_waves_and_spheres() {
        let l = layout();
        let mut step = vec![0.0; l.length];
        step[1] = 0.5;
        let c = change(&l, &step);
        assert_eq!((c.total, c.sphere), (0.0, 0.0));
        let expected = 0.5 * 8f64.sqrt() * (l.plane_scale / (sqrt_four_pi() * sqrt_four_pi()));
        assert!((c.plane - expected).abs() < 1e-15);
        // A plane wave above the low ones does not count.
        let mut high = vec![0.0; l.length];
        high[2] = 0.5;
        assert_eq!(change(&l, &high).plane, 0.0);
        // The second harmonic of the atom: the larger of the two harmonics counts, times the multiplicity.
        let mut sphere = vec![0.0; l.length];
        sphere[l.plane + 12 + 5] = -0.25;
        sphere[l.plane + 5] = 0.125;
        let c = change(&l, &sphere);
        let w = l.spheres[0].charge_weights()[5];
        assert!((c.sphere - 0.25 * w).abs() < 1e-18 && (c.total - 0.5 * w).abs() < 1e-18);
    }

    #[test]
    fn bounds_and_step_test() {
        let b = Bounds::start(2);
        assert_eq!((b.plane, b.total, b.sphere), (0.2, 0.2, 0.0325));
        let b = Bounds::start(40);
        assert!((b.plane - 0.575).abs() < 1e-15 && (b.total - 1.5).abs() < 1e-15);
        let l = layout();
        let mut step = vec![0.0; l.length];
        step[0] = 3.0;
        step[l.plane] = 4.0;
        let mut control = Control {
            fast: false,
            test_length: true,
            standard: true,
            length: 0.1,
            full: 50.0,
        };
        assert_eq!(step_allowed(&l, &control, &b, &step, 1.0), None);
        assert_eq!(step_allowed(&l, &control, &b, &step, 1.01), Some(Limit::Step));
        control.fast = true;
        assert_eq!(step_allowed(&l, &control, &b, &step, 100.0), None);
        control.fast = false;
        control.standard = false;
        control.length = 1.0;
        // Not standard: the plane-wave bound is tested first (3 * scale is far above it).
        assert_eq!(step_allowed(&l, &control, &b, &step, 1.0), Some(Limit::Plane));
        let mut means = Bounds::start(2);
        means.total_mean = -1.0;
        let zero = vec![0.0; l.length];
        means.after_step(&l, &step, &zero);
        let c = change(&l, &step);
        assert_eq!(means.total_mean, c.total);
        assert_eq!(means.plane_mean, 0.5 * (0.2 + c.plane));
    }

    #[test]
    fn metrics_of_a_straight_step() {
        let l = layout();
        let position = vec![1.0; l.length];
        let residual: Vec<f64> = (0..l.length).map(|k| 0.01 * (k as f64 + 1.0)).collect();
        let new: Vec<f64> = position.iter().zip(&residual).map(|(p, f)| p + 0.2 * f).collect();
        let text = metrics(&l, &position, &residual, &new, 0.2, "PRATT");
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines.len(), 3);
        let plane = (0.01f64.powi(2) + 0.02f64.powi(2) + 0.03f64.powi(2)).sqrt();
        let expected = format!(
            ":DIRP : |PRAT|={} |PRATT|={} ANGLE=   0.0 DEGREES",
            scientific(0.2 * plane, 10, 3),
            scientific(plane, 10, 3)
        );
        assert_eq!(lines[0], expected);
        assert!(lines[1].starts_with(":DIRQ : |PRAT|=") && lines[2].starts_with(":DIRT : |PRAT|="));
        assert!(lines[2].ends_with(" ANGLE=   0.0 DEGREES"));
    }
}
