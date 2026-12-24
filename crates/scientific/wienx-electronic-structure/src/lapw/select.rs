//! Search for the linearization energy of one angular momentum (`SELECT` of `lapw1`).

use super::radial::outwin;
use wienx_core::{Error, Result};

/// Result of the search.
#[derive(Debug, Clone, PartialEq)]
pub struct Selected {
    /// The energy to use, Ry.
    pub energy: f64,
    /// Energy at which the slope at the sphere boundary changes sign (bottom of the band), Ry; below -260 if none.
    pub bottom: f64,
    /// Energy at which the value changes sign (top of the band), Ry; below -260 if none.
    pub top: f64,
    /// Nodes of the radial function at the two energies, -1 if not found.
    pub nodes: [i32; 2],
    /// Number of radial integrations counted by the original.
    pub calls: i32,
}

/// The potential and mesh of one atom, as the radial solver takes them.
#[derive(Debug, Clone, Copy)]
pub struct Sphere<'a> {
    /// Relativistic treatment.
    pub relativistic: bool,
    /// `r V` in Hartree.
    pub v: &'a [f64],
    /// Radial mesh.
    pub r: &'a [f64],
    /// Logarithmic step.
    pub dx: f64,
    /// Nuclear charge.
    pub z: f64,
}

enum Sign {
    Value,
    Slope,
}

/// Scans upwards from `low` in steps of `de` (`SearchUP`, `SearchDN`): the energy just below the first sign change.
fn scan(s: &Sphere, l: usize, low: f64, high: f64, de: f64, sign: &Sign, calls: &mut i32) -> Option<f64> {
    let at = |e: f64| {
        let u = outwin(s.relativistic, s.v, s.r, s.dx, e, l, s.z);
        match sign {
            Sign::Value => u.value,
            Sign::Slope => u.slope,
        }
    };
    let mut old = at(low);
    let start = low + de;
    if high < start {
        return None;
    }
    // A DO loop over a real variable: the number of passes is fixed first, the variable is advanced by adding.
    let passes = ((high - start) / de) as i64 + 1;
    let mut e = start;
    for _ in 0..passes {
        let new = at(e);
        *calls += 1;
        let product = old * new;
        old = new;
        if product < 0.0 {
            return Some(e.min(e - de));
        }
        e += de;
    }
    None
}

/// Finds the energies at which value and slope of the radial function vanish at the sphere boundary, starting at
/// `energy` (Ry) with steps of `step` (Ry), and returns their mean.
///
/// `stop` is true for `STOP` in the input: no energy found is then an error; otherwise the starting energy (or the
/// larger of it and the bottom energy) is kept. `fermi` is the Fermi energy of the input in Ry and `atom` the
/// number of the atom for messages.
///
/// # Errors
/// If no bottom energy is found, or nothing is found and `stop` is set.
pub fn select(s: &Sphere, l: usize, energy: f64, step: f64, stop: bool, fermi: f64, atom: usize) -> Result<Selected> {
    let mut calls = 0;
    let mut upper = 0.5;
    // The original compares with the single-precision constant 0.8.
    if fermi > f64::from(0.8f32) {
        upper = fermi * 0.5 + 0.25;
        if l > 1 {
            upper = fermi * 0.5 + 0.5;
        }
    }
    let mut de = step.max(0.02);
    let (mut node1, mut node2) = (-1, -1);
    let saved = energy;
    let ei = energy * 0.5;
    de *= 0.5;
    let first = outwin(s.relativistic, s.v, s.r, s.dx, ei, l, s.z);
    calls += 1;
    let (mut eiup, mut eidn) = (ei, ei);
    let (mut e1, mut e2) = (-260.0, -260.0);
    let (mut upold, mut dupold, mut dnold, mut ddnold) = (first.value, first.slope, first.value, first.slope);
    'up: loop {
        eiup += de;
        let u = outwin(s.relativistic, s.v, s.r, s.dx, eiup, l, s.z);
        calls += 1;
        let (utst, dutst) = (upold * u.value, dupold * u.slope);
        upold = u.value;
        dupold = u.slope;
        if utst < 0.0 {
            e2 = eiup;
            node2 = u.nodes;
            if e1 > -250.0 {
                break;
            }
        }
        if dutst < 0.0 {
            e1 = eiup;
            node1 = u.nodes;
            if e2 > -250.0 {
                break;
            }
        }
        if e1 < -250.0 && eiup < 2.5 {
            loop {
                eidn -= de;
                let u = outwin(s.relativistic, s.v, s.r, s.dx, eidn, l, s.z);
                calls += 1;
                let (utst, dutst) = (dnold * u.value, ddnold * u.slope);
                dnold = u.value;
                ddnold = u.slope;
                if utst < 0.0 {
                    e2 = eidn;
                    node2 = u.nodes;
                    if e1 > -250.0 {
                        break 'up;
                    }
                }
                if dutst < 0.0 {
                    e1 = eidn;
                    node1 = u.nodes;
                    if e2 > -250.0 {
                        break 'up;
                    }
                }
                if e2 < -250.0 {
                    continue 'up;
                } else if eidn > ei - 3.0 {
                    continue;
                }
                break 'up;
            }
        } else if eiup < upper {
            continue;
        }
        break;
    }
    // Refine both energies with halved steps.
    for _ in 0..20 {
        if e2 > -260.0 {
            if let Some(e) = scan(s, l, e2 - de, e2 + de * 5.0, de, &Sign::Value, &mut calls) {
                e2 = e;
            }
        }
        if e1 > -260.0 {
            if let Some(e) = scan(s, l, e1 - de, e1 + de * 5.0, de, &Sign::Slope, &mut calls) {
                e1 = e;
            }
        }
        de *= 0.5;
        if de < 1e-8 {
            break;
        }
    }
    let ei = ei * 2.0;
    let (e1, e2) = (e1 * 2.0, e2 * 2.0);
    let none = || {
        Error::Invalid(format!(
            "no energy limits found for atom {atom}  L={l} (E-bottom {e1:.5}, E-top {e2:.5})"
        ))
    };
    let chosen = if e1 < -260.0 && e2 < -260.0 {
        if stop {
            return Err(none());
        }
        saved
    } else if e2 < -260.0 {
        if stop {
            return Err(none());
        }
        e1.max(ei)
    } else if e1 < -260.0 {
        return Err(none());
    } else {
        (e1 + e2) * 0.5
    };
    Ok(Selected {
        energy: chosen,
        bottom: e1,
        top: e2,
        nodes: [node1, node2],
        calls,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// In a hydrogen-like potential the 2p band lies between the energies of vanishing slope and vanishing value.
    #[test]
    fn brackets_a_band() {
        let n = 781;
        let (r0, rmt) = (1e-4f64, 2.5f64);
        let dx = (rmt / r0).ln() / (n - 1) as f64;
        let r: Vec<f64> = (0..n).map(|j| r0 * (dx * j as f64).exp()).collect();
        let v: Vec<f64> = r.iter().map(|_| -3.0).collect();
        let s = Sphere {
            relativistic: true,
            v: &v,
            r: &r,
            dx,
            z: 3.0,
        };
        let found = select(&s, 1, -1.0, 0.01, true, 0.5, 1).expect("band");
        assert!(found.bottom < found.top);
        assert_eq!(found.energy, (found.bottom + found.top) * 0.5);
        let at = |e: f64| outwin(true, &v, &r, dx, e * 0.5, 1, 3.0);
        // The search stops one step of 1e-8 Hartree below each sign change.
        let h = 4e-8;
        assert!(at(found.bottom).slope * at(found.bottom + h).slope < 0.0);
        assert!(at(found.top).value * at(found.top + h).value < 0.0);
        assert_eq!(found.nodes[0], 0);
        // With STOP a band whose top lies above the search range is an error, with CONT the bottom is used.
        assert!(select(&s, 0, 0.3, 0.01, true, 0.5, 1).is_err());
        let kept = select(&s, 0, 0.3, 0.01, false, 0.5, 1).expect("bottom");
        assert_eq!(kept.energy, kept.bottom);
        // Far below every band nothing is found.
        let v0: Vec<f64> = r.iter().map(|x| 50.0 * x).collect();
        let s0 = Sphere { v: &v0, z: 0.0, ..s };
        assert!(select(&s0, 0, 0.3, 0.01, true, 0.5, 1).is_err());
        assert_eq!(select(&s0, 0, 0.3, 0.01, false, 0.5, 1).expect("kept").energy, 0.3);
    }
}
