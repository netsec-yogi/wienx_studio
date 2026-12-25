//! Fermi energy and weights of all states: the part of `lapw2` before the density (the routines `FERMI`,
//! `fermi_tetra` and `eweigh` and the lines of the main program that follow them).
//!
//! Only the tetrahedron method (`TETRA`) without spin polarization is migrated.

use super::bands::Bands;
use super::input::Input;
use super::tetrahedron::{self, Tetrahedra, TOLERANCE};
use std::fmt::Write as _;
use wienx_core::fortran::{fixed_or_stars, scientific};
use wienx_core::{Error, Result};

/// Weights below this count as zero when the occupied bands and the gap are determined (`TEST1`).
const OCCUPIED: f64 = 2e-8;
/// The original compares the weights of degenerate states with this single-precision number.
const UNEQUAL: f64 = 1e-6_f32 as f64;
const RYDBERG: f64 = 13.605698;

/// The result of the Fermi-energy part of `lapw2`.
#[derive(Debug, Clone)]
pub struct Occupation {
    /// The Fermi energy as the program prints it (Ry).
    pub fermi: f64,
    /// The Fermi energy as the rest of the original uses it: shifted by 0.5 Ry.
    pub shifted: f64,
    /// Weight of every state including the factor two of spin, `width` values per k-point.
    pub weights: Vec<f64>,
    /// Values per k-point in `weights`.
    pub width: usize,
    /// The highest band that is occupied at any k-point, counted from one (`nbmax`).
    pub occupied_bands: usize,
    /// The gap between occupied and empty states if there is one (Ry).
    pub gap: Option<f64>,
    /// Energy that separates semicore from valence states, -999 if there is no such gap.
    pub separation: f64,
    /// The lines for `case.scf2`.
    pub scf: String,
    /// The contents of `case.weight`.
    pub weight_file: String,
}

/// Switches of the tetrahedron method, coded in the number that follows `TETRA` in `case.in2`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Switches {
    /// Blöchl's correction for the curvature of the bands; off for values of 100 and above.
    pub correction: bool,
    /// States closer in energy than this get equal weights.
    pub degenerate: f64,
}

impl Switches {
    /// Decodes the number of `case.in2`.
    pub fn new(value: f64) -> Self {
        let mut cordeg = -1e-6;
        if value > 0.0 {
            cordeg = -value;
        }
        if value - 100.0 > 0.0 {
            cordeg = -value + 100.0;
        }
        if value < 0.0 {
            cordeg = value;
        }
        if value < -100.0 {
            cordeg = value + 100.0;
        }
        if cordeg.abs() > 0.01 {
            cordeg = -1e-6;
        }
        Self {
            correction: value.abs() < 100.0,
            // Always negative here, so the original always equalizes.
            degenerate: cordeg.abs(),
        }
    }
}

/// Gives the states of a k-point that are degenerate within `tolerance` their mean weight, if their weights differ.
fn equalize(energies: &[f64], weights: &mut [f64], tolerance: f64) {
    let n = energies.len();
    let mut at = 0;
    while at < n {
        let mut unequal = false;
        let mut count = 1;
        let mut sum = weights[at];
        while at + count < n {
            if (energies[at + count] - energies[at]).abs() > tolerance {
                break;
            }
            if (weights[at + count] - weights[at]).abs() >= UNEQUAL {
                unequal = true;
            }
            sum += weights[at + count];
            count += 1;
        }
        if unequal {
            for w in &mut weights[at..at + count] {
                *w = sum / count as f64;
            }
        }
        at += count;
    }
}

/// Fermi energy and weights from the eigenvalues and the tetrahedra.
///
/// # Errors
/// For methods and selections that are not migrated, for input that does not fit together, if the Fermi energy
/// cannot be found, and, as in the original, for semicore bands wider than 0.3 Ry (ghost bands) unless the check
/// is switched off in `case.in2`.
pub fn occupation(input: &Input, bands: &Bands, tetrahedra: &Tetrahedra) -> Result<Occupation> {
    if input.method != "TETRA" {
        return Err(Error::Invalid(format!(
            "case.in2: the method {} is not available yet, only TETRA",
            input.method.trim_end()
        )));
    }
    if !input.selection.is_empty() {
        return Err(Error::Invalid(format!(
            "case.in2: {} is not available yet",
            input.selection
        )));
    }
    let gmax = input
        .gmax
        .ok_or_else(|| Error::Invalid("case.in2: GMAX is missing".into()))?;
    let (points, width) = (bands.points(), bands.width);
    if points == 0 || width == 0 {
        return Err(Error::Invalid(
            "case.energy holds no eigenvalues: check case.scf1".into(),
        ));
    }
    let switches = Switches::new(input.value);
    let electrons = input.electrons - 1e-10;
    let per_spin = electrons / 2.0;
    let mut scf = String::new();

    let mut fermi = tetrahedron::fermi_energy(per_spin, width, &bands.energies, tetrahedra)?;
    let mut weights = tetrahedron::weights(width, &bands.energies, fermi, switches.correction, tetrahedra)?;
    let mut sum = 0.0;
    for w in &weights {
        sum += w;
    }
    if (sum - per_spin).abs() > 10.0 * TOLERANCE {
        let _ = writeln!(
            scf,
            ":WARN : RESULT OF INTEGRATION: {}; SHOULD BE: {}",
            fixed_or_stars(sum, 13, 7),
            fixed_or_stars(per_spin, 13, 7)
        );
        if (sum - per_spin).abs() > 0.1 {
            // The original stops here too (`FERMI - Error`, "INTEGRATION FAILED"). It happens when states at
            // the Fermi energy are degenerate at all corners of the tetrahedra, which a mesh of one or very few
            // k-points makes likely: the number of states then jumps past the electrons.
            return Err(Error::Invalid(format!(
                "the tetrahedron integration gives {sum:.7} states instead of {per_spin:.7}: with {points} \
                 k-point{} no Fermi energy holds the electrons (states at the Fermi energy are degenerate); \
                 use more k-points. lapw2 of WIEN2k stops in the same way",
                if points == 1 { "" } else { "s" }
            )));
        }
    }

    // Equal weights for degenerate states, then the occupied bands and the gap (`eweigh`).
    let (mut occupied_bands, mut highest, mut lowest_empty) = (0, -1000.0_f64, 1000.0_f64);
    for k in 0..points {
        let e = &bands.energies[k * width..(k + 1) * width];
        let w = &mut weights[k * width..(k + 1) * width];
        equalize(e, w, switches.degenerate);
        for n in 0..width {
            if w[n].abs() > OCCUPIED {
                occupied_bands = occupied_bands.max(n + 1);
                highest = highest.max(e[n]);
                if n >= 1 && (w[n] - w[n - 1]).abs() > OCCUPIED {
                    lowest_empty = lowest_empty.min(e[n]);
                }
                if n + 1 < width && w[n + 1].abs() < OCCUPIED {
                    lowest_empty = lowest_empty.min(e[n + 1]);
                }
            }
        }
    }
    for w in &mut weights {
        *w *= 2.0;
    }
    let gap = if lowest_empty - highest > 1e-3 {
        if (highest - fermi).abs() > 1e-4 {
            scf.push_str("       Insulator, EF-inconsistency corrected\n");
            fermi = highest;
        }
        let gap = lowest_empty - highest;
        let _ = writeln!(
            scf,
            ":GAP (global)   :{} Ry ={} eV (accurate value if proper k-mesh)",
            fixed_or_stars(gap, 10, 6),
            fixed_or_stars(gap * RYDBERG, 10, 3)
        );
        Some(gap)
    } else {
        scf.push_str(":GAP (global)   :    0.0    Ry =     0.0   eV (metal)\n");
        None
    };
    // The original carries the Fermi energy shifted by half a Rydberg and subtracts the half again to print it.
    let shifted = fermi + 0.5;
    let printed = shifted - 0.5;

    // Ranges and occupation of the bands, as the main program prints them.
    scf.push_str("         Bandranges (emin - emax) and occupancy:\n");
    for band in 0..width {
        let (low, high) = (bands.lowest[band], bands.highest[band]);
        if high < -990.0 {
            break;
        }
        let mut occupancy = 0.0;
        for k in 0..points {
            occupancy += weights[k * width + band];
        }
        if high < input.emin {
            occupancy = 0.0;
        }
        let number = band as i64 + 1;
        let line = format!(
            "{number:05}:{number:4}{}{}{}",
            fixed_or_stars(low, 12, 6),
            fixed_or_stars(high, 12, 6),
            fixed_or_stars(occupancy, 12, 8)
        );
        if number <= occupied_bands as i64 + 5 && number >= occupied_bands as i64 - 10 {
            let _ = writeln!(scf, ":BAN{line}");
        }
        if low < -2.0 && (low - high).abs() > 0.3 {
            let _ = writeln!(scf, ":WARN :BAN{line}");
            if input.qtl_check == 1 {
                return Err(Error::Invalid(format!(
                    "semicore band-ranges too large, ghostbands ? Band {number} runs from {low:.6} to {high:.6} Ry"
                )));
            }
        }
    }
    let mut separation = -999.0;
    for i in (2..width).rev() {
        // i counts from one: bands i and i-1
        if bands.highest[i - 1] < -990.0 {
            continue;
        }
        if bands.highest[i - 2] < printed - input.separation_below
            && bands.lowest[i - 1] - input.separation_gap > bands.highest[i - 2]
        {
            separation = bands.lowest[i - 1] - input.separation_gap;
            break;
        }
    }
    let _ = writeln!(
        scf,
        "        Energy to separate low and high energystates: {}",
        fixed_or_stars(separation, 10, 5)
    );
    let _ = write!(
        scf,
        "\n\n:NOE  : NUMBER OF ELECTRONS          ={}\n\n:FER  : F E R M I - ENERGY(TETRAH.M.)= {}\n",
        fixed_or_stars(electrons, 9, 3),
        fixed_or_stars(printed, 14, 10)
    );
    let _ = writeln!(
        scf,
        ":GMA  : POTENTIAL AND CHARGE CUT-OFF{} Ry**.5",
        fixed_or_stars(gmax, 7, 2)
    );

    let mut weight_file = format!(
        "{} {} TETR\n{points:8} K-POINTS\n",
        scientific(printed, 23, 16),
        scientific(separation, 23, 16)
    );
    for k in 0..points {
        let _ = writeln!(weight_file, "K-PNT {:8}:{:8} BANDS", k + 1, bands.counts[k]);
        for n in 0..bands.counts[k] {
            let _ = writeln!(
                weight_file,
                "{:8} {:8} {} {}",
                k + 1,
                n + 1,
                scientific(bands.energy(k, n), 23, 16),
                scientific(weights[k * width + n], 23, 16)
            );
        }
    }
    Ok(Occupation {
        fermi: printed,
        shifted,
        weights,
        width,
        occupied_bands,
        gap,
        separation,
        scf,
        weight_file,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_number_after_tetra_holds_two_switches() {
        assert_eq!(
            Switches::new(0.0),
            Switches {
                correction: true,
                degenerate: 1e-6
            }
        );
        assert_eq!(
            Switches::new(0.002),
            Switches {
                correction: true,
                degenerate: 0.002
            }
        );
        assert_eq!(
            Switches::new(-0.005),
            Switches {
                correction: true,
                degenerate: 0.005
            }
        );
        assert_eq!(
            Switches::new(101.0),
            Switches {
                correction: false,
                degenerate: 1e-6
            }
        );
        assert_eq!(
            Switches::new(0.5),
            Switches {
                correction: true,
                degenerate: 1e-6
            }
        );
        assert!(!Switches::new(-100.0).correction);
    }

    #[test]
    fn degenerate_states_share_their_weight() {
        let energies = [0.0, 0.5, 0.5 + 1e-7, 0.5 + 2e-7, 0.9];
        let mut weights = [1.0, 0.6, 0.3, 0.3, 0.0];
        equalize(&energies, &mut weights, 1e-6);
        assert_eq!(weights[0], 1.0);
        for w in &weights[1..4] {
            assert!((w - 0.4).abs() < 1e-15);
        }
        assert_eq!(weights[4], 0.0);
    }
}
