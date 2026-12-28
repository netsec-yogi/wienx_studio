//! Fermi energy and weights of all states: the part of `lapw2` before the density (the routines `FERMI`,
//! `fermi_tetra` and `eweigh` and the lines of the main program that follow them).
//!
//! Migrated: the tetrahedron method (`TETRA`) and the broadening with the Fermi function (`TEMP` and `TEMPS`,
//! the routine `fermi5`), which the initialisation chooses for metals. With spin polarization the eigenvalues
//! of both spins give one Fermi energy, and the weights are those of the spin the program was called for.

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
    /// The energy up to which the rest of the original takes states: with the tetrahedron method the Fermi
    /// energy shifted by 0.5 Ry, with the broadening the chemical potential and thirty times the broadening.
    pub shifted: f64,
    /// What the original adds to the sum of eigenvalues: with `TEMP` half of `-TS`, with `TEMPS` all of it (the
    /// electronic entropy at the temperature of the broadening), zero for the tetrahedron method. Ry.
    pub entropy_term: f64,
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
    occupation_of_spin(input, bands, None, tetrahedra)
}

/// As [`occupation`]; with `other`, for a spin-polarized calculation: `bands` are the eigenvalues of the spin
/// the weights are wanted for (`case.energyup` for `lapw2 -up`), `other` those of the other spin. A state then
/// holds one electron.
///
/// # Errors
/// Those of [`occupation`], and if the two spins do not have the same k-points.
pub fn occupation_of_spin(
    input: &Input,
    bands: &Bands,
    other: Option<&Bands>,
    tetrahedra: &Tetrahedra,
) -> Result<Occupation> {
    occupation_of_states(input, bands, other, tetrahedra, false)
}

/// As [`occupation_of_spin`]. `paired` is for states with spin-orbit coupling of a calculation without spin
/// polarization, which are read as one spin beside an empty one: the entropy of a broadening then counts
/// twice, and so do the weights that are returned and written to `case.weight` (one spin component stands
/// for both), as in the original.
///
/// # Errors
/// Those of [`occupation_of_spin`].
pub fn occupation_of_states(
    input: &Input,
    bands: &Bands,
    other: Option<&Bands>,
    tetrahedra: &Tetrahedra,
    paired: bool,
) -> Result<Occupation> {
    let smearing = input.method.starts_with("TEMP");
    if input.method != "TETRA" && !smearing {
        return Err(Error::Invalid(format!(
            "case.in2: the method {} is not available yet, only TETRA, TEMP and TEMPS",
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
    if bands.points() == 0 || bands.width == 0 {
        return Err(Error::Invalid(
            "case.energy holds no eigenvalues: check case.scf1".into(),
        ));
    }
    let electrons = input.electrons - 1e-10;
    if let Some(other) = other {
        if other.points() != bands.points() {
            return Err(Error::Invalid(format!(
                "# of k-points in up and down not equal: {} and {}; check the inputs of lapw1",
                bands.points(),
                other.points()
            )));
        }
    }
    let found = if smearing {
        smeared(input, bands, other, electrons, paired)?
    } else {
        tetrahedral(input, bands, other, tetrahedra, electrons)?
    };
    finish(input, bands, gmax, electrons, found, paired)
}

/// The Fermi energy of the method `ROOT`: the states of all k-points (of both spins, if `other` is given) are
/// taken in the order of their energy, each with the weight of its k-point, until the electrons are used up;
/// the energy of the state that takes the last of them, raised by 2e-8 Ry. `x lapw2 -band -qtl` of WIEN2k
/// sets this method, because the k-points of a path have no tetrahedra; the number goes into the head of
/// `case.qtl` and nowhere else.
///
/// # Errors
/// If there are not enough states for the electrons.
pub fn root_energy(input: &Input, bands: &Bands, other: Option<&Bands>) -> Result<f64> {
    let electrons = input.electrons - 1e-10;
    let spins: Vec<&Bands> = std::iter::once(bands).chain(other).collect();
    let sum: f64 = spins.iter().flat_map(|b| b.weights.iter()).sum();
    // both spins must have the same k-points: the original compares the sums of their weights
    let first: f64 = bands.weights.iter().sum();
    if other.is_some() && (2.0 * first - sum).abs() > 2.0e-8 {
        return Err(Error::Invalid(
            "the eigenvalues of the two spins are not those of the same k-points (sums of the weights differ): \
             run lapw1 for both spins on the same list"
                .into(),
        ));
    }
    // (energy, weight of the k-point) in the order in which the original runs through its table
    let mut states: Vec<(f64, f64)> = Vec::new();
    for spin in &spins {
        for k in 0..spin.points() {
            let weight = spin.weights[k] * 2.0 / sum;
            states.extend((0..spin.counts[k]).map(|band| (spin.energy(k, band), weight)));
        }
    }
    // a stable sort: among equal energies the first one found comes first, as in the search of the original
    states.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut filled = 0.0;
    for (n, (energy, weight)) in states.iter().enumerate() {
        filled += weight;
        if filled > electrons {
            return Ok(energy + 2.0e-8);
        }
        if n + 1 == states.len() {
            break;
        }
    }
    Err(Error::Invalid(format!(
        "case.energy holds too few states for {} electrons (method ROOT)",
        input.electrons
    )))
}

/// The eigenvalues of this spin followed, k-point by k-point (`interleaved`) or as further k-points, by those of
/// the other spin, both in rows of the larger number of bands.
fn both(bands: &Bands, other: &Bands, interleaved: bool) -> (usize, Vec<f64>) {
    let width = bands.width.max(other.width);
    let points = bands.points();
    let mut energies = vec![super::bands::ABSENT; 2 * width * points];
    for (s, spin) in [bands, other].into_iter().enumerate() {
        for k in 0..points {
            let at = if interleaved {
                (2 * k + s) * width
            } else {
                (s * points + k) * width
            };
            energies[at..at + spin.width].copy_from_slice(&spin.energies[k * spin.width..(k + 1) * spin.width]);
        }
    }
    (width, energies)
}

/// What a method of integration hands to the common end of the routine.
struct Found {
    /// Weight of every state with the factor two of spin, `width` values per k-point.
    weights: Vec<f64>,
    /// The lines of `case.scf2` so far.
    scf: String,
    /// `nbmax` of the main program: the highest occupied band counted from one; -5 if none was found.
    highest_band: i64,
    /// The Fermi energy as it is printed.
    printed: f64,
    /// The energy up to which states are taken.
    shifted: f64,
    /// The energy at the head of `case.weight`, and the name of the method there.
    in_file: (f64, &'static str),
    /// The method in the line `:FER`.
    label: &'static str,
    gap: Option<f64>,
    entropy_term: f64,
}

/// `FermiOcc`: the Fermi function of the energy `de` above the chemical potential, in the two forms the original
/// uses so that the exponential does not overflow.
fn fermi_function(de: f64, beta: f64) -> f64 {
    let x = de * beta;
    if x > 10.0 {
        let f = (-x).exp();
        f / (f + 1.0)
    } else {
        1.0 / (x.exp() + 1.0)
    }
}

/// `fermi5` and the lines of the main program for `TEMP`: occupation by the Fermi function with the broadening
/// of `case.in2`, the chemical potential by bisection.
///
/// With spin polarization the original reads the k-points of the other spin behind those of this spin and
/// treats them as further k-points; the weights of the k-points then add up to one for each spin.
fn smeared(input: &Input, this: &Bands, other: Option<&Bands>, electrons: f64, paired: bool) -> Result<Found> {
    let combined;
    let bands = match other {
        Some(other) => {
            let (mut sum_up, mut sum) = (0.0, 0.0);
            for w in &this.weights {
                sum_up += w;
            }
            sum += sum_up;
            for w in &other.weights {
                sum += w;
            }
            let difference: f64 = 2.0 * sum_up - sum;
            if difference.abs() > 1e-10 {
                return Err(Error::Invalid(format!(
                    "the weights of the k-points of the two spins do not add up to the same: {sum_up:.7} of \
                     {sum:.7}"
                )));
            }
            let (width, energies) = both(this, other, false);
            combined = Bands {
                counts: [this.counts.as_slice(), other.counts.as_slice()].concat(),
                weights: [this.weights.as_slice(), other.weights.as_slice()].concat(),
                width,
                energies,
                lowest: Vec::new(),
                highest: Vec::new(),
            };
            &combined
        }
        None => this,
    };
    let (points, width) = (bands.points(), bands.width);
    // The broadening is the fraction of the number in case.in2; outside its range, room temperature.
    let mut etemp = input.value - input.value.trunc();
    if etemp > 0.1 {
        etemp = 0.0018;
    }
    if etemp < 0.1e-6 {
        etemp = 0.0018;
    }
    let mut scf = format!("\n\n       TEMP.-SMEARING WITH {} Ry \n", fixed_or_stars(etemp, 10, 5));
    let beta = 1.0 / etemp;
    // weights of the k-points, normalized to the two electrons a state holds
    let mut sumw = 0.0;
    for w in &bands.weights {
        sumw += w;
    }
    let fact = 2.0 / sumw;
    let weight: Vec<f64> = bands.weights.iter().map(|w| w * fact).collect();
    let (mut emax, mut emin) = (bands.energy(0, 0), bands.energy(0, 0));
    for k in 0..points {
        for n in 0..bands.counts[k] {
            emax = emax.max(bands.energy(k, n));
            emin = emin.min(bands.energy(k, n));
        }
    }
    // `electr`: the electrons at the chemical potential `emu`, less those of the cell
    let excess = |emu: f64| {
        let mut sum = 0.0;
        for k in 0..points {
            let mut sum2 = 0.0;
            for n in (0..bands.counts[k]).rev() {
                sum2 += fermi_function(bands.energy(k, n) - emu, beta);
            }
            sum += sum2 * weight[k];
        }
        sum - electrons
    };
    let emu = bisection(excess, emin, emax)?;
    // the energy above which no state has weight
    let ef = emu + 30.0 * etemp;
    if ef > emax {
        return Err(Error::Invalid(format!(
            "emax too low in vector-file: states are needed up to {ef:.5} Ry (the chemical potential {emu:.5} and \
             thirty times the broadening {etemp:.5}), the eigenvalues end at {emax:.5}; raise emax in case.in1"
        )));
    }
    let delef = emu - ef;
    let mut weights = vec![0.0; points * width];
    let mut sum = 0.0;
    for k in 0..points {
        for n in (0..bands.counts[k]).rev() {
            let w = weight[k] * fermi_function(bands.energy(k, n) - emu, beta);
            weights[k * width + n] = w;
            sum += w;
        }
    }
    let fact = electrons / sum;
    if (fact - 1.0).abs() > 1e-10 {
        for k in 0..points {
            for w in &mut weights[k * width..k * width + bands.counts[k]] {
                *w *= fact;
            }
        }
    }
    let mut entropy = 0.0;
    for k in 0..points {
        for n in (0..bands.counts[k]).rev() {
            let f1 = fermi_function(bands.energy(k, n) - emu, beta);
            let f2 = 1.0 - f1;
            if f1 > 0.0 && f1 < 1.0 {
                entropy += weight[k] * (f1 * f1.ln() + f2 * f2.ln());
            }
        }
    }
    // for spin-polarized systems the original divides by two
    let mut ts = etemp * entropy / if other.is_some() { 2.0 } else { 1.0 };
    if paired {
        ts *= 2.0;
    }
    let full = input.method == "TEMPS";
    let entropy_term = if full { ts } else { ts / 2.0 };
    let _ = writeln!(scf, "          -S / Kb           = {}", fixed_or_stars(entropy, 12, 8));
    let _ = writeln!(
        scf,
        "          {}          = {}",
        if full { "-(T*S)  " } else { "-(T*S)/2" },
        fixed_or_stars(entropy_term, 12, 8)
    );
    let _ = writeln!(scf, "          Chem Pot          = {}", fixed_or_stars(emu, 12, 8));
    // the first band that holds less than a tenth of an electron ends the occupied ones; counted over the
    // k-points of this spin, and over as many bands as either spin has
    let mut highest_band = -5;
    for band in 0..width {
        let mut held = 0.0;
        for k in 0..this.points() {
            held += weights[k * width + band];
        }
        if held < 1.0e-1 {
            highest_band = band as i64;
            break;
        }
    }
    // the weights of this spin, in rows of its own number of bands
    let mut own = vec![0.0; this.points() * this.width];
    for k in 0..this.points() {
        own[k * this.width..(k + 1) * this.width].copy_from_slice(&weights[k * width..k * width + this.width]);
    }
    let weights = own;
    Ok(Found {
        weights,
        scf,
        highest_band,
        printed: ef + delef,
        shifted: ef,
        in_file: (ef, "TEMP"),
        label: "FERMI-SM.",
        gap: None,
        entropy_term,
    })
}

/// `RTBIS` of the original: the zero of `f` between `x1` and `x2` by halving, to 1e-10.
fn bisection(f: impl Fn(f64) -> f64, x1: f64, x2: f64) -> Result<f64> {
    const ACCURACY: f64 = 1.0e-10;
    const SMALL: f64 = 1.0e-13;
    let fmid = f(x2);
    let first = f(x1);
    if first * fmid >= 0.0 {
        if fmid.abs() < SMALL {
            return Ok(x2);
        }
        if first.abs() < SMALL {
            return Ok(x1);
        }
        return Err(Error::Invalid(format!(
            "the chemical potential is not between the lowest and the highest eigenvalue ({x1:.5} and {x2:.5} \
             Ry): the eigenvalues cannot hold the electrons of case.in2; raise emax in case.in1"
        )));
    }
    let (mut root, mut dx) = if first < 0.0 { (x1, x2 - x1) } else { (x2, x1 - x2) };
    for _ in 0..300 {
        dx *= 0.5;
        let xmid = root + dx;
        let fmid = f(xmid);
        if fmid <= 0.0 {
            root = xmid;
        }
        if dx.abs() < ACCURACY || fmid == 0.0 {
            return Ok(root);
        }
    }
    Err(Error::Invalid("too many bisections for the chemical potential".into()))
}

/// The tetrahedron method (`fermi_tetra` and `eweigh`).
///
/// With spin polarization the bands of the other spin stand behind those of this spin at every k-point, and the
/// states together hold all electrons, one each.
fn tetrahedral(
    input: &Input,
    this: &Bands,
    other: Option<&Bands>,
    tetrahedra: &Tetrahedra,
    electrons: f64,
) -> Result<Found> {
    let points = this.points();
    let switches = Switches::new(input.value);
    let spins = if other.is_some() { 2 } else { 1 };
    // `width` bands of each spin in a row of `spins * width` at every k-point
    let (width, energies) = match other {
        Some(other) => both(this, other, true),
        None => (this.width, this.energies.clone()),
    };
    let row = spins * width;
    let states = electrons / 2.0 * spins as f64;
    let mut scf = String::new();

    let mut fermi = tetrahedron::fermi_energy(states, row, &energies, tetrahedra)?;
    let mut weights = tetrahedron::weights(row, &energies, fermi, switches.correction, tetrahedra)?;
    let mut sum = 0.0;
    for w in &weights {
        sum += w;
    }
    if (sum - states).abs() > 10.0 * TOLERANCE {
        let _ = writeln!(
            scf,
            ":WARN : RESULT OF INTEGRATION: {}; SHOULD BE: {}",
            fixed_or_stars(sum, 13, 7),
            fixed_or_stars(states, 13, 7)
        );
        if (sum - states).abs() > 0.1 {
            // The original stops here too (`FERMI - Error`, "INTEGRATION FAILED"). It happens when states at
            // the Fermi energy are degenerate at all corners of the tetrahedra, which a mesh of one or very few
            // k-points makes likely: the number of states then jumps past the electrons.
            return Err(Error::Invalid(format!(
                "the tetrahedron integration gives {sum:.7} states instead of {states:.7}: with {points} \
                 k-point{} no Fermi energy holds the electrons (states at the Fermi energy are degenerate); \
                 use more k-points. lapw2 of WIEN2k stops in the same way",
                if points == 1 { "" } else { "s" }
            )));
        }
    }

    // Equal weights for degenerate states, then the occupied bands and the gaps (`eweigh`): the gap between
    // all states, and that of this spin alone.
    let (mut occupied_bands, mut highest, mut lowest_empty) = (0, -1000.0_f64, 1000.0_f64);
    let (mut highest_spin, mut lowest_empty_spin) = (-1000.0_f64, 1000.0_f64);
    for k in 0..points {
        for spin in 0..spins {
            let from = k * row + spin * width;
            equalize(
                &energies[from..from + width],
                &mut weights[from..from + width],
                switches.degenerate,
            );
        }
        for n in 0..width {
            for spin in 0..spins {
                let from = k * row + spin * width;
                let (e, w) = (&energies[from..from + width], &weights[from..from + width]);
                if w[n].abs() > OCCUPIED {
                    if spin == 0 {
                        occupied_bands = occupied_bands.max(n + 1);
                        highest_spin = highest_spin.max(e[n]);
                    }
                    highest = highest.max(e[n]);
                    if n >= 1 && (w[n] - w[n - 1]).abs() > OCCUPIED {
                        if spin == 0 {
                            lowest_empty_spin = lowest_empty_spin.min(e[n]);
                        }
                        lowest_empty = lowest_empty.min(e[n]);
                    }
                    if n + 1 < width && w[n + 1].abs() < OCCUPIED {
                        if spin == 0 {
                            lowest_empty_spin = lowest_empty_spin.min(e[n + 1]);
                        }
                        lowest_empty = lowest_empty.min(e[n + 1]);
                    }
                }
            }
        }
    }
    // the weights of this spin, with the factor two of spin where one state stands for both
    let factor = 2.0 / spins as f64;
    let mut own = vec![0.0; points * this.width];
    for k in 0..points {
        for n in 0..this.width {
            own[k * this.width + n] = weights[k * row + n] * factor;
        }
    }
    let weights = own;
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
    if spins == 2 {
        let gap = lowest_empty_spin - highest_spin;
        if gap > 1e-3 {
            let _ = writeln!(
                scf,
                ":GAP (this spin):{} Ry ={} eV (accurate value if proper k-mesh)",
                fixed_or_stars(gap, 10, 6),
                fixed_or_stars(gap * RYDBERG, 10, 3)
            );
        } else {
            scf.push_str(":GAP (this spin):    0.0    Ry =     0.0   eV (metal)\n");
        }
    }
    // The original carries the Fermi energy shifted by half a Rydberg and subtracts the half again to print it.
    let shifted = fermi + 0.5;
    let printed = shifted - 0.5;
    Ok(Found {
        weights,
        scf,
        highest_band: occupied_bands as i64,
        printed,
        shifted,
        in_file: (printed, "TETR"),
        label: "TETRAH.M.",
        gap,
        entropy_term: 0.0,
    })
}

/// The lines of the main program after the Fermi energy: ranges of the bands, the energy that separates the
/// semicore states, the Fermi energy, and `case.weight`.
fn finish(input: &Input, bands: &Bands, gmax: f64, electrons: f64, found: Found, paired: bool) -> Result<Occupation> {
    let (points, width) = (bands.points(), bands.width);
    let Found {
        mut weights,
        mut scf,
        highest_band,
        printed,
        shifted,
        in_file,
        label,
        gap,
        entropy_term,
    } = found;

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
        if number <= highest_band + 5 && number >= highest_band - 10 {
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
        "\n\n:NOE  : NUMBER OF ELECTRONS          ={}\n\n:FER  : F E R M I - ENERGY({label})= {}\n",
        fixed_or_stars(electrons, 9, 3),
        fixed_or_stars(printed, 14, 10)
    );
    let _ = writeln!(
        scf,
        ":GMA  : POTENTIAL AND CHARGE CUT-OFF{} Ry**.5",
        fixed_or_stars(gmax, 7, 2)
    );

    if paired {
        // one spin component stands for both: from here on (the file of the weights, the density) the weights
        // count twice, while the occupancies printed above are those of single states
        for w in &mut weights {
            *w *= 2.0;
        }
    }
    let mut weight_file = format!(
        "{} {} {}\n{points:8} K-POINTS\n",
        scientific(in_file.0, 23, 16),
        scientific(separation, 23, 16),
        in_file.1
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
        // no band below a tenth of an electron: all that are there count as occupied
        occupied_bands: if highest_band < 0 { width } else { highest_band as usize },
        entropy_term,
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
