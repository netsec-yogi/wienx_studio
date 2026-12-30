//! Infrared and Raman spectra drawn from the lines of a phonon calculation.
//!
//! A phonon calculation gives lines: a frequency and an infrared intensity or a Raman activity for every set
//! of degenerate modes at the zone centre (`case.phonons.json`). Nothing in it gives a line a width, which
//! comes from anharmonicity, disorder and the instrument. Here every line becomes a Lorentzian of one width
//! that the user chooses, with the area of the line, and the Lorentzians are added. For the Raman spectrum the
//! activities can be turned into the intensities of the Stokes lines for a laser and a temperature.

use crate::programs::Flags;
use serde_json::{json, Value};
use wienx_core::{Error, Result};

/// Speed of light in nm THz: a wavelength in nm has the frequency `C_NM_THZ / wavelength`.
const C_NM_THZ: f64 = 299_792.458;
/// Planck's constant over Boltzmann's, in K per THz (CODATA 2018, both exact).
const KELVIN_PER_THZ: f64 = 47.992_430_733_662_21;
/// The width a line is drawn with if none is asked for, in THz (5 cm⁻¹).
const WIDTH: f64 = 0.15;
/// The temperature of the Stokes intensities if a laser is given without one, in K.
const TEMPERATURE: f64 = 300.0;
/// The most points a spectrum is given on.
const MOST_POINTS: usize = 20_000;

/// What is asked of the spectra.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Asked {
    /// Full width at half maximum of every line, in THz.
    pub width: f64,
    /// Wavelength of the light of a Raman experiment in nm and the temperature in K: the Raman spectrum is then
    /// made of Stokes intensities and not of activities.
    pub stokes: Option<(f64, f64)>,
}

impl Asked {
    pub(crate) fn new(width: Option<f64>, laser: Option<f64>, temperature: Option<f64>) -> Result<Self> {
        let width = width.unwrap_or(WIDTH);
        if !(0.001..=30.0).contains(&width) {
            return Err(Error::Invalid(format!(
                "-width needs the full width at half maximum of a line in THz, from 0.001 to 30, got {width}"
            )));
        }
        let stokes = match (laser, temperature) {
            (None, None) => None,
            (None, Some(_)) => {
                return Err(Error::Invalid(
                    "-temperature belongs to -laser NM: without the light of the experiment the Raman spectrum is \
                     made of activities, which have no temperature"
                        .into(),
                ))
            }
            (Some(laser), temperature) => {
                let temperature = temperature.unwrap_or(TEMPERATURE);
                if !(100.0..=20_000.0).contains(&laser) {
                    return Err(Error::Invalid(format!(
                        "-laser needs the wavelength of the light in nm, from 100 to 20000, got {laser}"
                    )));
                }
                if !(0.0..=5000.0).contains(&temperature) {
                    return Err(Error::Invalid(format!(
                        "-temperature needs kelvin from 0 to 5000, got {temperature}"
                    )));
                }
                Some((laser, temperature))
            }
        };
        Ok(Self { width, stokes })
    }
}

/// A Lorentzian of area one and full width at half maximum `width`, at the distance `x` from its centre.
fn lorentzian(x: f64, width: f64) -> f64 {
    let half = 0.5 * width;
    half / (std::f64::consts::PI * (x * x + half * half))
}

/// What turns the activity of a mode of frequency `mode` (THz) into the intensity of its Stokes line for light of
/// frequency `light` (THz) at `temperature` (K), up to a constant: `(ν₀ − ν)⁴ / ν × (n + 1)` with the number of
/// phonons `n = 1/(exp(hν/kT) − 1)`.
fn stokes_factor(light: f64, mode: f64, temperature: f64) -> f64 {
    let occupation = if temperature > 0.0 {
        1.0 / (KELVIN_PER_THZ * mode / temperature).exp_m1()
    } else {
        0.0
    };
    (light - mode).powi(4) / mode * (occupation + 1.0)
}

/// One line: frequency in THz, what it weighs, and the modes it is made of.
struct Line {
    frequency: f64,
    weight: f64,
    modes: Value,
}

/// The lines of one kind (`infrared` with `intensity`, `raman` with `activity`) that can be drawn, and those
/// that cannot, with the reason.
fn lines_of(gamma: &Value, kind: &str, weight: &str) -> Result<(Vec<Line>, Vec<Value>)> {
    let all = gamma[kind]["lines"]
        .as_array()
        .ok_or_else(|| Error::Invalid(format!("the lines of the {kind} spectrum cannot be read")))?;
    let (mut drawn, mut left) = (Vec::new(), Vec::new());
    for line in all {
        if line["acoustic"] == true {
            continue;
        }
        let (Some(frequency), Some(value)) = (line["frequency"].as_f64(), line[weight].as_f64()) else {
            return Err(Error::Invalid(format!("a line of the {kind} spectrum cannot be read")));
        };
        if frequency <= 0.0 {
            left.push(json!({ "frequency": frequency, "modes": line["modes"],
                "reason": "an imaginary frequency: the structure is not stable against this mode" }));
        } else {
            drawn.push(Line {
                frequency,
                weight: value.max(0.0),
                modes: line["modes"].clone(),
            });
        }
    }
    Ok((drawn, left))
}

/// The sum of the Lorentzians of the lines on the grid.
fn drawn(lines: &[Line], grid: &[f64], width: f64) -> Vec<f64> {
    grid.iter()
        .map(|&x| {
            lines
                .iter()
                .map(|l| l.weight * lorentzian(x - l.frequency, width))
                .sum()
        })
        .collect()
}

/// The infrared and the Raman spectrum of a phonon calculation (`case.phonons.json` as a value), whichever it
/// has the lines of.
///
/// # Errors
/// `Invalid` if the calculation has neither infrared intensities nor Raman activities, if no line of them can
/// be drawn, or if the light of the experiment is not far above the phonons.
pub(crate) fn vibrational(result: &Value, asked: &Asked) -> Result<Value> {
    let gamma = &result["gamma"];
    let has = |kind: &str| gamma[kind]["lines"].is_array();
    if !has("infrared") && !has("raman") {
        return Err(Error::Invalid(
            "this phonon calculation has neither infrared intensities (they need Born effective charges, -born) nor \
             Raman activities (-raman): there is nothing to draw a spectrum from"
                .into(),
        ));
    }
    let infrared = if has("infrared") {
        Some(lines_of(gamma, "infrared", "intensity")?)
    } else {
        None
    };
    let mut raman = if has("raman") {
        Some(lines_of(gamma, "raman", "activity")?)
    } else {
        None
    };
    let highest = [&infrared, &raman]
        .into_iter()
        .flatten()
        .flat_map(|(lines, _)| lines.iter().map(|l| l.frequency))
        .fold(0.0_f64, f64::max);
    if highest <= 0.0 {
        return Err(Error::Invalid(
            "no line of this calculation has a real frequency".into(),
        ));
    }
    // Stokes intensities, relative to the strongest line
    let mut activities = Vec::new();
    let mut light = None;
    if let (Some((lines, _)), Some((laser, temperature))) = (raman.as_mut(), asked.stokes) {
        let frequency = C_NM_THZ / laser;
        if frequency < 10.0 * highest {
            return Err(Error::Invalid(format!(
                "light of {laser} nm has {frequency:.0} THz, which is not far above the highest mode ({highest:.1} \
                 THz): the Raman activities hold far from resonance and for light far above the phonons"
            )));
        }
        activities = lines.iter().map(|l| l.weight).collect();
        for line in lines.iter_mut() {
            line.weight *= stokes_factor(frequency, line.frequency, temperature);
        }
        let strongest = lines.iter().map(|l| l.weight).fold(0.0_f64, f64::max);
        if strongest > 0.0 {
            for line in lines.iter_mut() {
                line.weight /= strongest;
            }
        }
        light = Some((laser, frequency, temperature));
    }
    let top = highest + (10.0 * asked.width).max(0.1 * highest);
    let points = ((top / (asked.width / 20.0)).ceil() as usize).clamp(400, MOST_POINTS);
    let step = top / points as f64;
    let grid: Vec<f64> = (0..=points).map(|i| i as f64 * step).collect();
    let mut answer = json!({
        "width_thz": asked.width,
        "shape": "Lorentzian of area one, full width at half maximum width_thz, the same for every line",
        "frequencies": grid,
        "step_thz": step,
        "units": { "frequency": "THz" },
        "note": "The width is chosen, not calculated: a phonon calculation in the harmonic approximation gives \
                 lines without a width.",
    });
    if let Some((lines, left)) = &infrared {
        answer["infrared"] = json!({
            "units": format!("{} per THz", gamma["infrared"]["units"].as_str().unwrap_or("e^2/amu")),
            "line_units": gamma["infrared"]["units"],
            "lines": lines.iter().map(|l| json!({ "frequency": l.frequency, "intensity": l.weight, "modes": l.modes }))
                .collect::<Vec<_>>(),
            "left_out": left,
            "spectrum": drawn(lines, &grid, asked.width),
        });
    }
    if let Some((lines, left)) = &raman {
        let mut of = json!({
            "left_out": left,
            "spectrum": drawn(lines, &grid, asked.width),
        });
        match light {
            Some((laser, frequency, temperature)) => {
                of["quantity"] = json!("stokes_intensity");
                of["units"] = json!("relative to the strongest line, per THz");
                of["line_units"] = json!("relative to the strongest line");
                of["laser_nm"] = json!(laser);
                of["laser_thz"] = json!(frequency);
                of["temperature_k"] = json!(temperature);
                of["factor"] = json!("(laser - frequency)^4 / frequency * (n + 1), n = 1/(exp(h frequency / k T) - 1)");
                of["lines"] = lines
                    .iter()
                    .zip(&activities)
                    .map(|(l, a)| json!({ "frequency": l.frequency, "activity": a, "intensity": l.weight, "modes": l.modes }))
                    .collect();
            }
            None => {
                of["quantity"] = json!("activity");
                of["units"] = json!(format!(
                    "{} per THz",
                    gamma["raman"]["units"].as_str().unwrap_or("angstrom^4/amu")
                ));
                of["line_units"] = gamma["raman"]["units"].clone();
                of["lines"] = lines
                    .iter()
                    .map(|l| json!({ "frequency": l.frequency, "activity": l.weight, "intensity": l.weight, "modes": l.modes }))
                    .collect();
            }
        }
        answer["raman"] = of;
    }
    Ok(answer)
}

/// `wienx spectra case [-width THz] [-laser NM [-temperature K]]`: the spectra of the phonon calculation in
/// this directory, one line of JSON on the standard output. Nothing is written.
///
/// # Errors
/// `Invalid` for a bad option, a missing or unreadable `case.phonons.json`, and what [`vibrational`] refuses.
pub fn spectra(case: &str, options: &[&str]) -> Result<bool> {
    let mut flags = Flags(options.to_vec());
    let width: Option<f64> = flags.value("-width")?;
    let laser: Option<f64> = flags.value("-laser")?;
    let temperature: Option<f64> = flags.value("-temperature")?;
    flags.finish()?;
    let asked = Asked::new(width, laser, temperature)?;
    let name = format!("{case}.phonons.json");
    let text = std::fs::read_to_string(&name).map_err(|_| {
        Error::Invalid(format!(
            "{name} is not here: spectra are drawn from a finished phonon calculation"
        ))
    })?;
    let result: Value = serde_json::from_str(&text).map_err(|_| Error::Invalid(format!("{name} cannot be read")))?;
    println!("{}", vibrational(&result, &asked)?);
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn result() -> Value {
        json!({ "gamma": {
            "infrared": { "units": "e^2/amu", "lines": [
                { "acoustic": true, "frequency": 0.0, "intensity": 0.0, "modes": [0, 1, 2] },
                { "acoustic": false, "frequency": 10.0, "intensity": 2.0, "modes": [3, 4] },
                { "acoustic": false, "frequency": 14.0, "intensity": 0.5, "modes": [5] },
            ] },
            "raman": { "units": "angstrom^4/amu", "lines": [
                { "acoustic": true, "frequency": 0.0, "activity": 0.0, "modes": [0, 1, 2] },
                { "acoustic": false, "frequency": 10.0, "activity": 4.0, "modes": [3, 4] },
                { "acoustic": false, "frequency": 14.0, "activity": 4.0, "modes": [5] },
                { "acoustic": false, "frequency": -2.0, "activity": 1.0, "modes": [6] },
            ] },
        } })
    }

    fn numbers(value: &Value) -> Vec<f64> {
        value.as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect()
    }

    #[test]
    fn a_line_keeps_its_area_its_place_and_its_width() {
        let asked = Asked::new(Some(0.2), None, None).unwrap();
        let made = vibrational(&result(), &asked).unwrap();
        let grid = numbers(&made["frequencies"]);
        let spectrum = numbers(&made["infrared"]["spectrum"]);
        let step = made["step_thz"].as_f64().unwrap();
        assert!(step <= 0.2 / 20.0 + 1e-12);
        // the highest point is at the strongest line, and its height is that of a Lorentzian of this area
        let top = (0..grid.len())
            .max_by(|&a, &b| spectrum[a].total_cmp(&spectrum[b]))
            .unwrap();
        assert!((grid[top] - 10.0).abs() <= step);
        let alone = 2.0 * 2.0 / (std::f64::consts::PI * 0.2);
        assert!(
            (spectrum[top] - alone).abs() < 2e-3 * alone,
            "{} against {alone}",
            spectrum[top]
        );
        // half the height half a width away
        let beside = spectrum[top + (0.1 / step).round() as usize];
        assert!((beside / spectrum[top] - 0.5).abs() < 5e-3);
        // the area under the curve is the sum of the lines but for the tails beyond the grid
        let area: f64 = spectrum.iter().sum::<f64>() * step;
        assert!((area - 2.5).abs() < 0.02 * 2.5, "{area}");
        // the Raman spectrum of activities: both lines as high as each other, the imaginary one left out
        let raman = &made["raman"];
        assert_eq!(raman["quantity"], "activity");
        assert_eq!(raman["lines"].as_array().unwrap().len(), 2);
        assert_eq!(raman["left_out"][0]["frequency"], -2.0);
        assert_eq!(raman["units"], "angstrom^4/amu per THz");
    }

    #[test]
    fn stokes_intensities_follow_the_light_and_the_temperature() {
        let light = C_NM_THZ / 532.0;
        // at zero temperature only the frequencies count
        let cold = Asked::new(None, Some(532.0), Some(0.0)).unwrap();
        let made = vibrational(&result(), &cold).unwrap();
        let lines = made["raman"]["lines"].as_array().unwrap();
        let ratio = lines[1]["intensity"].as_f64().unwrap() / lines[0]["intensity"].as_f64().unwrap();
        let expected = ((light - 14.0) / (light - 10.0)).powi(4) * 10.0 / 14.0;
        assert!((ratio - expected).abs() < 1e-12);
        assert_eq!(lines[0]["intensity"], 1.0);
        assert_eq!(lines[0]["activity"], 4.0);
        assert_eq!(made["raman"]["quantity"], "stokes_intensity");
        // at 300 K the lower mode has more phonons
        let warm = Asked::new(None, Some(532.0), None).unwrap();
        assert_eq!(warm.stokes, Some((532.0, 300.0)));
        let n = |f: f64| 1.0 / ((KELVIN_PER_THZ * f / 300.0).exp() - 1.0);
        let made = vibrational(&result(), &warm).unwrap();
        let lines = made["raman"]["lines"].as_array().unwrap();
        let ratio = lines[1]["intensity"].as_f64().unwrap() / lines[0]["intensity"].as_f64().unwrap();
        assert!((ratio - expected * (n(14.0) + 1.0) / (n(10.0) + 1.0)).abs() < 1e-12);
        // h/k: a mode of 1 THz is 47.99 K
        assert!((KELVIN_PER_THZ - 6.626_070_15e-34 * 1e12 / 1.380_649e-23).abs() < 1e-9);
    }

    #[test]
    fn what_cannot_be_drawn_is_refused() {
        let message = |r: Result<Value>| r.unwrap_err().to_string();
        let asked = Asked::new(None, None, None).unwrap();
        assert!(message(vibrational(&json!({ "gamma": { "sets": [] } }), &asked)).contains("nothing to draw"));
        assert!(Asked::new(Some(0.0), None, None)
            .unwrap_err()
            .to_string()
            .contains("0.001 to 30"));
        assert!(Asked::new(None, None, Some(300.0))
            .unwrap_err()
            .to_string()
            .contains("belongs to -laser"));
        assert!(Asked::new(None, Some(50.0), None)
            .unwrap_err()
            .to_string()
            .contains("100 to 20000"));
        // infrared light is not far above the phonons
        let far = Asked::new(None, Some(10_000.0), None).unwrap();
        assert!(message(vibrational(&result(), &far)).contains("not far above"));
        // without Raman activities the light changes nothing
        let mut only = result();
        only["gamma"].as_object_mut().unwrap().remove("raman");
        let made = vibrational(&only, &far).unwrap();
        assert!(made.get("raman").is_none() && made["infrared"]["lines"].as_array().unwrap().len() == 2);
    }
}
