//! The dielectric tensor of the electrons at zero frequency, for a calculation that has converged.
//!
//! The states of a dense mesh of k-points up to well above the Fermi energy (`lapw1`), their occupation
//! (`lapw2 -fermi`), the momentum matrix elements between full and empty bands (`optic`), the imaginary part of
//! the dielectric function by the tetrahedron method (`joint`) and from it the real part at zero frequency by
//! the Kramers-Kronig relation: `ε_ab = δ_ab + (2/π) ∫ Im ε_ab(ω) / ω dω`.
//!
//! This is the dielectric function of independent particles in the bands of the functional: no local fields
//! and no excitonic effects, and the gap is the one of the bands. For an insulator only: a metal has no finite
//! value. Not with spin-orbit coupling.

use crate::programs::{self, read};
use serde_json::{json, Value};
use std::path::Path;
use wienx_core::{Error, Result};
use wienx_electronic_structure::dielectric::{self, JointInput, Occupation, Products, Unit};
use wienx_electronic_structure::momentum;
use wienx_electronic_structure::valence::lattice::Geometry;
use wienx_electronic_structure::valence::tetrahedron;
use wienx_electronic_structure::valence::vector::Source;
use wienx_potential::System;

type M3 = [[f64; 3]; 3];

/// Step of the energy mesh of the transitions, Ry: that of the template of `case.injoint`.
const STEP: f64 = 0.001;

/// The most that the products of the matrix elements of all k-points may take, bytes.
const MOST_MEMORY: f64 = 2.0e9;

/// What is asked for.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Asked {
    /// Number of k-points in the whole zone (`kgen -n`).
    pub kpoints: usize,
    /// The states are taken up to this many Ry above the Fermi energy.
    pub above: f64,
}

impl Asked {
    pub(crate) const KPOINTS: usize = 5000;
    pub(crate) const ABOVE: f64 = 4.0;

    /// From the two numbers as they are typed; either may be missing.
    pub(crate) fn new(kpoints: Option<&str>, above: Option<&str>) -> Result<Self> {
        let kpoints = match kpoints {
            None => Self::KPOINTS,
            Some(text) => text
                .parse::<usize>()
                .ok()
                .filter(|n| (10..=1_000_000).contains(n))
                .ok_or_else(|| {
                    Error::Invalid(format!(
                        "the number of k-points of the dielectric tensor is a whole number from 10 to 1000000 \
                         (in the whole zone); got '{text}'"
                    ))
                })?,
        };
        let above = match above {
            None => Self::ABOVE,
            Some(text) => text
                .parse::<f64>()
                .ok()
                .filter(|e| (0.5..=50.0).contains(e))
                .ok_or_else(|| {
                    Error::Invalid(format!(
                        "the upper limit of the states of the dielectric tensor is 0.5 to 50 Ry above the Fermi \
                         energy; got '{text}'"
                    ))
                })?,
        };
        Ok(Self { kpoints, above })
    }
}

/// The last line of `case.in1` with the eigenvalues up to `above` Ry over the Fermi energy (or its own limit,
/// if that is higher) and no limit on their number.
fn with_limits(in1: &str, above: f64) -> Result<String> {
    let mut found = false;
    let mut out = String::with_capacity(in1.len() + 16);
    for line in in1.lines() {
        if let Some(rest) = line.strip_prefix("K-VECTORS FROM UNIT:") {
            let words: Vec<&str> = rest.split_whitespace().collect();
            let (Some(unit), Some(emin), Some(de)) = (
                words.first(),
                words.get(1).and_then(|w| w.parse::<f64>().ok()),
                words.get(2).and_then(|w| w.parse::<f64>().ok()),
            ) else {
                return Err(Error::Invalid(
                    "the line 'K-VECTORS FROM UNIT' of case.in1 cannot be read".into(),
                ));
            };
            out.push_str(&format!(
                "K-VECTORS FROM UNIT:{unit}   {emin:.1}{:>10.1}{:>6}   emin / de (emax=Ef+de) / nband\n",
                above.max(de),
                99999
            ));
            found = true;
        } else {
            out.push_str(line);
            out.push('\n');
        }
    }
    if found {
        Ok(out)
    } else {
        Err(Error::Invalid("case.in1 has no line 'K-VECTORS FROM UNIT'".into()))
    }
}

fn inverse(m: &M3) -> Option<M3> {
    let c = |i: usize, j: usize| {
        m[(i + 1) % 3][(j + 1) % 3] * m[(i + 2) % 3][(j + 2) % 3]
            - m[(i + 1) % 3][(j + 2) % 3] * m[(i + 2) % 3][(j + 1) % 3]
    };
    let det = m[0][0] * c(0, 0) + m[0][1] * c(0, 1) + m[0][2] * c(0, 2);
    (det.abs() > 1e-300).then(|| std::array::from_fn(|i| std::array::from_fn(|j| c(j, i) / det)))
}

fn product(a: &M3, b: &M3) -> M3 {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
}

fn transposed(a: &M3) -> M3 {
    std::array::from_fn(|i| std::array::from_fn(|j| a[j][i]))
}

/// The rotation from the Cartesian axes of the matrix elements (those of `BR1`) to the axes in which the
/// vectors of the position coordinates are `vectors` (one per row, bohr).
///
/// # Errors
/// If the two sets of axes are not related by a rotation: then the position coordinates do not refer to the
/// vectors that `BR1` belongs to.
fn rotation_to(vectors: &M3, br1: &M3) -> Result<M3> {
    let unavailable = || {
        Error::Invalid(
            "the dielectric tensor cannot be brought to the axes of the struct file for this lattice: the \
             calculated tensor is not available here"
                .into(),
        )
    };
    // r = 2π (BR1⁻¹)ᵀ x: the vector of coordinate i is 2π times row i of BR1⁻¹
    let ours = inverse(br1)
        .ok_or_else(unavailable)?
        .map(|row| row.map(|x| 2.0 * std::f64::consts::PI * x));
    // a_i = Q b_i for all three: Aᵀ = Q Bᵀ
    let q = product(
        &transposed(vectors),
        &inverse(&transposed(&ours)).ok_or_else(unavailable)?,
    );
    let identity = product(&q, &transposed(&q));
    let orthogonal = (0..3).all(|i| (0..3).all(|j| (identity[i][j] - if i == j { 1.0 } else { 0.0 }).abs() < 1e-6));
    if orthogonal {
        Ok(q)
    } else {
        Err(unavailable())
    }
}

/// The dielectric tensor of the electrons at zero frequency for the calculation in this directory, whose
/// density has converged. `vectors` are the vectors of the position coordinates in the axes the tensor is
/// wanted in (one per row, bohr); without them the axes are those of the matrix elements. `orbital`: the
/// states are those of an orbital potential (`lapw1 -orb`).
///
/// Writes the k-points, the states and the occupations of the dense mesh in place of those of the cycle;
/// `case.in1`, `case.klist` and `case.kgen` are put back.
pub(crate) fn static_dielectric(case: &str, asked: &Asked, orbital: bool, vectors: Option<&M3>) -> Result<Value> {
    let filled = |extension: &str| std::fs::metadata(format!("{case}.{extension}")).is_ok_and(|m| m.len() > 0);
    let complex = filled("in1c");
    let spins: &[&str] = if filled("clmup") && filled("clmdn") {
        &["up", "dn"]
    } else {
        &[""]
    };
    let in1 = if complex { "in1c" } else { "in1" };
    let kept: Vec<(&str, Option<Vec<u8>>)> = [in1, "klist", "kgen"]
        .into_iter()
        .map(|e| (e, std::fs::read(format!("{case}.{e}")).ok()))
        .collect();
    let result = on_dense_mesh(case, asked, orbital, vectors, (complex, spins, in1));
    for (extension, bytes) in kept {
        if let Some(bytes) = bytes {
            programs::replace(&format!("{case}.{extension}"), &bytes)?;
        }
    }
    result
}

fn on_dense_mesh(
    case: &str,
    asked: &Asked,
    orbital: bool,
    vectors: Option<&M3>,
    (complex, spins, in1): (bool, &[&str], &str),
) -> Result<Value> {
    let structure = crate::load(&format!("{case}.struct"))?;
    let geometry = Geometry::new(&structure, &System::new(&structure)?)?;
    let to_axes = match vectors {
        Some(vectors) => Some(rotation_to(vectors, &geometry.br1)?),
        None => None,
    };
    let in1_text = read(case, in1)?;
    let edited = with_limits(&in1_text, asked.above)?;
    programs::replace(&format!("{case}.{in1}"), edited.as_bytes())?;
    programs::kgen(case, &["-n", &asked.kpoints.to_string()])?;
    for spin in spins {
        let mut options: Vec<String> = Vec::new();
        if complex {
            options.push("-c".into());
        }
        if !spin.is_empty() {
            options.push(format!("-{spin}"));
        }
        if orbital {
            options.push("-orb".into());
        }
        programs::lapw1(case, &options.iter().map(String::as_str).collect::<Vec<_>>())?;
    }
    let operations = momentum::operations(&structure)?;
    let mut tensor = [[0.0; 3]; 3];
    let mut electrons = 0.0;
    let mut of_spins = Vec::new();
    let (mut irreducible, mut tetrahedra_count, mut highest) = (0, 0, 0.0f64);
    for spin in spins {
        let mut options: Vec<String> = Vec::new();
        if complex {
            options.push("-c".into());
        }
        if !spin.is_empty() {
            options.push(format!("-{spin}"));
        }
        options.push("-fermi".into());
        programs::lapw2(case, &options.iter().map(String::as_str).collect::<Vec<_>>())?;
        let weight = format!("weight{spin}");
        let occupation =
            Occupation::read(&read(case, &weight)?).map_err(|e| Error::Invalid(format!("{case}.{weight}: {e}")))?;
        let Some((occupied, gap)) = occupation.insulating() else {
            return Err(Error::Invalid(format!(
                "the dielectric tensor of the electrons is calculated for an insulator only: on the mesh of \
                 {} k-points{} bands are filled in part (a metal, or occupations that case.in2 smears)",
                asked.kpoints,
                if spin.is_empty() {
                    String::new()
                } else {
                    format!(" spin {spin}")
                }
            )));
        };
        let points = occupation.states.len();
        let most = occupation.states.iter().map(Vec::len).max().unwrap_or(0);
        let memory = points as f64 * occupied as f64 * most as f64 * 6.0 * 8.0;
        if memory > MOST_MEMORY {
            return Err(Error::Invalid(format!(
                "the matrix elements of {points} k-points, {occupied} full and {most} bands in all would take \
                 {:.1} GB: take fewer k-points or a lower limit of the states",
                memory / 1e9
            )));
        }
        let tetrahedra = tetrahedron::read(&read(case, "kgen")?, points)?;
        let (lowest, top) = occupation
            .states
            .iter()
            .flatten()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), s| (l.min(s.0), h.max(s.0)));
        let input = momentum::Input {
            points: 1_000_000_000,
            first_point: 1,
            emin: -1.0e6,
            emax: 1.0e6,
            valence_last: occupied,
            columns: (1..=6).collect(),
            elements: false,
            as_optic: false,
        };
        let vector = format!("{case}.vector{spin}");
        let mut products = Products {
            heads: ["x><x", "y><y", "z><z", "x><y", "x><z", "y><z"]
                .iter()
                .map(|pair| format!("Re <{pair}>"))
                .collect(),
            points: Vec::with_capacity(points),
        };
        momentum::elements(
            &structure,
            &in1_text,
            &read(case, &format!("vsp{spin}"))?,
            Source::File(Path::new(&vector)),
            complex,
            &input,
            |found| {
                let rows = found
                    .p
                    .iter()
                    .map(|p| momentum::symmetrized(*p, &operations)[..6].to_vec())
                    .collect();
                products.points.push((found.first, found.last, rows));
                Ok(())
            },
        )
        .map_err(|e| Error::Invalid(format!("{case}: {e}")))?;
        let joint_input = JointInput {
            first: 1,
            last: most,
            lower_last: occupied,
            emin: 0.0,
            step: STEP,
            emax: top - lowest + 2.0 * STEP,
            unit: Unit::Ry,
            columns: 6,
        };
        let joint = dielectric::joint(&joint_input, &products, &occupation, &tetrahedra, geometry.volume)
            .map_err(|e| Error::Invalid(format!("{case}: {e}")))?;
        drop(products);
        let mut parts = [0.0; 6];
        for (column, part) in parts.iter_mut().enumerate() {
            *part = dielectric::static_part(&joint, column)?;
        }
        for (column, (i, j)) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)].into_iter().enumerate() {
            tensor[i][j] += parts[column];
            if i != j {
                tensor[j][i] += parts[column];
            }
        }
        let counted: f64 = (0..3)
            .map(|c| dielectric::electrons_of_sum_rule(&joint, c))
            .sum::<f64>()
            / 3.0;
        electrons += counted;
        irreducible = points;
        tetrahedra_count = tetrahedra.list.len();
        highest = highest.max(joint.energies.last().copied().unwrap_or(0.0));
        of_spins.push(json!({ "spin": if spin.is_empty() { Value::Null } else { json!(spin) },
            "full_bands": occupied, "bands": most, "gap_ry": gap, "fermi_ry": occupation.fermi,
            "sum_rule_electrons": counted }));
    }
    for (i, row) in tensor.iter_mut().enumerate() {
        row[i] += 1.0;
    }
    let turned = match &to_axes {
        Some(q) => product(&product(q, &tensor), &transposed(q)),
        None => tensor,
    };
    // symmetric, and what is zero by symmetry without the last bits of the sums
    let in_axes: M3 = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let mean = 0.5 * (turned[i][j] + turned[j][i]);
            if mean.abs() < 1e-10 {
                0.0
            } else {
                mean
            }
        })
    });
    let valence = {
        let extension = if complex { "in2c" } else { "in2" };
        wienx_electronic_structure::valence::input::read(&read(case, extension)?, structure.sites.len())
            .map(|i| i.electrons)
            .ok()
    };
    Ok(json!({
        "tensor": in_axes,
        "axes": if to_axes.is_some() { "Cartesian, those of the vectors given to Phonopy" } else { "Cartesian, those of the matrix elements of optic" },
        "kpoints": asked.kpoints, "irreducible_kpoints": irreducible, "tetrahedra": tetrahedra_count,
        "above_fermi_ry": asked.above, "transitions_up_to_ry": highest, "step_ry": STEP,
        "spins": of_spins,
        "gap_ry": of_spins.iter().filter_map(|s| s["gap_ry"].as_f64()).fold(f64::INFINITY, f64::min),
        "sum_rule_electrons": electrons, "valence_electrons": valence,
        "approximation": "independent particles in the bands of the functional: no local fields, no excitons",
    }))
}

/// `wienx epsilon CASE [-k N] [-de E] [-orb]`: the dielectric tensor of the electrons at zero frequency of a
/// calculation that has converged, printed and written to `CASE.epsilon0.json`.
pub fn epsilon(case: &str, options: &[&str]) -> Result<bool> {
    let mut words = options.iter();
    let (mut kpoints, mut above, mut orbital) = (None, None, false);
    while let Some(word) = words.next() {
        match *word {
            "-k" => kpoints = Some(*words.next().ok_or_else(|| Error::Invalid("-k needs a number".into()))?),
            "-de" => {
                above = Some(
                    *words
                        .next()
                        .ok_or_else(|| Error::Invalid("-de needs a number".into()))?,
                )
            }
            "-orb" => orbital = true,
            other => return Err(Error::Invalid(format!("epsilon does not know the option '{other}'"))),
        }
    }
    let asked = Asked::new(kpoints, above)?;
    let found = static_dielectric(case, &asked, orbital, None)?;
    let name = format!("{case}.epsilon0.json");
    programs::replace(&name, format!("{found}\n").as_bytes())?;
    let tensor: M3 = serde_json::from_value(found["tensor"].clone())
        .map_err(|_| Error::Invalid("the tensor cannot be read back".into()))?;
    println!(
        "dielectric tensor of the electrons at zero frequency ({} k-points in the zone, {} irreducible, states \
         up to {} Ry above the Fermi energy):",
        asked.kpoints, found["irreducible_kpoints"], asked.above
    );
    for row in tensor {
        println!("  {:12.6} {:12.6} {:12.6}", row[0], row[1], row[2]);
    }
    println!(
        "gap {:.5} Ry; the sum rule counts {:.3} electrons{}; independent particles, no local fields; written \
         to {name}",
        found["gap_ry"].as_f64().unwrap_or(f64::NAN),
        found["sum_rule_electrons"].as_f64().unwrap_or(f64::NAN),
        found["valence_electrons"]
            .as_f64()
            .map_or(String::new(), |n| format!(" of {n} valence electrons")),
    );
    println!("{case}.vector, {case}.energy and {case}.weight are now those of the dense mesh");
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_last_line_of_in1_gets_the_new_limits() {
        let in1 = " 0    0.30     0.0000 CONT 1\nK-VECTORS FROM UNIT:4   -9.0       1.5    10   emin / de (emax=Ef+de) / nband\n";
        let edited = with_limits(in1, 4.0).unwrap();
        assert_eq!(
            edited,
            " 0    0.30     0.0000 CONT 1\nK-VECTORS FROM UNIT:4   -9.0       4.0 99999   emin / de (emax=Ef+de) / nband\n"
        );
        // a limit that is higher already is kept
        assert!(with_limits(&in1.replace("1.5", "6.0"), 4.0)
            .unwrap()
            .contains("       6.0 99999"));
        assert!(with_limits(" 0    0.30     0.0000 CONT 1\n", 4.0).is_err());
    }

    #[test]
    fn the_settings_are_kept_within_their_ranges() {
        assert_eq!(
            Asked::new(None, None).unwrap(),
            Asked {
                kpoints: 5000,
                above: 4.0
            }
        );
        assert_eq!(
            Asked::new(Some("800"), Some("2.5")).unwrap(),
            Asked {
                kpoints: 800,
                above: 2.5
            }
        );
        assert!(Asked::new(Some("5"), None).is_err());
        assert!(Asked::new(Some("many"), None).is_err());
        assert!(Asked::new(None, Some("0.1")).is_err());
        assert!(Asked::new(None, Some("nan")).is_err());
    }

    #[test]
    fn the_axes_of_two_settings_of_a_lattice_are_a_rotation_apart() {
        // BR1 of a hexagonal lattice as WIEN2k has it, and position vectors turned by 30 degrees about z
        let (a, c) = (6.0f64, 10.0f64);
        let tpi = 2.0 * std::f64::consts::PI;
        let br1 = [
            [tpi / (3f64.sqrt() * a) * 2.0, tpi / (3f64.sqrt() * a), 0.0],
            [0.0, tpi / a, 0.0],
            [0.0, 0.0, tpi / c],
        ];
        let ours = inverse(&br1).unwrap().map(|row| row.map(|x| tpi * x));
        let q = rotation_to(&ours, &br1).unwrap();
        assert!((0..3).all(|i| (0..3).all(|j| (q[i][j] - if i == j { 1.0 } else { 0.0 }).abs() < 1e-12)));
        let (cos, sin) = (30f64.to_radians().cos(), 30f64.to_radians().sin());
        let turn = [[cos, -sin, 0.0], [sin, cos, 0.0], [0.0, 0.0, 1.0]];
        let turned: M3 =
            std::array::from_fn(|i| std::array::from_fn(|k| (0..3).map(|l| turn[k][l] * ours[i][l]).sum()));
        let q = rotation_to(&turned, &br1).unwrap();
        assert!((0..3).all(|i| (0..3).all(|j| (q[i][j] - turn[i][j]).abs() < 1e-12)));
        // other vectors altogether are refused
        let mut other = ours;
        other[2] = [0.0, 3.0, c];
        assert!(rotation_to(&other, &br1).is_err());
    }
}
