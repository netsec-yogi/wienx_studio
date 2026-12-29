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
//!
//! The same transitions give the optical spectra (`optics`): the dielectric function over the energy with what
//! follows from it, also for a metal, where only the transitions between the bands are there (no Drude term).

use crate::programs::{self, read};
use serde_json::{json, Value};
use std::path::Path;
use wienx_core::{Error, Result};
use wienx_electronic_structure::dielectric::{self, JointInput, Occupation, Products, Unit};
use wienx_electronic_structure::kdotp;
use wienx_electronic_structure::kmesh::{self, Density, KMesh, Reduction};
use wienx_electronic_structure::momentum;
use wienx_electronic_structure::valence::lattice::Geometry;
use wienx_electronic_structure::valence::tetrahedron;
use wienx_electronic_structure::valence::vector::Source;
use wienx_potential::System;

type M3 = [[f64; 3]; 3];

/// The bands at a point of a finer mesh and the rows of `case.symmat` there.
type Beside = (Vec<f64>, Vec<Vec<f64>>);

/// Step of the energy mesh of the transitions, Ry: that of the template of `case.injoint`.
const STEP: f64 = 0.001;

/// The most that the products of the matrix elements of all k-points may take, bytes.
const MOST_MEMORY: f64 = 2.0e9;

/// The states of a k-point up to this many Ry above the Fermi energy make the bands beside it (k·p).
const KP_ABOVE: f64 = 1.0;

/// The bands beside a k-point are compared with the eigenvalues of its neighbours within this many Ry of the
/// Fermi energy.
const KP_WINDOW: f64 = 0.15;

/// Up to this root mean square of the differences to the eigenvalues of the neighbouring k-points, Ry, the bands
/// between the k-points are taken as good: aluminium is within one per cent of its plasma frequency at three
/// times as much. Beyond it the result says that more k-points are needed.
const KP_GOOD: f64 = 0.002;

/// The same for the finer mesh of the transitions, where all bands up to the limit asked for are compared: the
/// default broadening of the spectra, 0.1 eV.
const KP_GOOD_WIDE: f64 = 0.007;

/// So many bands above the highest one with electrons are followed on the finer mesh: one of them may come
/// below the Fermi energy between the points of the mesh of the transitions.
const KP_MORE: usize = 4;

/// With a finer mesh of the transitions the states of `lapw1` go this many Ry above the limit asked for: the bands
/// of k·p within 1 Ry of the highest state miss the eigenvalues of the neighbouring k-points by tenths of a Ry,
/// those below by a few mRy.
const KP_MARGIN: f64 = 1.0;

/// The most points that the finer mesh of the plasma frequency may have in the whole zone.
const FINEST: usize = 2_000_000;

/// Without a factor given, the mesh of the plasma frequency is made so fine that its points are no farther
/// apart than this along any reciprocal vector, bohr⁻¹.
const KP_SPACING: f64 = 0.015;

/// The largest factor of the finer mesh.
const MOST_REFINED: u32 = 15;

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

/// What the transitions between the bands on a dense mesh gave, for every spin.
struct Dense {
    /// The imaginary part of the dielectric function of every spin: six columns (xx, yy, zz, xy, xz, yz).
    joints: Vec<dielectric::Joint>,
    /// What is told about every spin.
    spins: Vec<Value>,
    irreducible: usize,
    tetrahedra: usize,
    /// Whether bands are filled in part.
    metal: bool,
    /// The smallest gap between full and empty bands over the spins, Ry; for an insulator.
    gap: Option<f64>,
    /// For a metal: the squared plasma frequencies along x, y and z in eV², the spins added.
    plasma2: Option<[f64; 3]>,
    /// For a metal: the mesh that the plasma frequency was summed on, if it is not that of the transitions.
    finer: Value,
    /// The mesh that the transitions were summed on, if it is not that of `lapw1`.
    wider: Value,
    br1: M3,
    /// Valence electrons of `case.in2`.
    valence: Option<f64>,
}

/// The files of the k-mesh of the cycle that the dense mesh takes the names of.
fn of_the_mesh(case: &str, spins: &[&str], in1: &str) -> Vec<String> {
    let mut names: Vec<String> = [in1, "klist", "kgen", "outputkgen"]
        .iter()
        .map(|e| format!("{case}.{e}"))
        .collect();
    for spin in spins {
        names.extend(
            [
                "energy", "vector", "output1", "scf1", "nsh", "weight", "scf2", "output2",
            ]
            .iter()
            .map(|e| format!("{case}.{e}{spin}")),
        );
    }
    names
}

/// The transitions between the bands of the calculation in this directory on a dense mesh of its own. The
/// files of the k-mesh of the cycle (and `case.in1`, which gets another limit of the eigenvalues) are set
/// aside and brought back at the end, also after an error; nothing of the dense mesh is left.
fn transitions(
    case: &str,
    asked: &Asked,
    (finer_transitions, refine): (Option<u32>, Option<u32>),
    orbital: bool,
    unit: Unit,
    insulator_only: bool,
) -> Result<Dense> {
    crate::bands::bring_back(case)?;
    let filled = |extension: &str| std::fs::metadata(format!("{case}.{extension}")).is_ok_and(|m| m.len() > 0);
    let complex = filled("in1c");
    let spins: &[&str] = if filled("clmup") && filled("clmdn") {
        &["up", "dn"]
    } else {
        &[""]
    };
    for spin in spins {
        if !filled(&format!("vsp{spin}")) {
            return Err(Error::Invalid(format!(
                "{case}.vsp{spin} is not there: the optical properties need the potential of a converged calculation"
            )));
        }
    }
    if ["energyso", "energysoup", "vectorso", "vectorsoup"]
        .iter()
        .any(|e| filled(e))
    {
        return Err(Error::Invalid(format!(
            "{case} is a calculation with spin-orbit coupling: the matrix elements between spinors are not available"
        )));
    }
    let in1 = if complex { "in1c" } else { "in1" };
    // for k·p the states go higher than the transitions that are wanted: the highest of them are not good beside
    // their k-point, where the states above them are missing
    let margin = if finer_transitions.is_some_and(|m| m > 1) {
        KP_MARGIN
    } else {
        0.0
    };
    let in1_text = with_limits(&read(case, in1)?, asked.above + margin)?;
    let names = of_the_mesh(case, spins, in1);
    let aside = crate::bands::Aside::files(&names)?;
    let result = on_dense_mesh(
        case,
        asked,
        (finer_transitions, refine),
        orbital,
        unit,
        insulator_only,
        (complex, spins, in1, &in1_text),
    );
    for name in &names {
        let _ = std::fs::remove_file(name);
    }
    drop(aside);
    result
}

fn on_dense_mesh(
    case: &str,
    asked: &Asked,
    (finer_transitions, refine): (Option<u32>, Option<u32>),
    orbital: bool,
    unit: Unit,
    insulator_only: bool,
    (complex, spins, in1, in1_text): (bool, &[&str], &str, &str),
) -> Result<Dense> {
    let structure = crate::load(&format!("{case}.struct"))?;
    let geometry = Geometry::new(&structure, &System::new(&structure)?)?;
    programs::replace(&format!("{case}.{in1}"), in1_text.as_bytes())?;
    programs::kgen(case, &["-n", &asked.kpoints.to_string()])?;
    let of = |spin: &str, more: &[&str]| -> Vec<String> {
        let mut options: Vec<String> = Vec::new();
        if complex {
            options.push("-c".into());
        }
        if !spin.is_empty() {
            options.push(format!("-{spin}"));
        }
        options.extend(more.iter().map(|m| (*m).to_string()));
        options
    };
    for spin in spins {
        let options = of(spin, if orbital { &["-orb"] } else { &[] });
        programs::lapw1(case, &options.iter().map(String::as_str).collect::<Vec<_>>())?;
    }
    let operations = momentum::operations(&structure)?;
    let mut dense = Dense {
        joints: Vec::new(),
        spins: Vec::new(),
        irreducible: 0,
        tetrahedra: 0,
        metal: false,
        gap: None,
        plasma2: None,
        finer: Value::Null,
        wider: Value::Null,
        br1: geometry.br1,
        valence: None,
    };
    // the occupations of both spins before the matrix elements of either: a metal is known early
    let mut occupations = Vec::new();
    for spin in spins {
        let options = of(spin, &["-fermi"]);
        programs::lapw2(case, &options.iter().map(String::as_str).collect::<Vec<_>>())?;
        let weight = format!("weight{spin}");
        let occupation =
            Occupation::read(&read(case, &weight)?).map_err(|e| Error::Invalid(format!("{case}.{weight}: {e}")))?;
        let insulating = occupation.insulating();
        if insulating.is_none() && insulator_only {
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
        }
        dense.metal |= insulating.is_none();
        occupations.push((occupation, insulating));
    }
    // the transitions on a finer mesh, if asked for: the bands and elements between the k-points from k·p
    let wider = match finer_transitions {
        Some(factor) if factor > 1 => Finer::new(
            &structure,
            asked.kpoints,
            Some(factor),
            &geometry.br1,
            occupations[0].0.states.len(),
        )?,
        _ => None,
    };
    // a metal: the plasma frequency is summed on a finer mesh still, with the bands between the k-points from k·p
    let finer = if dense.metal && refine != Some(1) {
        Finer::new(
            &structure,
            asked.kpoints,
            refine,
            &geometry.br1,
            occupations[0].0.states.len(),
        )?
        .filter(|f| wider.as_ref().is_none_or(|w| f.factor > w.factor))
    } else {
        None
    };
    let heads: Vec<String> = ["x><x", "y><y", "z><z", "x><y", "x><z", "y><z"]
        .iter()
        .map(|pair| format!("Re <{pair}>"))
        .collect();
    let mut gathered = Vec::new();
    let mut lowest_weights = Vec::new();
    for (spin, (occupation, insulating)) in spins.iter().zip(&occupations) {
        // the bands that hold electrons anywhere: only they are the lower one of a pair
        let occupied = with_electrons(occupation, insulating);
        let points = occupation.states.len();
        let most = occupation.states.iter().map(Vec::len).max().unwrap_or(0);
        // the states of k·p for the plasma frequency: at each k-point those up to KP_ABOVE over the Fermi energy
        let near = match &finer {
            Some(_) => occupation
                .states
                .iter()
                .map(|states| states.iter().filter(|s| s.0 <= occupation.fermi + KP_ABOVE).count())
                .max()
                .unwrap_or(0)
                .max(occupied),
            None => 0,
        };
        // on the finer mesh a band above those with electrons may come below the Fermi energy
        let lower_wide = (occupied + KP_MORE).min(most);
        let (lower, kept, lower_kept) = match &wider {
            Some(wider) => (most, wider.mesh.points.len(), lower_wide),
            None => (occupied.max(near), points, occupied.max(near)),
        };
        let memory = kept as f64 * lower_kept as f64 * most as f64 * 6.0 * 8.0 * spins.len() as f64;
        if memory > MOST_MEMORY {
            return Err(Error::Invalid(format!(
                "the matrix elements of {kept} k-points, {lower_kept} lower bands and {most} bands in all \
                 would take {:.1} GB: take fewer k-points or a lower limit of the states",
                memory / 1e9
            )));
        }
        let input = momentum::Input {
            points: 1_000_000_000,
            first_point: 1,
            emin: -1.0e6,
            emax: 1.0e6,
            valence_last: lower,
            columns: (1..=6).collect(),
            elements: false,
            as_optic: false,
        };
        let vector = format!("{case}.vector{spin}");
        let mut one = Gathered {
            products: Products {
                heads: heads.clone(),
                points: Vec::with_capacity(points),
            },
            wide: vec![None; wider.as_ref().map_or(0, |w| w.mesh.points.len())],
            beside: vec![None; finer.as_ref().map_or(0, |f| f.mesh.points.len())],
            fitted: kdotp::Fit::default(),
            fitted_wide: kdotp::Fit::default(),
        };
        let neighbours_of = |mesh: &Finer, point: usize| -> Vec<(Vec<f64>, [f64; 3])> {
            mesh.around
                .get(point)
                .map_or(&[][..], Vec::as_slice)
                .iter()
                .map(|(other, q)| (occupation.states[*other].iter().map(|s| s.0).collect(), *q))
                .collect()
        };
        let threads = crate::estimate::threads();
        momentum::elements(
            &structure,
            in1_text,
            &read(case, &format!("vsp{spin}"))?,
            Source::File(Path::new(&vector)),
            complex,
            &input,
            |found| {
                let total = found.last + 1 - found.first;
                if (finer.is_some() || wider.is_some()) && found.first != 1 {
                    return Err(Error::Invalid(format!(
                        "k-point {}: the bands start at number {}, k.p needs them from the lowest",
                        found.point, found.first
                    )));
                }
                if let Some(finer) = &finer {
                    let size = near.min(total);
                    let mut bands = kdotp::Bands::new(&found.energies[..size], &found.p, total)?;
                    let energies = neighbours_of(finer, found.point - 1);
                    let neighbours: Vec<([f64; 3], &[f64])> =
                        energies.iter().map(|(e, q)| (*q, e.as_slice())).collect();
                    let fit = bands.fit(
                        &neighbours,
                        occupied + KP_MORE,
                        (occupation.fermi - KP_WINDOW, occupation.fermi + KP_WINDOW),
                        threads,
                    )?;
                    one.fitted.add(&fit);
                    let children = finer.near.get(found.point - 1).map_or(&[][..], Vec::as_slice);
                    let beside = kdotp::in_parallel(threads, children.len(), |i| {
                        bands.beside(children[i].1, occupied + KP_MORE, &operations)
                    });
                    for ((point, _), beside) in children.iter().zip(beside) {
                        one.beside[*point] = Some(beside?);
                    }
                }
                match &wider {
                    Some(wider) => {
                        // all states of the k-point: the transitions go up to the highest of them
                        let mut bands = kdotp::Bands::new(&found.energies[..total], &found.p, total)?;
                        let energies = neighbours_of(wider, found.point - 1);
                        let neighbours: Vec<([f64; 3], &[f64])> =
                            energies.iter().map(|(e, q)| (*q, e.as_slice())).collect();
                        let fit = bands.fit(
                            &neighbours,
                            total,
                            (f64::NEG_INFINITY, occupation.fermi + asked.above),
                            threads,
                        )?;
                        one.fitted_wide.add(&fit);
                        let children = wider.near.get(found.point - 1).map_or(&[][..], Vec::as_slice);
                        let pairs = kdotp::in_parallel(threads, children.len(), |i| {
                            bands.pairs(children[i].1, lower_wide, occupation.fermi + asked.above, &operations)
                        });
                        for ((point, _), pairs) in children.iter().zip(pairs) {
                            one.wide[*point] = Some(pairs?);
                        }
                    }
                    None => {
                        let rows = found
                            .p
                            .iter()
                            .map(|p| momentum::symmetrized(*p, &operations)[..6].to_vec())
                            .collect();
                        one.products.points.push((found.first, found.last, rows));
                    }
                }
                Ok(())
            },
        )
        .map_err(|e| Error::Invalid(format!("{case}: {e}")))?;
        gathered.push(one);
        lowest_weights.push(
            occupation
                .states
                .iter()
                .filter_map(|states| states.first().map(|s| s.1))
                .filter(|w| *w > 1.0e-15)
                .sum::<f64>(),
        );
    }
    // the mesh that the transitions are summed on: that of lapw1, or the finer one with its own occupations
    let mut of_the_finer: Vec<(Occupation, Option<(usize, f64)>)> = Vec::new();
    let tetrahedra = match &wider {
        None => tetrahedron::read(&read(case, "kgen")?, occupations[0].0.states.len())?,
        Some(wider) => {
            let extension = if complex { "in2c" } else { "in2" };
            let in2 = wienx_electronic_structure::valence::input::read(&read(case, extension)?, structure.sites.len())
                .map_err(|e| Error::Invalid(format!("{case}.{extension}: {e}")))?;
            let correction = wienx_electronic_structure::valence::fermi::Switches::new(in2.value).correction;
            let mut energies: Vec<Vec<Vec<f64>>> = Vec::new();
            for one in &mut gathered {
                let mut of_spin = Vec::with_capacity(one.wide.len());
                let mut points = Vec::with_capacity(one.wide.len());
                for point in one.wide.drain(..) {
                    let Some((levels, rows)) = point else {
                        return Err(Error::Invalid(
                            "k.p: a point of the finer mesh has no k-point to take its bands from".into(),
                        ));
                    };
                    points.push((1, levels.len(), rows));
                    of_spin.push(levels);
                }
                one.products.points = points;
                energies.push(of_spin);
            }
            let (tetrahedra, fine) = wider.occupations(&energies, &occupations, &lowest_weights, correction)?;
            dense.metal = false;
            for occupation in fine {
                let insulating = occupation.insulating();
                if insulating.is_none() && insulator_only {
                    return Err(Error::Invalid(format!(
                        "the dielectric tensor of the electrons is calculated for an insulator only: on the finer                          mesh of {} k-points bands are filled in part (the bands from k.p cross the Fermi energy                          between the {} k-points of lapw1)",
                        wider.mesh.divisions.iter().map(|n| *n as usize).product::<usize>(),
                        asked.kpoints
                    )));
                }
                dense.metal |= insulating.is_none();
                of_the_finer.push((occupation, insulating));
            }
            let fits: Vec<kdotp::Fit> = gathered.iter().map(|g| g.fitted_wide).collect();
            dense.wider = wider.told(&tetrahedra, of_the_finer[0].0.fermi, &fits, KP_GOOD_WIDE);
            dense.wider["bands_compared_up_to_ry_above_fermi"] = json!(asked.above);
            dense.wider["states_up_to_ry_above_fermi"] = json!(asked.above + KP_MARGIN);
            tetrahedra
        }
    };
    let used = if wider.is_some() { &of_the_finer } else { &occupations };
    let (lowest, top) = used
        .iter()
        .flat_map(|o| o.0.states.iter().flatten())
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), s| (l.min(s.0), h.max(s.0)));
    for ((spin, (occupation, insulating)), one) in spins.iter().zip(used).zip(&gathered) {
        let occupied = with_electrons(occupation, insulating);
        let most = occupation.states.iter().map(Vec::len).max().unwrap_or(0);
        let products = &one.products;
        let joint_input = JointInput {
            first: 1,
            last: most,
            lower_last: occupied,
            emin: 0.0,
            step: STEP,
            emax: top - lowest + 2.0 * STEP,
            unit,
            columns: 6,
            intraband: None,
        };
        let joint = dielectric::joint(&joint_input, products, occupation, &tetrahedra, geometry.volume)
            .map_err(|e| Error::Invalid(format!("{case}: {e}")))?;
        // a metal: the plasma frequency of this spin from every band with itself at the Fermi energy
        let (mut plasma, mut of_joint, mut at_fermi, mut averaged) = (Value::Null, Value::Null, Value::Null, 0);
        if insulating.is_none() {
            let own_of = |average: bool, averaged: &mut usize| Products {
                heads: products.heads.clone(),
                points: products
                    .points
                    .iter()
                    .zip(&occupation.states)
                    .map(|((first, last, rows), states)| {
                        let size = last + 1 - first;
                        let own = size.min(occupied.saturating_sub(first - 1));
                        let energies: Vec<f64> = (0..own)
                            .map(|a| match states.get(first - 1 + a) {
                                // apart by more than any tolerance: every state for itself
                                Some(s) if average => s.0,
                                _ => 10.0 * a as f64,
                            })
                            .collect();
                        (*first, *last, of_each_band(rows, size, &energies, averaged))
                    })
                    .collect(),
            };
            let near_fermi = JointInput {
                last: occupied,
                ..joint_input.clone()
            };
            // as joint has it from case.mat_diag, and with the states that are degenerate taken together
            let as_joint = dielectric::intraband(
                &near_fermi,
                &own_of(false, &mut 0),
                occupation,
                &tetrahedra,
                geometry.volume,
            )
            .map_err(|e| Error::Invalid(format!("{case}: {e}")))?;
            let found = dielectric::intraband(
                &near_fermi,
                &own_of(true, &mut averaged),
                occupation,
                &tetrahedra,
                geometry.volume,
            )
            .map_err(|e| Error::Invalid(format!("{case}: {e}")))?;
            // in eV², whatever the unit of the mesh
            let to_ev = (Unit::Ev.from_rydberg() / unit.from_rydberg()).powi(2);
            let squared: Vec<f64> = found.plasma2.iter().map(|p| p * to_ev).collect();
            let total = dense.plasma2.get_or_insert([0.0; 3]);
            for (sum, part) in total.iter_mut().zip(&squared) {
                *sum += part;
            }
            plasma = json!(squared);
            of_joint = json!(as_joint.plasma2.iter().map(|p| p * to_ev).collect::<Vec<f64>>());
            at_fermi = json!(found.bands.iter().map(|b| b.0).collect::<Vec<_>>());
        }
        let counted: f64 = (0..3)
            .map(|c| dielectric::electrons_of_sum_rule(&joint, c))
            .sum::<f64>()
            / 3.0;
        // the mesh of lapw1; that of the sum, if it is a finer one, is told apart
        dense.irreducible = occupations[0].0.states.len();
        dense.tetrahedra = match &wider {
            None => tetrahedra.list.len(),
            Some(_) => tetrahedron::read(&read(case, "kgen")?, dense.irreducible)?.list.len(),
        };
        if let Some((_, gap)) = insulating {
            dense.gap = Some(dense.gap.map_or(*gap, |g: f64| g.min(*gap)));
        }
        dense
            .spins
            .push(json!({ "spin": if spin.is_empty() { Value::Null } else { json!(spin) },
            "full_bands": insulating.map(|i| i.0), "bands_with_electrons": occupied, "bands": most,
            "gap_ry": insulating.map(|i| i.1), "fermi_ry": occupation.fermi, "sum_rule_electrons": counted,
            "plasma_frequency_squared_ev2": plasma, "plasma_frequency_squared_as_joint_ev2": of_joint,
            "bands_at_fermi": at_fermi,
            "degenerate_states_averaged": if insulating.is_none() { json!(averaged) } else { Value::Null } }));
        dense.joints.push(joint);
    }
    if let (Some(finer), true) = (&finer, dense.metal) {
        let beside: Vec<Vec<Option<kdotp::Beside>>> =
            gathered.iter_mut().map(|g| std::mem::take(&mut g.beside)).collect();
        let fits: Vec<kdotp::Fit> = gathered.iter().map(|g| g.fitted).collect();
        finer.plasma(
            &mut dense,
            &occupations,
            &beside,
            (&lowest_weights, &fits),
            unit,
            geometry.volume,
        )?;
    }
    dense.valence = {
        let extension = if complex { "in2c" } else { "in2" };
        wienx_electronic_structure::valence::input::read(&read(case, extension)?, structure.sites.len())
            .map(|i| i.electrons)
            .ok()
    };
    Ok(dense)
}

/// The products of every band with itself, from those of the pairs of one k-point (`n1 <= n2`, `n1` ascending).
///
/// For states that are degenerate the element of a state with itself depends on which combinations of them the
/// diagonalisation happened to return; what does not is the trace of the square of the momentum within them, the
/// sum of the squared velocities that degenerate perturbation theory gives: `Σ_nm p_a,nm p_b,mn` over the states
/// of the set. Every state of the set gets its share of that. `averaged` counts the states treated so.
fn of_each_band(rows: &[Vec<f64>], size: usize, energies: &[f64], averaged: &mut usize) -> Vec<Vec<f64>> {
    let pair = |a: usize, b: usize| rows.get(((2 * size - a - 1) * a) / 2 + b);
    let mut own = Vec::with_capacity(energies.len());
    let mut start = 0;
    while start < energies.len() {
        let mut end = start + 1;
        while end < energies.len() && (energies[end] - energies[end - 1]).abs() < kdotp::DEGENERATE {
            end += 1;
        }
        let Some(first) = pair(start, start) else { break };
        if end - start == 1 {
            own.push(first.clone());
        } else {
            let mut trace = vec![0.0; first.len()];
            for a in start..end {
                for b in a..end {
                    let Some(row) = pair(a, b) else { return own };
                    let twice = if a == b { 1.0 } else { 2.0 };
                    for (sum, value) in trace.iter_mut().zip(row) {
                        *sum += twice * value;
                    }
                }
            }
            let share: Vec<f64> = trace.iter().map(|t| t / (end - start) as f64).collect();
            own.extend(std::iter::repeat_n(share, end - start));
            *averaged += end - start;
        }
        start = end;
    }
    own
}

/// The bands that hold electrons at some k-point, counted from the lowest.
fn with_electrons(occupation: &Occupation, insulating: &Option<(usize, f64)>) -> usize {
    match insulating {
        Some((full, _)) => *full,
        None => occupation
            .states
            .iter()
            .map(|states| states.iter().rposition(|s| s.1.abs() > 1.0e-12).map_or(0, |n| n + 1))
            .max()
            .unwrap_or(0),
    }
}

/// What the pass over the k-points of one spin leaves.
struct Gathered {
    /// The products of the pairs on the mesh that the transitions are summed on.
    products: Products,
    /// Per point of the finer mesh of the transitions: all its bands and the products of the pairs.
    wide: Vec<Option<Beside>>,
    /// Per point of the finer mesh of the plasma frequency: the bands around the Fermi energy.
    beside: Vec<Option<kdotp::Beside>>,
    fitted: kdotp::Fit,
    fitted_wide: kdotp::Fit,
}

/// A finer mesh whose bands come from k·p: that of the plasma frequency of a metal, or that of the transitions.
///
/// The Fermi surface of a metal with small gaps at the zone faces has pieces where the velocity turns within a
/// distance in k that no mesh of `lapw1` resolves at a bearable cost; the bands there are those of two or three
/// states that k·p gives exactly. Each point of the finer mesh takes its bands from the nearest point of the
/// mesh of the transitions (through the operation that brings that one to its irreducible point).
struct Finer {
    factor: u32,
    mesh: KMesh,
    /// Per irreducible point of the mesh of the transitions: the irreducible points of the finer mesh that take
    /// their bands from it, with the distance from it (Cartesian in the axes of the matrix elements, bohr⁻¹).
    near: Vec<Vec<(usize, [f64; 3])>>,
    /// Per irreducible point of the mesh of the transitions: its neighbours along the reciprocal vectors, as
    /// the irreducible point that has their eigenvalues, with the distance to them.
    around: Vec<Vec<(usize, [f64; 3])>>,
    /// The longest way from a point of the mesh of the transitions to a point that takes its bands, bohr⁻¹.
    farthest: f64,
}

impl Finer {
    /// With `factor` that many times finer; without, as fine as [`KP_SPACING`] asks for (not at all, `None`, if
    /// the mesh of the transitions is that fine already).
    fn new(
        structure: &wienx_crystal::Structure,
        kpoints: usize,
        factor: Option<u32>,
        br1: &M3,
        points: usize,
    ) -> Result<Option<Self>> {
        let coarse = kmesh::generate(
            structure,
            Density::Total(kpoints as u32),
            false,
            Reduction::WithTimeReversal,
        )?;
        if coarse.points.len() != points {
            return Err(Error::Invalid(format!(
                "the mesh of {kpoints} k-points has {} irreducible ones, the eigenvalues are there for {points}",
                coarse.points.len()
            )));
        }
        let n = coarse.divisions;
        let total = |factor: u32| -> usize { n.iter().map(|x| (x * factor) as usize).product() };
        let factor = match factor {
            Some(factor) => factor,
            None => {
                // the smallest odd factor that brings the largest step below KP_SPACING: with an odd one every
                // point of the mesh of the transitions has the same surroundings
                let widest = coarse.spacing().into_iter().fold(0.0, f64::max);
                let mut factor = (widest / KP_SPACING).ceil().max(1.0) as u32;
                factor += 1 - factor % 2;
                factor = factor.min(MOST_REFINED);
                while factor > 1 && total(factor) > FINEST {
                    factor -= 2;
                }
                factor
            }
        };
        if factor <= 1 {
            return Ok(None);
        }
        let total = total(factor);
        if total > FINEST {
            return Err(Error::Invalid(format!(
                "the finer mesh of the plasma frequency would have {total} k-points, at most {FINEST} are taken: \
                 a smaller -refine or fewer k-points"
            )));
        }
        let mesh = kmesh::generate(
            structure,
            Density::Divisions(n.map(|x| x * factor)),
            false,
            Reduction::WithTimeReversal,
        )?;
        let m = i64::from(factor);
        let n = n.map(i64::from);
        let position = |g: [i64; 3]| ((g[0] * (n[1] + 1) + g[1]) * (n[2] + 1) + g[2]) as usize;
        let turned =
            |r: &[[i64; 3]; 3], v: [i64; 3]| -> [i64; 3] { r.map(|row| row[0] * v[0] + row[1] * v[1] + row[2] * v[2]) };
        let cartesian = |internal: [f64; 3]| -> [f64; 3] {
            let listed: [f64; 3] =
                std::array::from_fn(|l| (0..3).map(|i| coarse.listing[l][i] * internal[i]).sum::<f64>());
            std::array::from_fn(|i| (0..3).map(|l| br1[i][l] * listed[l]).sum::<f64>())
        };
        let around = coarse
            .points
            .iter()
            .map(|point| {
                let own: [i64; 3] = std::array::from_fn(|k| (point.internal[k] * n[k] as f64).round() as i64);
                let mut list = Vec::new();
                for k in 0..3 {
                    if n[k] < 2 {
                        continue;
                    }
                    for sign in [1, -1] {
                        let mut g = own;
                        g[k] = (g[k] + sign).rem_euclid(n[k]);
                        let mut step = [0.0; 3];
                        step[k] = sign as f64 / n[k] as f64;
                        list.push((coarse.map[position(g)] as usize, cartesian(step)));
                    }
                }
                list
            })
            .collect();
        let mut near = vec![Vec::new(); coarse.points.len()];
        let mut farthest = 0.0_f64;
        for (index, point) in mesh.points.iter().enumerate() {
            // the point of the mesh of the transitions that is nearest along each reciprocal vector
            let j: [i64; 3] = std::array::from_fn(|k| (point.internal[k] * (m * n[k]) as f64).round() as i64);
            let g: [i64; 3] = std::array::from_fn(|k| (j[k] + m / 2).div_euclid(m));
            let parent = coarse.map[position(g)] as usize;
            let own: [i64; 3] =
                std::array::from_fn(|k| (coarse.points[parent].internal[k] * n[k] as f64).round() as i64);
            let rotation = coarse
                .rotations
                .iter()
                .find(|r| {
                    let v = turned(r, g);
                    (0..3).all(|k| (v[k] - own[k]).rem_euclid(n[k]) == 0)
                })
                .ok_or_else(|| {
                    Error::Invalid("k.p: no operation brings a k-point of the mesh to its irreducible one".into())
                })?;
            let step = turned(rotation, std::array::from_fn(|k| j[k] - m * g[k]));
            let internal: [f64; 3] = std::array::from_fn(|k| step[k] as f64 / (m * n[k]) as f64);
            let q = cartesian(internal);
            farthest = farthest.max((q[0] * q[0] + q[1] * q[1] + q[2] * q[2]).sqrt());
            near[parent].push((index, q));
        }
        Ok(Some(Self {
            factor,
            mesh,
            near,
            around,
            farthest,
        }))
    }

    /// The Fermi energy of the bands of the finer mesh and the plasma frequency at it, put into `dense`.
    fn plasma(
        &self,
        dense: &mut Dense,
        occupations: &[(Occupation, Option<(usize, f64)>)],
        beside: &[Vec<Option<kdotp::Beside>>],
        (lowest_weights, fits): (&[f64], &[kdotp::Fit]),
        unit: Unit,
        volume: f64,
    ) -> Result<()> {
        let points = self.mesh.points.len();
        let mut bands = usize::MAX;
        for spin in beside {
            for point in spin {
                let Some(found) = point else {
                    return Err(Error::Invalid(
                        "k.p: a point of the finer mesh has no k-point to take its bands from".into(),
                    ));
                };
                bands = bands.min(found.energies.len());
            }
        }
        // states below the Fermi energy per k-point, both spins: from the weights of the mesh of the transitions
        let mut states = 0.0;
        for ((occupation, _), lowest) in occupations.iter().zip(lowest_weights) {
            let all: f64 = occupation.states.iter().flatten().map(|s| s.1).sum();
            states += all / lowest;
        }
        if bands == usize::MAX || (bands * beside.len()) as f64 <= states {
            return Err(Error::Invalid(format!(
                "k.p: {bands} bands on the finer mesh do not hold the {states:.3} states below the Fermi energy: a \
                 higher limit of the states (-de)"
            )));
        }
        let row = bands * beside.len();
        let mut energies = Vec::with_capacity(points * row);
        for point in 0..points {
            for spin in beside {
                energies.extend_from_slice(spin[point].as_ref().map_or(&[][..], |b| &b.energies[..bands]));
            }
        }
        let tetrahedra = self.tetrahedra();
        let fermi = tetrahedron::fermi_energy(states, row, &energies, &tetrahedra)?;
        let weights: f64 = self.mesh.points.iter().map(|p| p.weight).sum();
        let to_ev = (Unit::Ev.from_rydberg() / unit.from_rydberg()).powi(2);
        let mut total = [0.0; 3];
        for (number, spin) in beside.iter().enumerate() {
            let occupation = Occupation {
                fermi,
                states: (0..points)
                    .map(|point| {
                        let share = lowest_weights[number] * self.mesh.points[point].weight / weights;
                        spin[point]
                            .iter()
                            .flat_map(|b| &b.energies[..bands])
                            .enumerate()
                            .map(|(n, e)| (*e, if n == 0 { share } else { 0.0 }))
                            .collect()
                    })
                    .collect(),
            };
            let own = Products {
                heads: ["x><x", "y><y", "z><z", "x><y", "x><z", "y><z"]
                    .iter()
                    .map(|pair| format!("Re <{pair}>"))
                    .collect(),
                points: spin
                    .iter()
                    .flatten()
                    .map(|b| (1, bands, b.own[..bands].iter().map(|o| o.to_vec()).collect()))
                    .collect(),
            };
            let input = JointInput {
                first: 1,
                last: bands,
                lower_last: bands,
                emin: 0.0,
                step: STEP,
                emax: 1.0,
                unit,
                columns: 6,
                intraband: None,
            };
            let found = dielectric::intraband(&input, &own, &occupation, &tetrahedra, volume)?;
            let squared: Vec<f64> = found.plasma2.iter().map(|p| p * to_ev).collect();
            for (sum, part) in total.iter_mut().zip(&squared) {
                *sum += part;
            }
            if let Some(told) = dense.spins.get_mut(number) {
                told["plasma_frequency_squared_on_the_mesh_ev2"] = told["plasma_frequency_squared_ev2"].take();
                told["plasma_frequency_squared_ev2"] = json!(squared);
                told["bands_at_fermi"] = json!(found.bands.iter().map(|b| b.0).collect::<Vec<_>>());
            }
        }
        dense.plasma2 = Some(total);
        dense.finer = self.told(&tetrahedra, fermi, fits, KP_GOOD);
        dense.finer["bands"] = json!(bands);
        dense.finer["states_up_to_ry_above_fermi"] = json!(KP_ABOVE);
        dense.finer["neighbours_compared_within_ry_of_fermi"] = json!(KP_WINDOW);
        Ok(())
    }

    fn tetrahedra(&self) -> tetrahedron::Tetrahedra {
        tetrahedron::Tetrahedra {
            volume: self.mesh.tetrahedron_volume(),
            list: self
                .mesh
                .tetrahedra
                .iter()
                .map(|t| (t.multiplicity as i32, t.corners.map(|c| c as usize)))
                .collect(),
        }
    }

    /// What is told about the mesh: `bands` for that of the plasma frequency, with the states around the Fermi
    /// energy only; without, that of the transitions with all states.
    fn told(&self, tetrahedra: &tetrahedron::Tetrahedra, fermi: f64, fits: &[kdotp::Fit], wanted: f64) -> Value {
        let compared = fits.iter().map(|f| f.compared).sum::<usize>();
        let rms = (fits.iter().map(|f| f.squares).sum::<f64>() / compared.max(1) as f64).sqrt();
        json!({
            "refinement": self.factor, "divisions": self.mesh.divisions,
            "kpoints": self.mesh.divisions.iter().map(|n| *n as usize).product::<usize>(),
            "irreducible_kpoints": self.mesh.points.len(), "tetrahedra": tetrahedra.list.len(),
            "fermi_ry": fermi,
            "eigenvalues_compared": compared,
            "largest_difference_at_neighbours_unfitted_ry": fits.iter().map(|f| f.before).fold(0.0, f64::max),
            "largest_difference_at_neighbours_ry": fits.iter().map(|f| f.after).fold(0.0, f64::max),
            "rms_difference_at_neighbours_ry": rms, "rms_difference_wanted_ry": wanted,
            "neighbours_met": rms <= wanted,
            "largest_step_from_a_kpoint_per_bohr": self.farthest,
        })
    }

    /// The occupations of the bands of this mesh (`energies[spin][point]`, all bands of the point): the Fermi
    /// energy for the number of states that the weights of the mesh of `lapw1` add up to, and the weights of the
    /// tetrahedron method as `lapw2` makes them.
    fn occupations(
        &self,
        energies: &[Vec<Vec<f64>>],
        coarse: &[(Occupation, Option<(usize, f64)>)],
        lowest_weights: &[f64],
        correction: bool,
    ) -> Result<(tetrahedron::Tetrahedra, Vec<Occupation>)> {
        let points = self.mesh.points.len();
        // k-points with fewer bands than the most get energies above all others there: empty states
        let bands = energies.iter().flatten().map(Vec::len).max().unwrap_or(0);
        let above = energies
            .iter()
            .flatten()
            .flatten()
            .fold(f64::NEG_INFINITY, |h, e| h.max(*e))
            + 1.0;
        let mut states = 0.0;
        for ((occupation, _), lowest) in coarse.iter().zip(lowest_weights) {
            let all: f64 = occupation.states.iter().flatten().map(|s| s.1).sum();
            states += all / lowest;
        }
        let row = bands * energies.len();
        if row as f64 <= states {
            return Err(Error::Invalid(format!(
                "k.p: {bands} bands on the finer mesh do not hold the {states:.3} states below the Fermi energy: a \
                 higher limit of the states (-de)"
            )));
        }
        let mut flat = Vec::with_capacity(points * row);
        for point in 0..points {
            for spin in energies {
                flat.extend_from_slice(&spin[point]);
                flat.extend(std::iter::repeat_n(above, bands - spin[point].len()));
            }
        }
        let tetrahedra = self.tetrahedra();
        let fermi = tetrahedron::fermi_energy(states, row, &flat, &tetrahedra)?;
        let weights = tetrahedron::weights(row, &flat, fermi, correction, &tetrahedra)?;
        let found = (0..energies.len())
            .map(|spin| Occupation {
                fermi,
                states: (0..points)
                    .map(|point| {
                        let at = point * row + spin * bands;
                        // in the measure of case.weight: a full band adds up to what it does there
                        (0..energies[spin][point].len())
                            .map(|n| (flat[at + n], weights[at + n] * lowest_weights[spin]))
                            .collect()
                    })
                    .collect(),
            })
            .collect();
        Ok((tetrahedra, found))
    }
}

/// The columns of the spins added up: without spin polarization the one there is.
fn summed(joints: &[dielectric::Joint]) -> dielectric::Joint {
    let mut total = joints[0].clone();
    for other in &joints[1..] {
        for (column, more) in total.columns.iter_mut().zip(&other.columns) {
            for (value, add) in column.iter_mut().zip(more) {
                *value += add;
            }
        }
        total.weight_sum += other.weight_sum;
    }
    total
}

/// The dielectric tensor of the electrons at zero frequency for the calculation in this directory, whose
/// density has converged. `vectors` are the vectors of the position coordinates in the axes the tensor is
/// wanted in (one per row, bohr); without them the axes are those of the matrix elements. `orbital`: the
/// states are those of an orbital potential (`lapw1 -orb`).
pub(crate) fn static_dielectric(
    case: &str,
    asked: &Asked,
    finer: Option<u32>,
    orbital: bool,
    vectors: Option<&M3>,
) -> Result<Value> {
    let dense = transitions(case, asked, (finer, Some(1)), orbital, Unit::Ry, true)?;
    let to_axes = match vectors {
        Some(vectors) => Some(rotation_to(vectors, &dense.br1)?),
        None => None,
    };
    let total = summed(&dense.joints);
    let mut tensor = [[0.0; 3]; 3];
    for (column, (i, j)) in COLUMNS.into_iter().enumerate() {
        let part = dielectric::static_part(&total, column)?;
        tensor[i][j] = part;
        tensor[j][i] = part;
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
    let electrons: f64 = dense
        .spins
        .iter()
        .filter_map(|s| s["sum_rule_electrons"].as_f64())
        .sum();
    Ok(json!({
        "tensor": in_axes,
        "axes": if to_axes.is_some() { "Cartesian, those of the vectors given to Phonopy" } else { AXES },
        "kpoints": asked.kpoints, "irreducible_kpoints": dense.irreducible, "tetrahedra": dense.tetrahedra,
        "above_fermi_ry": asked.above, "transitions_up_to_ry": total.energies.last().copied().unwrap_or(0.0),
        "step_ry": STEP,
        "spins": dense.spins,
        "gap_ry": dense.gap,
        "transitions_mesh": dense.wider,
        "sum_rule_electrons": electrons, "valence_electrons": dense.valence,
        "approximation": APPROXIMATION,
    }))
}

/// The pairs of axes of the six columns.
const COLUMNS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];
const AXES: &str = "Cartesian, those of the matrix elements of optic";
const APPROXIMATION: &str = "independent particles in the bands of the functional: no local fields, no excitons";

/// The options of `optics`.
#[derive(Clone, Debug, PartialEq)]
struct Shown {
    mesh: Asked,
    /// Lorentzian broadening, eV; zero for none.
    broadening: f64,
    /// Shift of the imaginary part to higher energies, eV (scissors operator).
    shift: f64,
    /// Damping of the Drude term of a metal, eV; without it the term is not added.
    drude: Option<f64>,
    /// How many times finer along each reciprocal vector the mesh of the plasma frequency is; 1 for the mesh of
    /// the transitions itself, nothing for as fine as needed.
    refine: Option<u32>,
    /// How many times finer along each reciprocal vector the mesh of the transitions is than that of `lapw1`;
    /// nothing or 1 for that mesh itself.
    finer: Option<u32>,
    orbital: bool,
}

/// The factor after `-finer`.
fn finer_of(text: Option<&&str>) -> Result<u32> {
    text.and_then(|t| t.parse::<u32>().ok())
        .filter(|m| (1..=MOST_REFINED).contains(m))
        .ok_or_else(|| {
            Error::Invalid(format!(
                "-finer needs a whole number from 1 to {MOST_REFINED}: how many times finer along each reciprocal \
                 vector the mesh of the transitions is than the k-points of lapw1, with the bands and matrix \
                 elements between them from k.p (1: those k-points themselves)"
            ))
        })
}

fn shown(options: &[&str]) -> Result<Shown> {
    let mut words = options.iter();
    let (mut kpoints, mut above, mut orbital) = (None, None, false);
    let (mut broadening, mut shift, mut drude, mut refine, mut finer) = (0.1, 0.0, None, None, None);
    let number = |word: &str, text: Option<&&str>, low: f64, high: f64, what: &str| -> Result<f64> {
        text.and_then(|t| t.parse::<f64>().ok())
            .filter(|v| (low..=high).contains(v))
            .ok_or_else(|| Error::Invalid(format!("{word} needs {what}, from {low} to {high}")))
    };
    while let Some(word) = words.next() {
        match *word {
            "-numk" => {
                kpoints = Some(
                    *words
                        .next()
                        .ok_or_else(|| Error::Invalid("-numk needs a number".into()))?,
                )
            }
            "-de" => {
                above = Some(
                    *words
                        .next()
                        .ok_or_else(|| Error::Invalid("-de needs a number".into()))?,
                )
            }
            "-gamma" => broadening = number(word, words.next(), 0.0, 5.0, "the broadening in eV")?,
            "-shift" => shift = number(word, words.next(), 0.0, 20.0, "the shift in eV")?,
            "-drude" => {
                drude = Some(number(
                    word,
                    words.next(),
                    0.001,
                    5.0,
                    "the damping of the Drude term in eV",
                )?)
            }
            "-refine" => {
                refine = Some(
                    words
                        .next()
                        .and_then(|t| t.parse::<u32>().ok())
                        .filter(|m| (1..=MOST_REFINED).contains(m))
                        .ok_or_else(|| {
                            Error::Invalid(format!(
                                "-refine needs a whole number from 1 to {MOST_REFINED}: how many times finer along \
                                 each reciprocal vector the mesh of the plasma frequency of a metal is (1: the mesh \
                                 of the transitions itself)"
                            ))
                        })?,
                )
            }
            "-finer" => finer = Some(finer_of(words.next())?),
            "-orb" => orbital = true,
            other => return Err(Error::Invalid(format!("optics does not know the option '{other}'"))),
        }
    }
    if kpoints.is_none() {
        return Err(Error::Invalid(
            "optics needs -numk N, the k-points in the whole zone: nothing is assumed for them".into(),
        ));
    }
    Ok(Shown {
        mesh: Asked::new(kpoints, above)?,
        broadening,
        shift,
        drude,
        refine,
        finer,
        orbital,
    })
}

/// Whether `optics` understands these options; nothing is written.
pub(crate) fn check(options: &[&str]) -> Result<()> {
    shown(options).map(|_| ())
}

/// `wienx optics CASE -numk N [-de E] [-gamma G] [-shift S] [-orb]`: the optical spectra of a calculation that
/// has converged, from the interband transitions on a dense mesh: the complex dielectric function with the
/// conductivity, the absorption coefficient, the loss function, refraction and reflectivity. Writes
/// `CASE.optics.json` for the application and the files of `joint` and `kram` (`CASE.joint`, summed over the
/// spins, `CASE.epsilon`, `.sigmak`, `.absorp`, `.eloss`, `.refraction`, `.reflectivity`, `.sumrules`).
pub fn optics(case: &str, options: &[&str]) -> Result<bool> {
    let asked = shown(options)?;
    let dense = transitions(
        case,
        &asked.mesh,
        (asked.finer, asked.refine),
        asked.orbital,
        Unit::Ev,
        false,
    )?;
    if dense.metal && asked.shift > 0.0 {
        return Err(Error::Invalid(
            "-shift moves the transitions across a gap (scissors operator): this calculation has none".into(),
        ));
    }
    if !dense.metal && asked.drude.is_some() {
        return Err(Error::Invalid(
            "-drude adds the term of the electrons at the Fermi energy: on this mesh no band is filled in part \
             (an insulator)"
                .into(),
        ));
    }
    let total = summed(&dense.joints);
    // the plasma frequencies of the three axes; off the diagonal no Drude term is added
    let plasma: Option<[f64; 3]> = dense.plasma2.map(|squared| squared.map(|p| p.max(0.0).sqrt()));
    let intraband = match (asked.drude, plasma) {
        (Some(damping), Some(plasma)) => Some(dielectric::Drude {
            plasma: (0..total.heads.len())
                .map(|column| plasma.get(column).copied().unwrap_or(0.0))
                .collect(),
            damping: vec![damping; total.heads.len()],
            as_original: false,
        }),
        _ => None,
    };
    let with_drude = intraband.is_some();
    let spectra = dielectric::kram(
        dielectric::KramInput {
            broadening: asked.broadening,
            shift: asked.shift,
            intraband,
        },
        &total,
    )
    .map_err(|e| Error::Invalid(format!("{case}: {e}")))?;
    for (extension, text) in [
        ("joint", total.file()),
        ("epsilon", spectra.epsilon_file()),
        ("sigmak", spectra.sigma_file()),
        ("absorp", spectra.absorption_file()),
        ("eloss", spectra.loss_file()),
        ("refraction", spectra.refraction_file()),
        ("reflectivity", spectra.reflectivity_file()),
        ("sumrules", spectra.sum_rules_file()),
    ] {
        programs::replace(&format!("{case}.{extension}"), text.as_bytes())?;
    }
    // transitions of an energy up to the limit of the states are all there: so far the spectra are shown
    let ev = Unit::Ev.from_rydberg();
    let complete = asked.mesh.above * ev;
    let count = spectra.energies.iter().take_while(|e| **e <= complete).count();
    // components that are the same by symmetry are one curve; off-diagonal ones only if they are not zero
    let largest = total.columns[..3]
        .iter()
        .flatten()
        .fold(0.0f64, |l, v| l.max(v.abs()))
        .max(1e-300);
    let same = |a: usize, b: usize| {
        total.columns[a]
            .iter()
            .zip(&total.columns[b])
            .all(|(x, y)| (x - y).abs() <= 1e-6 * largest)
            && plasma.is_none_or(|p| (p[a] - p[b]).abs() <= 1e-6 * p[a].abs().max(p[b].abs()))
    };
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for column in 0..3 {
        match groups.iter_mut().find(|g| same(g[0], column)) {
            Some(group) => group.push(column),
            None => groups.push(vec![column]),
        }
    }
    for (column, values) in total.columns.iter().enumerate().take(6).skip(3) {
        if values.iter().any(|v| v.abs() > 1e-6 * largest) {
            groups.push(vec![column]);
        }
    }
    let names = ["xx", "yy", "zz", "xy", "xz", "yz"];
    let unshifted = asked.shift == 0.0 && !dense.metal;
    let mut components = Vec::new();
    for group in &groups {
        let column = group[0];
        let diagonal = column < 3;
        let series = |value: &dyn Fn(usize) -> f64| -> Vec<f64> { (0..count).map(value).collect() };
        let mut component = json!({
            "label": group.iter().map(|c| names[*c]).collect::<Vec<_>>().join(" = "),
            "members": group.iter().map(|c| names[*c]).collect::<Vec<_>>(),
            "diagonal": diagonal,
            "epsilon_re": series(&|i| spectra.epsilon[column][i].re),
            "epsilon_im": series(&|i| spectra.epsilon[column][i].im),
            "conductivity": series(&|i| spectra.conductivity(column, i)),
            // without broadening and shift, for an insulator: the real part at zero frequency
            // for a metal, along a principal axis: what the electrons at the Fermi energy give
            "plasma_frequency_ev": match plasma {
                Some(plasma) if diagonal => json!(plasma[column]),
                _ => Value::Null,
            },
            "static": if unshifted {
                json!(dielectric::static_part(&total, column)? + if diagonal { 1.0 } else { 0.0 })
            } else {
                Value::Null
            },
        });
        if diagonal {
            // what follows from one element alone holds for light polarized along a principal axis
            component["absorption"] = json!(series(&|i| spectra.absorption(column, i)));
            component["loss"] = json!(series(&|i| spectra.loss(column, i)));
            component["refractive_index"] = json!(series(&|i| spectra.refraction(column, i).0));
            component["extinction"] = json!(series(&|i| spectra.refraction(column, i).1));
            component["reflectivity"] = json!(series(&|i| spectra.reflectivity(column, i)));
        }
        components.push(component);
    }
    let electrons: f64 = dense
        .spins
        .iter()
        .filter_map(|s| s["sum_rule_electrons"].as_f64())
        .sum();
    let all = json!({
        "energies_ev": &spectra.energies[..count],
        "components": components,
        "units": { "energy": "eV", "conductivity": "1/(Ohm cm)", "absorption": "10^4/cm" },
        "axes": AXES,
        "kpoints": asked.mesh.kpoints, "irreducible_kpoints": dense.irreducible, "tetrahedra": dense.tetrahedra,
        "above_fermi_ry": asked.mesh.above, "complete_up_to_ev": complete,
        "transitions_up_to_ev": total.energies.last().copied().unwrap_or(0.0),
        "broadening_ev": spectra.broadening, "broadening_asked_ev": asked.broadening, "shift_ev": asked.shift,
        "metal": dense.metal, "transitions_mesh": dense.wider, "plasma_frequency_mesh": dense.finer, "intraband": with_drude, "drude_damping_ev": asked.drude,
        "gap_ev": dense.gap.map(|g| g * ev),
        "spins": dense.spins,
        "sum_rule_electrons": electrons, "valence_electrons": dense.valence,
        "approximation": if with_drude {
            format!("{APPROXIMATION}; the electrons at the Fermi energy as a Drude term with the calculated plasma \
                     frequency and the damping that was given")
        } else {
            APPROXIMATION.to_string()
        },
    });
    programs::replace(&format!("{case}.optics.json"), format!("{all}\n").as_bytes())?;
    let finer = match on_the_finer(&dense.finer) {
        Some(told) => format!(" ({told})"),
        None => String::new(),
    };
    let wider = match on_the_finer(&dense.wider) {
        Some(told) => format!("; the transitions summed {told}"),
        None => String::new(),
    };
    println!(
        "optics: {case}.optics.json holds the spectra up to {complete:.2} eV ({} energies, components {}); {} k-points \
         ({} irreducible){wider}, broadening {} eV{}; {case}.joint and the files of kram are written as well",
        count,
        groups
            .iter()
            .map(|g| g.iter().map(|c| names[*c]).collect::<Vec<_>>().join("="))
            .collect::<Vec<_>>()
            .join(", "),
        asked.mesh.kpoints,
        dense.irreducible,
        spectra.broadening,
        match (plasma, asked.drude) {
            (Some(p), Some(damping)) => format!(
                "; a metal, plasma frequency {:.3} {:.3} {:.3} eV along x, y, z{finer}: Drude term added with the \
                 damping {damping} eV",
                p[0], p[1], p[2]
            ),
            (Some(p), None) => format!(
                "; a metal, plasma frequency {:.3} {:.3} {:.3} eV along x, y, z{finer}: transitions between the \
                 bands only, the Drude term is added with -drude G (its damping in eV)",
                p[0], p[1], p[2]
            ),
            _ => String::new(),
        }
    );
    Ok(true)
}

/// What is said of a finer mesh with the bands from k·p, if there is one.
fn on_the_finer(mesh: &Value) -> Option<String> {
    let (points, rms) = (
        mesh["kpoints"].as_u64()?,
        mesh["rms_difference_at_neighbours_ry"].as_f64()?,
    );
    Some(format!(
        "on {points} k-points with the bands between the k-points from k.p, which meet the eigenvalues of the \
         neighbouring k-points within {:.2} mRy, root mean square{}",
        rms * 1000.0,
        if mesh["neighbours_met"] == json!(false) {
            format!(
                ": more than the {} mRy wanted, take more k-points",
                mesh["rms_difference_wanted_ry"].as_f64().unwrap_or(KP_GOOD) * 1000.0
            )
        } else {
            String::new()
        }
    ))
}

/// `wienx epsilon CASE [-k N] [-de E] [-finer M] [-orb]`: the dielectric tensor of the electrons at zero frequency of a
/// calculation that has converged, printed and written to `CASE.epsilon0.json`.
pub fn epsilon(case: &str, options: &[&str]) -> Result<bool> {
    let mut words = options.iter();
    let (mut kpoints, mut above, mut orbital, mut finer) = (None, None, false, None);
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
            "-finer" => finer = Some(finer_of(words.next())?),
            "-orb" => orbital = true,
            other => return Err(Error::Invalid(format!("epsilon does not know the option '{other}'"))),
        }
    }
    let asked = Asked::new(kpoints, above)?;
    let found = static_dielectric(case, &asked, finer, orbital, None)?;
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
    if let Some(told) = on_the_finer(&found["transitions_mesh"]) {
        println!("the transitions summed {told}");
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
    fn the_finer_mesh_is_asked_for_by_its_factor() {
        assert_eq!(shown(&["-numk", "500"]).unwrap().refine, None);
        assert_eq!(shown(&["-numk", "500", "-refine", "1"]).unwrap().refine, Some(1));
        assert_eq!(shown(&["-numk", "500", "-refine", "7"]).unwrap().refine, Some(7));
        for wrong in ["0", "16", "2.5", "many"] {
            assert!(shown(&["-numk", "500", "-refine", wrong]).is_err(), "{wrong}");
        }
        assert!(shown(&["-numk", "500", "-refine"]).is_err());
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
