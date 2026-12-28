//! `berry`: the Berry phases of the occupied bands and the polarization of an insulator, from the vectors of a
//! regular mesh over the whole zone.

use crate::load;
use crate::programs::{read, write, Flags};
use serde_json::{json, Value};
use std::path::Path;
use wienx_core::{Error, Result};
use wienx_electronic_structure::berry::{self, Cell, Mesh, Phases};
use wienx_electronic_structure::overlap::{self, Window};
use wienx_electronic_structure::valence::input;
use wienx_electronic_structure::valence::vector::{Reader, Source};

/// What the overlaps are made with.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Expansion {
    /// Largest angular momentum of the wave functions in the spheres.
    pub lmax: usize,
    /// Largest angular momentum of the expansion of the plane wave between two k-points.
    pub ljmax: usize,
}

impl Default for Expansion {
    /// Those of `w2w` as BerryPI runs it.
    fn default() -> Self {
        Self { lmax: 5, ljmax: 3 }
    }
}

/// The result for one structure.
#[derive(Debug, Clone)]
pub(crate) struct Polarization {
    pub cell: Cell,
    pub divisions: [usize; 3],
    /// The spins (`""`, or `"up"` and `"dn"`), with the occupied bands and the phases of each.
    pub spins: Vec<(String, usize, Phases)>,
    /// Phase of the electrons along the three reciprocal vectors: the sum over the spins times the electrons of
    /// a state, not wrapped.
    pub electronic: [f64; 3],
    /// Phase of the ions, not wrapped.
    pub ionic: [f64; 3],
}

impl Polarization {
    /// The whole phase in `(-π, π]`.
    pub(crate) fn total(&self) -> [f64; 3] {
        std::array::from_fn(|i| berry::wrapped(self.electronic[i] + self.ionic[i]))
    }

    /// As JSON; the polarization in C/m².
    pub(crate) fn json(&self) -> Value {
        let si = |p: [f64; 3]| p.map(|x| x * berry::C_PER_M2);
        let wrap = |p: [f64; 3]| p.map(berry::wrapped);
        json!({
            "mesh": self.divisions,
            "volume_bohr3": self.cell.volume,
            "lattice_vectors_bohr": self.cell.vectors,
            "spins": self.spins.iter().map(|(name, bands, phases)| json!({
                "spin": name,
                "occupied_bands": bands,
                "phase": phases.mean,
                "spread": phases.spread,
                "strings": phases.strings.iter().map(|d| d.iter().map(|(k, p)| json!([k + 1, p])).collect::<Vec<_>>()).collect::<Vec<_>>(),
            })).collect::<Vec<_>>(),
            "electronic_phase": wrap(self.electronic),
            "ionic_phase": wrap(self.ionic),
            "total_phase": self.total(),
            "electronic_polarization_c_m2": si(berry::polarization(&self.cell, wrap(self.electronic))),
            "ionic_polarization_c_m2": si(berry::polarization(&self.cell, wrap(self.ionic))),
            "total_polarization_c_m2": si(berry::polarization(&self.cell, self.total())),
            "quantum_c_m2": self.cell.vectors.map(|a| a.map(|x| x / self.cell.volume * berry::C_PER_M2)),
        })
    }
}

impl Polarization {
    /// What the comparison with another structure needs ([`change`]): the occupied bands and the phases of the
    /// strings of every spin, and the phase of the ions.
    pub(crate) fn kept(&self) -> Value {
        json!({
            "mesh": self.divisions,
            "bands": self.spins.iter().map(|s| s.1).collect::<Vec<_>>(),
            "strings": self.spins.iter().map(|s| s.2.strings.iter().map(|d| d.iter().map(|p| p.1).collect::<Vec<_>>()).collect::<Vec<_>>()).collect::<Vec<_>>(),
            "spread": self.spins.iter().map(|s| s.2.spread).collect::<Vec<_>>(),
            "ionic": self.ionic,
        })
    }
}

/// A phase of a string may change by this much between two structures that are compared, rad: beyond it the
/// branch of the phase is not safe.
const LARGEST_CHANGE: f64 = 1.0;

/// The change of the whole phase along the three reciprocal vectors from the structure `minus` to the
/// structure `plus` (both as [`Polarization::kept`]), with the same cell and mesh: every string is compared
/// with itself, so that no choice of a branch of the mean enters; the electrons count twice if the spins are
/// alike.
pub(crate) fn change(plus: &Value, minus: &Value) -> Result<[f64; 3]> {
    type Strings = Vec<[Vec<f64>; 3]>;
    let garbled = || Error::Invalid("the phases of a displaced cell cannot be read".into());
    let read = |v: &Value| -> Result<(Vec<usize>, Strings, [f64; 3])> {
        Ok((
            serde_json::from_value(v["bands"].clone()).map_err(|_| garbled())?,
            serde_json::from_value(v["strings"].clone()).map_err(|_| garbled())?,
            serde_json::from_value(v["ionic"].clone()).map_err(|_| garbled())?,
        ))
    };
    let (bands, forth, ions_forth) = read(plus)?;
    let (bands_back, back, ions_back) = read(minus)?;
    if bands != bands_back || plus["mesh"] != minus["mesh"] {
        return Err(Error::Invalid(format!(
            "the occupied bands or the mesh differ between the two displaced cells ({bands:?} and {bands_back:?} bands)"
        )));
    }
    let weight = if bands.len() == 1 { 2.0 } else { 1.0 };
    let mut out: [f64; 3] = std::array::from_fn(|i| berry::wrapped(ions_forth[i] - ions_back[i]));
    for (a, b) in forth.iter().zip(&back) {
        for direction in 0..3 {
            if a[direction].len() != b[direction].len() {
                return Err(garbled());
            }
            if a[direction].is_empty() {
                continue;
            }
            let changes: Vec<f64> = a[direction]
                .iter()
                .zip(&b[direction])
                .map(|(p, m)| berry::wrapped(p - m))
                .collect();
            let largest = changes.iter().fold(0.0f64, |l, c| l.max(c.abs()));
            if largest > LARGEST_CHANGE {
                return Err(Error::Invalid(format!(
                    "the Berry phase of a string of k-points changes by {largest:.2} rad between the two displaced \
                     cells: the branch of the phase is not safe (a smaller displacement or a denser mesh is needed)"
                )));
            }
            out[direction] += weight * changes.iter().sum::<f64>() / changes.len() as f64;
        }
    }
    Ok(out)
}

/// The k-points of a vector file with their eigenvalues.
type Eigenvalues = (Vec<[f64; 3]>, Vec<Vec<f64>>);

fn eigenvalues(path: &str, atoms: usize, complex: bool) -> Result<Eigenvalues> {
    let (mut reader, _) = Reader::new(Source::File(Path::new(path)), atoms, complex)?;
    let (mut points, mut energies) = (Vec::new(), Vec::new());
    while let Some(point) = reader.next_point()? {
        points.push(point.k);
        energies.push(point.energies);
    }
    Ok((points, energies))
}

/// The phases and the polarization from `case.vector{spin}` of the mesh `divisions`.
pub(crate) fn compute(
    case: &str,
    complex: bool,
    spins: &[&str],
    divisions: [usize; 3],
    expansion: Expansion,
) -> Result<Polarization> {
    let s = load(&format!("{case}.struct"))?;
    let cell = Cell::new(&s)?;
    let atoms = s.sites.len();
    let in1 = read(case, if complex { "in1c" } else { "in1" })?;
    let in2 = read(case, if complex { "in2c" } else { "in2" })?;
    let electrons = input::read(&in2, atoms)
        .map_err(|e| Error::Invalid(format!("{case}.in2: {e}")))?
        .electrons;
    let mut all = Vec::new();
    let mut mesh = None;
    for spin in spins {
        let (points, energies) = eigenvalues(&format!("{case}.vector{spin}"), atoms, complex)?;
        let this =
            Mesh::new(&cell, &points, divisions).map_err(|e| Error::Invalid(format!("{case}.vector{spin}: {e}")))?;
        if mesh.as_ref().is_some_and(|m| *m != this) {
            return Err(Error::Invalid("the k-points of the two spins differ".into()));
        }
        mesh = Some(this);
        all.push(energies);
    }
    let mesh = mesh.ok_or_else(|| Error::Invalid("no spin is given".into()))?;
    let bands = berry::occupied(&all, electrons)?;
    let pairs = mesh.pairs();
    let weight = if spins.len() == 1 { 2.0 } else { 1.0 };
    let mut electronic = [0.0; 3];
    let mut out = Vec::new();
    for (spin, bands) in spins.iter().zip(bands) {
        let phases = if bands == 0 {
            Phases {
                strings: Default::default(),
                mean: [0.0; 3],
                spread: [0.0; 3],
            }
        } else {
            let vector = format!("{case}.vector{spin}");
            let made = overlap::overlaps(
                &s,
                &in1,
                &read(case, &format!("vsp{spin}"))?,
                Source::File(Path::new(&vector)),
                complex,
                Window {
                    first: 1,
                    last: bands,
                    ljmax: expansion.ljmax,
                },
                expansion.lmax,
                &pairs,
            )
            .map_err(|e| Error::Invalid(format!("{case}: {e}")))?;
            berry::phases(&mesh, &made)?
        };
        for i in 0..3 {
            electronic[i] += weight * phases.mean[i];
        }
        out.push(((*spin).to_string(), bands, phases));
    }
    let core = berry::core_electrons(&read(case, "inc")?, atoms)?;
    let charges: Vec<f64> = s.sites.iter().zip(&core).map(|(site, core)| site.z - core).collect();
    let ionic = berry::ionic(&cell, &charges);
    Ok(Polarization {
        cell,
        divisions,
        spins: out,
        electronic,
        ionic,
    })
}

/// `berry`: writes `case.berry`.
pub fn berry(case: &str, options: &[&str]) -> Result<bool> {
    let mut flags = Flags(options.to_vec());
    let complex = flags.switch("-c");
    let spins: &[&str] = if flags.switch("-sp") { &["up", "dn"] } else { &[""] };
    let divisions: [usize; 3] = flags
        .three("-k")?
        .ok_or_else(|| Error::Invalid("berry needs the mesh of the k-points: -k N1 N2 N3".into()))?;
    let mut expansion = Expansion::default();
    if let Some(lmax) = flags.value("-lmax")? {
        expansion.lmax = lmax;
    }
    if let Some(ljmax) = flags.value("-ljmax")? {
        expansion.ljmax = ljmax;
    }
    flags.finish()?;
    let result = compute(case, complex, spins, divisions, expansion)?;
    let value = result.json();
    write(
        case,
        "berry",
        &serde_json::to_string_pretty(&value).map_err(|e| Error::Invalid(e.to_string()))?,
    )?;
    let row = |name: &str| -> String {
        value[name]
            .as_array()
            .map(|a| {
                a.iter()
                    .map(|x| format!("{:14.6}", x.as_f64().unwrap_or(f64::NAN)))
                    .collect()
            })
            .unwrap_or_default()
    };
    for (spin, bands, phases) in &result.spins {
        let name = if spin.is_empty() { "both spins alike" } else { spin };
        println!("{name}: {bands} occupied bands");
        println!(
            "  Berry phase (rad)          {:14.6}{:14.6}{:14.6}",
            phases.mean[0], phases.mean[1], phases.mean[2]
        );
        println!(
            "  largest distance of a string{:13.6}{:14.6}{:14.6}",
            phases.spread[0], phases.spread[1], phases.spread[2]
        );
    }
    println!("along the reciprocal vectors of the primitive cell, wrapped to (-pi, pi]:");
    println!("  phase of the electrons     {}", row("electronic_phase"));
    println!("  phase of the ions          {}", row("ionic_phase"));
    println!("  whole phase                {}", row("total_phase"));
    println!("Cartesian, C/m2, each defined up to a quantum:");
    println!("  electrons                  {}", row("electronic_polarization_c_m2"));
    println!("  ions                       {}", row("ionic_polarization_c_m2"));
    println!("  whole polarization         {}", row("total_polarization_c_m2"));
    println!("only the change of the polarization between two structures means something; {case}.berry written");
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    fn kept(bands: &[usize], strings: &[f64], ionic: f64) -> Value {
        json!({ "mesh": [2, 2, 2], "bands": bands, "ionic": [ionic, 0.0, 0.0],
            "strings": bands.iter().map(|_| [strings.to_vec(), vec![0.0; strings.len()], vec![0.0; strings.len()]]).collect::<Vec<_>>() })
    }

    #[test]
    fn two_cells_are_compared_string_by_string() {
        // strings on both sides of the cut at pi: the change of each is small, whatever its branch
        let back = kept(&[4], &[3.10, -3.12, 1.0, -1.0], 0.30);
        let forth = kept(&[4], &[-3.13, -3.08, 1.02, -0.98], 0.25);
        let change = change(&forth, &back).expect("change");
        let electrons = ((-3.13 + 2.0 * PI - 3.10) + 0.04 + 0.02 + 0.02) / 4.0;
        // without spin polarization a band holds two electrons
        assert!((change[0] - (2.0 * electrons - 0.05)).abs() < 1e-12, "{change:?}");
        assert_eq!(change[1], 0.0);
        // two spins count once each
        let back = kept(&[2, 1], &[0.5, 0.7], 0.0);
        let forth = kept(&[2, 1], &[0.6, 0.8], 0.0);
        assert!((super::change(&forth, &back).expect("spins")[0] - 0.2).abs() < 1e-12);
    }

    #[test]
    fn cells_that_cannot_be_compared_are_refused() {
        let back = kept(&[4], &[0.0, 0.0], 0.0);
        let message = |forth: &Value| change(forth, &back).expect_err("refused").to_string();
        assert!(message(&kept(&[5], &[0.0, 0.0], 0.0)).contains("occupied bands"));
        assert!(message(&kept(&[4], &[0.0, 1.5], 0.0)).contains("branch of the phase is not safe"));
        assert!(message(&json!({ "bands": [4] })).contains("cannot be read"));
    }
}
