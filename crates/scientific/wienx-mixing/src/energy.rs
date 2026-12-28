//! Total energy and forces from the lines the other programs of the cycle wrote into `case.scf` (`scfana.f`).

use wienx_core::{Error, Result};

/// What `case.scf` says about the current iteration.
#[derive(Debug, Clone, PartialEq)]
pub struct Summary {
    /// Number of the iteration.
    pub iteration: i32,
    /// Total energy, Ry.
    pub total: f64,
    /// Kinetic energy, Ry, if the cycle printed its ingredients (`:INTRV`).
    pub kinetic: Option<f64>,
    /// Per atom, the sum of the force contributions printed (`|F|`, then the components in the local frame),
    /// mRy/bohr; `None` for atoms for which `lapw0` printed no force (`:FHF`), as in the original.
    pub forces: Vec<Option<[f64; 4]>>,
    /// True if the iteration has the forces of the valence states (`:FVA`): the sums are then total forces,
    /// otherwise partial ones.
    pub valence_forces: bool,
    /// True if a line of the iteration carries a warning.
    pub warning: bool,
    /// True if a line of the iteration carries a note (`:INFO`).
    pub info: bool,
    /// The charge of the plane-wave density inside the spheres from the last `:NPC` line of the file.
    pub pseudo_charge: Option<f64>,
}

/// Place of a core state in the sums, from its principal quantum number and κ.
fn place(n: i32, kappa: i32) -> Option<usize> {
    const TABLE: [(i32, i32); 26] = [
        (1, -1),
        (2, -1),
        (2, 1),
        (2, -2),
        (3, -1),
        (3, 1),
        (3, -2),
        (3, 2),
        (3, -3),
        (4, -1),
        (4, 1),
        (4, -2),
        (4, 2),
        (4, -3),
        (5, -1),
        (5, 1),
        (5, -2),
        (4, 3),
        (4, -4),
        (5, 2),
        (5, -3),
        (6, -1),
        (6, 1),
        (6, -2),
        (5, 3),
        (5, -4),
    ];
    TABLE.iter().position(|&s| s == (n, kappa))
}

/// Labels of the core states in `case.scfc`, in the order of the places.
const LABELS: [&str; 26] = [
    "1S ", "2S ", "2PP", "2P ", "3S ", "3PP", "3P ", "3DD", "3D ", "4S ", "4PP", "4P ", "4DD", "4D ", "5S ", "5PP",
    "5P ", "4FF", "4F ", "5DD", "5D ", "6S ", "6PP", "6P ", "5FF", "5F ",
];

/// Lines of the cycle that enter the energy of calculations that are not available here.
const OTHER: [&str; 12] = [
    "ENLVDW",
    "AEXHFCC",
    "AEXHFVC",
    "AEXHFVV1",
    "AEXSL",
    "ARHOVALVX",
    "CCESUM",
    "SLSUM",
    "HFNOSOSUM",
    "VXCRHOC1",
    "VXCRHOC2",
    "VTAUTAUC",
];

/// A number in list-directed form at the start of `text`.
fn number(text: &str) -> Option<f64> {
    text.split([' ', ','])
        .find(|t| !t.is_empty())?
        .replace(['d', 'D'], "e")
        .parse()
        .ok()
}

/// Occupation numbers of the core states of every atom from `case.inc`, by place.
fn occupations(inc: &str, atoms: usize) -> Result<Vec<[f64; 26]>> {
    let bad = |message: String| Error::Invalid(format!("case.inc: {message}"));
    let mut lines = inc.lines();
    let mut list = Vec::new();
    for jatom in 0..atoms {
        let line = lines
            .next()
            .ok_or_else(|| bad(format!("no line for atom {}", jatom + 1)))?;
        let orbitals = number(line).ok_or_else(|| bad(format!("cannot read the number of orbitals from '{line}'")))?;
        let mut occupation = [0.0; 26];
        for _ in 0..orbitals as usize {
            let line = lines.next().ok_or_else(|| bad("the file ends too early".into()))?;
            let fields: Vec<f64> = line
                .split([' ', ',', '('])
                .filter(|t| !t.is_empty())
                .map_while(|t| t.parse().ok())
                .collect();
            let [n, kappa, electrons, ..] = fields[..] else {
                return Err(bad(format!("cannot read n, kappa and occupation from '{line}'")));
            };
            let at = place(n as i32, kappa as i32)
                .ok_or_else(|| bad(format!("a core state with n = {n}, kappa = {kappa} is not known")))?;
            occupation[at] = electrons;
        }
        list.push(occupation);
    }
    Ok(list)
}

/// Reads the last iteration of `case.scf`. `multiplicity` holds the number of atoms of each kind, `spins` is 2
/// for a spin-polarized calculation: the core states of both spins are then listed, each with half its weight,
/// and `inc_of_spins` (`case.incup`, `case.incdn`) gives their occupation numbers if both files can be read
/// (`case.inc` otherwise, as in the original).
///
/// # Errors
/// If numbers cannot be read, or the iteration contains contributions of methods that are not available.
pub fn read(
    scf: &str,
    inc: &str,
    inc_of_spins: Option<(&str, &str)>,
    spins: usize,
    multiplicity: &[usize],
) -> Result<Summary> {
    let bad = |message: String| Error::Invalid(format!("case.scf: {message}"));
    let atoms = multiplicity.len();
    let of_spins = inc_of_spins
        .filter(|_| spins == 2)
        .and_then(|(up, down)| Some([occupations(up, atoms).ok()?, occupations(down, atoms).ok()?]));
    let occupation = match of_spins {
        Some(both) => both,
        None => {
            let one = occupations(inc, atoms)?;
            [one.clone(), one]
        }
    };
    let weight = 1.0 / spins as f64;
    // The spin of a line of a core state: it changes with every line of the 1s state of the first atom.
    let mut spin = 0;
    let label = |line: &str, from: usize, to: usize| line.get(from..to).unwrap_or("").to_string();
    let lines: Vec<&str> = scf.lines().collect();
    let mut pseudo_charge = None;
    let mut start = None;
    for (i, line) in lines.iter().enumerate() {
        if label(line, 1, 5) == "NPC " {
            let t = line.trim_end();
            pseudo_charge = Some(t.get(t.len().saturating_sub(13)..).and_then(number).unwrap_or(-1.0));
        }
        if label(line, 1, 4) == "ITE" {
            start = Some(i);
        }
    }
    let start = start.ok_or_else(|| bad("the file has no line of an iteration (:ITE)".into()))?;
    let iteration: i32 = label(lines[start], 4, 7)
        .trim()
        .parse()
        .map_err(|_| bad(format!("cannot read the iteration number from '{}'", lines[start])))?;
    let atom = |line: &str| -> Result<usize> {
        let j: usize = label(line, 4, 7)
            .trim()
            .parse()
            .map_err(|_| bad(format!("cannot read the atom number from '{line}'")))?;
        if j == 0 || j > atoms {
            return Err(bad(format!("atom {j} in '{line}', the structure has {atoms}")));
        }
        Ok(j - 1)
    };
    let value = |line: &str, from: usize| -> Result<f64> {
        line.get(from..)
            .and_then(number)
            .ok_or_else(|| bad(format!("cannot read a number from '{line}'")))
    };
    let (mut sum, mut density, mut kinetic) = (0.0, 0.0, 0.0);
    let (mut warning, mut info) = (false, false);
    let mut core = vec![[0.0; 26]; atoms];
    let mut sums = vec![[0.0; 4]; atoms];
    let mut with_force = vec![false; atoms];
    let mut valence_forces = false;
    let mut first_state_seen = false;
    for line in &lines[start + 1..] {
        if line.starts_with(":INFO") {
            info = true;
        }
        if (label(line, 1, 4) == "WAR" || label(line, 2, 5) == "WAR")
            && label(line, 8, 13) != "QTL-B"
            && label(line, 7, 12) != "FCORE"
        {
            warning = true;
        }
        if let Some(other) = OTHER.iter().find(|o| line.get(1..).is_some_and(|t| t.starts_with(**o))) {
            return Err(bad(format!(
                "the iteration has a line :{other}; the energy of such calculations is not available"
            )));
        }
        if label(line, 1, 5) == "STR_" {
            return Err(bad(
                "the iteration has lines of the stress tensor, which is not available".into(),
            ));
        }
        match label(line, 1, 4).as_str() {
            "DEN" => density = value(line, 30)?,
            "SUM" => sum += value(line, 30)?,
            // the energy of the orbital potential, one line per shell and spin (written by orb)
            "EOR" if label(line, 1, 5) == "EORB" => sum += value(line, 7)?,
            part @ ("FHF" | "FVA" | "FSU" | "FCO") => {
                let j = atom(line)?;
                let fields: Vec<f64> = line
                    .get(17..)
                    .unwrap_or("")
                    .split_whitespace()
                    .map_while(|t| t.parse().ok())
                    .collect();
                let [_, x, y, z, ..] = fields[..] else {
                    return Err(bad(format!("cannot read a force from '{line}'")));
                };
                with_force[j] |= part == "FHF";
                valence_forces |= part == "FVA";
                let f = &mut sums[j];
                if part == "FCO" {
                    // the core forces of both spins are listed
                    f[1] += x / spins as f64;
                    f[2] += y / spins as f64;
                    f[3] += z / spins as f64;
                } else {
                    f[1] += x;
                    f[2] += y;
                    f[3] += z;
                }
            }
            _ => {}
        }
        if label(line, 1, 6) == "INTRV" {
            kinetic = value(line, 30)?;
        }
        if let Some(at) = LABELS.iter().position(|l| *l == label(line, 1, 4)) {
            let j = atom(line)?;
            if at == 0 && j == 0 {
                first_state_seen = true;
                spin = if spin >= 2 { 1 } else { spin + 1 };
            }
            if !first_state_seen {
                // The original counts the spin with the 1S line of the first atom and has no valid spin before.
                return Err(bad(
                    "core states are listed, but none for the 1s state of the first atom; the original takes the \
                     occupation numbers from outside its tables in that case"
                        .into(),
                ));
            }
            core[j][at] += value(line, 20)? * occupation[spin - 1][j][at] * multiplicity[j] as f64 * weight;
        }
    }
    let has_kinetic = kinetic.abs() > 1e-6;
    if has_kinetic {
        kinetic += sum;
    }
    let mut total = sum + density;
    for states in &core {
        for e in states {
            total += e;
            if has_kinetic {
                kinetic += e;
            }
        }
    }
    Ok(Summary {
        iteration,
        total,
        kinetic: has_kinetic.then_some(kinetic),
        forces: sums
            .into_iter()
            .zip(with_force)
            .map(|(f, there)| there.then_some(f))
            .collect(),
        valence_forces,
        warning,
        info,
        pseudo_charge,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const INC: &str = " 2 0.00  0  NUMBER OF ORBITALS\n1,-1,2   ( N,KAPPA,OCCUP)\n2,-1,2   ( N,KAPPA,OCCUP)\n 0\n";

    #[test]
    fn energy_is_the_sum_of_the_printed_parts() {
        let scf = ":ITE001:  1. ITERATION\n:DEN  : DENSITY INTEGRAL  =          -100.00000000   (Ry)\n\
                   :ITE002:  2. ITERATION\n:DEN  : DENSITY INTEGRAL  =          -200.50000000   (Ry)\n\
                   :SUM  : SUM OF EIGENVALUES =           1.250000000\n\
                   :1S 001: 1S                  -10.000000000 Ry\n:2S 001: 2S                   -2.000000000 Ry\n\
                   :NPC   : INTERSTITIAL CHARGE  =     4.663102\n";
        let s = read(scf, INC, None, 1, &[2, 1]).expect("scf");
        assert_eq!(s.iteration, 2);
        // -200.5 + 1.25 + 2 atoms × 2 electrons × (-10 - 2)
        assert_eq!(s.total, -247.25);
        assert_eq!(s.kinetic, None);
        assert_eq!(s.pseudo_charge, Some(4.663102));
        assert!(!s.warning && !s.info);
    }

    #[test]
    fn core_states_of_two_spins_count_half_each() {
        let scf = ":ITE001:  1. ITERATION\n:DEN  : DENSITY INTEGRAL  =          -100.00000000   (Ry)\n\
                   :SUM  : SUM OF EIGENVALUES =           1.000000000\n:SUM  : SUM OF EIGENVALUES =           0.500000000\n\
                   :1S 001: 1S                  -10.000000000 Ry\n:2S 001: 2S                   -2.000000000 Ry\n\
                   :FCO001:   1.ATOM   2.0  1.0 -1.0 0.5\n\
                   :1S 001: 1S                  -11.000000000 Ry\n:2S 001: 2S                   -3.000000000 Ry\n\
                   :FCO001:   1.ATOM   2.0  3.0 -1.0 0.5\n";
        let s = read(scf, INC, None, 2, &[1, 1]).expect("scf");
        // -100 + 1.5 + 2 electrons × half of (-10 - 2 - 11 - 3)
        assert_eq!(s.total, -124.5);
        // without a force of lapw0 the original prints none for the atom
        assert_eq!(s.forces[0], None);
        let with = format!("{scf}:FHF001:   1.ATOM   1.0  1.0 0.0 0.0\n:FVA001:   1.ATOM  1.0  0.0 0.0 1.0\n");
        let s = read(&with, INC, None, 2, &[1, 1]).expect("scf");
        assert_eq!(s.forces[0], Some([0.0, 3.0, -1.0, 1.5]));
        assert!(s.valence_forces);
        // With case.incup and case.incdn the occupation numbers are those of each spin.
        let up = " 2 0.00  0  NUMBER OF ORBITALS\n1,-1,2   ( N,KAPPA,OCCUP)\n2,-1,2   ( N,KAPPA,OCCUP)\n 0\n";
        let down = " 2 0.00  0  NUMBER OF ORBITALS\n1,-1,2   ( N,KAPPA,OCCUP)\n2,-1,0   ( N,KAPPA,OCCUP)\n 0\n";
        let s = read(scf, INC, Some((up, down)), 2, &[1, 1]).expect("scf");
        assert_eq!(s.total, -100.0 + 1.5 - 10.0 - 2.0 - 11.0);
        // A file that ends early: case.inc is taken.
        let s = read(scf, INC, Some((up, "")), 2, &[1, 1]).expect("scf");
        assert_eq!(s.total, -124.5);
    }

    #[test]
    fn warnings_and_unknown_contributions() {
        let scf = ":ITE001:  1. ITERATION\n:WARN : something\n:INFO : note\n:FHF001:   1.ATOM   1.5  1.0 -1.0 0.5\n";
        let s = read(scf, INC, None, 1, &[1, 1]).expect("scf");
        assert!(s.warning && s.info);
        assert_eq!(s.forces[0], Some([0.0, 1.0, -1.0, 0.5]));
        assert_eq!(s.forces[1], None);
        assert!(!s.valence_forces);
        assert!(read(":ITE001:  1. ITERATION\n:ENLVDW:  1.0\n", INC, None, 1, &[1, 1]).is_err());
        assert!(read("no iteration\n", INC, None, 1, &[1, 1]).is_err());
    }
}
