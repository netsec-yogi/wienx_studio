//! Hubbard U in a calculation: what `init_orb_lapw` of WIEN2k prepares, `case.inorb` for the orbital potential
//! and `case.indm` for the density matrices, written from the settings of the calculation.
//!
//! A shell is named by an atom and the letter of its angular momentum, with U and J in eV:
//! `Ni:d:8.0:0.95;2:f:6.0:0.7`, the shell d or f. The atom is an element (every inequivalent atom of it gets the potential) or
//! the number of one inequivalent atom of the struct file as the initialisation left it. There are no values
//! of U and J that are right by themselves: none is assumed.

use serde_json::{json, Value};
use wienx_core::{Error, Result};
use wienx_crystal::Structure;
use wienx_orbital::files::{indm, inorb, Shell};
use wienx_orbital::potential::DoubleCounting;

pub(crate) const RYDBERG_EV: f64 = 13.605_693_122_994;
/// Above this a U is taken for a mistake of the unit.
const LARGEST_EV: f64 = 30.0;
const LETTERS: [char; 4] = ['s', 'p', 'd', 'f'];

/// The shells of one inequivalent atom, by its number from one.
type Shells = (usize, Vec<Shell>);

#[derive(Clone, Debug, PartialEq)]
enum Atom {
    Element(String),
    Number(usize),
}

#[derive(Clone, Debug, PartialEq)]
struct Wish {
    atom: Atom,
    l: usize,
    /// eV
    u: f64,
    /// eV
    j: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Hubbard {
    wishes: Vec<Wish>,
    pub scheme: DoubleCounting,
}

/// The letters of the element in the name of a site: `Ni` of `Ni1`.
fn element(name: &str) -> String {
    name.trim()
        .chars()
        .take_while(char::is_ascii_alphabetic)
        .collect::<String>()
        .to_ascii_lowercase()
}

impl Hubbard {
    /// From `-hubbard` and `-dc` of `calculate`. Without `-dc`: the fully localized limit, which is what
    /// `init_orb_lapw` offers first.
    pub(crate) fn new(shells: &str, scheme: Option<&str>) -> Result<Self> {
        let scheme = match scheme.map(str::to_ascii_lowercase).as_deref() {
            None | Some("fll" | "sic") => DoubleCounting::FullyLocalized,
            Some("amf") => DoubleCounting::AroundMeanField,
            Some("hmf") => DoubleCounting::MeanFieldHubbard,
            Some(other) => {
                return Err(Error::Invalid(format!(
                    "-dc {other}: the double counting is fll (fully localized limit, also called sic), amf (around \
                     the mean field) or hmf (mean field Hubbard)"
                )))
            }
        };
        let mut wishes: Vec<Wish> = Vec::new();
        for word in shells.split(';').map(str::trim).filter(|w| !w.is_empty()) {
            let parts: Vec<&str> = word.split(':').map(str::trim).collect();
            let (atom, letter, u, j) = match parts[..] {
                [atom, letter, u] => (atom, letter, u, "0"),
                [atom, letter, u, j] => (atom, letter, u, j),
                _ => {
                    return Err(Error::Invalid(format!(
                        "-hubbard '{word}': a shell is atom:l:U:J with U and J in eV, such as Ni:d:8.0:0.95"
                    )))
                }
            };
            let atom = match atom.parse::<usize>() {
                Ok(0) => return Err(Error::Invalid("-hubbard: the atoms are counted from 1".into())),
                Ok(number) => Atom::Number(number),
                Err(_) if !atom.is_empty() && atom.chars().all(|c| c.is_ascii_alphabetic()) => {
                    Atom::Element(atom.to_ascii_lowercase())
                }
                Err(_) => {
                    return Err(Error::Invalid(format!(
                        "-hubbard '{word}': '{atom}' is neither an element nor the number of an atom"
                    )))
                }
            };
            let mut letters = letter.chars();
            let l = match (letters.next().map(|c| c.to_ascii_lowercase()), letters.next()) {
                (Some(c), None) => LETTERS.iter().position(|x| *x == c),
                _ => None,
            }
            .ok_or_else(|| Error::Invalid(format!("-hubbard '{word}': the shell is s, p, d or f, got '{letter}'")))?;
            if l < 2 {
                return Err(Error::Invalid(format!(
                    "-hubbard '{word}': the orbital potential is available for d and f shells; WIEN2k has no Slater \
                     integrals for an {} shell",
                    LETTERS[l]
                )));
            }
            let number = |text: &str, what: &str| {
                text.parse::<f64>()
                    .ok()
                    .filter(|v| v.is_finite() && *v >= 0.0)
                    .ok_or_else(|| {
                        Error::Invalid(format!(
                            "-hubbard '{word}': {what} is a number in eV, not below 0, got '{text}'"
                        ))
                    })
            };
            let (u, j) = (number(u, "U")?, number(j, "J")?);
            if u == 0.0 {
                return Err(Error::Invalid(format!(
                    "-hubbard '{word}': U is 0: there is no potential to add"
                )));
            }
            if u > LARGEST_EV {
                return Err(Error::Invalid(format!(
                    "-hubbard '{word}': U = {u} eV is above {LARGEST_EV} eV; U and J are given in eV, not in Ry"
                )));
            }
            if j > u {
                return Err(Error::Invalid(format!(
                    "-hubbard '{word}': J = {j} eV is above U = {u} eV"
                )));
            }
            if wishes.iter().any(|w| w.atom == atom && w.l == l) {
                return Err(Error::Invalid(format!(
                    "-hubbard: the shell '{}:{letter}' is given twice",
                    parts[0]
                )));
            }
            wishes.push(Wish { atom, l, u, j });
        }
        if wishes.is_empty() {
            return Err(Error::Invalid(
                "-hubbard needs at least one shell, such as Ni:d:8.0:0.95".into(),
            ));
        }
        Ok(Self { wishes, scheme })
    }

    /// The shells of the inequivalent atoms of a structure, atoms in rising order, U and J in Ry, and with
    /// them what the record of events tells.
    fn resolved(&self, structure: &Structure) -> Result<(Vec<Shells>, Vec<Value>)> {
        let mut atoms: Vec<Shells> = Vec::new();
        let mut told: Vec<(usize, Value)> = Vec::new();
        for wish in &self.wishes {
            let numbers: Vec<usize> = match &wish.atom {
                Atom::Number(n) if *n <= structure.sites.len() => vec![*n],
                Atom::Number(n) => {
                    return Err(Error::Invalid(format!(
                        "Hubbard U: atom {n} is asked for, the structure has {} inequivalent atoms",
                        structure.sites.len()
                    )))
                }
                Atom::Element(e) => {
                    let found: Vec<usize> = (1..=structure.sites.len())
                        .filter(|n| element(&structure.sites[n - 1].name) == *e)
                        .collect();
                    if found.is_empty() {
                        let there: Vec<String> = structure.sites.iter().map(|s| s.name.trim().to_string()).collect();
                        return Err(Error::Invalid(format!(
                            "Hubbard U: there is no atom of the element '{e}' in the structure (its atoms: {})",
                            there.join(", ")
                        )));
                    }
                    found
                }
            };
            for number in numbers {
                let site = &structure.sites[number - 1];
                // an f shell on an atom without f electrons within reach is a mistake of the input
                if wish.l == 3 && site.z < 57.0 {
                    return Err(Error::Invalid(format!(
                        "Hubbard U: an f shell on {} (Z = {}) is not a correlated shell; f shells begin at La",
                        site.name.trim(),
                        site.z
                    )));
                }
                if wish.l == 2 && site.z < 21.0 {
                    return Err(Error::Invalid(format!(
                        "Hubbard U: a d shell on {} (Z = {}) is not a correlated shell; d shells begin at Sc",
                        site.name.trim(),
                        site.z
                    )));
                }
                let at = match atoms.iter().position(|a| a.0 == number) {
                    Some(at) => at,
                    None => {
                        atoms.push((number, Vec::new()));
                        atoms.len() - 1
                    }
                };
                if atoms[at].1.iter().any(|s| s.l == wish.l) {
                    return Err(Error::Invalid(format!(
                        "Hubbard U: the {} shell of atom {number} ({}) is given twice, by its element and by its number",
                        LETTERS[wish.l],
                        site.name.trim()
                    )));
                }
                atoms[at].1.push(Shell {
                    l: wish.l,
                    u: wish.u / RYDBERG_EV,
                    j: wish.j / RYDBERG_EV,
                });
                told.push((
                    number,
                    json!({ "atom": number, "name": site.name.trim(), "l": wish.l, "shell": LETTERS[wish.l].to_string(),
                        "u_ev": wish.u, "j_ev": wish.j, "u_ry": wish.u / RYDBERG_EV, "j_ry": wish.j / RYDBERG_EV }),
                ));
            }
        }
        atoms.sort_by_key(|a| a.0);
        told.sort_by_key(|t| t.0);
        Ok((atoms, told.into_iter().map(|t| t.1).collect()))
    }

    /// True if a shell is named by the number of an inequivalent atom and not by an element: such a number
    /// means nothing in another cell (a displaced supercell of a phonon calculation).
    pub(crate) fn by_number(&self) -> bool {
        self.wishes.iter().any(|w| matches!(w.atom, Atom::Number(_)))
    }

    /// Writes `case.inorb`, `case.indm` and `case.indmc` for the struct file as it is now, and returns the
    /// event of the record. A calculation that is not spin-polarized is refused: the orbital potential is
    /// made for one spin.
    pub(crate) fn prepare(&self, case: &str) -> Result<Value> {
        if !std::path::Path::new(&format!("{case}.clmup")).exists() {
            return Err(Error::Invalid(
                "Hubbard U needs a spin-polarized calculation (init -sp): the orbital potential is made for each \
                 spin from the density matrices of both"
                    .into(),
            ));
        }
        let structure = crate::load(&format!("{case}.struct"))?;
        let (atoms, told) = self.resolved(&structure)?;
        let inorb = inorb(&atoms, self.scheme);
        // what is written must be what the programs read
        inorb
            .parse::<wienx_orbital::files::Input>()
            .map_err(|e| Error::Invalid(format!("{case}.inorb: {e}")))?;
        wienx_core::files::write(format!("{case}.inorb"), &inorb)?;
        let indm = indm(&atoms);
        wienx_core::files::write(format!("{case}.indm"), &indm)?;
        wienx_core::files::write(format!("{case}.indmc"), &indm)?;
        Ok(
            json!({ "event": "hubbard", "double_counting": self.scheme.word().trim().to_lowercase(),
            "method": self.scheme.title(), "shells": told }),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shells_are_read_with_their_units_and_refused_when_they_make_no_sense() {
        let h = Hubbard::new("Ni:d:8.0:0.95; 2:f:6", Some("AMF")).expect("shells");
        assert_eq!(h.scheme, DoubleCounting::AroundMeanField);
        assert_eq!(
            h.wishes[0],
            Wish {
                atom: Atom::Element("ni".into()),
                l: 2,
                u: 8.0,
                j: 0.95
            }
        );
        assert_eq!(
            h.wishes[1],
            Wish {
                atom: Atom::Number(2),
                l: 3,
                u: 6.0,
                j: 0.0
            }
        );
        assert_eq!(
            Hubbard::new("Ni:d:8", None).expect("default").scheme,
            DoubleCounting::FullyLocalized
        );
        for (bad, word) in [
            ("", "at least one shell"),
            ("Ni:d", "atom:l:U:J"),
            ("Ni:g:5", "s, p, d or f"),
            ("Ni:s:5", "d and f shells"),
            ("Ni:p:5", "d and f shells"),
            ("Ni:d:0", "U is 0"),
            ("Ni:d:100", "not in Ry"),
            ("Ni:d:2:3", "above U"),
            ("Ni:d:-2", "not below 0"),
            ("0:d:2", "counted from 1"),
            ("Ni1:d:2", "neither an element"),
            ("Ni:d:2;ni:D:3", "given twice"),
        ] {
            let message = Hubbard::new(bad, None).expect_err(bad).to_string();
            assert!(message.contains(word), "{bad}: {message}");
        }
        assert!(Hubbard::new("Ni:d:8", Some("lda"))
            .expect_err("scheme")
            .to_string()
            .contains("fll"));
    }
}
