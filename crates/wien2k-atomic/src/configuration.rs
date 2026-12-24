//! Electron configurations of free atoms, `case.inst`.

use crate::dirac::Shell;
use wien2k_core::fortran::read_real;
use wien2k_core::{Error, Result};

/// One shell and its electrons.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Occupied {
    /// Quantum numbers.
    pub shell: Shell,
    /// Electrons with spin up and down.
    pub electrons: [f64; 2],
    /// Flag column of the file, per spin. `P` includes the shell in the density written to `case.sigma`.
    pub flag: [char; 2],
}

impl Occupied {
    /// Whether the electrons of a spin belong to the plotted density.
    pub fn plotted(&self, spin: usize) -> bool {
        self.flag[spin] == 'P'
    }
}

/// Configuration of one atom.
#[derive(Debug, Clone, PartialEq)]
pub struct Configuration {
    /// First 36 columns of the first line: name of the atom and keyword.
    pub title: String,
    /// Shells in the order of the file; those of the noble gas come first.
    pub shells: Vec<Occupied>,
    /// Radius and charge of a Watson sphere, a charged shell that stabilizes anions.
    pub watson: Option<(f64, f64)>,
    /// Fixed fraction of the new potential mixed in at every step, instead of an adaptive one.
    pub mixing: Option<f64>,
}

/// Shells of the noble gases, in WIEN2k's order.
const NOBLE_GAS_SHELLS: [(i32, i32); 24] = [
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
];

/// Noble-gas shells, whether to plot them, and how many further shells follow.
fn parse_core(line: &str) -> Option<(usize, bool, usize)> {
    let c: Vec<char> = line.chars().chain(std::iter::repeat(' ')).take(20).collect();
    let (mut closed, mut plot) = (0, false);
    for i in 0..18 {
        closed = match c[i] {
            'R' => 24,
            'X' => 17,
            'K' => 12,
            'A' => 7,
            'N' => 4,
            'H' => 1,
            _ => closed,
        };
        plot |= c[i] == 'P';
        if let Some(d) = c[i].to_digit(10) {
            let open = c[i + 1].to_digit(10).map_or(d, |e| 10 * d + e);
            return Some((closed, plot, open as usize));
        }
    }
    None
}

/// Read all configurations of `case.inst`.
///
/// # Errors
/// If the file does not end with `****`, or a line is wrong.
pub fn read(text: &str) -> Result<Vec<Configuration>> {
    let mut lines = text.lines().enumerate().map(|(i, l)| (i + 1, l));
    let mut next = |what: &str| {
        lines.next().ok_or_else(|| Error::Parse {
            line: text.lines().count(),
            message: format!("file ends where {what} was expected"),
        })
    };
    let mut atoms = Vec::new();
    loop {
        let (_, title) = next("an atom or ****")?;
        if title.starts_with("****") {
            return Ok(atoms);
        }
        let keyword = title.get(4..title.len().min(8)).unwrap_or("");
        let numbers = |(number, line): (usize, &str), n: usize| -> Result<Vec<f64>> {
            let v: Option<Vec<f64>> = line
                .split([' ', ',', '\t'])
                .filter(|t| !t.is_empty())
                .take(n)
                .map(read_real)
                .collect();
            v.filter(|v| v.len() == n).ok_or_else(|| Error::Parse {
                line: number,
                message: format!("expected {n} numbers after {keyword}"),
            })
        };
        let watson = match keyword {
            "Wats" => {
                let v = numbers(next("the Watson sphere")?, 2)?;
                Some((v[0], v[1]))
            }
            _ => None,
        };
        let mixing = match keyword {
            "PRAT" => Some(numbers(next("the mixing factor")?, 1)?[0]),
            _ => None,
        };
        let (number, line) = next("the configuration")?;
        let (closed, plot, open) = parse_core(line).ok_or_else(|| Error::Parse {
            line: number,
            message: "expected a noble gas and the number of further shells, e.g. 'Ar 4'".into(),
        })?;
        let mut shells = Vec::new();
        for &(n, kappa) in &NOBLE_GAS_SHELLS[..closed] {
            shells.push(Occupied {
                shell: Shell::new(n, kappa)?,
                electrons: [f64::from(kappa.abs()); 2],
                flag: [if plot { 'P' } else { ' ' }; 2],
            });
        }
        for _ in 0..open {
            let mut spins = Vec::new();
            for _ in 0..2 {
                let (number, line) = next("a shell")?;
                spins.push((
                    number,
                    parse_shell(line).map_err(|m| Error::Parse {
                        line: number,
                        message: m,
                    })?,
                ));
            }
            let (number, (shell, down, flag_down)) = spins[1];
            let (_, (first, up, flag_up)) = spins[0];
            let wrong = if first != shell {
                Some(format!("{first} must be followed by {first} with the other spin"))
            } else if shells.iter().any(|s| s.shell == shell) {
                Some(format!("{shell} is listed twice"))
            } else {
                None
            };
            if let Some(message) = wrong {
                return Err(Error::Parse { line: number, message });
            }
            shells.push(Occupied {
                shell,
                electrons: [up, down],
                flag: [flag_up, flag_down],
            });
        }
        atoms.push(Configuration {
            title: format!("{:36.36}", title),
            shells,
            watson,
            mixing,
        });
    }
}

/// Columns `(I1,1X,I2,1X,F5.3,A1)`.
fn parse_shell(line: &str) -> std::result::Result<(Shell, f64, char), String> {
    let field = |a: usize, b: usize| line.get(a..line.len().min(b)).unwrap_or("").trim();
    let bad = || format!("expected 'n,kk,occup N' in fixed columns, got '{line}'");
    let n = field(0, 1).parse().map_err(|_| bad())?;
    let kappa = field(2, 4).parse().map_err(|_| bad())?;
    let text = field(5, 10);
    let mut electrons = if text.is_empty() {
        0.0
    } else {
        read_real(text).ok_or_else(bad)?
    };
    if !text.contains('.') {
        // F5.3 without a decimal point.
        electrons *= 1e-3;
    }
    let shell = Shell::new(n, kappa).map_err(|e| e.to_string())?;
    if !(0.0..=f64::from(kappa.abs())).contains(&electrons) {
        return Err(format!(
            "{shell} holds at most {} electrons per spin, not {electrons}",
            kappa.abs()
        ));
    }
    Ok((shell, electrons, line.chars().nth(10).unwrap_or(' ')))
}

impl Configuration {
    /// Number of electrons.
    pub fn electrons(&self) -> f64 {
        self.shells.iter().map(|s| s.electrons[0] + s.electrons[1]).sum()
    }

    /// Plot the open shells instead of those marked in the file (`x lstart -sigma`).
    pub fn plot_open_shells(text: &str) -> String {
        let marked = text.lines().map(|l| l.replacen(" N", " P", 1) + "\n");
        marked.collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_reference_layout() {
        let text = "Ga\nAr 2  \n3, 2,2.0  N\n3, 2,1.5  P\n4,-1,1.0  N\n4,-1,1    N\nO   Wats\n1.5 2.0\nHe 1\n2,-1,1.0  N\n2,-1,1.0  N\n****\n";
        let v = read(text).unwrap();
        assert_eq!(v.len(), 2);
        assert_eq!(v[0].shells.len(), 9);
        assert_eq!(v[0].shells[7].electrons, [2.0, 1.5]);
        assert_eq!(v[0].shells[7].flag, ['N', 'P']);
        assert_eq!(v[0].shells[8].electrons, [1.0, 0.001]);
        assert_eq!(v[1].watson, Some((1.5, 2.0)));
        assert_eq!(v[1].electrons(), 4.0);
        assert!(read("Ga\nAr 0\n").is_err());
        assert!(read("Ga\nAr\n****\n").is_err());
        assert!(read("H\nH 1\n1,-1,1.0  N\n1,-1,1.0  N\n****\n").is_err());
    }

    #[test]
    fn noble_gases_are_neutral() {
        for (name, z) in [
            ("He", 2.0),
            ("Ne", 10.0),
            ("Ar", 18.0),
            ("Kr", 36.0),
            ("Xe", 54.0),
            ("Rn", 86.0),
        ] {
            let v = read(&format!("X\n{name} 0\n****\n")).unwrap();
            assert_eq!(v[0].electrons(), z);
        }
    }
}
