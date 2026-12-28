//! `orb` for one spin: the potential file `case.vorbup` or `case.vorbdn` and the record `case.scforbup` or
//! `case.scforbdn` (`main.f`, `init.f`).

use crate::coulomb::{interaction, slater_integrals};
use crate::files::{density_matrices, Input};
use crate::potential::{shell, DoubleCounting};
use crate::Result;
use std::fmt::Write as _;
use wienx_core::fortran::{exponential, fixed_or_stars, scientific};

/// The spin a potential is made for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Spin {
    /// Majority spin by convention.
    Up,
    /// The other.
    Down,
}

/// What `orb` writes.
#[derive(Clone, Debug)]
pub struct Output {
    /// `case.vorbup` or `case.vorbdn`.
    pub potential: String,
    /// `case.scforbup` or `case.scforbdn`.
    pub record: String,
    /// Per atom and shell of the input: the energy correction of this spin for all atoms of the set, Ry
    /// (the lines `:EORB`).
    pub corrections: Vec<f64>,
}

/// The potential of `spin` from `case.inorb`, the density matrices of that spin (`own`) and of the other
/// one, and the number of equivalent atoms of every inequivalent atom of the structure.
///
/// # Errors
/// What the input or the density matrices lack, in words.
pub fn orb(input: &str, own: &str, other: &str, multiplicities: &[usize], spin: Spin) -> Result<Output> {
    let input: Input = input
        .parse()
        .map_err(|e| format!("the input of the orbital potential: {e}"))?;
    if let Some((atom, _)) = input.atoms.iter().find(|(atom, _)| *atom > multiplicities.len()) {
        return Err(format!(
            "the input of the orbital potential names atom {atom}, the structure has {} inequivalent atoms",
            multiplicities.len()
        ));
    }
    let name = |s: Spin| if s == Spin::Up { "up" } else { "down" };
    let opposite = if spin == Spin::Up { Spin::Down } else { Spin::Up };
    let of_own = density_matrices(own, &input).map_err(|e| format!("density matrix of spin {}: {e}", name(spin)))?;
    let of_other =
        density_matrices(other, &input).map_err(|e| format!("density matrix of spin {}: {e}", name(opposite)))?;
    let (number, word) = if spin == Spin::Up { (1, "up  ") } else { (-1, "down") };

    let mut potential = format!(
        "{:4}{number:4}{:4}{} nmod, nsp, natorb, muB*Bext (Ry), spin {word}\n",
        1,
        input.atoms.len(),
        exponential(0.0, 14, 6, 'E')
    );
    let mut record = format!("        {}\n", input.scheme.title());
    for (atom, shells) in &input.atoms {
        for s in shells {
            let _ = writeln!(
                record,
                "        Atom{atom:3} L={:3} U={} J={} Ry",
                s.l,
                fixed_or_stars(s.u, 7, 3),
                fixed_or_stars(s.j, 7, 3)
            );
        }
    }
    let mut corrections = Vec::new();
    for (index, (atom, shells)) in input.atoms.iter().enumerate() {
        let _ = writeln!(potential, "{atom:12}{:12}  atom type, number of L", shells.len());
        for (which, s) in shells.iter().enumerate() {
            let vee = interaction(s.l, slater_integrals(s.l, s.u, s.j)?);
            let found = shell(
                input.scheme,
                s.u,
                s.j,
                &vee,
                &of_own[index][which],
                &of_other[index][which],
            );
            #[allow(clippy::cast_precision_loss)]
            let correction = found.correction * multiplicities[atom - 1] as f64;
            corrections.push(correction);
            let _ = writeln!(record, ":EORB:{}", fixed_or_stars(correction, 13, 8));
            for (part, title) in [
                (
                    'r',
                    format!("        Atom{atom:12}  spin {word} Potential real part (Ry)"),
                ),
                ('i', "                       Potential imaginary part (Ry)".to_string()),
            ] {
                let _ = writeln!(record, "\n{title}");
                for (row, values) in found.potential.iter().enumerate() {
                    let m = i64::try_from(row).unwrap_or(0) - i64::try_from(s.l).unwrap_or(0);
                    let _ = write!(record, ":VORB{part}{atom:3}_{number:2}   M={m:3}");
                    for v in values {
                        record.push_str(&fixed_or_stars(if part == 'r' { v.re } else { v.im }, 10, 5));
                    }
                    record.push('\n');
                }
            }
            let _ = writeln!(
                potential,
                "{:4}{}{}{} L, modus, U, J (Ry)",
                s.l,
                input.scheme.word(),
                fixed_or_stars(s.u, 9, 4),
                fixed_or_stars(s.j, 9, 4)
            );
            for v in found.potential.iter().flatten() {
                let _ = writeln!(potential, "{}{}", scientific(v.re, 24, 13), scientific(v.im, 24, 13));
            }
        }
    }
    debug_assert!(matches!(
        input.scheme,
        DoubleCounting::AroundMeanField | DoubleCounting::FullyLocalized | DoubleCounting::MeanFieldHubbard
    ));
    Ok(Output {
        potential,
        record,
        corrections,
    })
}
