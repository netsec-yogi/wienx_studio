//! The orbital potential in the Hamiltonian (`horb.F`, and the part of `inilpw.f` that reads `case.vorbup` or
//! `case.vorbdn`): for the shells named there, `<i|V|j> = Σ conj(A_m(i)) V(m, m') A_m'(j)` with the radial
//! overlaps of the functions of that shell.
//!
//! One term is kept as the original has it although it looks like a slip: between two basis functions that
//! both contain a local orbital of the shell (a true local orbital, with a radial function of its own), the
//! product of the two local parts is counted with `1 + <u_lo|u_lo'>` where `<u_lo|u_lo'>` is expected
//! (`TMP4` and `TMP8` of the original both hold it). The `lo` of APW+lo has no radial function of its own and
//! is not affected.

use super::atomic::Basis;
use super::element::Element;
use super::hamiltonian::{first_atoms, matching, Matrices};
use super::lattice::{rotate, Geometry};
use super::special::ylm;
use super::waves::Waves;
use super::LOMAX;
use num_complex::Complex64;
use wienx_core::{Error, Result};

/// The potential of one shell.
#[derive(Debug, Clone, PartialEq)]
pub struct Shell {
    /// The inequivalent atom, counted from zero.
    pub atom: usize,
    /// Angular momentum.
    pub l: usize,
    /// `V(m, m')` in the local coordinates of the atom, Ry.
    pub v: Vec<Vec<Complex64>>,
}

/// `case.vorbup` or `case.vorbdn`.
#[derive(Debug, Clone, PartialEq)]
pub struct Potential {
    /// The spin the file says it is for: 1 up, -1 down, 0 none.
    pub spin: i32,
    /// The shells in the order of the file.
    pub shells: Vec<Shell>,
}

fn numbers(line: &str) -> Vec<f64> {
    line.split(|c: char| c.is_whitespace() || c == ',')
        .filter(|w| !w.is_empty())
        .map_while(|w| w.replace(['d', 'D'], "e").parse::<f64>().ok())
        .collect()
}

impl Potential {
    /// Reads the file. An empty file (the first iteration of a cycle, before there is a density matrix) is
    /// no potential.
    ///
    /// # Errors
    /// If the file is cut off, names an atom the structure does not have or an `l` above 3, or holds
    /// something else than an LDA+U potential.
    pub fn read(text: &str, atoms: usize) -> Result<Option<Self>> {
        let wrong = |what: &str| Error::Invalid(format!("the file of the orbital potential: {what}"));
        let mut lines = text.lines();
        let head = lines.next().map(numbers).unwrap_or_default();
        if head.len() < 4 {
            // the original goes on without a potential if it cannot read the first line
            return Ok(None);
        }
        #[allow(clippy::cast_possible_truncation)]
        let (mode, spin, count) = (head[0] as i64, head[1] as i32, head[2] as i64);
        if mode != 1 {
            return Err(wrong(&format!(
                "nmod = {mode}; only the LDA+U potential (1) is available, not orbital polarization or an external field"
            )));
        }
        let mut shells = Vec::new();
        for _ in 0..count {
            let line = lines.next().map(numbers).unwrap_or_default();
            if line.len() < 2 {
                return Err(wrong("it ends before an atom and the number of its shells"));
            }
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let (atom, count) = (line[0] as usize, line[1] as usize);
            if atom < 1 || atom > atoms {
                return Err(wrong(&format!(
                    "atom {atom} is not among the {atoms} atoms of the structure"
                )));
            }
            if count > 3 {
                return Err(wrong(&format!(
                    "atom {atom} has {count} shells, at most 3 are possible"
                )));
            }
            for _ in 0..count {
                let line = lines.next().map(numbers).unwrap_or_default();
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let l = match line.first() {
                    Some(l) if (0.0..=LOMAX as f64).contains(l) => *l as usize,
                    _ => {
                        return Err(wrong(&format!(
                            "atom {atom}: an angular momentum from 0 to {LOMAX} expected"
                        )))
                    }
                };
                let n = 2 * l + 1;
                let mut v = vec![vec![Complex64::default(); n]; n];
                for row in &mut v {
                    for entry in row.iter_mut() {
                        let pair = lines.next().map(numbers).unwrap_or_default();
                        if pair.len() < 2 {
                            return Err(wrong(&format!("it ends within the potential of atom {atom}, l = {l}")));
                        }
                        *entry = Complex64::new(pair[0], pair[1]);
                    }
                }
                shells.push(Shell { atom: atom - 1, l, v });
            }
        }
        Ok(Some(Self { spin, shells }))
    }

    /// The lines `lapw1` writes to `case.scf1` for it.
    pub fn record(&self) -> String {
        let spin = match self.spin {
            1 => " up  ",
            -1 => " down",
            _ => " para",
        };
        self.shells
            .iter()
            .map(|s| {
                format!(
                    " LDA+U potential       added for atom type{:3} L={:3} spin{spin}\n",
                    s.atom + 1,
                    s.l
                )
            })
            .collect()
    }

    /// Whether the basis can carry the potential: the original stops if the first shell of an atom has a
    /// local orbital made of the second energy derivative (`HDLO`).
    ///
    /// # Errors
    /// In that case.
    pub fn check(&self, basis: &Basis) -> Result<()> {
        let mut seen = Vec::new();
        for shell in &self.shells {
            if seen.contains(&shell.atom) {
                continue;
            }
            seen.push(shell.atom);
            if basis.atoms[shell.atom].local[shell.l]
                .iter()
                .any(|lo| lo.second_derivative)
            {
                return Err(Error::Invalid(format!(
                    "case.in1: atom {} has a local orbital of the second energy derivative (HDLO) for l = {}, which \
                     does not go with an orbital potential on that shell",
                    shell.atom + 1,
                    shell.l
                )));
            }
        }
        Ok(())
    }
}

/// `HORB`: adds the matrix elements of the orbital potential to the Hamiltonian. The real version keeps the
/// real part of every element, as the original does.
///
/// # Errors
/// If the basis does not belong to the geometry.
pub fn add_orbital<T: Element>(
    m: &mut Matrices<T>,
    geometry: &Geometry,
    basis: &Basis,
    waves: &Waves,
    potential: &Potential,
) -> Result<()> {
    let nv = waves.plane_waves;
    let n = nv + basis.local_orbitals;
    if m.size != n || waves.vectors.len() != n {
        return Err(Error::Invalid(
            "basis functions and atoms do not belong together".into(),
        ));
    }
    let pi = 4.0 * 1.0f64.atan();
    let first = first_atoms(geometry);
    let (xk, kzz, rk) = (&waves.vectors, &waves.indices, &waves.lengths);
    let zero = Complex64::default();
    for shell in &potential.shells {
        let (jneq, l) = (shell.atom, shell.l);
        let atom = &basis.atoms[jneq];
        let r = geometry.rmt[jneq];
        let mult = geometry.multiplicity[jneq];
        let size = 2 * l + 1;
        let ilo = |at: &super::atomic::AtomBasis, l: usize| if l <= LOMAX { at.local[l].len() } else { 0 };
        // LOHNS: where the local orbitals of this atom and l begin
        let before: usize = (0..jneq)
            .map(|a| {
                (0..=LOMAX)
                    .map(|l| ilo(&basis.atoms[a], l) * (2 * l + 1) * geometry.multiplicity[a])
                    .sum::<usize>()
            })
            .sum();
        let start = nv + before + (0..l).map(|k| ilo(atom, k) * (2 * k + 1) * mult).sum::<usize>();
        let block = size * mult;
        let locals = &atom.local[l];
        // 0: a plane wave or a local orbital of another shell; k + 1: local orbital k of this shell
        let mut kind = vec![0usize; n];
        for jlo in 0..locals.len() {
            kind[start + jlo * block..start + (jlo + 1) * block].fill(jlo + 1);
        }
        let (al, bl) = matching(atom, r, l, rk)?;
        let rhoatm = 4.0 * pi * geometry.inverse_volume.sqrt() * r * r;
        let cil = Complex64::new(0.0, 1.0).powu(u32::try_from(l).unwrap_or(0));
        let pei = atom.norm[l];
        let mut a = vec![vec![zero; n]; size];
        let mut b = vec![vec![zero; n]; size];
        let mut c = vec![vec![zero; n]; size];
        let mut yl = vec![zero; ((l + 1) * (l + 1)).max(4)];
        // T1, T2, T3 of the original with the overlaps of the column put in: what stands right of conj(A),
        // conj(B) and conj(C) of the row
        let mut right_a = vec![vec![zero; n]; size];
        let mut right_b = vec![vec![zero; n]; size];
        let mut t = [
            vec![vec![zero; n]; size],
            vec![vec![zero; n]; size],
            vec![vec![zero; n]; size],
        ];
        for jeq in 0..mult {
            let index = first[jneq] + jeq;
            let pos = geometry.positions[index];
            for i in 0..n {
                let local = kind[i];
                if i >= nv && local == 0 {
                    continue;
                }
                let arg =
                    (pos[0] * f64::from(kzz[i][0]) + pos[1] * f64::from(kzz[i][1]) + pos[2] * f64::from(kzz[i][2]))
                        * 2.0
                        * pi;
                let phase = Complex64::new(arg.cos(), arg.sin());
                let v = rotate(rotate(xk[i], &geometry.rotij[index]), &geometry.rotloc[jneq]);
                ylm(v, l, &mut yl);
                for m0 in 0..size {
                    let tmp = rhoatm * cil * phase * yl[l * l + m0].conj();
                    if local == 0 {
                        a[m0][i] = tmp * al[i][l];
                        b[m0][i] = tmp * bl[i][l];
                    } else {
                        let [alo, blo, clo] = locals[local - 1].coefficients;
                        a[m0][i] = alo * tmp;
                        b[m0][i] = blo * tmp;
                        c[m0][i] = clo * tmp;
                    }
                }
            }
            for j in 0..n {
                let local = kind[j];
                if j >= nv && local == 0 {
                    continue;
                }
                let (with_u, with_udot) = if local == 0 {
                    (0.0, 0.0)
                } else {
                    (locals[local - 1].with_u, locals[local - 1].with_udot)
                };
                for m0 in 0..size {
                    let (mut t1, mut t2, mut t3) = (zero, zero, zero);
                    for m1 in 0..size {
                        t1 += shell.v[m0][m1] * a[m1][j];
                        t2 += shell.v[m0][m1] * b[m1][j];
                        t3 += shell.v[m0][m1] * c[m1][j];
                    }
                    t[0][m0][j] = t1;
                    t[1][m0][j] = t2;
                    t[2][m0][j] = t3;
                    right_a[m0][j] = t1 + t3 * with_u;
                    right_b[m0][j] = t2 * pei + t3 * with_udot;
                }
            }
            let size_of_matrix = m.size;
            for j in 0..n {
                let column = kind[j];
                if j >= nv && column == 0 {
                    continue;
                }
                for i in j..n {
                    let row = kind[i];
                    if i >= nv && row == 0 {
                        continue;
                    }
                    let mut sum = zero;
                    for m0 in 0..size {
                        sum += a[m0][i].conj() * right_a[m0][j] + b[m0][i].conj() * right_b[m0][j];
                    }
                    if row > 0 {
                        let lo = &locals[row - 1];
                        // the product of two local parts: once plainly and once with their overlap
                        let both = if column > 0 {
                            1.0 + atom.local_overlap[l][column - 1][row - 1]
                        } else {
                            0.0
                        };
                        for m0 in 0..size {
                            sum += c[m0][i].conj()
                                * (t[0][m0][j] * lo.with_u + t[1][m0][j] * lo.with_udot + t[2][m0][j] * both);
                        }
                    }
                    m.hs[j * size_of_matrix + i] += T::parts(sum.re, sum.im);
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_file_of_the_potential_is_read_and_an_empty_one_is_none() {
        assert_eq!(Potential::read("", 2).expect("empty"), None);
        let mut text = String::from("   1  -1   1  0.000000E+00 nmod, nsp, natorb, muB*Bext (Ry), spin down\n");
        text.push_str(
            "           2           1  atom type, number of L\n   1 FLL   0.5000   0.0700 L, modus, U, J (Ry)\n",
        );
        for k in 0..9 {
            text.push_str(&format!(
                "    {:.13E}     {:.13E}\n",
                f64::from(k) * 0.1,
                -f64::from(k % 2) * 0.01
            ));
        }
        let p = Potential::read(&text, 2).expect("file").expect("potential");
        assert_eq!((p.spin, p.shells.len(), p.shells[0].atom, p.shells[0].l), (-1, 1, 1, 1));
        // the first index is the outer one
        assert_eq!(p.shells[0].v[0][1], Complex64::new(0.1, -0.01));
        assert_eq!(p.shells[0].v[2][0], Complex64::new(0.6, 0.0));
        assert_eq!(
            p.record(),
            " LDA+U potential       added for atom type  2 L=  1 spin down\n"
        );
        assert!(Potential::read(&text, 1).is_err());
        assert!(Potential::read(&text[..text.len() - 40], 2).is_err());
        assert!(Potential::read(&text.replacen("   1  -1", "   3  -1", 1), 2).is_err());
    }
}
