//! What the Coulomb part of `lapw0` takes from `case.in0` and `case.inm` (`inputpars.F`), and the
//! files it writes: `case.vsp` and `case.vns`, and with the option `R2V` also `case.vcoul`, `case.r2v`
//! and `case.vtotal`.

use crate::coulomb::{Coulomb, Settings};
use crate::density::Density;
use crate::mesh::{MeshRequest, MeshXc};
use crate::system::System;
use crate::xc::SphereXc;
use wienx_core::fortran::{int_or_stars, scientific};
use wienx_core::radial_file::format_values;
use wienx_core::{Error, Result};
use wienx_density_functional::Functional;
use wienx_math::Complex64;

/// The 80 columns Fortran reads a line into.
fn padded(line: &str) -> Vec<u8> {
    let mut bytes: Vec<u8> = line.bytes().take(80).collect();
    bytes.resize(85, b' ');
    bytes
}

/// First number of a list-directed read from `text`.
fn first_number(text: &str) -> Option<f64> {
    let token = text.split([' ', ',', '\t']).find(|t| !t.is_empty())?;
    wienx_core::fortran::read_real(token)
}

/// `NCON` as `lapw0` takes it from `case.in0`: the number after the word on the line with the FFT
/// mesh (or on the second line if that does not announce one), limited to 3…19; 9 if absent.
///
/// # Errors
/// For the options `EECE` and `HYBR`, whose Coulomb potential is a different calculation.
pub fn read_ncon(in0: &str) -> Result<i32> {
    let mut lines = in0.lines();
    lines.next();
    let second = lines.next().unwrap_or("");
    let line = padded(second);
    let mut ifft = false;
    for i in 0..75 {
        match &line[i..i + 5] {
            b" EECE" | b" HYBR" => {
                return Err(Error::Invalid(format!(
                    "the option{} of case.in0 is not supported",
                    String::from_utf8_lossy(&line[i..i + 5])
                )))
            }
            b" IFFT" => ifft = true,
            _ => {}
        }
        if (line[i] == b' ' || line[i] == b'-') && line[i + 1].is_ascii_digit() {
            break;
        }
        if matches!(line[i], b'(' | b'!' | b'#') {
            break;
        }
    }
    let line = if ifft { lines.next().map_or(line, padded) } else { line };
    let mut ncon = 9;
    for i in 0..75 {
        if &line[i..i + 4] == b"NCON" {
            let field = String::from_utf8_lossy(&line[i + 4..(i + 14).min(80)]).into_owned();
            if let Some(v) = first_number(&field).filter(|v| v.fract() == 0.0 && v.abs() < 1e9) {
                ncon = (v as i32).clamp(3, 19);
            }
            break;
        }
        if line[i] == b'#' {
            break;
        }
    }
    Ok(ncon)
}

/// The functional named on the first line of `case.in0`, by its number or as `XC_PBE`, `XC_LDA`, ….
///
/// # Errors
/// If the line names no functional, one that is not known here, switches for the separate parts
/// (`EX_…`, `VX_…`, `EC_…`, `VC_…`) or parameters after the functional.
pub fn read_functional(in0: &str) -> Result<Functional> {
    let first = in0.lines().next().unwrap_or("");
    let rest: String = first.chars().skip(4).take(80).collect();
    let mut found = None;
    for token in rest.split([' ', ',', '\t']).filter(|t| !t.is_empty()) {
        if token.starts_with(['(', '!', '#']) {
            break;
        }
        let parameter = token.parse::<f64>().is_ok();
        match found {
            None if token.parse::<i64>().is_ok() => found = Some(token.parse()?),
            None if token.starts_with("XC_") => found = Some(token[3..].parse()?),
            Some(_)
                if !parameter
                    && !token
                        .get(..3)
                        .is_some_and(|t| matches!(t, "EX_" | "EC_" | "VX_" | "VC_" | "XC_")) =>
            {
                break
            }
            _ => {
                return Err(Error::Invalid(format!(
                    "case.in0: '{token}' on the first line is not supported (only a functional by number or XC_ name)"
                )))
            }
        }
    }
    found.ok_or_else(|| Error::Invalid("case.in0 names no functional on its first line".into()))
}

/// Order of the angular rule for exchange and correlation in the spheres (`LUSE`): the first number
/// on the second line of `case.in0`, 13 if there is none before a bracket or comment sign.
///
/// # Errors
/// If that number is not an integer.
pub fn read_luse(in0: &str) -> Result<i32> {
    let line = padded(in0.lines().nth(1).unwrap_or(""));
    for i in 0..75 {
        let from = match line[i] {
            b' ' if line[i + 1].is_ascii_digit() => i + 1,
            b'-' if line[i + 1].is_ascii_digit() => i,
            b'(' | b'!' | b'#' => break,
            _ => continue,
        };
        let text = String::from_utf8_lossy(&line[from..80]).into_owned();
        let token = text.split([' ', ',', '\t']).find(|t| !t.is_empty()).unwrap_or("");
        return token.parse().map_err(|_| {
            Error::Invalid(format!(
                "case.in0: cannot read the order of the angular rule from '{token}'"
            ))
        });
    }
    Ok(13)
}

/// The FFT mesh that `case.in0` asks for: if its second line has the word `IFFT` (before any
/// number, bracket or comment sign), the third line gives three sizes and a factor. A line that
/// cannot be read that way counts as no request, as in the original.
pub fn read_mesh(in0: &str) -> MeshRequest {
    let mut lines = in0.lines();
    lines.next();
    let line = padded(lines.next().unwrap_or(""));
    let mut ifft = false;
    for i in 0..75 {
        if &line[i..i + 5] == b" IFFT" {
            ifft = true;
        }
        if (line[i] == b' ' || line[i] == b'-') && line[i + 1].is_ascii_digit() {
            break;
        }
        if matches!(line[i], b'(' | b'!' | b'#') {
            break;
        }
    }
    let third: String = lines.next().unwrap_or("").chars().take(80).collect();
    let tokens: Vec<&str> = third.split([' ', ',', '\t']).filter(|t| !t.is_empty()).collect();
    let sizes: Vec<i32> = tokens.iter().take(3).map_while(|t| t.parse().ok()).collect();
    let factor = tokens.get(3).and_then(|t| wienx_core::fortran::read_real(t));
    match (ifft, sizes.len(), factor) {
        (true, 3, Some(factor)) => MeshRequest {
            sizes: [sizes[0], sizes[1], sizes[2]],
            factor,
        },
        _ => MeshRequest::default(),
    }
}

/// The charge of the cell compensated by a uniform background: the number after the mixing scheme
/// on the first line of `case.inm`; zero if there is none.
pub fn read_background(inm: &str) -> f64 {
    let first = inm.lines().next().unwrap_or("");
    let field: String = first.chars().skip(5).take(75).collect();
    first_number(&field).unwrap_or(0.0)
}

/// Settings from the two input files.
///
/// # Errors
/// As [`read_ncon`].
pub fn settings(in0: &str, inm: &str) -> Result<Settings> {
    Ok(Settings {
        ncon: read_ncon(in0)?,
        background: read_background(inm),
    })
}

/// What `case.in0` asks for beyond the functional, the angular rule and the mesh.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Mode {
    /// The first four characters: `TOT`, `KXC`, `POT`, `MULT`, `COUL`, `EXCH`, `STR`.
    pub switch: String,
    /// The second line has ` HYBR` or ` EECE` (before any number, bracket or comment sign).
    pub exact_exchange: bool,
    /// The line after the mesh starts a block of staggered fields.
    pub staggered_field: bool,
    /// The line after the mesh switches on an electric field (its first number is not zero).
    pub electric_field: bool,
}

/// The switches of `case.in0` that select another calculation than the plain potential.
pub fn read_mode(in0: &str) -> Mode {
    let mut lines = in0.lines();
    let switch: String = lines.next().unwrap_or("").chars().take(4).collect();
    let line = padded(lines.next().unwrap_or(""));
    let (mut exact_exchange, mut ifft) = (false, false);
    for i in 0..75 {
        if &line[i..i + 5] == b" HYBR" || &line[i..i + 5] == b" EECE" {
            exact_exchange = true;
        }
        if &line[i..i + 5] == b" IFFT" {
            ifft = true;
        }
        if (line[i] == b' ' || line[i] == b'-') && line[i + 1].is_ascii_digit() {
            break;
        }
        if matches!(line[i], b'(' | b'!' | b'#') {
            break;
        }
    }
    if ifft {
        lines.next();
    }
    let next = lines.next().unwrap_or("");
    let staggered_field = next.starts_with("STAGFIELD");
    let first = next.split([' ', ',', '\t']).find(|t| !t.is_empty());
    let electric_field = !staggered_field && first.and_then(|t| t.parse::<i32>().ok()).is_some_and(|i| i != 0);
    Mode {
        switch: switch.trim_end().to_string(),
        exact_exchange,
        staggered_field,
        electric_field,
    }
}

/// One lattice harmonic of a sphere as it is printed: `(L, M)` and the values.
type Harmonic = ((i32, i32), Vec<f64>);

/// The plane-wave list of a potential file: its title, the vectors and the coefficients.
type Waves<'a> = (&'a str, &'a [[i32; 3]], &'a [Complex64]);

/// A potential in the layout of the density files: the lattice harmonics in the spheres, then,
/// if there are any, the plane-wave coefficients under the title `between`.
fn potential_file(
    head: &str,
    system: &System,
    spheres: impl Fn(usize) -> Vec<Harmonic>,
    waves: Option<Waves>,
) -> String {
    let mut s = String::from(head);
    for i in 0..system.atoms.len() {
        let harmonics = spheres(i);
        s.push_str(&format!(
            "   ATOMNUMBER ={}\n   NUMBER OF LM{}\n\n\n",
            int_or_stars(i as i64 + 1, 3),
            int_or_stars(harmonics.len() as i64, 3)
        ));
        for ((l, m), values) in &harmonics {
            s.push_str(&format!(
                "   VLM(R) FOR L{}   M={}\n\n",
                int_or_stars(i64::from(*l), 3),
                int_or_stars(i64::from(*m), 2)
            ));
            s.push_str(&format_values(values));
            s.push_str("\n\n");
        }
        s.push_str("\n\n\n\n");
    }
    if let Some((between, vectors, waves)) = waves {
        s.push_str(&format!(
            "     {between} IN INTERSTITIAL\n\n         {} NUMBER OF PW\n",
            int_or_stars(waves.len() as i64, 10)
        ));
        for (k, z) in vectors.iter().zip(waves) {
            s.push_str("   ");
            for component in k {
                s.push_str(&int_or_stars(i64::from(*component), 5));
            }
            let imaginary = if system.inversion { 0.0 } else { z.im };
            s.push_str(&scientific(z.re, 19, 12));
            s.push_str(&scientific(imaginary, 19, 12));
            s.push('\n');
        }
    }
    s
}

/// The harmonics of atom `i` with each value of `values` times `r²`.
fn times_r2(system: &System, density: &Density, i: usize, values: &[Vec<f64>]) -> Vec<Harmonic> {
    let r = system.atoms[i].mesh();
    density.lm[i]
        .iter()
        .zip(values)
        .map(|(lm, v)| (*lm, v.iter().zip(&r).map(|(v, r)| v * r * r).collect()))
        .collect()
}

/// Sum of the Coulomb and the exchange-correlation potential in the sphere of atom `i` (`VTOT`).
fn total(coulomb: &Coulomb, spheres: &SphereXc, i: usize) -> Vec<Vec<f64>> {
    coulomb.spheres[i]
        .iter()
        .zip(&spheres.potential[i])
        .map(|(c, x)| c.iter().zip(x).map(|(c, x)| c + x).collect())
        .collect()
}

/// `case.vcoul`: the Coulomb potential times `r²` in the spheres and its plane-wave coefficients,
/// in the layout of the density files.
pub fn vcoul(system: &System, density: &Density, potential: &Coulomb) -> String {
    potential_file(
        "     COULOMB POTENTIAL\n     NORM OF VC(L,M)=VC(L,M)*r**2\n\n",
        system,
        |i| times_r2(system, density, i, &potential.spheres[i]),
        Some(("COULOMB POTENTIAL", &density.vectors, &potential.waves)),
    )
}

/// `case.r2v`: the exchange-correlation potential times `r²` in the spheres and its plane-wave
/// coefficients (not multiplied by the step function). `iteration` is the number in the head
/// of the density file plus one.
pub fn r2v(system: &System, density: &Density, iteration: i32, spheres: &SphereXc, mesh: &MeshXc) -> String {
    potential_file(
        &format!(
            "                exchange correlation potential BY{}. ITERATION (NORM: CLM=CLM*R*R)\n\n\n",
            int_or_stars(i64::from(iteration), 3)
        ),
        system,
        |i| times_r2(system, density, i, &spheres.potential[i]),
        Some(("EXCHANGE-CORRELATION POTENTIAL", &density.vectors, &mesh.potential)),
    )
}

/// `case.vtotal`: the sum of the Coulomb and the exchange-correlation potential, as [`r2v`].
pub fn vtotal(system: &System, density: &Density, coulomb: &Coulomb, spheres: &SphereXc, mesh: &MeshXc) -> String {
    let waves: Vec<Complex64> = coulomb.waves.iter().zip(&mesh.potential).map(|(c, x)| c + x).collect();
    potential_file(
        "     TOTAL POTENTIAL\n     NORM OF VC(L,M)=VC(L,M)*r**2\n\n",
        system,
        |i| times_r2(system, density, i, &total(coulomb, spheres, i)),
        Some(("TOTAL POTENTIAL", &density.vectors, &waves)),
    )
}

/// `case.vsp`: the spherical part of the total potential in each sphere, as `r V(r)` (the `L = 0`
/// harmonic times `r/√4π`), which is what `lapw1` and `lcore` integrate the radial equations with.
pub fn vsp(system: &System, iteration: i32, coulomb: &Coulomb, spheres: &SphereXc) -> String {
    let sqfp = (4.0 * std::f64::consts::PI).sqrt();
    potential_file(
        &format!(
            "     TOTAL SPHERICAL POTENTIAL IN MT SPHERES     {}.ITERATION\n     NORM:  V*R\n\n",
            int_or_stars(i64::from(iteration), 3)
        ),
        system,
        |i| {
            let r = system.atoms[i].mesh();
            let v = total(coulomb, spheres, i).swap_remove(0);
            vec![((0, 0), v.iter().zip(&r).map(|(v, r)| v * r / sqfp).collect())]
        },
        None,
    )
}

/// `case.vns`: the other harmonics of the total potential in the spheres, and the plane-wave
/// coefficients of the total potential multiplied by the step function (`stepped`, the result of
/// [`crate::step::times_step`] for the sum of the two potentials).
pub fn vns(system: &System, density: &Density, coulomb: &Coulomb, spheres: &SphereXc, stepped: &[Complex64]) -> String {
    let tmp = 1.0 / system.lattice.volume;
    let waves: Vec<Complex64> = stepped
        .iter()
        .map(|c| Complex64::new(c.re * tmp, -(c.im * tmp)))
        .collect();
    potential_file(
        "     TOTAL NONSPHERICAL POTENTIAL OF MT-SPHERES\n     NORM  OF VLM(R) = VLM(R)\n\n",
        system,
        |i| {
            density.lm[i]
                .iter()
                .copied()
                .zip(total(coulomb, spheres, i))
                .skip(1)
                .collect()
        },
        Some(("TOTAL POTENTIAL", &density.vectors, &waves)),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn functional_and_angular_rule() {
        let pbe = "TOT  XC_PBE     (XC_LDA,XC_PBESOL,XC_WC,XC_MBJ,XC_SCAN)\nNR2V      IFFT      (R2V)\n";
        assert_eq!(read_functional(pbe).unwrap(), Functional::Pbe);
        assert_eq!(read_luse(pbe).unwrap(), 13);
        assert_eq!(
            read_functional("TOT    5   (5...CA-LDA, 13...PBE-GGA)\n").unwrap(),
            Functional::Lda
        );
        assert_eq!(read_functional("KXC  XC_PBESOL\n").unwrap(), Functional::PbeSol);
        assert!(read_functional("TOT  EX_PBE EC_PBE VX_PBE VC_PBE\n").is_err());
        assert!(read_functional("TOT  XC_PBE 0.5\n").is_err());
        assert!(read_functional("TOT  XC_SCAN\n").is_err());
        assert!(read_functional("TOT  (no functional)\n").is_err());
        assert_eq!(read_luse("TOT XC_PBE\nNR2V IFFT 20 (R2V)\n").unwrap(), 20);
        let mesh = |text: &str| read_mesh(text);
        let asked = MeshRequest {
            sizes: [54, 60, -1],
            factor: 2.0,
        };
        assert_eq!(
            mesh("TOT XC_PBE\nNR2V IFFT (R2V)\n 54 60 -1 2.00 1 NCON 9 # comment\n"),
            asked
        );
        assert_eq!(mesh("TOT XC_PBE\nNR2V IFFT (R2V)\n 54 60 -1 2.00\n"), asked);
        assert_eq!(
            mesh("TOT XC_PBE\nNR2V (IFFT)\n 54 60 -1 2.00\n"),
            MeshRequest::default()
        );
        assert_eq!(mesh("TOT XC_PBE\nNR2V IFFT\n 54 60 2.00\n"), MeshRequest::default());
        assert_eq!(mesh("TOT XC_PBE\nNR2V IFFT\n"), MeshRequest::default());
        assert_eq!(read_luse("TOT XC_PBE\nNR2V IFFT -9\n").unwrap(), -9);
        assert_eq!(read_luse("TOT XC_PBE\nNR2V (R2V) 20\n").unwrap(), 13);
        assert!(read_luse("TOT XC_PBE\nNR2V IFFT 1x\n").is_err());
    }

    #[test]
    fn ncon_and_background() {
        let in0 = "TOT  XC_PBE\nNR2V      IFFT      (R2V)\n   54   54   54    2.00  1 NCON 7  # min\n";
        assert_eq!(read_ncon(in0).unwrap(), 7);
        assert_eq!(read_ncon("TOT XC_PBE\nNR2V IFFT (R2V)\n 30 30 30 2.0 1\n").unwrap(), 9);
        assert_eq!(
            read_ncon("TOT XC_PBE\nNR2V IFFT\n 30 30 30 2.0 1 NCON 25\n").unwrap(),
            19
        );
        assert_eq!(
            read_ncon("TOT XC_PBE\nNR2V IFFT\n 30 30 30 2.0 1 # NCON 5\n").unwrap(),
            9
        );
        // A number before IFFT ends the scan of the second line: no third line is read.
        assert_eq!(
            read_ncon("TOT XC_PBE\nNR2V 13 IFFT\n 30 30 30 2.0 1 NCON 5\n").unwrap(),
            9
        );
        assert!(read_ncon("TOT XC_PBE\nNR2V EECE IFFT\n").is_err());
        assert_eq!(read_background("MSR1  -1.0   YES  (BROYD/PRATT, BG charge)\n"), -1.0);
        assert_eq!(read_background("MSR1   0.0   YES\n"), 0.0);
        assert_eq!(read_background("MSR1\n"), 0.0);
    }

    #[test]
    fn switches_that_select_another_calculation() {
        let plain = read_mode("TOT  XC_PBE\nNR2V      IFFT      (R2V)\n  30 30 30 2.00 1\n");
        assert_eq!(plain.switch, "TOT");
        assert!(!plain.exact_exchange && !plain.staggered_field && !plain.electric_field);
        assert!(read_mode("KXC  13\nNR2V EECE IFFT\n0 0 0 2.0\n").exact_exchange);
        // the word after a number or a bracket is not read
        assert!(!read_mode("TOT  13\nNR2V 14 HYBR\n").exact_exchange);
        assert!(read_mode("TOT  13\nNR2V IFFT\n0 0 0 2.0\n10 0.1 1.0\n").electric_field);
        assert!(!read_mode("TOT  13\nNR2V IFFT\n0 0 0 2.0\n0 0.1 1.0\n").electric_field);
        assert!(read_mode("TOT  13\nNR2V\n10 0.1\n").electric_field);
        assert!(read_mode("TOT  13\nNR2V IFFT\n0 0 0 2.0\nSTAGFIELD\n1\n1 0.1\n").staggered_field);
        assert_eq!(read_mode("MULT 13\n").switch, "MULT");
    }
}
