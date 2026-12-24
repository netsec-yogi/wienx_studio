//! What the Coulomb part of `lapw0` takes from `case.in0` and `case.inm` (`inputpars.F`), and the
//! file `case.vcoul` that it writes with the option `R2V`.

use crate::coulomb::{Coulomb, Settings};
use crate::density::Density;
use crate::system::System;
use wienx_core::fortran::{int_or_stars, scientific};
use wienx_core::radial_file::format_values;
use wienx_core::{Error, Result};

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

/// `case.vcoul`: the Coulomb potential times `r²` in the spheres and its plane-wave coefficients,
/// in the layout of the density files.
pub fn vcoul(system: &System, density: &Density, potential: &Coulomb) -> String {
    let mut s = String::from("     COULOMB POTENTIAL\n     NORM OF VC(L,M)=VC(L,M)*r**2\n\n");
    for (i, (atom, sphere)) in system.atoms.iter().zip(&potential.spheres).enumerate() {
        let r = atom.mesh();
        s.push_str(&format!(
            "   ATOMNUMBER ={}\n   NUMBER OF LM{}\n\n\n",
            int_or_stars(i as i64 + 1, 3),
            int_or_stars(sphere.len() as i64, 3)
        ));
        for (&(l, m), v) in density.lm[i].iter().zip(sphere) {
            s.push_str(&format!(
                "   VLM(R) FOR L{}   M={}\n\n",
                int_or_stars(i64::from(l), 3),
                int_or_stars(i64::from(m), 2)
            ));
            let scaled: Vec<f64> = v.iter().zip(&r).map(|(v, r)| v * r * r).collect();
            s.push_str(&format_values(&scaled));
            s.push_str("\n\n");
        }
        s.push_str("\n\n\n\n");
    }
    s.push_str(&format!(
        "     COULOMB POTENTIAL IN INTERSTITIAL\n\n         {} NUMBER OF PW\n",
        int_or_stars(potential.waves.len() as i64, 10)
    ));
    for (k, z) in density.vectors.iter().zip(&potential.waves) {
        s.push_str("   ");
        for component in k {
            s.push_str(&int_or_stars(i64::from(*component), 5));
        }
        let imaginary = if system.inversion { 0.0 } else { z.im };
        s.push_str(&scientific(z.re, 19, 12));
        s.push_str(&scientific(imaginary, 19, 12));
        s.push('\n');
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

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
}
