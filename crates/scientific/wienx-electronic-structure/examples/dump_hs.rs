//! Writes the overlap and Hamiltonian matrices of every k-point as the original `lapw1` does when unit 12 is in
//! its def file: Fortran sequential records with the size, the columns of the overlap down to the diagonal, and the
//! columns of the Hamiltonian from the diagonal on.
//!
//! Usage: `dump_hs CASE OUTPUT [complex] [nohns]` reads `CASE.struct`, `CASE.in1`, `CASE.vsp`, `CASE.vns` and
//! `CASE.klist`. Without `complex` the real version is used if the structure has inversion symmetry.

use num_complex::Complex64;
use std::io::Write as _;
use wienx_core::radial_file::{read_nonspherical, read_spherical};
use wienx_electronic_structure::lapw::element::Element;
use wienx_electronic_structure::lapw::hamiltonian::{add_nonspherical, spherical, Matrices};
use wienx_electronic_structure::lapw::lattice::Geometry;
use wienx_electronic_structure::lapw::warp::{read_coefficients, Warp};
use wienx_electronic_structure::lapw::{atomic, input, waves};
use wienx_potential::System;

fn record(out: &mut Vec<u8>, payload: &[u8]) {
    let n = (payload.len() as u32).to_le_bytes();
    out.extend_from_slice(&n);
    out.extend_from_slice(payload);
    out.extend_from_slice(&n);
}

fn number<T: Element>(bytes: &mut Vec<u8>, x: T) {
    bytes.extend_from_slice(&x.re().to_le_bytes());
    if T::COMPLEX {
        bytes.extend_from_slice(&x.im().to_le_bytes());
    }
}

fn write<T: Element>(out: &mut Vec<u8>, m: &Matrices<T>) {
    let n = m.size;
    record(out, &(n as u32).to_le_bytes());
    for i in 0..n {
        let mut bytes = Vec::new();
        for j in 0..=i {
            number(&mut bytes, m.s(j, i));
        }
        record(out, &bytes);
    }
    for i in 0..n {
        let mut bytes = Vec::new();
        for j in i..n {
            number(&mut bytes, m.h(j, i));
        }
        record(out, &bytes);
    }
}

fn run<T: Element>(case: &str, nohns: bool) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let read = |extension: &str| std::fs::read_to_string(format!("{case}.{extension}"));
    let structure: wienx_crystal::Structure = read("struct")?.parse()?;
    let geometry = Geometry::new(&structure)?;
    geometry.check_spheres()?;
    let system = System::new(&structure)?;
    let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
    let given = input::read(&read("in1")?, points.len())?;
    let (_, vsp) = read_spherical(&read("vsp")?, &points)?;
    let vns_text = read("vns").unwrap_or_default();
    let vns = read_nonspherical(&vns_text, &points)?;
    let mut basis = atomic::atomic(
        &system,
        &given,
        !structure.mode.starts_with("NREL"),
        &vsp,
        vns.as_deref(),
    )?;
    basis.round_apw_energies();
    let warp = Warp::<T>::new(&structure, &read_coefficients(&vns_text)?);
    let rnn = geometry.rmt.iter().copied().fold(f64::INFINITY, f64::min);
    let rkm = given.rkmax / rnn;
    let mut carry = waves::Carry::default();
    let mut out = Vec::new();
    for point in input::read_klist(&read("klist")?)? {
        let w = waves::waves(&geometry, &basis, rkm, point.k, T::COMPLEX, &mut carry)?;
        let mut m = spherical(&geometry, &basis, &w, &warp)?;
        if !nohns {
            add_nonspherical(&mut m, &geometry, &basis, &w)?;
        }
        write(&mut out, &m);
    }
    Ok(out)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        eprintln!("usage: dump_hs CASE OUTPUT [complex] [nohns]");
        std::process::exit(2);
    }
    let has = |word: &str| args[3..].iter().any(|a| a == word);
    let complex = has("complex") || {
        let inversion = std::fs::read_to_string(format!("{}.struct", args[1]))
            .ok()
            .and_then(|t| t.parse::<wienx_crystal::Structure>().ok())
            .is_some_and(|s| s.has_inversion());
        !inversion
    };
    let result = if complex {
        run::<Complex64>(&args[1], has("nohns"))
    } else {
        run::<f64>(&args[1], has("nohns"))
    };
    match result.and_then(|bytes| Ok(std::fs::File::create(&args[2])?.write_all(&bytes)?)) {
        Ok(()) => {}
        Err(e) => {
            eprintln!("dump_hs: {e}");
            std::process::exit(1);
        }
    }
}
