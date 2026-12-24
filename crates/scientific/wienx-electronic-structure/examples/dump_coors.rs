//! Prints the lattice data and the basis functions of every k-point at full precision, in the order of the dump
//! that `validation/compare_coors.py` adds to the original `lapw1`.
//!
//! Usage: `dump_coors CASE` reads `CASE.struct`, `CASE.in1`, `CASE.vsp`, `CASE.vns` and `CASE.klist`.

use std::fmt::Write as _;
use wienx_core::radial_file::{read_nonspherical, read_spherical};
use wienx_electronic_structure::lapw::lattice::{Geometry, M3};
use wienx_electronic_structure::lapw::{atomic, input, waves};
use wienx_potential::System;

fn matrix(out: &mut String, m: &M3) {
    for row in m {
        let _ = writeln!(out, "{:e} {:e} {:e}", row[0], row[1], row[2]);
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 2 {
        eprintln!("usage: dump_coors CASE");
        std::process::exit(2);
    }
    let read = |extension: &str| std::fs::read_to_string(format!("{}.{extension}", args[1]));
    let run = || -> Result<String, Box<dyn std::error::Error>> {
        let structure: wienx_crystal::Structure = read("struct")?.parse()?;
        let geometry = Geometry::new(&structure)?;
        geometry.check_spheres()?;
        let system = System::new(&structure)?;
        let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
        let given = input::read(&read("in1")?, points.len())?;
        let (_, vsp) = read_spherical(&read("vsp")?, &points)?;
        let vns = read_nonspherical(&read("vns").unwrap_or_default(), &points)?;
        let basis = atomic::atomic(
            &system,
            &given,
            !structure.mode.starts_with("NREL"),
            &vsp,
            vns.as_deref(),
        )?;
        let rnn = geometry.rmt.iter().copied().fold(f64::INFINITY, f64::min);
        let rkm = given.rkmax / rnn;
        let mut out = String::new();
        writeln!(out, "LATTICE {}", u8::from(geometry.ortho))?;
        matrix(&mut out, &geometry.br2);
        writeln!(
            out,
            "{:e} {:e} {:e} {:e}",
            geometry.pia[0], geometry.pia[1], geometry.pia[2], geometry.inverse_volume
        )?;
        for (r, t) in geometry.rotij.iter().zip(&geometry.tauij) {
            writeln!(out, "ROTIJ")?;
            matrix(&mut out, r);
            writeln!(out, "{:e} {:e} {:e}", t[0], t[1], t[2])?;
        }
        for r in &geometry.rotloc {
            writeln!(out, "ROTLOC")?;
            matrix(&mut out, r);
        }
        let mut carry = waves::Carry::default();
        for point in input::read_klist(&read("klist")?)? {
            let w = waves::waves(&geometry, &basis, rkm, point.k, false, &mut carry)?;
            writeln!(out, "K {} {} {:e}", w.plane_waves, basis.local_orbitals, w.rkmt)?;
            for (i, v) in w.indices.iter().zip(&w.vectors) {
                writeln!(out, "{} {} {} {:e} {:e} {:e}", i[0], i[1], i[2], v[0], v[1], v[2])?;
            }
            for r in &w.lengths {
                writeln!(out, "{r:e}")?;
            }
        }
        Ok(out)
    };
    match run() {
        Ok(out) => print!("{out}"),
        Err(e) => {
            eprintln!("dump_coors: {e}");
            std::process::exit(1);
        }
    }
}
