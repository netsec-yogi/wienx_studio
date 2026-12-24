//! Prints the atomic part of the `lapw1` basis at full precision, in the order of the dump that
//! `validation/compare_atpar.py` adds to the original, or with `--text` what the original prints to
//! `case.output1` and `case.scf1` in this part.
//!
//! Usage: `dump_atpar CASE [--text]` reads `CASE.struct`, `CASE.in1`, `CASE.vsp` and `CASE.vns`.

use wienx_core::radial_file::{read_nonspherical, read_spherical};
use wienx_electronic_structure::lapw::{atomic, input};
use wienx_potential::System;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: dump_atpar CASE [--text]");
        std::process::exit(2);
    }
    let read = |extension: &str| std::fs::read_to_string(format!("{}.{extension}", args[1]));
    let run = || -> Result<String, Box<dyn std::error::Error>> {
        let structure: wienx_crystal::Structure = read("struct")?.parse()?;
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
        if args.get(2).is_some_and(|a| a == "--text") {
            return Ok(format!("{}=== scf1\n{}", basis.output, basis.scf));
        }
        Ok(atomic::dump(&basis))
    };
    match run() {
        Ok(out) => print!("{out}"),
        Err(e) => {
            eprintln!("dump_atpar: {e}");
            std::process::exit(1);
        }
    }
}
