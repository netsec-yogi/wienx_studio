//! Prints exchange and correlation in the spheres at full precision, in the order of the dump that
//! `validation/compare_xc.py` adds to the original `lapw0`.
//!
//! Usage: `dump_xc CASE` reads `CASE.struct`, `CASE.clmsum` and `CASE.in0`.

use std::fmt::Write as _;
use wienx_potential::{density, files, xc, System};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 2 {
        eprintln!("usage: dump_xc CASE");
        std::process::exit(2);
    }
    let read = |extension: &str| std::fs::read_to_string(format!("{}.{extension}", args[1]));
    let run = || -> Result<String, Box<dyn std::error::Error>> {
        let structure: wienx_crystal::Structure = read("struct")?.parse()?;
        let system = System::new(&structure)?;
        let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
        let rho = density::read(&read("clmsum")?, &points)?;
        let in0 = read("in0")?;
        let x = xc::spheres(&system, &rho, files::read_functional(&in0)?, files::read_luse(&in0)?)?;
        let mut out = String::new();
        for i in 0..system.atoms.len() {
            writeln!(out, "XC {} {} {}", i + 1, rho.lm[i].len(), x.directions[i])?;
            for (k, lm) in rho.lm[i].iter().enumerate() {
                writeln!(out, "VXC {} {}", lm.0, lm.1)?;
                for (v, e) in x.potential[i][k].iter().zip(&x.energy[i][k]) {
                    writeln!(out, "{v:e} {e:e}")?;
                }
            }
            writeln!(out, "SIGMA {:e} {:e}", x.sigma[i], x.sigma[i])?;
        }
        Ok(out)
    };
    match run() {
        Ok(out) => print!("{out}"),
        Err(e) => {
            eprintln!("dump_xc: {e}");
            std::process::exit(1);
        }
    }
}
