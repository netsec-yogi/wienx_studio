//! Prints every number of the Coulomb potential at full precision, in the order of the dump that
//! `validation/compare_coulomb.py` adds to the original `lapw0`.
//!
//! Usage: `dump_coulomb CASE` reads `CASE.struct`, `CASE.clmsum`, `CASE.in0` and `CASE.inm`.

use std::fmt::Write as _;
use wienx_potential::{coulomb, density, files, System};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 2 {
        eprintln!("usage: dump_coulomb CASE");
        std::process::exit(2);
    }
    let read = |extension: &str| std::fs::read_to_string(format!("{}.{extension}", args[1]));
    let run = || -> Result<String, Box<dyn std::error::Error>> {
        let structure: wienx_crystal::Structure = read("struct")?.parse()?;
        let system = System::new(&structure)?;
        let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
        let rho = density::read(&read("clmsum")?, &points)?;
        let settings = files::settings(&read("in0")?, &read("inm")?)?;
        let c = coulomb(&system, &rho, settings)?;
        let mut out = String::new();
        for (i, (surface, sphere)) in c.surface.iter().zip(&c.spheres).enumerate() {
            writeln!(out, "CVOUT {} {} {}", i + 1, surface.len(), system.atoms[i].points)?;
            for z in surface {
                writeln!(out, "{:e} {:e}", z.re, z.im)?;
            }
            for (lm, column) in rho.lm[i].iter().zip(sphere) {
                writeln!(out, "V {} {} {}", i + 1, lm.0, lm.1)?;
                for v in column {
                    writeln!(out, "{v:e}")?;
                }
            }
        }
        for (i, (qq, qqnew)) in c.sphere_moments.iter().zip(&c.moments).enumerate() {
            for (tag, list) in [("QQ", qq), ("QQNEW", qqnew)] {
                writeln!(out, "{tag} {} {}", i + 1, list.len())?;
                for ((l, m), z) in list {
                    writeln!(out, "{l} {m} {:e} {:e}", z.re, z.im)?;
                }
            }
        }
        writeln!(out, "POTK {}", c.waves.len())?;
        for z in &c.waves {
            writeln!(out, "{:e} {:e}", z.re, z.im)?;
        }
        Ok(out)
    };
    match run() {
        Ok(out) => print!("{out}"),
        Err(e) => {
            eprintln!("dump_coulomb: {e}");
            std::process::exit(1);
        }
    }
}
