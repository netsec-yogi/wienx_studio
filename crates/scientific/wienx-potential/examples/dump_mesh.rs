//! Prints the star coefficients of exchange and correlation between the spheres at full precision,
//! in the order of the dump that `validation/compare_mesh.py` adds to the original `lapw0`.
//!
//! Usage: `dump_mesh CASE` reads `CASE.struct`, `CASE.clmsum` and `CASE.in0`.

use std::fmt::Write as _;
use wienx_potential::{density, files, mesh, System};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 2 {
        eprintln!("usage: dump_mesh CASE");
        std::process::exit(2);
    }
    let read = |extension: &str| std::fs::read_to_string(format!("{}.{extension}", args[1]));
    let run = || -> Result<String, Box<dyn std::error::Error>> {
        let structure: wienx_crystal::Structure = read("struct")?.parse()?;
        let system = System::new(&structure)?;
        let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
        let rho = density::read(&read("clmsum")?, &points)?;
        let in0 = read("in0")?;
        let x = mesh::interstitial(&system, &rho, files::read_functional(&in0)?, files::read_mesh(&in0))?;
        let mut out = String::new();
        writeln!(
            out,
            "VKXC {} {} {} {}",
            x.potential.len(),
            x.size[0],
            x.size[1],
            x.size[2]
        )?;
        for (v, e) in x.potential.iter().zip(&x.energy) {
            writeln!(out, "{:e} {:e} {:e} {:e}", v.re, v.im, e.re, e.im)?;
        }
        eprintln!(
            "stencil of {} points, {} low-density points",
            x.stencil, x.low_density_points
        );
        Ok(out)
    };
    match run() {
        Ok(out) => print!("{out}"),
        Err(e) => {
            eprintln!("dump_mesh: {e}");
            std::process::exit(1);
        }
    }
}
