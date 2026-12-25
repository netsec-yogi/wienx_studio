//! Prints the energy integrals of `lapw0` at full precision, in the order of the dump that
//! `validation/compare_energy.py` adds to the original: `EKVOL1`, `EKININT`, `EXCINT`, `ETOTAL`
//! (`:DEN`), `EKIN`, `EXC2`, the background correction.
//!
//! Usage: `dump_energy CASE` reads `CASE.struct`, `CASE.clmsum`, `CASE.in0` and `CASE.inm`.

use wienx_potential::{density, files, potential, Request, System};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 2 {
        eprintln!("usage: dump_energy CASE");
        std::process::exit(2);
    }
    let read = |extension: &str| std::fs::read_to_string(format!("{}.{extension}", args[1]));
    let run = || -> Result<String, Box<dyn std::error::Error>> {
        let structure: wienx_crystal::Structure = read("struct")?.parse()?;
        let system = System::new(&structure)?;
        let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
        let rho = density::read(&read("clmsum")?, &points)?;
        let in0 = read("in0")?;
        let request = Request {
            settings: files::settings(&in0, &read("inm")?)?,
            functional: files::read_functional(&in0)?,
            luse: files::read_luse(&in0)?,
            mesh: files::read_mesh(&in0),
            energy: true,
            components: files::read_mode(&in0).switch == "KXC",
        };
        let p = potential(&system, &rho, None, &request)?;
        let (i, e) = (p.integrals.expect("asked for"), p.energy.expect("asked for"));
        Ok(format!(
            "ENERGY\n{:e}\n{:e}\n{:e}\n{:e}\n{:e}\n{:e}\n{:e}\n",
            i.density_potential,
            i.effective,
            i.exchange_correlation,
            e.density_integral,
            e.effective,
            e.exchange_correlation,
            e.background
        ))
    };
    match run() {
        Ok(out) => print!("{out}"),
        Err(e) => {
            eprintln!("dump_energy: {e}");
            std::process::exit(1);
        }
    }
}
