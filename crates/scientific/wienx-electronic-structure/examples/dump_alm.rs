//! Prints what `lapw2` sets up before it sums the charge density, at full precision and in the order of the dump
//! that `validation/compare_alm.py` adds to the original: lattice, rotations and the radial functions.
//!
//! With `--alm` it adds, for the first three k-points and every atom of the cell, the bands that are summed with
//! their energies and weights and the coefficients `A_lm`, `B_lm`, `C_lm`.
//!
//! With `--rho` it adds per atom the partial charges and the density `ρ_LM(r) r²`, then the sums over the cell, and
//! after lines `=== scf2` and `=== clmval` the text for these files.
//!
//! Usage: `dump_alm CASE [-c] [--alm | --rho]` reads `CASE.struct`, `CASE.in1`, `CASE.vsp` and `CASE.vector`, with
//! `--alm` also `CASE.in2`, `CASE.energy` and `CASE.kgen`.

use std::fmt::Write as _;
use wienx_core::radial_file::read_spherical;
use wienx_electronic_structure::lapw::input;
use wienx_electronic_structure::valence::{
    atomic, bands, density, fermi, interstitial, lattice::Geometry, matching, output, tetrahedron, vector::Reader,
};
use wienx_potential::System;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: dump_alm CASE [-c]");
        std::process::exit(2);
    }
    let complex = args.iter().any(|a| a == "-c");
    let read = |extension: &str| std::fs::read_to_string(format!("{}.{extension}", args[1]));
    let run = || -> Result<String, Box<dyn std::error::Error>> {
        let structure: wienx_crystal::Structure = read("struct")?.parse()?;
        let system = System::new(&structure)?;
        let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
        let given = input::read(&read(if complex { "in1c" } else { "in1" })?, points.len())?;
        let (_, vsp) = read_spherical(&read("vsp")?, &points)?;
        let geometry = Geometry::new(&structure, &system)?;
        let bytes = std::fs::read(format!("{}.vector", args[1]))?;
        let (_, energies) = Reader::new(&bytes, points.len(), complex)?;
        let rho = args.iter().any(|a| a == "--rho");
        let occupation = if rho || args.iter().any(|a| a == "--alm") {
            let input = wienx_electronic_structure::valence::input::read(
                &read(if complex { "in2c" } else { "in2" })?,
                points.len(),
            )?;
            let bands = bands::read(&read("energy")?, points.len())?;
            let tetrahedra = tetrahedron::read(&read("kgen")?, bands.points())?;
            Some((
                input.emin,
                fermi::occupation(&input, &bands, &tetrahedra)?,
                input,
                bands,
            ))
        } else {
            None
        };
        let basis = atomic::Basis::new(&given)?;
        let e = |v: f64| format!("{v:26.17e}");
        let mut w = format!("VOL {}\n", e(geometry.volume));
        for m in [&geometry.br1, &geometry.br2] {
            for row in m {
                let _ = writeln!(w, "{}{}{}", e(row[0]), e(row[1]), e(row[2]));
            }
        }
        for (r, t) in geometry.rotij.iter().zip(&geometry.tauij) {
            for i in 0..3 {
                let _ = writeln!(w, "{}{}{}{}", e(r[i][0]), e(r[i][1]), e(r[i][2]), e(t[i]));
            }
        }
        let relativistic = !structure.mode.starts_with("NREL");
        let spheres = match &occupation {
            Some((_, occupation, input, _)) if rho => Some(density::spheres(
                &structure,
                &system,
                &geometry,
                &basis,
                input,
                occupation,
                (&bytes).into(),
                complex,
                &vsp,
                1,
                false,
                None,
                None,
                None,
                None,
            )?),
            _ => None,
        };
        for jatom in 0..points.len() {
            let sphere = atomic::sphere(&system.atoms, jatom, &basis, &energies, relativistic, &vsp[jatom])?;
            w.push_str(&atomic::dump(jatom + 1, &sphere));
            if let Some(spheres) = &spheres {
                let c = &spheres.charges[jatom];
                let _ = writeln!(w, "X {}", jatom + 1);
                for v in c.partial {
                    let _ = writeln!(w, "{}", e(v));
                }
                for (q, qe) in c.low.iter().chain(&c.high) {
                    let _ = writeln!(w, "{}{}", e(*q), e(*qe));
                }
                let _ = writeln!(w, "R {} {}", jatom + 1, c.lm.len());
                for values in &c.density {
                    for v in values {
                        let _ = writeln!(w, "{}", e(*v));
                    }
                }
                continue;
            }
            let Some((emin, occupation, _, _)) = &occupation else {
                continue;
            };
            let atom = &system.atoms[jatom];
            let (mut reader, _) = Reader::new(&bytes, points.len(), complex)?;
            for kkk in 0..3 {
                let Some(point) = reader.next_point()? else { break };
                let weights = &occupation.weights[kkk * occupation.width..][..point.energies.len()];
                let window = matching::window(&point.energies, weights, *emin);
                let waves = point.indices.len() - sphere.orbitals.iter().sum::<usize>();
                let bessel = matching::Bessel::new(&geometry, &point, waves, atom.rmt)?;
                for mu in 0..atom.multiplicity {
                    let c = matching::coefficients(
                        &geometry,
                        &system,
                        jatom,
                        atom.first + mu,
                        &sphere,
                        basis.lmax,
                        &point,
                        &bessel,
                        window.clone(),
                        false,
                    );
                    let _ = writeln!(
                        w,
                        "K {} {} {} {} {} {}",
                        jatom + 1,
                        mu + 1,
                        kkk + 1,
                        window.start + 1,
                        window.end,
                        point.indices.len()
                    );
                    for (slot, num) in window.clone().enumerate() {
                        let _ = writeln!(w, "B {} {}{}", num + 1, e(point.energies[num]), e(weights[num]));
                        for index in 0..(basis.lmax + 1) * (basis.lmax + 1) {
                            let (a, b) = (c.alm[slot][index], c.blm[slot][index]);
                            let _ = writeln!(w, "{}{}{}{}", e(a.re), e(a.im), e(b.re), e(b.im));
                            let l = (index as f64).sqrt() as usize;
                            if l <= 3 {
                                for lo in c.clm.iter().take(sphere.local[l].len()) {
                                    let v = lo[slot][index];
                                    let _ = writeln!(w, "{}{}", e(v.re), e(v.im));
                                }
                            }
                        }
                    }
                }
            }
        }
        if let Some(spheres) = &spheres {
            let mut share = (0.0, 0.0, 0, 0);
            for (jatom, c) in spheres.charges.iter().enumerate() {
                if c.derivative_share.0 > share.0 {
                    share = (
                        c.derivative_share.0,
                        c.derivative_share.1,
                        jatom + 1,
                        c.derivative_share.2,
                    );
                }
            }
            let _ = writeln!(
                w,
                "S {}{}{}",
                e(spheres.electrons),
                e(spheres.eigenvalue_sum),
                e(share.0)
            );
            w.push_str("=== scf2\n");
            for (jatom, c) in spheres.charges.iter().enumerate() {
                w.push_str(&output::atom(
                    jatom + 1,
                    &structure.sites[jatom],
                    &system.atoms[jatom],
                    c,
                    "",
                ));
            }
            let (text, state) = output::summary(spheres.electrons, spheres.eigenvalue_sum, share);
            w.push_str(&text);
            if state != output::Linearization::Good {
                w.push_str(&output::warning(share));
            }
            w.push_str("=== clmval\n");
            let iteration = read("vsp")?
                .lines()
                .next()
                .and_then(|l| l.get(49..52)?.trim().parse().ok())
                .unwrap_or(0);
            w.push_str(&output::density_head(iteration));
            for (jatom, c) in spheres.charges.iter().enumerate() {
                w.push_str(&output::density(jatom + 1, c));
            }
            if let Some((emin, occupation, input, bands)) = &occupation {
                let stars = interstitial::Stars::new(&structure, &geometry, input.gmax.unwrap_or(12.0), complex)?;
                let orbitals: usize = spheres.functions[0].orbitals.iter().sum();
                let coefficients = interstitial::density(
                    &geometry,
                    &stars,
                    (&bytes).into(),
                    points.len(),
                    complex,
                    orbitals,
                    bands,
                    occupation,
                    *emin,
                    false,
                )?
                .coefficients;
                w.push_str(&interstitial::text(&stars, &coefficients));
            }
        }
        Ok(w)
    };
    match run() {
        Ok(out) => print!("{out}"),
        Err(e) => {
            eprintln!("dump_alm: {e}");
            std::process::exit(1);
        }
    }
}
