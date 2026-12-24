//! Command-line entry point.

mod programs;

use std::process::ExitCode;
use wien2k_core::{Error, Result};
use wien2k_crystal::Structure;

const USAGE: &str = "usage:
  wien2k struct check FILE...       validate case.struct files
  wien2k struct format FILE         print the file in standard WIEN2k layout
  wien2k nn CASE [-factor F] [-dlimit D] [-dstmax D] [-add] [-first]
                                    neighbours, sphere overlaps, equivalence of atoms
                                    reads CASE.struct, writes CASE.outputnn, CASE.nnshells
                                    and, if atoms are grouped wrongly, CASE.struct_nn
  wien2k symmetry CASE              space group, site symmetries, local axes, lattice harmonics
                                    reads CASE.struct, writes CASE.outputs, CASE.struct_st, CASE.in2_sy
  wien2k kgen CASE (-n N | -div N1 N2 N3 | -dk D) [-shift] [-fbz] [-so] [-hf]
                                    k-points and tetrahedra for N points in the whole zone, given
                                    divisions, or a spacing in 1/bohr
                                    -so uses CASE.ksym if present, without adding inversion
                                    reads CASE.struct, writes CASE.klist, CASE.kgen, CASE.outputkgen
                                    and with -hf CASE.outputkgenhf";

fn load(path: &str) -> Result<Structure> {
    let s: Structure = std::fs::read_to_string(path)?.parse()?;
    s.validate()?;
    Ok(s)
}

fn check(paths: &[&str]) -> bool {
    let mut ok = true;
    for path in paths {
        match load(path) {
            Ok(s) => println!(
                "{path}: ok, lattice {}, {} inequivalent atoms, {} atoms, {} operations{}",
                s.lattice,
                s.sites.len(),
                s.atom_count(),
                s.operations.len(),
                if s.has_inversion() { ", inversion" } else { "" }
            ),
            Err(e) => {
                eprintln!("{path}: {e}");
                ok = false;
            }
        }
    }
    ok
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let done: Result<bool> = match args[..] {
        ["struct", "check", ref files @ ..] if !files.is_empty() => Ok(check(files)),
        ["struct", "format", file] => load(file).and_then(|s| s.to_struct_file()).map(|t| {
            print!("{t}");
            true
        }),
        ["nn", case, ref options @ ..] => programs::nn(case, options),
        ["symmetry", case, ref options @ ..] => programs::symmetry(case, options),
        ["kgen", case, ref options @ ..] => programs::kgen(case, options),
        _ => Err(Error::Invalid(format!("unknown command\n{USAGE}"))),
    };
    match done {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::FAILURE,
        Err(e) => {
            eprintln!("{e}");
            ExitCode::from(2)
        }
    }
}
