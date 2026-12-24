//! Command-line entry point.

use std::process::ExitCode;
use wien2k_core::{Error, Result};
use wien2k_crystal::Structure;

const USAGE: &str = "usage:
  wien2k struct check FILE...       validate case.struct files
  wien2k struct format FILE         print the file in standard WIEN2k layout";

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
