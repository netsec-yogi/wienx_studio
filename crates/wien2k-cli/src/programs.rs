//! Commands that replace WIEN2k programs. Each reads and writes the files of a case.

use crate::load;
use std::path::Path;
use std::str::FromStr;
use wien2k_core::{Error, Result};
use wien2k_geometry::{neighbours, nn_report};
use wien2k_symmetry::report;

/// Options of the form `-name` or `-name value`.
struct Flags<'a>(Vec<&'a str>);

impl<'a> Flags<'a> {
    fn switch(&mut self, name: &str) -> bool {
        let found = self.0.iter().position(|a| *a == name);
        found.map(|i| self.0.remove(i)).is_some()
    }

    fn value<T: FromStr>(&mut self, name: &str) -> Result<Option<T>> {
        let Some(i) = self.0.iter().position(|a| *a == name) else {
            return Ok(None);
        };
        self.0.remove(i);
        if i == self.0.len() {
            return Err(Error::Invalid(format!("{name} needs a value")));
        }
        let text = self.0.remove(i);
        match text.parse() {
            Ok(v) => Ok(Some(v)),
            Err(_) => Err(Error::Invalid(format!("{name}: cannot use '{text}'"))),
        }
    }

    fn finish(self) -> Result<()> {
        match self.0.first() {
            Some(a) => Err(Error::Invalid(format!("unknown option {a}"))),
            None => Ok(()),
        }
    }
}

fn write(case: &str, extension: &str, text: &str) -> Result<()> {
    Ok(std::fs::write(format!("{case}.{extension}"), text)?)
}

/// `nn`. Returns false if the equivalent atoms had to be regrouped.
pub fn nn(case: &str, options: &[&str]) -> Result<bool> {
    let mut flags = Flags(options.to_vec());
    let mut o = neighbours::Options {
        all_bonds: flags.switch("-add"),
        max_distance: flags.value("-dstmax")?,
        ..Default::default()
    };
    o.bond_factor = flags.value("-factor")?.unwrap_or(o.bond_factor);
    o.shell_tolerance = flags.value("-dlimit")?.unwrap_or(o.shell_tolerance);
    let first_only = flags.switch("-first");
    flags.finish()?;
    let calibration = Path::new(".latcalib");
    if calibration.exists() {
        let text = std::fs::read_to_string(calibration)?;
        o.length_scale = text
            .split_whitespace()
            .next()
            .and_then(|t| t.parse().ok())
            .ok_or_else(|| Error::Invalid(".latcalib does not start with a number".into()))?;
    }

    let s = load(&format!("{case}.struct"))?;
    let a = neighbours::analyse(&s, &o)?;
    write(case, "outputnn", &nn_report::output_nn(&s, &a, &o, first_only)?)?;
    write(case, "nnshells", &nn_report::shells(&a))?;
    for w in nn_report::input_warnings(&s) {
        println!("{w}");
    }
    for (i, j, d) in a.overlaps() {
        println!("ERROR: spheres of atoms {} and {} overlap, distance {d:.5}", i + 1, j + 1);
    }
    if let Some(new) = &a.regrouped {
        write(case, "struct_nn", &new.to_struct_file()?)?;
        println!("atoms are grouped wrongly: created {case}.struct_nn, see {case}.outputnn");
    }
    Ok(a.regrouped.is_none())
}

/// `symmetry`. Returns false if multiplicities and site symmetries contradict each other.
pub fn symmetry(case: &str, options: &[&str]) -> Result<bool> {
    Flags(options.to_vec()).finish()?;
    let s = load(&format!("{case}.struct"))?;
    let a = wien2k_symmetry::analyse(&s)?;
    write(case, "outputs", &report::outputs(&s, &a)?)?;
    write(case, "in2_sy", &report::in2_sy(&a))?;
    write(case, "struct_st", &a.structure.to_struct_file()?)?;
    let g = &a.space_group;
    println!("{} symmetry operations", g.operations.len());
    match g.inversion_shift {
        None => println!("no inversion"),
        Some([x, y, z]) if g.needs_shift() => {
            println!("inversion centre is not at the origin: shift all atoms by {x:.8} {y:.8} {z:.8}");
        }
        Some(_) => println!("inversion at the origin"),
    }
    let bad = a.inconsistent_sites();
    for (i, mult, order) in &bad {
        println!(
            "ERROR: atom {}: multiplicity {mult} times {order} site operations is not {}; check the struct file",
            i + 1,
            g.operations.len()
        );
    }
    Ok(bad.is_empty())
}
