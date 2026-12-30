//! `wienx init`: the initialisation of a calculation, in the order of `init_lapw` in its batch mode.

use crate::programs::{self, Flags};
use std::path::Path;
use wienx_core::{Error, Result};
use wienx_electronic_structure::kmesh::{self, Density, Reduction};
use wienx_init::choices::{self, Wishes};
use wienx_init::decimal::Decimal;
use wienx_init::{configurations, edits};

fn read(case: &str, extension: &str) -> Result<String> {
    std::fs::read_to_string(format!("{case}.{extension}"))
        .map_err(|e| Error::Invalid(format!("{case}.{extension}: {e}")))
}

fn write(case: &str, extension: &str, text: &str) -> Result<()> {
    wienx_core::files::write(format!("{case}.{extension}"), text)
}

/// True if the file exists and is not empty.
fn filled(case: &str, extension: &str) -> bool {
    std::fs::metadata(format!("{case}.{extension}")).is_ok_and(|m| m.len() > 0)
}

fn copy(case: &str, from: &str, to: &str) -> Result<()> {
    wienx_core::files::copy(format!("{case}.{from}"), format!("{case}.{to}"))?;
    Ok(())
}

/// The words of all lines that hold `pattern`, as the script gets them from `grep` in backquotes.
fn words<'a>(text: &'a str, pattern: &str) -> Vec<&'a str> {
    text.lines()
        .filter(|l| l.contains(pattern))
        .flat_map(str::split_whitespace)
        .collect()
}

/// How many k-points are asked for.
enum Mesh {
    /// Chosen from the cell: one point per 0.1 bohr⁻¹ along each reciprocal vector, times the factor of the
    /// precision.
    Automatic,
    Total(String),
    Divisions([u32; 3]),
    Spacing(f64),
}

/// Takes `-numk N`, `-numk 0 N1 N2 N3` or `-numk -1 SPACING` out of the options.
fn mesh_wish(options: &mut Vec<&str>) -> Result<Mesh> {
    let Some(at) = options.iter().position(|o| *o == "-numk") else {
        return Ok(Mesh::Automatic);
    };
    let bad = || Error::Invalid("-numk needs a number, or 0 and three divisions, or -1 and a spacing".into());
    let first = *options.get(at + 1).ok_or_else(bad)?;
    let taken = match first {
        "0" => 5,
        "-1" => 3,
        _ => 2,
    };
    if options.len() < at + taken {
        return Err(bad());
    }
    let values: Vec<&str> = options.drain(at..at + taken).skip(2).collect();
    Ok(match first {
        "0" => {
            let n: Vec<u32> = values.iter().filter_map(|v| v.parse().ok()).collect();
            Mesh::Divisions(<[u32; 3]>::try_from(n).map_err(|_| bad())?)
        }
        "-1" => Mesh::Spacing(values[0].parse().map_err(|_| bad())?),
        _ => Mesh::Total(first.to_string()),
    })
}

/// `nn` with the bond factor 2; atoms that are grouped wrongly are regrouped and `nn` runs again.
pub(crate) fn regroup(case: &str, factor: f64, overlaps_end: bool) -> Result<()> {
    let mut rounds = 0;
    let factor = factor.to_string();
    loop {
        println!("init: nn");
        programs::nn(case, &["-factor", &factor])?;
        let report = read(case, "outputnn")?;
        if report.contains("UNPHYSICAL RMT of") {
            return Err(Error::Invalid(format!(
                "the sphere sizes are unphysically small, see {case}.outputnn"
            )));
        }
        if report.contains("WARNING:") {
            rounds += 1;
            if !Path::new(&format!("{case}.struct_nn")).exists() || rounds > 5 {
                return Err(Error::Invalid(format!(
                    "nn warns and gives no new struct file that ends the warning, see {case}.outputnn (init_lapw \
                     would run nn without end here)"
                )));
            }
            copy(case, "struct", "struct_init")?;
            copy(case, "struct_nn", "struct")?;
            println!("init: atoms regrouped by nn, the struct file before is kept as {case}.struct_init");
            continue;
        }
        if overlaps_end && report.contains("ERROR") {
            return Err(Error::Invalid(format!("nn reports an error, see {case}.outputnn")));
        }
        break;
    }
    Ok(())
}

/// Writes the radii given by hand into the struct file and checks the spheres against their neighbours.
///
/// # Errors
/// Radii for other atoms than those of the file, a radius that the precision would set back, spheres that
/// overlap.
fn spheres_by_hand(
    case: &str,
    by_hand: Option<&[crate::spheres::Given]>,
    hand: &[usize],
    factor: f64,
    level: u8,
) -> Result<()> {
    if let Some(given) = by_hand {
        println!("init: sphere radii given by hand for {} of the atoms", given.len());
        crate::spheres::apply(case, given)?;
        if level >= 2 {
            // these precisions set every sphere above 2.35 bohr back to 2.35, all atoms of an element at once:
            // with radii by hand nothing is set back, so every sphere has to be small enough as it is
            let largest = crate::spheres::LARGEST_AT_HIGH_PRECISION;
            let now = crate::load(&format!("{case}.struct"))?;
            if let Some((i, site)) = now.sites.iter().enumerate().find(|(_, s)| s.rmt > largest + 1e-9) {
                return Err(Error::Invalid(format!(
                    "the precisions 2 and 3 take no sphere above {largest} bohr and would set that of atom {} ({}), \
                     now {}, back; with radii given by hand nothing is set back for you: give this atom at most \
                     {largest} or take the precision 0 or 1",
                    i + 1,
                    site.name.trim(),
                    site.rmt
                )));
            }
        }
    }
    {
        // the spheres against their neighbours, before anything is built on them: overlapping ones end here
        let found = crate::spheres::checked(case, factor, hand)?;
        for atom in found["atoms"].as_array().into_iter().flatten() {
            let nearest = &atom["nearest"];
            println!(
                "init: atom {} {:<3} RMT {:.4}{}  nearest {} at {:.5} bohr, {:.4} between the spheres",
                atom["atom"],
                atom["element"].as_str().unwrap_or(""),
                atom["rmt"].as_f64().unwrap_or(0.0),
                if atom["by_hand"] == true { " (by hand)" } else { "" },
                nearest["name"].as_str().unwrap_or("none"),
                nearest["distance"].as_f64().unwrap_or(0.0),
                nearest["gap"].as_f64().unwrap_or(0.0)
            );
        }
    }
    Ok(())
}

/// `symmetry`, with the checks of the script on what it reports. Returns `case.outputs`.
fn symmetry_checked(case: &str) -> Result<String> {
    println!("init: symmetry");
    let _ = std::fs::remove_file(format!("{case}.in2_sy"));
    programs::symmetry(case, &[])?;
    let report = read(case, "outputs")?;
    if words(&report, "SHIFTED").len() == 9 {
        return Err(Error::Invalid(format!(
            "the structure has an inversion centre that is not at the origin; shift the atoms as {case}.outputs \
         says (struct file with the shift: {case}.struct_st is not it; use x sgroup of WIEN2k or shift by hand)"
        )));
    }
    let orders: Vec<&str> = report
        .lines()
        .filter(|l| l.contains("nsym found by symmetry differs"))
        .flat_map(|l| l.get(55..).unwrap_or("").split_whitespace())
        .collect();
    if let [found, given] = orders[..] {
        if found.parse::<i64>().unwrap_or(0) < given.parse::<i64>().unwrap_or(0) {
            return Err(Error::Invalid(format!(
                "the struct file lists {given} symmetry operations but only {found} are symmetries of the structure"
            )));
        }
    }
    if report.contains("ERROR") {
        return Err(Error::Invalid(format!("symmetry reports an error, see {case}.outputs")));
    }
    Ok(report)
}

/// `wienx kmesh`: the k-mesh that a calculation with these choices would get, without running it. Does the
/// steps of the initialisation that fix the mesh (`sgroup` if asked for, `nn`, `symmetry`, `kgen`) on the struct
/// file of `case` and prints one line of JSON: the divisions, the number of k-points of the whole Brillouin
/// zone and of its irreducible wedge, and whether the mesh is shifted. Changes the files of `case`: meant for
/// a copy of the struct file in a directory of its own.
///
/// # Errors
/// As the initialisation, and if no mesh is named (`-numk N`, `-numk 0 N1 N2 N3` or `-numk -1 SPACING`).
pub fn kmesh_preview(case: &str, options: &[&str]) -> Result<bool> {
    let mut options: Vec<&str> = options.to_vec();
    let mesh = mesh_wish(&mut options)?;
    let mut flags = Flags(options);
    let shift = !flags.switch("-nokshift");
    let exact: Option<String> = flags.value("-exact")?;
    let find_symmetry = flags.switch("-sgroup") || exact.is_some();
    flags.finish()?;
    let density = match mesh {
        Mesh::Divisions(n) => Density::Divisions(n),
        Mesh::Spacing(d) => Density::Spacing(d),
        Mesh::Total(text) => Density::Total(
            text.parse()
                .map_err(|_| Error::Invalid(format!("-numk: cannot use '{text}'")))?,
        ),
        Mesh::Automatic => {
            return Err(Error::Invalid(
                "kmesh needs -numk N, -numk 0 N1 N2 N3 or -numk -1 SPACING".into(),
            ))
        }
    };
    if find_symmetry {
        crate::calculate::symmetrise(case, exact.as_deref())?;
    }
    regroup(case, crate::spheres::FACTOR, true)?;
    symmetry_checked(case)?;
    if Path::new(&format!("{case}.struct_st")).exists() {
        copy(case, "struct_st", "struct")?;
    }
    let structure = crate::load(&format!("{case}.struct"))?;
    let k = kmesh::generate(&structure, density, shift, Reduction::WithTimeReversal)?;
    let whole: u64 = k.divisions.iter().map(|n| u64::from(*n)).product();
    println!(
        "{}",
        serde_json::json!({
            "divisions": k.divisions,
            "points": whole,
            "irreducible": k.points.len(),
            "shifted": k.shifted,
            "shift_allowed": k.shift_allowed,
            "lattice": structure.lattice.trim(),
            "atoms": structure.sites.iter().map(|site| site.positions.len()).sum::<usize>(),
        })
    );
    Ok(true)
}

/// `init_lapw -b`. Returns false if a program reports that it did not finish properly.
#[allow(clippy::too_many_lines)]
/// The moments named by the letters `u`, `d`, `n` (commas between them are allowed), as the answers to
/// `instgen_lapw -ask`.
fn moments_of(letters: &str) -> Result<Vec<configurations::Moment>> {
    let moments: Option<Vec<_>> = letters
        .chars()
        .filter(|c| *c != ',')
        .map(configurations::Moment::from_letter)
        .collect();
    match moments {
        Some(m) if !m.is_empty() => Ok(m),
        _ => Err(Error::Invalid(format!(
            "'{letters}' does not name moments: one letter for each atom of the struct file, u (up), d (down) or n (none)"
        ))),
    }
}

/// `wienx instgen CASE [-up | -dn | -nm | -ask LETTERS]`: the atomic configurations `CASE.inst` from
/// `CASE.struct`, as `instgen_lapw -s` writes them; `-ask` takes the answers of the script's questions as one
/// letter for each atom. An existing file is replaced.
pub fn instgen(case: &str, options: &[&str]) -> Result<bool> {
    use configurations::Moment;
    let moments = match options {
        [] | ["-up"] => vec![Moment::Up],
        ["-dn"] => vec![Moment::Down],
        ["-nm"] => vec![Moment::None],
        ["-ask", letters] => moments_of(letters)?,
        _ => return Err(Error::Invalid("instgen takes -up, -dn, -nm or -ask LETTERS".into())),
    };
    let structure = read(case, "struct")?;
    write(case, "inst", &configurations::inst_of(&structure, &moments)?)?;
    println!(
        "{} atoms: {}",
        configurations::symbols(&structure).len(),
        configurations::symbols(&structure).join(" ")
    );
    Ok(true)
}

pub fn init(case: &str, options: &[&str]) -> Result<bool> {
    let mut options = options.to_vec();
    let mesh = mesh_wish(&mut options)?;
    let mut flags = Flags(options);
    flags.switch("-b");
    let mut no_metal = flags.switch("-nometal");
    let precision = match flags.value::<String>("-prec")? {
        None => None,
        Some(text) => {
            // as the script: the first character is the level, an n after it stands for -nometal
            no_metal |= text.chars().nth(1) == Some('n');
            let level = text.chars().next().and_then(|c| c.to_digit(10));
            Some(level.ok_or_else(|| Error::Invalid(format!("-prec: cannot use '{text}'")))? as u8)
        }
    };
    let functional: String = flags.value("-vxc")?.unwrap_or_else(|| "13".into());
    let mut core_limit: f64 = flags.value("-ecut")?.unwrap_or(-6.0);
    if core_limit > 1.01 {
        println!("ecut value invalid, reset to -6.0 Ry");
        core_limit = -6.0;
    }
    if core_limit < -12.0 {
        println!("ecut value lower than -12., reset to -6.0 Ry");
        core_limit = -6.0;
    }
    let wishes = Wishes {
        precision,
        rkmax: flags.value("-rkmax")?,
        lvns: flags.value::<u32>("-lvns")?.map(|l| l.clamp(4, 10)),
        gmax: flags.value("-gmax")?,
        fftfac: flags.value("-fftfac")?,
    };
    let lmax = flags.value::<u32>("-lmax")?.map(|l| l.clamp(8, 12));
    let fourier: Option<[String; 3]> = flags.three::<u32>("-fft")?.map(|m| m.map(|n| n.to_string()));
    let automatic_fourier = flags.switch("-autofft");
    let mixing: Option<String> = flags.value("-mix")?;
    let fermi: Option<String> = flags.value("-fermit")?;
    let fermi_entropy: Option<String> = flags.value("-fermits")?;
    for width in [&fermi, &fermi_entropy].into_iter().flatten() {
        if width.parse::<f64>().map_or(true, |w| w > 0.020) {
            return Err(Error::Invalid(
                "the Fermi smearing must be a number not above 0.02 Ry".into(),
            ));
        }
    }
    let shift = !flags.switch("-nokshift");
    let (wanted, unwanted) = (flags.switch("-hdlo"), flags.switch("-nohdlo"));
    // the precisions 2 and 3 set them, -nohdlo stands against both
    let level = precision.unwrap_or(1);
    let high_los = (wanted || level >= 2) && !unwanted;
    let spin_polarized = flags.switch("-sp");
    // not an option of init_lapw: the answers of instgen_lapw -ask, which a user of WIEN2k gives before it
    let moments = flags
        .value::<String>("-moments")?
        .map(|letters| moments_of(&letters))
        .transpose()?;
    // -red X: the spheres of setrmt, X per cent below touching ones, or with X = Si:2.0,O:1.6 the radii named
    let reduction: Option<String> = flags.value("-red")?;
    // not options of init_lapw: the radii of single atoms given by hand (ATOM:ELEMENT:RADIUS,...), and the factor
    // that x nn is asked for (init_lapw answers 2)
    let by_hand = flags
        .value::<String>("-rmt")?
        .map(|list| crate::spheres::parse(&list))
        .transpose()?;
    let nn_factor = flags
        .value::<String>("-nn")?
        .map(|f| crate::spheres::factor_of(&f))
        .transpose()?;
    if by_hand.is_some() && reduction.is_some() {
        return Err(Error::Invalid(
            "-rmt and -red do not go together: -red sets all radii anew, which would undo the ones given by hand"
                .into(),
        ));
    }
    for missing in ["-nodstart", "-s", "-e", "-m", "-bw", "-f"] {
        if flags.switch(missing) {
            return Err(Error::Invalid(format!("init {missing} is not available")));
        }
    }
    flags.finish()?;
    if level > 3 {
        return Err(Error::Invalid(format!("-prec {level}: the precision is 0, 1, 2 or 3")));
    }

    if let Some(wish) = &reduction {
        println!("init: setrmt");
        let how = if wish.contains(':') { "-a" } else { "-r" };
        programs::setrmt(case, &[how, wish.as_str()])?;
        copy(case, "struct_setrmt", "struct")?;
    }

    // nn first: it may group the atoms anew, and the radii given by hand go by the numbers of the atoms after that
    let factor = nn_factor.unwrap_or(crate::spheres::FACTOR);
    if by_hand.is_some() {
        // overlapping spheres of the file do not end it here: the radii by hand may be what mends them
        regroup(case, factor, false)?;
    }
    let hand: Vec<usize> = by_hand.iter().flatten().map(|g| g.atom).collect();
    if by_hand.is_some() || nn_factor.is_some() {
        // radii that are refused leave the struct file as it was
        let name = format!("{case}.struct");
        let before = wienx_core::files::read(&name)?;
        if let Err(refused) = spheres_by_hand(case, by_hand.as_deref(), &hand, factor, level) {
            programs::replace(&name, &before)?;
            return Err(refused);
        }
    }

    regroup(case, factor, true)?;

    let mut limit = core_limit.to_string();
    // how often lstart was repeated for leaking core charge, and spheres were set back
    let (mut tail, mut resets) = (0usize, 0usize);
    let (report, chosen) = 'symmetry: loop {
        let report = symmetry_checked(case)?;

        'lstart: loop {
            // lstart, with the configurations of instgen_lapw unless the case has its own
            println!("init: lstart");
            if let Some(moments) = &moments {
                write(case, "inst", &configurations::inst_of(&read(case, "struct")?, moments)?)?;
            } else if !Path::new(&format!("{case}.inst")).exists() {
                write(case, "inst", &configurations::inst(&read(case, "struct")?)?)?;
            }
            let mut lstart = vec!["-xc", functional.as_str(), "-ecut", limit.as_str()];
            if high_los {
                lstart.push("-hdlo");
            }
            // As the script, the run goes on if an atom did not become self-consistent; lstart has said so.
            programs::lstart(case, &lstart)?;
            let _ = std::fs::remove_file(programs::beside(case, ".lcore"));
            let warnings = read(case, "outputst")?
                .lines()
                .filter(|l| l.contains("WARNING") && !l.contains("R0"))
                .flat_map(str::split_whitespace)
                .count();
            let leaking = warnings > 2;
            if leaking {
                wienx_core::files::write(programs::beside(case, ".lcore"), "")?;
                println!("init: core charge leaks out of a sphere: file .lcore created");
            }
            write(
                case,
                "in2_st",
                &format!("{}{}", read(case, "in2_ls")?, read(case, "in2_sy")?),
            )?;

            // At the precisions 2 and 3 the script takes no sphere above 2.35 bohr and no core charge outside the
            // spheres: it sets the spheres of the first such atom's element to 2.35 and starts again at symmetry, and
            // it lowers the energy that separates core and valence states below the leaking state and repeats lstart.
            let structure = read(case, "struct")?;
            if level >= 2 {
                if let Some(name) = choices::first_large(&structure)? {
                    if by_hand.is_some() {
                        // the reset goes by the name of the element and would also change radii given by hand
                        return Err(Error::Invalid(format!(
                            "the precisions 2 and 3 take no sphere above 2.35 bohr, and that of {name} is larger;                              with radii given by hand nothing is set back for you: give this atom at most 2.35 as well,                              or take the precision 0 or 1"
                        )));
                    }
                    resets += 1;
                    if resets > configurations::symbols(&structure).len() {
                        return Err(Error::Invalid(format!(
                    "the sphere of {name} stays above 2.35 bohr after it was set to 2.35; set the radii in {case}.struct"
                )));
                    }
                    println!("init: RMT of atom {name} reset to 2.35");
                    programs::setrmt(case, &["-a", &format!("{name}:2.35")])?;
                    copy(case, "struct_setrmt", "struct")?;
                    continue 'symmetry;
                }
                if leaking {
                    tail += 1;
                    if tail >= warnings {
                        return Err(Error::Invalid("no more orbitals for core leakage".into()));
                    }
                    // the energy of the state named in one of the last lines of lstart's warnings, less 0.1 Ry
                    let output = read(case, "outputst")?;
                    let lines: Vec<&str> = output.lines().filter(|l| l.contains(":WARNING")).collect();
                    let line = lines[lines.len().saturating_sub(tail)..].first().copied().unwrap_or("");
                    let energy: String = line.chars().skip(29).take(11).collect();
                    let energy = energy.split_whitespace().next().unwrap_or("");
                    limit = wienx_init::decimal::minus_tenth(energy).map_err(|_| {
                        Error::Invalid(format!(
                            "no energy of a leaking core state in {case}.outputst: '{line}'"
                        ))
                    })?;
                    println!("init: core charge leaks out of a sphere; lstart again with the core limit {limit} Ry");
                    continue 'lstart;
                }
            }
            // the cutoffs
            break 'symmetry (report, choices::choose(&structure, &wishes)?);
        }
    };
    println!(
        "init: smallest sphere {} (Z = {}); RKmax {}, LVNS {}, GMAX {}, IFFT factor {}",
        chosen.smallest_radius, chosen.its_number, chosen.rkmax, chosen.lvns, chosen.gmax, chosen.fftfac
    );
    if chosen.large_sphere {
        println!("init: there are spheres above 2.35 bohr: consider high-derivative local orbitals (-hdlo) or smaller spheres");
    }
    let mut in1 = edits::rkmax(&read(case, "in1_st")?, &chosen.rkmax);
    if let Some(l) = lmax {
        in1 = edits::lmax(&in1, l);
    }
    in1 = edits::lvns(&in1, chosen.lvns);
    write(case, "in1_st", &in1)?;
    let mut in2 = read(case, "in2_st")?;
    if let Some(width) = &fermi {
        in2 = edits::smearing(&in2, &format!("TEMP   {width}  "));
    }
    if let Some(width) = &fermi_entropy {
        in2 = edits::smearing(&in2, &format!("TEMPS  {width}   "));
    }
    in2 = edits::gmax(&in2, &chosen.gmax);
    write(case, "in2_st", &in2)?;
    if let Some(factor) = &mixing {
        write(case, "inm_st", &edits::mixing(&read(case, "inm_st")?, factor))?;
    }

    // the input files
    if Path::new(&format!("{case}.struct_st")).exists() {
        copy(case, "struct", "struct_orig")?;
        copy(case, "struct_st", "struct")?;
    }
    for (from, to) in [
        ("in0_st", "in0"),
        ("in1_st", "in1"),
        ("in2_st", "in2"),
        ("inc_st", "inc"),
        ("inm_st", "inm"),
        ("inq_st", "inq"),
    ] {
        if Path::new(&format!("{case}.{from}")).exists() {
            copy(case, from, to)?;
        }
    }
    if words(&report, "INVERSION").len() == 7 {
        println!("init: no inversion symmetry: input files for the complex versions");
        wienx_core::files::rename(format!("{case}.in1"), format!("{case}.in1c"))?;
        wienx_core::files::rename(format!("{case}.in2"), format!("{case}.in2c"))?;
    } else if filled(case, "in1c") {
        return Err(Error::Invalid(format!(
            "{case}.in1c is left from another structure without inversion symmetry; remove {case}.in1c and {case}.in2c"
        )));
    }
    let complex = if filled(case, "in1c") { "c" } else { "" };

    // the k-mesh
    println!("init: kgen");
    let structure = crate::load(&format!("{case}.struct"))?;
    let density = match mesh {
        Mesh::Divisions(n) => Density::Divisions(n),
        Mesh::Spacing(d) => Density::Spacing(d),
        Mesh::Total(text) => {
            let whole = text.split('.').next().unwrap_or("");
            Density::Total(
                whole
                    .parse()
                    .map_err(|_| Error::Invalid(format!("-numk: cannot use '{text}'")))?,
            )
        }
        Mesh::Automatic => {
            // the lengths of the reciprocal vectors as kgen prints them, with three decimals
            let probe = kmesh::generate(&structure, Density::Total(1), true, Reduction::WithTimeReversal)?;
            let mut points: u128 = 1;
            let mut basic = [0u128; 3];
            for (i, g) in probe.reciprocal.iter().enumerate() {
                let length = (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt();
                let printed = wienx_core::fortran::fixed_or_stars(length, 8, 3);
                let shown = Decimal::parse(printed.trim())?;
                basic[i] = shown.with_scale(3).digits / 100 + 1;
                points *= basic[i];
            }
            // factor 30, 10, 1 and 0.1 at the precisions 3 to 0, a tenth of that for insulators
            let times: u128 = match level {
                3 => 30,
                2 => 10,
                _ => 1,
            };
            let tenths = u32::from(level == 0) + u32::from(no_metal);
            let total = (points * times / 10u128.pow(tenths)).max(1);
            println!(
                "init: basic k-mesh {} {} {} = {points}, factor {times}e-{tenths}: {total} k-points asked for",
                basic[0], basic[1], basic[2]
            );
            Density::Total(u32::try_from(total).map_err(|_| Error::Invalid("too many k-points".into()))?)
        }
    };
    let k = kmesh::generate(&structure, density, shift, Reduction::WithTimeReversal)?;
    write(
        case,
        "klist",
        &wienx_electronic_structure::kmesh_files::klist(&k, density),
    )?;
    write(case, "kgen", &wienx_electronic_structure::kmesh_files::tetrahedra(&k))?;
    write(case, "outputkgen", &wienx_electronic_structure::kmesh_files::log(&k))?;
    println!(
        "init: {} k-points, divisions {} {} {}",
        k.points.len(),
        k.divisions[0],
        k.divisions[1],
        k.divisions[2]
    );
    if fermi.is_none() && fermi_entropy.is_none() && k.divisions[2] == 1 {
        let name = if filled(case, "in2c") { "in2c" } else { "in2" };
        write(case, name, &edits::smearing(&read(case, name)?, "TEMP   0.002  "))?;
        println!("init: two-dimensional k-mesh: {case}.{name} set to TEMP 0.002");
    }

    // the starting density
    println!("init: dstart");
    if !filled(case, &format!("in1{complex}")) {
        return Err(Error::Invalid(format!("{case}.in1{complex} is missing or empty")));
    }
    programs::dstart(case, &[])?;
    if filled(case, "in0_std") {
        let mut in0 = read(case, "in0_std")?;
        if let Some([a, b, c]) = &fourier {
            in0 = edits::mesh(&in0, Some([a, b, c]));
        }
        if automatic_fourier {
            in0 = edits::mesh(&in0, None);
        }
        in0 = edits::enhancement(&in0, &chosen.fftfac);
        write(case, "in0_std", &in0)?;
        copy(case, "in0_std", "in0")?;
    }
    wienx_core::files::copy(format!("{case}.clmsum"), "new_super.clmsum")?;

    if spin_polarized {
        // the densities of the two spins, from the atoms as lstart polarized them
        for spin in ["up", "dn"] {
            println!("init: dstart -{spin}");
            programs::dstart(case, &[&format!("-{spin}")])?;
            wienx_core::files::copy(format!("{case}.clm{spin}"), format!("new_super.clm{spin}"))?;
        }
    } else {
        // without spin polarization half the bands
        write(case, "in1_st", &edits::half_the_bands(&read(case, "in1_st")?))?;
        copy(case, "in1_st", &format!("in1{complex}"))?;
    }
    println!("init: done; next: wienx scf {case}");
    Ok(true)
}
