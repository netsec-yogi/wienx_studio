//! The cycle with programs that only write the lines the control reads.

use std::path::PathBuf;
use wienx_core::{Error, Result};
use wienx_scf::cycle::{run, End, Event, Programs, Settings, Spin, Step};

/// Stand-ins for the programs: each call is recorded, `mixer` prints the next energy and distance of a list.
struct Fake {
    calls: Vec<(Step, bool)>,
    spins: Vec<(Step, Option<Spin>)>,
    energies: Vec<&'static str>,
    distances: Vec<&'static str>,
    mixed: usize,
    fail_at: Option<(usize, Step)>,
    stop_after: Option<usize>,
    /// If set: `lapw0` prints a force, and `mixer` prints for the one atom the z component of this list; the
    /// modes of `case.in2` that `lapw2` found are recorded.
    forces: Option<Vec<&'static str>>,
    modes: Vec<String>,
}

impl Fake {
    fn new(energies: &[&'static str], distances: &[&'static str]) -> Self {
        Fake {
            calls: Vec::new(),
            spins: Vec::new(),
            energies: energies.to_vec(),
            distances: distances.to_vec(),
            mixed: 0,
            fail_at: None,
            stop_after: None,
            forces: None,
            modes: Vec::new(),
        }
    }
}

impl Programs for Fake {
    fn run(&mut self, step: Step, case: &str, complex: bool, spin: Option<Spin>) -> Result<()> {
        self.calls.push((step, complex));
        self.spins.push((step, spin));
        let s = spin.map_or("", Spin::ending);
        let tag = spin.map_or(String::new(), |x| format!(" {}", x.ending()));
        if self.fail_at == Some((self.mixed, step)) {
            return Err(Error::Invalid(format!("{} fails", step.name())));
        }
        let write = |ending: &str, text: String| std::fs::write(format!("{case}.{ending}"), text);
        let n = self.mixed + 1;
        match step {
            Step::Lapw0 => {
                let force = if self.forces.is_some() {
                    ":FHF001:   1.ATOM   1.0  0.0 0.0 1.0\n"
                } else {
                    ""
                };
                write("scf0", format!(":ITE{n:03}: {n}. ITERATION\n{force}"))?;
                write("vsp", format!("potential {n}\n"))?;
                write("vspup", format!("potential up {n}\n"))?;
            }
            Step::Orb => {
                // the potential is made from the mixed density matrix of the iteration before
                let matrix = std::fs::read_to_string(format!("{case}.dmat{s}"))?;
                assert_eq!(matrix, format!("mixed{tag} {}\n", self.mixed));
                write(&format!("vorb{s}"), format!("potential{tag} {n}\n"))?;
                write(&format!("scforb{s}"), format!("orb{tag} {n}\n:EORB:   0.5\n"))?;
            }
            Step::Lapw1 => {
                write(&format!("scf1{s}"), format!("lapw1{tag} {n}\n"))?;
                write(&format!("energy{s}"), format!("eigenvalues{tag} {n}\n"))?;
            }
            Step::Lapw2 => {
                if self.forces.is_some() {
                    let in2 = std::fs::read_to_string(format!("{case}.in2"))?;
                    self.modes.push(in2[..3].to_string());
                }
                if std::path::Path::new(&format!("{case}.indm")).exists() {
                    write(&format!("dmat{s}"), format!("from lapw2{tag} {n}\n"))?;
                }
                write(
                    &format!("scf2{s}"),
                    // spin down prints another Fermi energy here, to show which one the cycle takes
                    format!(
                        "lapw2{tag} {n}\n:FER  : F E R M I - ENERGY(TETRAH.M.)=   0.{}000000000\n",
                        if spin == Some(Spin::Down) { 9 } else { n }
                    ),
                )?
            }
            Step::Lcore => {
                write(&format!("scfc{s}"), format!("lcore{tag} {n}\n"))?;
                write(&format!("clmcor{s}"), "core in its sphere\n".into())?;
            }
            Step::CoreSuperposition => write(
                &format!("clmsc{s}"),
                format!("spheres {n}\n    0    0    0 0.{n}00E+01\n    1    1    1 0.5\n   10    0    0 0.{n}00E-09\n"),
            )?,
            Step::Mixer => {
                let old = std::fs::read_to_string(format!("{case}.clmsum_old"))?;
                assert_eq!(
                    old,
                    format!("density {}\n", self.mixed),
                    "the density before is kept for mixer"
                );
                let (e, d) = (self.energies[self.mixed], self.distances[self.mixed]);
                let mut text = format!(
                    ":DIS  :  CHARGE DISTANCE      (  {d} for atom    1 spin 1)      {d}\n\
                     :ENE  : ********** TOTAL ENERGY IN Ry =        {e}\n"
                );
                if let Some(forces) = &self.forces {
                    let total = self.modes.last().is_some_and(|m| m == "FOR");
                    let (z, kind) = (forces[self.mixed], if total { "total" } else { "partial" });
                    text.push_str(&format!(
                        ":FOR001:   1.ATOM{z:>15}{:>15}{:>15}{z:>15} {kind} forces\n",
                        "0.000", "0.000"
                    ));
                }
                write("scfm", text)?;
                if std::path::Path::new(&format!("{case}.indm")).exists() {
                    for spin in ["up", "dn"] {
                        write(&format!("dmat{spin}"), format!("mixed {spin} {n}\n"))?;
                    }
                    write("broyd1", format!("history {n}\n"))?;
                }
                write("clmsum", format!("density {n}\n"))?;
                self.mixed = n;
                if self.stop_after == Some(n) {
                    let stop = PathBuf::from(case).parent().unwrap().join(".stop");
                    std::fs::write(stop, "")?;
                }
            } // the stand-in for clmcopy: spin down is what spin up is
            Step::SpinDown => {
                std::fs::copy(format!("{case}.scf2up"), format!("{case}.scf2dn"))?;
                write("clmvaldn", format!("valence of spin down {n}\n"))?;
            }
            Step::SpinDownTotal => write("clmdn", format!("dn {}\n", self.mixed))?,
        }
        Ok(())
    }
}

/// A new directory with the files a cycle starts from; returns the case path.
fn case(name: &str, complex: bool) -> String {
    let dir = std::env::temp_dir().join(format!("wienx-scf-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let case = dir.join("a").to_string_lossy().into_owned();
    std::fs::write(format!("{case}.clmsum"), "density 0\n").unwrap();
    std::fs::write(format!("{case}.inc"), "core\n").unwrap();
    let in1 = if complex { "in1c" } else { "in1" };
    std::fs::write(
        format!("{case}.{in1}"),
        "WFFIL  EF= 0.50000       (WFFIL, WFPRI, ENFIL, SUPWF)\nrest\n",
    )
    .unwrap();
    case
}

fn settings(energy: Option<&str>, charge: Option<&str>, iterations: u32) -> Settings {
    Settings {
        iterations,
        command: "test".into(),
        version: "WienX test".into(),
        ..Settings::with_limits(energy.map(String::from), charge.map(String::from), None)
    }
}

const ENERGIES: [&str; 6] = [
    "-10.00000000",
    "-10.10000000",
    "-10.10100000",
    "-10.10110000",
    "-10.10110100",
    "-10.10110100",
];
const DISTANCES: [&str; 6] = [
    "0.1000000",
    "0.0100000",
    "0.0010000",
    "0.0001000",
    "0.0000100",
    "0.0000010",
];

#[test]
fn stops_when_the_energy_has_settled() {
    let case = case("energy", false);
    let mut fake = Fake::new(&ENERGIES, &DISTANCES);
    let mut cycles = Vec::new();
    let mut observe = |e: &Event| {
        if let Event::Cycle { number, left } = e {
            cycles.push((*number, *left));
        }
    };
    // Iteration 4: (|-10.1 + 10.1011| + |-10.101 + 10.1011|) / 2 = 0.0006: not below 0.0001.
    // Iteration 5: (0.000101 + 0.000001) / 2 = 0.000051: below.
    let summary = run(&case, &settings(None, None, 40), &mut fake, &mut observe).unwrap();
    assert_eq!(summary.end, End::Converged);
    assert_eq!(summary.iterations.len(), 5);
    assert_eq!(cycles, [(1, 40), (2, 39), (3, 38), (4, 37), (5, 36)]);
    assert_eq!(summary.iterations[4].energy.as_deref(), Some("-10.10110100"));
    assert_eq!(summary.iterations[4].energy_test.difference, ".0000510000000000");
    assert_eq!(summary.iterations[3].energy_test.difference, ".0006000000000000");
    assert!(!summary.iterations[1].energy_test.converged);
    let order = [Step::Lapw0, Step::Lapw1, Step::Lapw2, Step::Lcore, Step::Mixer];
    assert_eq!(fake.calls.len(), 25);
    assert!(fake
        .calls
        .chunks(5)
        .all(|c| c.iter().map(|x| x.0).eq(order) && c.iter().all(|x| !x.1)));

    let scf = std::fs::read_to_string(format!("{case}.scf")).unwrap();
    assert!(scf.starts_with("\n:LABEL1: Calculations in "));
    assert!(scf.contains(":LABEL3: using WienX test\n") && scf.contains(":LABEL4: using the command: test\n"));
    let body = &scf[scf.find(":ITE001").unwrap()..];
    let first = ":ITE001: 1. ITERATION\nlapw1 1\nlapw2 1\n:FER  : F E R M I - ENERGY(TETRAH.M.)=   0.1000000000\nlcore 1\n:DIS  :  CHARGE DISTANCE      (  0.1000000 for atom    1 spin 1)      0.1000000\n:ENE  : ********** TOTAL ENERGY IN Ry =        -10.00000000\n:ITE002: 2. ITERATION\n";
    assert!(body.starts_with(first), "{body}");
    assert_eq!(body.matches(":ENE").count(), 5);
    // The potential of the iteration before is kept under the name the original gives it.
    assert_eq!(
        std::fs::read_to_string(format!("{case}.vsp_old")).unwrap(),
        "potential 4\n"
    );
    assert_eq!(
        std::fs::read_to_string(format!("{case}.clmsum_old")).unwrap(),
        "density 4\n"
    );
    // The Fermi energy of lapw2 is worked into the input of lapw1 after every iteration.
    let in1 = std::fs::read_to_string(format!("{case}.in1")).unwrap();
    assert!(
        in1.starts_with("WFFIL  EF=.") && in1.contains(" 0.5000000000  (WFFIL") && in1.ends_with("\nrest\n"),
        "{in1}"
    );
    let day = std::fs::read_to_string(format!("{case}.dayfile")).unwrap();
    assert!(day.contains("    cycle 5 \t(") && day.contains(":ENERGY convergence:  1 0.0001 .0000510000000000\n"));
    assert!(day.contains(":CHARGE convergence:  0 0.0000 0\n") || day.contains(":CHARGE convergence:  0 0.0000 ."));
    assert!(day.ends_with("\n>   stop\n"));
}

#[test]
fn charge_limit_alone_switches_the_energy_test_off() {
    let case = case("charge", true);
    let mut fake = Fake::new(&ENERGIES, &DISTANCES);
    let summary = run(&case, &settings(None, Some("0.005"), 40), &mut fake, &mut |_| {}).unwrap();
    // The distance is below the limit in iteration 3, and three values are there by then.
    assert_eq!((summary.end, summary.iterations.len()), (End::Converged, 3));
    assert_eq!(summary.iterations[2].charge_test.words(), "1 0.005 -.0040000");
    assert!(fake.calls.iter().all(|c| c.1), "in1c selects the complex versions");
    assert!(std::fs::read_to_string(format!("{case}.in1c"))
        .unwrap()
        .contains(" Old "));
}

#[test]
fn both_limits_must_be_met() {
    let case = case("both", false);
    let mut fake = Fake::new(&ENERGIES, &DISTANCES);
    let s = settings(Some("0.0001"), Some("0.000005"), 40);
    let summary = run(&case, &s, &mut fake, &mut |_| {}).unwrap();
    assert_eq!((summary.end, summary.iterations.len()), (End::Converged, 6));
}

#[test]
fn iterations_run_out() {
    let case = case("limit", false);
    let mut fake = Fake::new(&ENERGIES, &DISTANCES);
    let summary = run(
        &case,
        &settings(Some("0.0001"), Some("0.000005"), 5),
        &mut fake,
        &mut |_| {},
    )
    .unwrap();
    assert_eq!((summary.end, summary.iterations.len()), (End::ChargeNotConverged, 5));
    let day = std::fs::read_to_string(format!("{case}.dayfile")).unwrap();
    assert!(
        day.ends_with("\n>   charge in SCF NOT CONVERGED\n\n>   stop\n"),
        "{day}"
    );

    let case = self::case("limit2", false);
    let mut fake = Fake::new(&ENERGIES, &DISTANCES);
    let summary = run(
        &case,
        &settings(Some("0.0001"), Some("0.000005"), 3),
        &mut fake,
        &mut |_| {},
    )
    .unwrap();
    assert_eq!(summary.end, End::EnergyNotConverged);
}

#[test]
fn a_stop_file_ends_the_run_after_the_iteration() {
    let case = case("stop", false);
    let mut fake = Fake::new(&ENERGIES, &DISTANCES);
    fake.stop_after = Some(2);
    let summary = run(&case, &settings(None, None, 40), &mut fake, &mut |_| {}).unwrap();
    assert_eq!((summary.end, summary.iterations.len()), (End::Stopped, 2));
    assert!(!PathBuf::from(&case).parent().unwrap().join(".stop").exists());
}

#[test]
fn a_failing_program_ends_the_run_with_its_error() {
    let case = case("fail", false);
    let mut fake = Fake::new(&ENERGIES, &DISTANCES);
    fake.fail_at = Some((1, Step::Lapw2));
    let error = run(&case, &settings(None, None, 40), &mut fake, &mut |_| {}).unwrap_err();
    assert!(error.to_string().contains("lapw2 fails"));
    assert_eq!(fake.calls.len(), 8);
    let day = std::fs::read_to_string(format!("{case}.dayfile")).unwrap();
    assert!(day.contains(">   stop error: ") && day.contains("lapw2 fails"));
}

#[test]
fn starts_from_the_kept_density_and_refuses_without_any() {
    let case = case("start", false);
    std::fs::rename(format!("{case}.clmsum"), format!("{case}.clmsum_old")).unwrap();
    let mut fake = Fake::new(&ENERGIES, &DISTANCES);
    let summary = run(&case, &settings(None, None, 1), &mut fake, &mut |_| {}).unwrap();
    assert_eq!(summary.end, End::EnergyNotConverged);

    let case = self::case("none", false);
    std::fs::remove_file(format!("{case}.clmsum")).unwrap();
    let mut fake = Fake::new(&ENERGIES, &DISTANCES);
    let error = run(&case, &settings(None, None, 1), &mut fake, &mut |_| {}).unwrap_err();
    assert!(error.to_string().contains("clmsum"));
    assert!(fake.calls.is_empty());
    assert!(run(&case, &settings(Some("1e-5"), None, 1), &mut fake, &mut |_| {}).is_err());
}

/// With the file `.lcore` the core densities are superposed after `lcore` in every iteration: `case.clmcor` is
/// gone before the mixer runs, and the record notes the first and the last plane wave of `case.clmsc`.
#[test]
fn core_densities_are_superposed_when_the_mark_is_there() {
    let case = case("superposed", false);
    std::fs::write(PathBuf::from(&case).parent().unwrap().join(".lcore"), "").unwrap();
    let mut fake = Fake::new(&ENERGIES, &DISTANCES);
    let summary = run(&case, &settings(None, None, 2), &mut fake, &mut |_| ()).unwrap();
    assert_eq!(summary.iterations.len(), 2);
    let order = [
        Step::Lapw0,
        Step::Lapw1,
        Step::Lapw2,
        Step::Lcore,
        Step::CoreSuperposition,
        Step::Mixer,
    ];
    assert!(fake.calls.chunks(6).all(|c| c.iter().map(|x| x.0).eq(order)));
    assert!(!PathBuf::from(format!("{case}.clmcor")).exists());
    let scf = std::fs::read_to_string(format!("{case}.scf")).unwrap();
    let note = "lcore 2\n:LCORE   core superposition due to .lcore file\n         First and last fourier coefficient \
                of PW representation:\n    0    0    0 0.200E+01\n   10    0    0 0.200E-09\n:DIS";
    assert!(scf.contains(note), "{scf}");
    let dayfile = std::fs::read_to_string(format!("{case}.dayfile")).unwrap();
    assert!(dayfile.contains(">   dstart -lcore\t("), "{dayfile}");
}

/// A spin-polarized calculation: `lapw1`, `lapw2`, `lcore` (and the superposition of the core densities) run
/// for spin up and then for spin down, the potentials and densities of both spins are kept, the record takes
/// the files of both spins, and the Fermi energy for `lapw1` is that of spin up.
#[test]
fn a_spin_polarized_cycle_runs_the_programs_for_both_spins() {
    let case = case("spin", false);
    std::fs::write(PathBuf::from(&case).parent().unwrap().join(".lcore"), "").unwrap();
    std::fs::write(format!("{case}.clmup"), "up 0\n").unwrap();
    std::fs::write(format!("{case}.clmdn"), "dn 0\n").unwrap();
    let mut fake = Fake::new(&ENERGIES, &DISTANCES);
    let settings = Settings {
        spin_polarized: true,
        ..settings(None, None, 2)
    };
    let summary = run(&case, &settings, &mut fake, &mut |_| ()).unwrap();
    assert_eq!(summary.iterations.len(), 2);
    let (up, down) = (Some(Spin::Up), Some(Spin::Down));
    let order = [
        (Step::Lapw0, None),
        (Step::Lapw1, up),
        (Step::Lapw1, down),
        (Step::Lapw2, up),
        (Step::Lapw2, down),
        (Step::Lcore, up),
        (Step::Lcore, down),
        (Step::CoreSuperposition, up),
        (Step::CoreSuperposition, down),
        (Step::Mixer, None),
    ];
    assert_eq!(fake.spins.len(), 20);
    assert!(fake.spins.chunks(10).all(|c| c == order), "{:?}", fake.spins);
    let text = |ending: &str| std::fs::read_to_string(format!("{case}.{ending}")).unwrap();
    assert_eq!(text("vspup_old"), "potential up 1\n");
    assert_eq!(text("clmup_old"), "up 0\n");
    assert_eq!(text("clmdn_old"), "dn 0\n");
    assert_eq!(text("clmsum_old"), "density 1\n");
    for gone in ["clmcorup", "clmcordn"] {
        assert!(!PathBuf::from(format!("{case}.{gone}")).exists(), "{gone}");
    }
    let scf = text("scf");
    let record = ":ITE002: 2. ITERATION\nlapw1 up 2\nlapw1 dn 2\nlapw2 up 2\n:FER  : F E R M I - ENERGY(TETRAH.M.)=   \
                  0.2000000000\nlapw2 dn 2\n:FER  : F E R M I - ENERGY(TETRAH.M.)=   0.9000000000\nlcore up 2\n\
                  :LCORE   core superposition due to .lcore file\n         First and last fourier coefficient of PW \
                  representation:\n    0    0    0 0.200E+01\n   10    0    0 0.200E-09\nlcore dn 2\n:DIS";
    assert!(scf.contains(record), "{scf}");
    let in1 = text("in1");
    let first = in1.lines().next().unwrap();
    assert!(first.contains("0.2000000000") && !first.contains("0.9"), "{first}");
    let dayfile = text("dayfile");
    for line in [
        ">   lapw1 -up\t(",
        ">   lapw2 -dn\t(",
        ">   lcore -up\t(",
        ">   dstart -lcore -dn\t(",
    ] {
        assert!(dayfile.contains(line), "{line}: {dayfile}");
    }
}

/// A fixed spin moment: the order of `runfsm_lapw`, with the input of `lapw2` and the eigenvalues exchanged
/// around each call, and the input of `lapw2` as it was at the end.
#[test]
fn a_fixed_moment_runs_lapw2_of_each_spin_with_its_own_electrons() {
    let case = case("fsm", false);
    std::fs::write(format!("{case}.clmup"), "up 0\n").unwrap();
    std::fs::write(format!("{case}.clmdn"), "dn 0\n").unwrap();
    let in2 = "TOT\n  -9.0   8.0   0.50 0.05  1   EMIN, NE, ESEPERMIN, ESEPER0, iqtlsave\nTETRA\n";
    std::fs::write(format!("{case}.in2"), in2).unwrap();
    std::fs::write(format!("{case}.energyup"), "eigenvalues up\n").unwrap();
    std::fs::write(format!("{case}.energydn"), "eigenvalues dn\n").unwrap();
    let mut fake = Fake::new(&ENERGIES, &DISTANCES);
    let fixed = Settings {
        spin_polarized: true,
        fixed_moment: Some("1.5".into()),
        ..settings(None, None, 1)
    };
    run(&case, &fixed, &mut fake, &mut |_| ()).unwrap();
    let (up, down) = (Some(Spin::Up), Some(Spin::Down));
    let order = [
        (Step::Lapw0, None),
        (Step::Lapw1, up),
        (Step::Lapw2, up),
        (Step::Lapw1, down),
        (Step::Lapw2, down),
        (Step::Lcore, up),
        (Step::Lcore, down),
        (Step::Mixer, None),
    ];
    assert_eq!(fake.spins, order);
    let text = |ending: &str| std::fs::read_to_string(format!("{case}.{ending}")).unwrap();
    assert_eq!(text("in2"), in2);
    assert_eq!(text("in2_fsm"), in2);
    assert!(
        text("in2up").contains("      -9.0      9.5     0.50 0.05      1 "),
        "{}",
        text("in2up")
    );
    assert!(
        text("in2dn").contains("      -9.0      6.5     0.50 0.05      1 "),
        "{}",
        text("in2dn")
    );
    assert_eq!(text("energyUP"), "eigenvalues up 1\n");
    assert_eq!(text("energyDN"), "eigenvalues dn 1\n");
    assert_eq!(text("energyup"), "eigenvalues up 1\n");

    // without two spins there is nothing to fix
    let alone = Settings {
        fixed_moment: Some("1.5".into()),
        ..settings(None, None, 1)
    };
    let refused = run(&case, &alone, &mut Fake::new(&ENERGIES, &DISTANCES), &mut |_| ()).unwrap_err();
    assert!(
        refused.to_string().contains("needs a spin-polarized calculation"),
        "{refused}"
    );
}

/// An antiferromagnet: the order of `runafm_lapw`. `lapw1` and `lapw2` run for spin up only, spin down is made
/// from spin up after `lapw2` and once more after the mixer, the eigenvalues of spin up stand for both spins,
/// and the record has no part of `lapw1` for spin down.
#[test]
fn an_antiferromagnet_runs_lapw1_and_lapw2_for_one_spin() {
    let case = case("afm", false);
    std::fs::write(format!("{case}.clmup"), "up 0\n").unwrap();
    std::fs::write(format!("{case}.clmdn"), "dn 0\n").unwrap();
    std::fs::write(format!("{case}.energyup"), "eigenvalues up\n").unwrap();
    std::fs::write(format!("{case}.scf1dn"), "left by an earlier calculation\n").unwrap();
    let afm = Settings {
        spin_polarized: true,
        antiferromagnetic: true,
        ..settings(None, None, 2)
    };
    // the rules are needed
    let refused = run(&case, &afm, &mut Fake::new(&ENERGIES, &DISTANCES), &mut |_| ()).unwrap_err();
    assert!(
        refused.to_string().contains("a.inclmcopy is missing or empty"),
        "{refused}"
    );
    std::fs::write(format!("{case}.inclmcopy"), "rules\n").unwrap();
    // and a fixed moment contradicts the symmetry
    let both = Settings {
        fixed_moment: Some("1".into()),
        ..afm.clone()
    };
    let refused = run(&case, &both, &mut Fake::new(&ENERGIES, &DISTANCES), &mut |_| ()).unwrap_err();
    assert!(refused.to_string().contains("zero by symmetry"), "{refused}");

    let mut fake = Fake::new(&ENERGIES, &DISTANCES);
    let summary = run(&case, &afm, &mut fake, &mut |_| ()).unwrap();
    assert_eq!(summary.iterations.len(), 2);
    let (up, down) = (Some(Spin::Up), Some(Spin::Down));
    let order = [
        (Step::Lapw0, None),
        (Step::Lapw1, up),
        (Step::Lapw2, up),
        (Step::SpinDown, None),
        (Step::Lcore, up),
        (Step::Lcore, down),
        (Step::Mixer, None),
        (Step::SpinDownTotal, None),
    ];
    assert_eq!(fake.spins.len(), 16);
    assert!(fake.spins.chunks(8).all(|c| c == order), "{:?}", fake.spins);
    let text = |ending: &str| std::fs::read_to_string(format!("{case}.{ending}")).unwrap();
    assert_eq!(text("energydn"), "eigenvalues up 2\n");
    assert_eq!(text("clmdn"), "dn 2\n");
    assert_eq!(text("clmdn_old"), "dn 1\n");
    assert_eq!(text("vspup_old"), "potential up 2\n");
    let scf = text("scf");
    assert!(scf.contains("lapw1 up 2\nlapw2 up 2\n"), "{scf}");
    assert_eq!(
        scf.matches("lapw2 up 2\n").count(),
        2,
        "the record of spin down is that of spin up: {scf}"
    );
    assert!(!scf.contains("left by an earlier calculation"), "{scf}");
    assert!(text("in1").contains(" 0.2000000000  (WFFIL"), "{}", text("in1"));
    let dayfile = text("dayfile");
    assert!(
        dayfile.contains(">   clmcopy\t(") && dayfile.contains(">   clmcopy -sum\t("),
        "{dayfile}"
    );
}

#[test]
fn forces_are_tested_before_a_cycle_and_then_made_total() {
    let case = case("forces", false);
    std::fs::write(format!("{case}.struct"), "title\nP   LATTICE,NONEQUIV.ATOMS:  1\n").unwrap();
    // an earlier run left the mode FOR: a run with a test of the forces starts without it
    std::fs::write(format!("{case}.in2"), "FOR             (TOT,FOR,QTL,EFG,FERMI)\nrest\n").unwrap();
    let energies = [
        "-10.00000000",
        "-10.10000000",
        "-10.10000100",
        "-10.10000100",
        "-10.10000100",
        "-10.10000100",
    ];
    let mut fake = Fake::new(&energies, &DISTANCES);
    fake.forces = Some(vec!["30.000", "12.000", "11.500", "11.900", "11.800", "11.812345"]);
    let settings = Settings {
        iterations: 10,
        command: "test".into(),
        version: "WienX test".into(),
        ..Settings::with_limits(Some("0.0001".into()), None, Some("0.5".into()))
    };
    let summary = run(&case, &settings, &mut fake, &mut |_| {}).expect("cycle");
    // the energy has settled after the fourth cycle; before the fifth the forces 12, 11.5, 11.9 are tested:
    // (0.1 + 0.4) / 2 = 0.25 is below the limit, and the fifth cycle runs with total forces
    assert_eq!(fake.modes, ["TOT", "TOT", "TOT", "TOT", "FOR"]);
    assert_eq!((summary.end, summary.iterations.len()), (End::Converged, 5));
    let tests: Vec<Option<bool>> = summary
        .iterations
        .iter()
        .map(|i| i.force_test.as_ref().map(|t| t.converged))
        .collect();
    assert_eq!(tests, [None, None, None, None, Some(true)]);
    assert!(summary.iterations[4].total_forces && !summary.iterations[3].total_forces);
    assert!(summary.iterations[4].forces[0].total);
    assert_eq!(summary.iterations[4].forces[0].local[3], 11.8);
    assert!(std::fs::read_to_string(format!("{case}.in2"))
        .unwrap()
        .starts_with("FOR "));
    let dayfile = std::fs::read_to_string(format!("{case}.dayfile")).unwrap();
    assert!(dayfile.contains(":FORCE convergence: 1 0.5 0 XCO"), "{dayfile}");
    assert!(dayfile.contains("ec cc fc and str_conv 1 1 0 1"), "{dayfile}");

    // too few iterations for the forces: the end says so
    let case = self::case("forces_short", false);
    std::fs::write(format!("{case}.struct"), "title\nP   LATTICE,NONEQUIV.ATOMS:  1\n").unwrap();
    std::fs::write(format!("{case}.in2"), "TOT             (TOT,FOR,QTL,EFG,FERMI)\nrest\n").unwrap();
    let mut fake = Fake::new(&energies, &DISTANCES);
    fake.forces = Some(vec!["30.000", "12.000", "11.500", "11.900", "11.800", "11.812345"]);
    let short = Settings {
        force: Some("0.2".into()),
        iterations: 5,
        ..settings.clone()
    };
    let summary = run(&case, &short, &mut fake, &mut |_| {}).expect("cycle");
    assert_eq!(summary.end, End::ForceNotConverged);
    assert_eq!(
        summary.iterations[4].force_test.as_ref().map(|t| t.words()).as_deref(),
        Some("0 0.2 .250 ZCO")
    );
    assert!(std::fs::read_to_string(format!("{case}.in2"))
        .unwrap()
        .starts_with("TOT "));

    // no force from lapw0: the test cannot be made
    let case = self::case("forces_none", false);
    std::fs::write(format!("{case}.struct"), "title\nP   LATTICE,NONEQUIV.ATOMS:  1\n").unwrap();
    std::fs::write(format!("{case}.in2"), "TOT             (TOT,FOR,QTL,EFG,FERMI)\nrest\n").unwrap();
    let mut fake = Fake::new(&energies, &DISTANCES);
    let error = run(&case, &settings, &mut fake, &mut |_| {}).expect_err("no forces");
    assert!(error.to_string().contains("Forces not present"), "{error}");
}

/// An orbital potential: while there is no density matrix `orb` is left out and the history of the mixer is
/// dropped after the iteration; from then on `orb` runs for both spins after `lapw0`, the mixed matrices of
/// the iteration before are kept as the old ones, those of `lapw2` are kept beside the mixed ones, and the
/// record takes what `orb` printed.
#[test]
fn an_orbital_potential_starts_with_an_iteration_without_it() {
    let case = case("orbital", false);
    std::fs::write(format!("{case}.clmup"), "up 0\n").unwrap();
    std::fs::write(format!("{case}.clmdn"), "dn 0\n").unwrap();
    let orbital = Settings {
        spin_polarized: true,
        orbital: true,
        ..settings(None, None, 3)
    };
    // without the inputs that name the shells the run does not start
    let refused = run(&case, &orbital, &mut Fake::new(&ENERGIES, &DISTANCES), &mut |_| ()).unwrap_err();
    assert!(refused.to_string().contains("a.inorb is missing"), "{refused}");
    std::fs::write(format!("{case}.inorb"), "shells\n").unwrap();
    std::fs::write(format!("{case}.indm"), "shells\n").unwrap();
    // a potential and a record of orb left by an earlier run must not be used
    std::fs::write(format!("{case}.vorbup"), "stale\n").unwrap();
    std::fs::write(format!("{case}.scforbup"), ":EORB:   9.0\n").unwrap();
    let mut fake = Fake::new(&ENERGIES, &DISTANCES);
    let summary = run(&case, &orbital, &mut fake, &mut |_| ()).unwrap();
    assert_eq!(summary.iterations.len(), 3);
    let (up, down) = (Some(Spin::Up), Some(Spin::Down));
    let rest = [
        (Step::Lapw1, up),
        (Step::Lapw1, down),
        (Step::Lapw2, up),
        (Step::Lapw2, down),
        (Step::Lcore, up),
        (Step::Lcore, down),
        (Step::Mixer, None),
    ];
    let mut order = vec![(Step::Lapw0, None)];
    order.extend(rest);
    for _ in 0..2 {
        order.extend([(Step::Lapw0, None), (Step::Orb, up), (Step::Orb, down)]);
        order.extend(rest);
    }
    assert_eq!(fake.spins, order);
    let text = |ending: &str| std::fs::read_to_string(format!("{case}.{ending}")).unwrap();
    assert_eq!(text("dmatup_old"), "mixed up 2\n");
    assert_eq!(text("dmatdn_unmixed"), "from lapw2 dn 3\n");
    assert_eq!(text("dmatup"), "mixed up 3\n");
    // the history of the mixer was dropped after the first iteration only
    assert_eq!(text("broyd1"), "history 3\n");
    let record = text("scf");
    assert_eq!(record.matches(":EORB:   0.5").count(), 4);
    assert!(!record.contains("9.0") && !record.contains("orb up 1"));
    assert!(record.find("orb dn 2").unwrap() < record.find("lapw1 up 2").unwrap());
    let dayfile = text("dayfile");
    assert!(dayfile.contains("no density matrix yet") && dayfile.contains(">   lapw1 -up -orb"));
    assert!(dayfile.contains(">   mixer -orb") && dayfile.contains(">   orb -dn"));

    // what does not go with it
    for (settings, word) in [
        (
            Settings {
                spin_polarized: false,
                ..orbital.clone()
            },
            "spin-polarized",
        ),
        (
            Settings {
                fixed_moment: Some("1.0".into()),
                ..orbital.clone()
            },
            "fixed spin moment",
        ),
        (
            Settings {
                force: Some("1".into()),
                ..orbital.clone()
            },
            "forces",
        ),
    ] {
        let e = run(&case, &settings, &mut Fake::new(&ENERGIES, &DISTANCES), &mut |_| ()).unwrap_err();
        assert!(e.to_string().contains(word), "{e}");
    }
}
