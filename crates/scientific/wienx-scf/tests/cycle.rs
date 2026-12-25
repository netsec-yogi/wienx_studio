//! The cycle with programs that only write the lines the control reads.

use std::path::PathBuf;
use wienx_core::{Error, Result};
use wienx_scf::cycle::{run, End, Event, Programs, Settings, Step};

/// Stand-ins for the programs: each call is recorded, `mixer` prints the next energy and distance of a list.
struct Fake {
    calls: Vec<(Step, bool)>,
    energies: Vec<&'static str>,
    distances: Vec<&'static str>,
    mixed: usize,
    fail_at: Option<(usize, Step)>,
    stop_after: Option<usize>,
}

impl Fake {
    fn new(energies: &[&'static str], distances: &[&'static str]) -> Self {
        Fake {
            calls: Vec::new(),
            energies: energies.to_vec(),
            distances: distances.to_vec(),
            mixed: 0,
            fail_at: None,
            stop_after: None,
        }
    }
}

impl Programs for Fake {
    fn run(&mut self, step: Step, case: &str, complex: bool) -> Result<()> {
        self.calls.push((step, complex));
        if self.fail_at == Some((self.mixed, step)) {
            return Err(Error::Invalid(format!("{} fails", step.name())));
        }
        let write = |ending: &str, text: String| std::fs::write(format!("{case}.{ending}"), text);
        let n = self.mixed + 1;
        match step {
            Step::Lapw0 => {
                write("scf0", format!(":ITE{n:03}: {n}. ITERATION\n"))?;
                write("vsp", format!("potential {n}\n"))?;
            }
            Step::Lapw1 => write("scf1", format!("lapw1 {n}\n"))?,
            Step::Lapw2 => write(
                "scf2",
                format!("lapw2 {n}\n:FER  : F E R M I - ENERGY(TETRAH.M.)=   0.{n}000000000\n"),
            )?,
            Step::Lcore => {
                write("scfc", format!("lcore {n}\n"))?;
                write("clmcor", "core in its sphere\n".into())?;
            }
            Step::CoreSuperposition => write(
                "clmsc",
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
                let text = format!(
                    ":DIS  :  CHARGE DISTANCE      (  {d} for atom    1 spin 1)      {d}\n\
                     :ENE  : ********** TOTAL ENERGY IN Ry =        {e}\n"
                );
                write("scfm", text)?;
                write("clmsum", format!("density {n}\n"))?;
                self.mixed = n;
                if self.stop_after == Some(n) {
                    let stop = PathBuf::from(case).parent().unwrap().join(".stop");
                    std::fs::write(stop, "")?;
                }
            }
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
        ..Settings::with_limits(energy.map(String::from), charge.map(String::from))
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
