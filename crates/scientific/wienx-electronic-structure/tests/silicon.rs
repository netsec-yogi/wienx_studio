//! The atomic part of `lapw1` for the silicon reference case, against a dump of the original program.

use wienx_core::radial_file::{read_nonspherical, read_spherical};
use wienx_electronic_structure::lapw::{atomic, input};
use wienx_potential::System;

fn reference(name: &str) -> String {
    let path = format!("{}/../../../validation/{name}", env!("CARGO_MANIFEST_DIR"));
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

/// Numbers in one notation (a zero without its sign), everything else as written.
fn tokens(text: &str) -> Vec<String> {
    text.split_whitespace()
        .map(|t| {
            t.parse::<f64>()
                .map_or_else(|_| t.to_string(), |v| format!("{:e}", v + 0.0))
        })
        .collect()
}

/// Every number that the instrumented original prints after `ATPAR` (linearization energies, boundary values,
/// local-orbital coefficients, Gaunt coefficients, radial integrals) and the lines it writes to `case.scf1`.
#[test]
fn atomic_part_is_identical_to_the_original() {
    let structure: wienx_crystal::Structure = reference("reference/si/si.struct").parse().expect("struct");
    let system = System::new(&structure).expect("system");
    let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
    let given = input::read(&reference("reference/si/si.in1"), 1).expect("in1");
    let (_, vsp) = read_spherical(&reference("reference/si/si.vsp"), &points).expect("vsp");
    let vns = read_nonspherical(&reference("reference/si/si.vns"), &points).expect("vns");
    let basis = atomic::atomic(&system, &given, true, &vsp, vns.as_deref()).expect("basis");
    // The original prints the logical flags as T and F.
    let golden = reference("golden/lapw1_si.atpar");
    let (ours, theirs) = (tokens(&atomic::dump(&basis)), tokens(&golden));
    assert_eq!(ours.len(), theirs.len());
    let mut flags = false;
    for (i, (a, b)) in ours.iter().zip(&theirs).enumerate() {
        if a == "LAPW" {
            flags = true;
        } else if a == "U" {
            flags = false;
        }
        let b = match (flags, b.as_str()) {
            (true, "T") => "1e0",
            (true, "F") => "0e0",
            _ => b,
        };
        assert_eq!(a, b, "item {i}");
    }
    assert_eq!(basis.scf, reference("golden/lapw1_si.scf1"));
    assert_eq!((basis.angular, basis.lnsmax, basis.local_orbitals), (11, 6, 8));
}

/// The payloads of the records of a Fortran sequential file.
fn records(name: &str) -> Vec<Vec<u8>> {
    let path = format!("{}/../../../validation/{name}", env!("CARGO_MANIFEST_DIR"));
    let data = std::fs::read(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut out = Vec::new();
    let mut at = 0;
    while at < data.len() {
        let n = u32::from_le_bytes(data[at..at + 4].try_into().expect("marker")) as usize;
        out.push(data[at + 4..at + 4 + n].to_vec());
        at += n + 8;
    }
    out
}

fn numbers(record: &[u8]) -> Vec<f64> {
    record
        .as_chunks::<8>()
        .0
        .iter()
        .map(|c| f64::from_le_bytes(*c))
        .collect()
}

/// Overlap and Hamiltonian of two k-points with `R-MT*K-MAX = 4`, against the matrices that the original writes
/// when unit 12 is in its def file (built without the `omp simd` directives of `hamilt.F`). The overlap must be
/// identical; the Hamiltonian contains sums that the original leaves to BLAS and agrees to rounding (D-021).
fn matrices_agree<T: wienx_electronic_structure::lapw::element::Element>(golden: &str) {
    use wienx_electronic_structure::lapw::hamiltonian::{add_nonspherical, spherical};
    use wienx_electronic_structure::lapw::lattice::Geometry;
    use wienx_electronic_structure::lapw::warp::{read_coefficients, Warp};
    use wienx_electronic_structure::lapw::waves;

    let structure: wienx_crystal::Structure = reference("reference/si/si.struct").parse().expect("struct");
    let geometry = Geometry::new(&structure).expect("geometry");
    geometry.check_spheres().expect("spheres");
    let system = System::new(&structure).expect("system");
    let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
    let in1 = reference("reference/si/si.in1");
    let mut lines: Vec<String> = in1.lines().map(str::to_string).collect();
    lines[1].replace_range(..6, "  4.00");
    let given = input::read(&(lines.join("\n") + "\n"), 1).expect("in1");
    let (_, vsp) = read_spherical(&reference("reference/si/si.vsp"), &points).expect("vsp");
    let vns_text = reference("reference/si/si.vns");
    let vns = read_nonspherical(&vns_text, &points).expect("vns");
    let mut basis = atomic::atomic(&system, &given, true, &vsp, vns.as_deref()).expect("basis");
    basis.round_apw_energies();
    let warp = Warp::<T>::new(&structure, &read_coefficients(&vns_text).expect("coefficients"));
    let rkm = given.rkmax / geometry.rmt[0];
    let theirs = records(golden);
    let width = if T::COMPLEX { 2 } else { 1 };
    let mut carry = waves::Carry::default();
    let mut at = 0;
    for (k, size) in [([0.0, 0.0, 0.0], 35), ([1.0 / 7.0, 2.0 / 7.0, 3.0 / 7.0], 40)] {
        let w = waves::waves(&geometry, &basis, rkm, k, T::COMPLEX, &mut carry).expect("waves");
        let mut m = spherical(&geometry, &basis, &w, &warp).expect("matrices");
        add_nonspherical(&mut m, &geometry, &basis, &w).expect("non-spherical part");
        assert_eq!(m.size, size);
        assert_eq!(theirs[at], (size as u32).to_le_bytes());
        let mut largest = 0.0f64;
        let mut worst = 0.0f64;
        for i in 0..size {
            let s = numbers(&theirs[at + 1 + i]);
            assert_eq!(s.len(), width * (i + 1));
            for j in 0..=i {
                let ours = m.s(j, i);
                assert_eq!(ours.re(), s[width * j], "overlap {j} {i}");
                if T::COMPLEX {
                    assert_eq!(ours.im(), s[width * j + 1], "overlap {j} {i}");
                }
            }
            let h = numbers(&theirs[at + 1 + size + i]);
            assert_eq!(h.len(), width * (size - i));
            for j in i..size {
                let ours = m.h(j, i);
                let (re, im) = (
                    h[width * (j - i)],
                    if T::COMPLEX { h[width * (j - i) + 1] } else { 0.0 },
                );
                largest = largest.max(re.abs()).max(im.abs());
                worst = worst.max((ours.re() - re).abs()).max((ours.im() - im).abs());
            }
        }
        assert!(
            worst <= 1e-13 * largest,
            "Hamiltonian differs by {worst:e}, largest element {largest:e}"
        );
        at += 1 + 2 * size;
    }
    assert_eq!(at, theirs.len());
    assert!(!carry.cut);
}

#[test]
fn real_matrices_agree_with_the_original() {
    matrices_agree::<f64>("golden/lapw1_si_rk4.ham");
}

#[test]
fn complex_matrices_agree_with_the_original() {
    matrices_agree::<num_complex::Complex64>("golden/lapw1_si_rk4.hamc");
}

/// Full Hermitian matrices (H, S) of the two k-points above, as complex numbers.
fn full_matrices<T: wienx_electronic_structure::lapw::element::Element>(
) -> Vec<(usize, Vec<num_complex::Complex64>, Vec<num_complex::Complex64>)> {
    use num_complex::Complex64;
    use wienx_electronic_structure::lapw::hamiltonian::{add_nonspherical, spherical};
    use wienx_electronic_structure::lapw::lattice::Geometry;
    use wienx_electronic_structure::lapw::warp::{read_coefficients, Warp};
    use wienx_electronic_structure::lapw::waves;

    let structure: wienx_crystal::Structure = reference("reference/si/si.struct").parse().expect("struct");
    let geometry = Geometry::new(&structure).expect("geometry");
    let system = System::new(&structure).expect("system");
    let points: Vec<usize> = system.atoms.iter().map(|a| a.points).collect();
    let in1 = reference("reference/si/si.in1");
    let mut lines: Vec<String> = in1.lines().map(str::to_string).collect();
    lines[1].replace_range(..6, "  4.00");
    let given = input::read(&(lines.join("\n") + "\n"), 1).expect("in1");
    let (_, vsp) = read_spherical(&reference("reference/si/si.vsp"), &points).expect("vsp");
    let vns_text = reference("reference/si/si.vns");
    let vns = read_nonspherical(&vns_text, &points).expect("vns");
    let mut basis = atomic::atomic(&system, &given, true, &vsp, vns.as_deref()).expect("basis");
    basis.round_apw_energies();
    let warp = Warp::<T>::new(&structure, &read_coefficients(&vns_text).expect("coefficients"));
    let rkm = given.rkmax / geometry.rmt[0];
    let mut carry = waves::Carry::default();
    let mut out = Vec::new();
    for k in [[0.0, 0.0, 0.0], [1.0 / 7.0, 2.0 / 7.0, 3.0 / 7.0]] {
        let w = waves::waves(&geometry, &basis, rkm, k, T::COMPLEX, &mut carry).expect("waves");
        let mut m = spherical(&geometry, &basis, &w, &warp).expect("matrices");
        add_nonspherical(&mut m, &geometry, &basis, &w).expect("non-spherical part");
        let n = m.size;
        let (mut h, mut s) = (
            vec![Complex64::new(0.0, 0.0); n * n],
            vec![Complex64::new(0.0, 0.0); n * n],
        );
        for i in 0..n {
            for j in 0..=i {
                let (below, above) = (m.h(i, j), m.s(j, i));
                h[i * n + j] = Complex64::new(below.re(), below.im());
                h[j * n + i] = h[i * n + j].conj();
                // The vectors written belong to the conjugate of the stored overlap (see `run`).
                s[j * n + i] = Complex64::new(above.re(), -above.im());
                s[i * n + j] = s[j * n + i].conj();
            }
        }
        out.push((n, h, s));
    }
    out
}

/// The complete `lapw1` for the two k-points above: `case.scf1` and `case.nsh` identical to the original's,
/// `case.energy` with the same lines and eigenvalues within 1e-12 Ry, and every eigenvector of `case.vector`
/// solving the eigenproblem of the matrices (H as stored below the diagonal, the conjugate of S as stored above;
/// silicon has inversion symmetry, so its complex matrices are real and cannot tell the conventions apart: that is
/// checked with GaAs in `validation/compare_lapw1.py`).
fn complete_run_agrees<T: wienx_electronic_structure::lapw::element::Element>(golden_energy: &str) {
    use num_complex::Complex64;
    use wienx_electronic_structure::lapw::run::{run, Request};

    let structure: wienx_crystal::Structure = reference("reference/si/si.struct").parse().expect("struct");
    let in1 = reference("reference/si/si.in1");
    let mut lines: Vec<String> = in1.lines().map(str::to_string).collect();
    lines[1].replace_range(..6, "  4.00");
    let in1 = lines.join("\n") + "\n";
    let request = Request {
        structure: &structure,
        in1: &in1,
        vsp: &reference("reference/si/si.vsp"),
        vns: &reference("reference/si/si.vns"),
        klist: "GAMMA              0         0         0         1  1.0\n\
                GENERAL            1         2         3         7  1.0\nEND\n",
        nohns: false,
        above: None,
        at_once: wienx_electronic_structure::lapw::run::AtOnce::ONE,
        vorb: None,
    };
    let out = run(&request, T::COMPLEX).expect("lapw1");
    assert_eq!((out.k_points, out.eigenvalues.clone()), (2, vec![15, 17]));
    // Several k-points at the same time change nothing: with room for all of them, with room for two of five,
    // and with room for none beyond the one that is always worked on.
    {
        use wienx_electronic_structure::lapw::run::AtOnce;
        let klist = "GAMMA              0         0         0         1  1.0\n\
                     GENERAL            1         2         3         7  1.0\n\
                     THIRD              1         1         3         7  1.0\n\
                     FOURTH             0         2         5         7  1.0\n\
                     FIFTH              3         3         3         7  1.0\nEND\n";
        let five = Request { klist, ..request };
        let one_by_one = run(&five, T::COMPLEX).expect("one by one");
        assert_eq!(one_by_one.k_points, 5);
        let largest = (one_by_one.energy.lines())
            .filter(|l| l.len() > 79 && l[..57].matches('E').count() == 3)
            .map(|l| l[67..73].trim().parse::<usize>().expect("matrix size"))
            .max()
            .expect("k-points");
        for (threads, matrices) in [(4, 100), (8, 2), (3, 0)] {
            let at_once = AtOnce {
                threads,
                matrix_bytes: matrices * AtOnce::bytes(largest, T::COMPLEX),
            };
            let together = run(&Request { at_once, ..five }, T::COMPLEX).expect("together");
            assert!(
                together == one_by_one,
                "{threads} threads, room for {matrices} matrices"
            );
        }
    }
    // Written to a file k-point by k-point, the vectors are the same bytes; and read from the file one k-point
    // at a time, the same k-points as from memory.
    {
        use wienx_electronic_structure::lapw::run::run_into;
        use wienx_electronic_structure::valence::vector::{Reader, Source};
        let path = std::env::temp_dir().join(format!(
            "wienx-lapw1-vector-{}-{}",
            std::process::id(),
            if T::COMPLEX { "complex" } else { "real" }
        ));
        let mut file = std::fs::File::create(&path).expect("file");
        let streamed = run_into(&request, T::COMPLEX, &mut file).expect("lapw1 to a file");
        drop(file);
        assert!(streamed.vector.is_empty());
        assert_eq!(streamed.energy, out.energy);
        assert!(std::fs::read(&path).expect("read") == out.vector, "case.vector differs");
        let (mut memory, head) = Reader::new(&out.vector, 1, T::COMPLEX).expect("memory");
        let (mut disk, head_of_file) = Reader::new(Source::File(&path), 1, T::COMPLEX).expect("disk");
        assert_eq!(head, head_of_file);
        let mut points = 0;
        loop {
            let (a, b) = (memory.next_point().expect("memory"), disk.next_point().expect("disk"));
            assert_eq!(a, b);
            if a.is_none() {
                break;
            }
            points += 1;
        }
        assert_eq!(points, 2);
        let _ = std::fs::remove_file(&path);
    }
    assert_eq!(out.scf, reference("golden/lapw1_si_rk4.scf1"));
    let path = format!(
        "{}/../../../validation/golden/lapw1_si_rk4.nsh",
        env!("CARGO_MANIFEST_DIR")
    );
    assert!(out.nsh == std::fs::read(path).expect("nsh"), "case.nsh differs");

    let golden = reference(golden_energy);
    let (ours, theirs): (Vec<&str>, Vec<&str>) = (out.energy.lines().collect(), golden.lines().collect());
    assert_eq!(ours.len(), theirs.len());
    let mut values = Vec::new();
    for (a, b) in ours.iter().zip(&theirs) {
        let (x, y): (Vec<&str>, Vec<&str>) = (a.split_whitespace().collect(), b.split_whitespace().collect());
        if x.len() == 2 && a.len() < 40 {
            assert_eq!(x[0], y[0]);
            let (p, q): (f64, f64) = (x[1].parse().expect("number"), y[1].parse().expect("number"));
            assert!((p - q).abs() < 1e-12, "eigenvalue {p} against {q}");
            values.push(p);
        } else {
            assert_eq!(a, b);
        }
    }
    assert_eq!(values.len(), 32);

    // case.vector: two records per atom, then per k-point a header, the plane waves, and per eigenvalue its
    // number and energy followed by the coefficients.
    let mut list = Vec::new();
    let mut at = 0;
    while at < out.vector.len() {
        let n = u32::from_le_bytes(out.vector[at..at + 4].try_into().expect("marker")) as usize;
        list.push(&out.vector[at + 4..at + 4 + n]);
        at += n + 8;
    }
    let mut at = 2;
    let mut seen = 0;
    for ((size, h, s), count) in full_matrices::<T>().into_iter().zip(out.eigenvalues.clone()) {
        assert_eq!(list[at + 1].len(), 12 * size);
        for state in 0..count {
            let head = list[at + 2 + 2 * state];
            assert_eq!(
                i32::from_le_bytes(head[..4].try_into().expect("number")),
                state as i32 + 1
            );
            let e = f64::from_le_bytes(head[4..12].try_into().expect("energy"));
            assert!((e - values[seen + state]).abs() < 1e-14);
            let raw = numbers(list[at + 3 + 2 * state]);
            let z: Vec<Complex64> = if T::COMPLEX {
                raw.chunks(2).map(|c| Complex64::new(c[0], c[1])).collect()
            } else {
                raw.iter().map(|&v| Complex64::new(v, 0.0)).collect()
            };
            assert_eq!(z.len(), size);
            let mut norm = Complex64::new(0.0, 0.0);
            let mut residual = 0.0f64;
            for i in 0..size {
                let hz: Complex64 = (0..size).map(|j| h[i * size + j] * z[j]).sum();
                let sz: Complex64 = (0..size).map(|j| s[i * size + j] * z[j]).sum();
                residual = residual.max((hz - e * sz).norm());
                norm += z[i].conj() * sz;
            }
            assert!(residual < 1e-11, "residual {residual:e} of state {state}");
            assert!((norm.re - 1.0).abs() < 1e-12 && norm.im.abs() < 1e-12, "norm {norm}");
        }
        at += 2 + 2 * count;
        seen += count;
    }
    assert_eq!(at, list.len());
}

#[test]
fn complete_real_run_agrees_with_the_original() {
    complete_run_agrees::<f64>("golden/lapw1_si_rk4.energy");
}

#[test]
fn complete_complex_run_agrees_with_the_original() {
    complete_run_agrees::<num_complex::Complex64>("golden/lapw1_si_rk4.energyc");
}
