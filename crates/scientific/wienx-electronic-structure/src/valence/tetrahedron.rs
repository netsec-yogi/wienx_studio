//! The tetrahedron method of P. E. Blöchl for the Fermi energy and the weights of the states (the routines `DOS`,
//! `EFERMI`, `TOTNOS`, `EFI`, `SAMFAC` and `WEIGHT` of the original).
//!
//! The number of states below an energy is accumulated on a mesh of 1000 energies from all tetrahedra and bands;
//! the Fermi energy is interpolated in the mesh cell that holds the wanted number of electrons, and the cell is
//! refined until the numbers of states at its two ends differ by less than the tolerance.

use wienx_core::{Error, Result};

/// Number of points of the energy mesh (`NP`).
const MESH: usize = 1000;
/// Tolerance in the number of states at the Fermi energy (`TOLMAX`).
pub const TOLERANCE: f64 = 1e-7;
/// Energy differences inside a tetrahedron are not taken smaller than this.
const SMALLEST: f64 = 1e-10;

/// The irreducible tetrahedra of `case.kgen`.
#[derive(Debug, Clone, PartialEq)]
pub struct Tetrahedra {
    /// Volume of one tetrahedron as a fraction of the zone.
    pub volume: f64,
    /// Multiplicity and the four corners (k-points counted from zero) of every tetrahedron.
    pub list: Vec<(i32, [usize; 4])>,
}

/// Reads `case.kgen` and checks it against the number of k-points.
///
/// # Errors
/// If the file cannot be read or belongs to another list of k-points.
pub fn read(text: &str, points: usize) -> Result<Tetrahedra> {
    let bad = |what: &str| Error::Invalid(format!("case.kgen: {what}"));
    let mut lines = text.lines();
    let header = lines.next().ok_or_else(|| bad("the file is empty"))?;
    // (2I10, E20.12, 2I10)
    let integer = |from: usize| header.get(from..from + 10).and_then(|t| t.trim().parse::<usize>().ok());
    let volume = header.get(20..40).and_then(wienx_core::fortran::read_real);
    let (Some(count), Some(tetrahedra), Some(volume), Some(record)) = (integer(0), integer(10), volume, integer(40))
    else {
        return Err(bad("cannot read the first line"));
    };
    if count != points {
        return Err(bad(&format!(
            "it is for {count} k-points, case.energy has {points}: check case.in1 and case.klist"
        )));
    }
    // The original repairs the rounding of the volume, which is one over a whole number.
    let volume = 1.0 / f64::from((1.0 / volume).round() as i32);
    // Records of 5*record integers, six to a line, every record on new lines.
    let per_record = (5 * record).div_ceil(6);
    let rest: Vec<&str> = lines.collect();
    let mut list = Vec::with_capacity(tetrahedra);
    for chunk in rest.chunks(per_record.max(1)) {
        let mut numbers = Vec::with_capacity(5 * record);
        for line in chunk {
            let mut at = 0;
            while at < line.len() && numbers.len() < 5 * record {
                let field = line.get(at..line.len().min(at + 10)).unwrap_or("");
                numbers.push(
                    field
                        .trim()
                        .parse::<i32>()
                        .map_err(|_| bad("a field is not a whole number"))?,
                );
                at += 10;
            }
        }
        for t in numbers.as_chunks::<5>().0 {
            if list.len() == tetrahedra {
                break;
            }
            let mut corners = [0; 4];
            for (c, &k) in corners.iter_mut().zip(&t[1..]) {
                if k < 1 || k as usize > points {
                    return Err(bad("a tetrahedron names a k-point that does not exist"));
                }
                *c = k as usize - 1;
            }
            list.push((t[0], corners));
        }
    }
    if list.len() != tetrahedra {
        return Err(bad("the list of tetrahedra is cut off"));
    }
    Ok(Tetrahedra { volume, list })
}

/// Conversion of a real number to an integer as the compiled original does it: towards zero, and the most
/// negative integer for a value out of range.
fn truncate(v: f64) -> i32 {
    if v > -2_147_483_649.0 && v < 2_147_483_648.0 {
        v as i32
    } else {
        i32::MIN
    }
}

/// Adds the number of states of one tetrahedron and band to the energy mesh (`TOTNOS`).
///
/// `nos` receives the part that varies with the energy, `sos` at index `i` the weight of tetrahedra that are full
/// from mesh point `i` on.
fn count_states(vol: f64, mut e: [f64; 4], emin: f64, emax: f64, nos: &mut [f64], sos: &mut [f64]) {
    let np = MESH as i32;
    if e[0].min(e[1]).min(e[2]).min(e[3]) >= emax {
        return;
    }
    if e[0].max(e[1]).max(e[2]).max(e[3]) <= emin {
        sos[0] += vol;
        return;
    }
    for i in 0..3 {
        for j in i + 1..4 {
            let (low, high) = (e[i].min(e[j]), e[i].max(e[j]));
            e[i] = low;
            e[j] = high;
        }
    }
    let mut e21 = e[1] - e[0];
    let mut e31 = e[2] - e[0];
    let mut e41 = e[3] - e[0];
    let mut e32 = e[2] - e[1];
    let mut e42 = e[3] - e[1];
    let e43 = e[3] - e[2];
    let floor = |v: &mut f64| {
        if *v < SMALLEST {
            *v = SMALLEST;
        }
    };
    let estep = (emax - emin) / f64::from(np - 1);
    let mut imin = truncate(2.0 + (e[0] - emin) / estep).max(1);
    let mut imax = truncate(1.0 + (e[1] - emin) / estep).min(np);
    let mut en = emin + estep * f64::from(imin - 1);
    if imax >= imin {
        floor(&mut e21);
        floor(&mut e31);
        floor(&mut e41);
        let a = vol / (e21 * e31 * e41);
        for i in imin..=imax {
            nos[i as usize - 1] += a * (en - e[0]).powi(3);
            en += estep;
        }
    }
    imin = (imax + 1).max(1);
    imax = truncate(1.0 + (e[2] - emin) / estep).min(np);
    if imax >= imin {
        floor(&mut e31);
        floor(&mut e41);
        floor(&mut e32);
        floor(&mut e42);
        let a = vol * e21.powi(2) / (e31 * e41);
        let b = 3.0 * vol * e21 / (e31 * e41);
        let c = 3.0 * vol / (e31 * e41);
        let d = -vol / (e32 * e41 * e31 * e42) * (e31 + e42);
        for i in imin..=imax {
            let de = en - e[1];
            nos[i as usize - 1] = nos[i as usize - 1] + a + de * (b + de * (c + d * de));
            en += estep;
        }
    }
    imin = (imax + 1).max(1);
    imax = truncate(1.0 + (e[3] - emin) / estep).min(np);
    if e43 > 0.0 {
        floor(&mut e42);
        floor(&mut e41);
        let d = vol / (e41 * e42 * e43);
        for i in imin..=imax {
            nos[i as usize - 1] = nos[i as usize - 1] + vol + d * (en - e[3]).powi(3);
            en += estep;
        }
    }
    imin = (imax + 1).max(1);
    if imin > np {
        return;
    }
    sos[imin as usize - 1] += vol;
}

/// Completes the number of states on the mesh and interpolates the energy with `electrons` states below it
/// (`EFI`). Returns that energy and the difference of the numbers of states at the ends of its mesh cell.
fn interpolate(electrons: f64, tol: f64, emin: f64, emax: f64, nos: &mut [f64], sos: &[f64]) -> Result<(f64, f64)> {
    let mut add = 0.0;
    for (n, s) in nos.iter_mut().zip(sos) {
        add += s;
        *n += add;
    }
    if nos[0] > electrons + 0.5 * tol || nos[MESH - 1] < electrons - 0.5 * tol {
        return Err(Error::Invalid(format!(
            "the Fermi energy is outside the energy range of the bands: {:.5} states below {emin:.5} Ry, {:.5} below {emax:.5} Ry, {electrons:.5} wanted",
            nos[0],
            nos[MESH - 1]
        )));
    }
    let (mut low, mut up) = (1, MESH);
    let (mut nos_low, mut nos_up) = (nos[0], nos[MESH - 1]);
    let mut found = false;
    for _ in 0..MESH {
        let ip = low + (up - low) / 2;
        let value = nos[ip - 1];
        if electrons - value > 0.0 {
            low = ip;
            nos_low = value;
        } else {
            up = ip;
            nos_up = value;
        }
        if up == low + 1 {
            found = true;
            break;
        }
    }
    if !found {
        return Err(Error::Invalid(
            "the Fermi energy was not found on the energy mesh".into(),
        ));
    }
    let estep = (emax - emin) / (MESH - 1) as f64;
    let elow = emin + (low - 1) as f64 * estep;
    let fermi = if nos_up - nos_low != 0.0 {
        elow + (electrons - nos_low) / (nos_up - nos_low) * estep
    } else {
        elow
    };
    Ok((fermi, nos_up - nos_low))
}

/// The energy below which the bands hold `electrons` states per spin (`EFERMI`).
///
/// `energies` holds `bands` values for every k-point.
///
/// # Errors
/// If the tetrahedra do not fill the zone or the energy cannot be found.
pub fn fermi_energy(electrons: f64, bands: usize, energies: &[f64], tetrahedra: &Tetrahedra) -> Result<f64> {
    let (mut emin, mut emax) = (energies[0], energies[bands - 1]);
    for &e in energies {
        emin = emin.min(e);
        emax = emax.max(e);
    }
    let de = (emax - emin) / (MESH - 1) as f64;
    emax += de;
    emin -= de;
    // The two tables lie one behind the other, as in the work array of the original.
    let mut tables = vec![0.0; 2 * MESH];
    let mut round = 0;
    loop {
        round += 1;
        tables.fill(0.0);
        let (nos, sos) = tables.split_at_mut(MESH);
        let mut sum = 0.0;
        for &(multiplicity, corners) in &tetrahedra.list {
            let vol = tetrahedra.volume * f64::from(multiplicity);
            sum += vol;
            for band in 0..bands {
                let e = corners.map(|k| energies[k * bands + band]);
                count_states(vol, e, emin, emax, nos, sos);
            }
        }
        if (sum - 1.0).abs() > 1e-5 {
            return Err(Error::Invalid(format!(
                "case.kgen: the tetrahedra fill {sum:.5} of the zone instead of all of it"
            )));
        }
        let (fermi, tol) = interpolate(electrons, TOLERANCE, emin, emax, nos, sos)?;
        if tol <= TOLERANCE {
            return Ok(fermi);
        }
        let estep = (emax - emin) / (MESH - 1) as f64;
        let ip = truncate(1.0 + (fermi - emin) / estep);
        emin += estep * f64::from(ip - 1);
        emax = emin + estep;
        if estep < 1e-8 {
            // The original prints a warning: the Fermi energy is not accurate.
            return Ok((emin + emax) / 2.0);
        }
        if ip < 1 {
            return Err(Error::Invalid(
                "cannot find the Fermi energy: the energy mesh is too fine".into(),
            ));
        }
        let ip = ip as usize;
        if electrons - tables[ip - 1] <= TOLERANCE {
            return Ok(emin);
        } else if tables[ip] - electrons <= TOLERANCE {
            return Ok(emax);
        }
        if round > 5 {
            return Err(Error::Invalid(format!(
                "cannot find the Fermi energy: between {emin:.5} and {emax:.5} Ry the number of states still changes by {tol:.5}"
            )));
        }
    }
}

/// Weights of the four corners of a tetrahedron for the states below `fermi` (`WEIGHT`), with the correction for
/// the curvature of the bands if `correction` is set.
fn corner_weights(vol: f64, mut e: [f64; 4], fermi: f64, correction: bool) -> Result<[f64; 4]> {
    if e[0].min(e[1]).min(e[2]).min(e[3]) >= fermi {
        return Ok([0.0; 4]);
    }
    if e[0].max(e[1]).max(e[2]).max(e[3]) <= fermi {
        return Ok([0.25 * vol; 4]);
    }
    let mut index = [0, 1, 2, 3];
    for i in 0..3 {
        let mut ip = i;
        for j in i + 1..4 {
            if e[ip] > e[j] {
                ip = j;
            }
        }
        if ip > i {
            e.swap(ip, i);
            index.swap(ip, i);
        }
    }
    let floor = |v: f64| if v < SMALLEST { SMALLEST } else { v };
    let e21 = floor(e[1] - e[0]);
    let e31 = floor(e[2] - e[0]);
    let e41 = floor(e[3] - e[0]);
    let e32 = floor(e[2] - e[1]);
    let e42 = floor(e[3] - e[1]);
    let e43 = floor(e[3] - e[2]);
    let mut w = [0.0; 4];
    let dos = if fermi > e[0] && fermi <= e[1] {
        let de = fermi - e[0];
        let vprime = 0.25 * vol * de.powi(3) / (e21 * e31 * e41);
        w[0] = vprime * (4.0 - de / e21 - de / e31 - de / e41);
        w[1] = vprime * de / e21;
        w[2] = vprime * de / e31;
        w[3] = vprime * de / e41;
        3.0 * vprime * 4.0 / (fermi - e[0])
    } else if fermi > e[1] && fermi < e[2] {
        let de1 = fermi - e[0];
        let de2 = fermi - e[1];
        let de3 = e[2] - fermi;
        let de4 = e[3] - fermi;
        let mut vprime = vol * de1.powi(2) / (e41 * e31) * 0.25;
        w[1] = vprime;
        w[2] = vprime * (de1 / e31);
        w[3] = vprime * (de1 / e41);
        w[0] = vprime * (3.0 - de1 / e41 - de1 / e31);
        vprime = 0.25 * vol * de2 * de3 * de1 / (e32 * e31 * e41);
        w[0] += vprime * (2.0 - de1 / e31 - de1 / e41);
        w[1] += vprime * (2.0 - de2 / e32);
        w[2] += vprime * (de2 / e32 + de1 / e31);
        w[3] += vprime * (de1 / e41);
        vprime = 0.25 * vol * de2.powi(2) * de4 / (e42 * e32 * e41);
        w[0] += vprime * (1.0 - de1 / e41);
        w[1] += vprime * (3.0 - de2 / e32 - de2 / e42);
        w[2] += vprime * (de2 / e32);
        w[3] += vprime * (de2 / e42 + de1 / e41);
        let da = 3.0 * vol * e21 / (e31 * e41);
        let db = 6.0 * vol / (e31 * e41);
        let dc = -(3.0 * vol / (e32 * e41 * e31 * e42) * (e31 + e42));
        da + db * de2 + dc * de2.powi(2)
    } else if fermi >= e[2] && fermi < e[3] {
        let de = e[3] - fermi;
        let vprime = 0.25 * vol * de.powi(3) / (e41 * e42 * e43);
        let quarter = 0.25 * vol;
        w[0] = quarter - vprime * de / e41;
        w[1] = quarter - vprime * de / e42;
        w[2] = quarter - vprime * de / e43;
        w[3] = quarter - vprime * (4.0 - de / e41 - de / e42 - de / e43);
        3.0 * vprime * 4.0 / (e[3] - fermi)
    } else {
        return Err(Error::Invalid("an eigenvalue is not a number".into()));
    };
    if correction {
        for m in 0..4 {
            for n in 0..4 {
                w[m] += 0.25 * (e[n] - e[m]) * dos * 0.1;
            }
        }
    }
    let mut out = [0.0; 4];
    for i in 0..4 {
        out[index[i]] = w[i];
    }
    Ok(out)
}

/// Weights of all states for the given Fermi energy (`SAMFAC`), in the layout of `energies`: one spin, the sum
/// over a full band is one.
///
/// # Errors
/// If an eigenvalue is not a number.
pub fn weights(
    bands: usize,
    energies: &[f64],
    fermi: f64,
    correction: bool,
    tetrahedra: &Tetrahedra,
) -> Result<Vec<f64>> {
    let mut out = vec![0.0; energies.len()];
    for &(multiplicity, corners) in &tetrahedra.list {
        let vol = tetrahedra.volume * f64::from(multiplicity);
        for band in 0..bands {
            let e = corners.map(|k| energies[k * bands + band]);
            let w = corner_weights(vol, e, fermi, correction)?;
            for (k, w) in corners.iter().zip(w) {
                out[k * bands + band] += w;
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One tetrahedron that fills the zone, with four different corners.
    fn single() -> Tetrahedra {
        Tetrahedra {
            volume: 1.0,
            list: vec![(1, [0, 1, 2, 3])],
        }
    }

    #[test]
    fn reads_records_that_start_on_new_lines() {
        // two tetrahedra per record: ten integers on two lines, the second record padded with zeros
        let text = "         4         3  3.333333333333E-01         2         2\n         1         1         2         3         4         1\n         1         2         3         3\n         1         4         3         2         1         0\n         0         0         0         0\n";
        let t = read(text, 4).expect("tetrahedra");
        assert_eq!(t.volume, 1.0 / 3.0);
        assert_eq!(t.list, [(1, [0, 1, 2, 3]), (1, [0, 1, 2, 2]), (1, [3, 2, 1, 0])]);
        assert!(read(text, 5).is_err());
    }

    #[test]
    fn a_full_and_an_empty_band_give_the_fermi_energy_between_them() {
        let energies = [-1.0, 1.0, -0.9, 1.2, -0.8, 1.1, -0.7, 1.3];
        let fermi = fermi_energy(1.0 - 1e-10, 2, &energies, &single()).expect("energy");
        assert!(fermi > -0.7 - 1e-6 && fermi < 1.0, "{fermi}");
        let w = weights(2, &energies, fermi, true, &single()).expect("weights");
        let lower: f64 = w.iter().step_by(2).sum();
        let upper: f64 = w.iter().skip(1).step_by(2).sum();
        assert!((lower - 1.0).abs() < 1e-6 && upper.abs() < 1e-6, "{lower} {upper}");
    }

    #[test]
    fn a_partly_filled_band_holds_the_wanted_number_of_states() {
        let energies = [0.0, 0.1, 0.25, 0.4];
        for (electrons, correction) in [(0.1, false), (0.5, false), (0.9, false), (0.3, true), (0.7, true)] {
            let fermi = fermi_energy(electrons, 1, &energies, &single()).expect("energy");
            let w = weights(1, &energies, fermi, correction, &single()).expect("weights");
            let sum: f64 = w.iter().sum();
            assert!((sum - electrons).abs() < 2e-7, "{electrons}: {sum}");
        }
    }

    #[test]
    fn numbers_out_of_range_become_the_most_negative_integer() {
        assert_eq!(truncate(-3.7), -3);
        assert_eq!(truncate(2.9), 2);
        assert_eq!(truncate(3e12), i32::MIN);
        assert_eq!(truncate(f64::NAN), i32::MIN);
    }
}
