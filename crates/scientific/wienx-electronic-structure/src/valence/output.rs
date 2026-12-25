//! What `lapw2` writes about the spheres: the lines of `case.scf2` and the first part of `case.clmval`.

use super::charge::SphereCharge;
use std::fmt::Write as _;
use wienx_core::fortran::fixed_or_stars as f;
use wienx_core::radial_file::format_values;
use wienx_crystal::Site;
use wienx_potential::system::Atom;

/// Names of the partial charges after `S,P,D,F`, as `ISPLIT` selects them.
fn labels(isplit: i32) -> Option<&'static str> {
    Some(match isplit {
        1 => " S,P,D,F,PZ,PXY",
        2 => " S,P,D,F,      D-EG,D-T2G ",
        3 => " S,P,D,F,      D-Z2,D-XY,X2Y2,D-XZ,YZ ",
        -2 => " S,P,D,F,PZ,PXY,,D-Z2,D-XY,D-X2Y2,D-XZ,YZ ",
        4 => " S,P,D,F,PZ,PXY, D-Z2,D-XY,X2Y2,D-XZ,YZ ",
        5 => " S,P,D,F,      D-Z2,D-X2Y2,D-XY,D-XZ,D-YZ ",
        6 => " S,P,D,F,PX,PY,PZ, ",
        8 => " S,P,D,F,PX,PY,PZ,D-Z2,D-X2Y2,D-XY,D-XZ,D-YZ ",
        15 => " S,P,D,F,PX,PY,PZ,D-Z2,D-X2Y2,D-XY,D-XZ,D-YZ,F00,F11,F22,F33,F1M,F2M,F3M ",
        _ => return None,
    })
}

/// The lines of `case.scf2` for inequivalent atom `number` (from one): position, harmonics, charge in the
/// sphere, partial charges, and the electric field gradient of the valence density.
pub fn atom(number: usize, site: &Site, atom: &Atom, charge: &SphereCharge) -> String {
    let position = site.positions[0];
    let mut w = format!(
        "\n:POS{number:03}: ATOM {:4} X,Y,Z ={}{}{}  MULT={:2}  ZZ={}  {:<10}\n",
        site.index,
        f(position[0], 8, 5),
        f(position[1], 8, 5),
        f(position[2], 8, 5),
        atom.multiplicity,
        f(atom.z, 7, 3),
        site.name
    );
    let _ = write!(w, "\n       LMMAX{:3}\n", charge.lm.len());
    if charge.lm.len() != 49 {
        w.push_str("       LM= ");
        for (i, (l, m)) in charge.lm.iter().enumerate() {
            if i >= 17 && (i - 17) % 18 == 0 {
                w.push_str("\n       ");
            }
            let _ = write!(w, "{l:3}{m:2}");
        }
        w.push('\n');
        if charge.lm.len() == 17 {
            // The format is (…,17(I3,I2),/,(7X,18(I3,I2))): with exactly 17 entries the slash is still processed
            // before the list is found to be at its end.
            w.push('\n');
        }
    }
    let _ = writeln!(
        w,
        "\n:CHA{number:03}: TOTAL VALENCE CHARGE INSIDE SPHERE {number:3} = {}    (RMT={} )",
        f(charge.total, 8, 4),
        f(atom.rmt, 8, 4)
    );
    if let Some(names) = labels(site.isplit) {
        let last = if site.isplit == 15 { 21 } else { 14 };
        let _ = write!(
            w,
            ":PCS{number:03}: PARTIAL CHARGES SPHERE ={number:3}{names}\n:QTL{number:03}:"
        );
        for i in (0..=3).chain(7..=last) {
            w.push_str(&f(charge.partial[i], 7, 4));
        }
        w.push('\n');
    }
    // Empty ranges are shown with a charge of 0.00001 at an energy of 10 Ry.
    let shown = |side: &[(f64, f64); 4]| -> String {
        let mut s = String::new();
        for &(mut q, mut e) in side {
            if q < 0.00005 {
                q = 0.00001;
                e = q * 10.00001;
            }
            let _ = write!(s, "{}{}  ", f(q, 8, 4), f(e / q, 8, 4));
        }
        s.truncate(s.trim_end().len());
        s
    };
    let _ = writeln!(
        w,
        "        Q-s-low E-s-low   Q-p-low E-p-low   Q-d-low E-d-low   Q-f-low E-f-low"
    );
    let _ = writeln!(w, ":EPL{number:03}:{}", shown(&charge.low));
    let _ = writeln!(
        w,
        "        Q-s-hi  E-s-hi    Q-p-hi  E-p-hi    Q-d-hi  E-d-hi    Q-f-hi  E-f-hi "
    );
    let _ = writeln!(w, ":EPH{number:03}:{}", shown(&charge.high));
    w.push_str(&gradient(number, atom, charge));
    w
}

/// `WriteEFG`: the electric field gradient from the `L = 2` harmonics of the valence density in the sphere.
fn gradient(number: usize, atom: &Atom, charge: &SphereCharge) -> String {
    let find = |from: usize, l: i32, m: i32| (from..charge.lm.len()).find(|&i| charge.lm[i] == (l, m));
    if charge.lm.len() <= 1 {
        return String::new();
    }
    let Some(first) = find(0, 2, 0) else {
        return String::new();
    };
    let second = find(first + 1, 2, 2);
    let third = second.and_then(|s| find(s + 1, -2, 2));
    let r = atom.mesh();
    let pi = std::f64::consts::PI;
    let efgfact = f64::from(0.02997925f32);
    let fac = 0.8 * pi * 324.14;
    let integral = |ilm: usize| -> f64 {
        let scaled: Vec<f64> = charge.density[ilm].iter().zip(&r).map(|(v, x)| v / x.powi(3)).collect();
        wienx_math::mesh::integrate(&r, atom.dx, &scaled) * 1.0 * 1.0 * fac
    };
    let radius = r[r.len() - 1];
    let efg20 = integral(first);
    let mut w = String::new();
    match (second, third) {
        (None, _) => {
            let mut v = efg20 * 2.0 / 3.0f64.sqrt() * (15.0 / 4.0 / pi).sqrt();
            v = -v * efgfact;
            let _ = writeln!(
                w,
                ":VZZ{number:03}: EFG INSIDE SPHERE {number:3} = {}      UP TO R ={}",
                f(v, 12, 6),
                f(radius, 10, 5)
            );
        }
        (Some(second), None) => {
            let efg22 = integral(second);
            let scale = (15.0 / 4.0 / pi).sqrt();
            let vxx = -((-efg20 / 3.0f64.sqrt() + efg22) * scale) * efgfact;
            let vyy = -((-efg20 / 3.0f64.sqrt() - efg22) * scale) * efgfact;
            let vzz = -((efg20 * 2.0 / 3.0f64.sqrt()) * scale) * efgfact;
            let _ = writeln!(w, "\n{:22}VXX{:9}VYY{:9}VZZ{:7}UP TO R", "", "", "", "");
            let _ = writeln!(
                w,
                ":VZZ{number:03}:{:8}{}{}{}{}",
                "",
                f(vxx, 12, 5),
                f(vyy, 12, 5),
                f(vzz, 12, 5),
                f(radius, 12, 3)
            );
        }
        (Some(second), Some(third)) => {
            let (efg22, efg2m) = (integral(second), integral(third));
            let scale = (15.0 / 4.0 / pi).sqrt();
            let qxx = -((-efg20 / 3.0f64.sqrt() + efg22) * scale) * efgfact;
            let qyy = -((-efg20 / 3.0f64.sqrt() - efg22) * scale) * efgfact;
            let qzz = -((efg20 * 2.0 / 3.0f64.sqrt()) * scale) * efgfact;
            let qxy = -(efg2m * scale) * efgfact;
            let _ = writeln!(w, "\n{:22}QXX{:9}QXY{:9}QYY{:9}QZZ{:7}UP TO R", "", "", "", "", "");
            let _ = writeln!(
                w,
                ":VZZ{number:03}:{:8}{}{}{}{}{}",
                "",
                f(qxx, 12, 5),
                f(qxy, 12, 5),
                f(qyy, 12, 5),
                f(qzz, 12, 5),
                f(radius, 12, 3)
            );
        }
    }
    w
}

/// How the largest share of the energy derivative in the charge of a band is to be judged.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Linearization {
    /// Below 2 percent.
    Good,
    /// A warning in `case.scf2`.
    Warning,
    /// 15 percent or more: the original stops with an error unless `case.in2` switches the check off.
    Ghostbands,
}

/// The lines that close the sphere part in `case.scf2`: number of electrons, sum of eigenvalues, and the
/// messages about the share of the energy derivative (`QTL-B`), given as (percent, energy, atom from one, l).
pub fn summary(electrons: f64, eigenvalue_sum: f64, share: (f64, f64, usize, usize)) -> (String, Linearization) {
    let mut w = format!(
        "\n:CHA  : TOTAL VALENCE CHARGE INSIDE UNIT CELL ={}\n\n:SUM  : SUM OF EIGENVALUES =  {}\n\n",
        f(electrons, 15, 6),
        f(eigenvalue_sum, 20, 9)
    );
    let (test, energy, atom, l) = share;
    if test > 15.0 {
        let _ = write!(
            w,
            "\n\n   QTL-B VALUE .EQ. {} in Band of energy {}  ATOM={atom:5}  L={l:3}\n    Check for ghostbands or EIGENVALUES BELOW XX messages\n    Adjust your Energy-parameters for this ATOM and L (or use -in1new switch), check RMTs  !!!\n\n\n",
            f(test, 10, 5),
            f(energy, 9, 5)
        );
    } else if test > 2.0 {
        let _ = write!(
            w,
            "\n\n   QTL-B VALUE .EQ. {}   in Band of energy {}   ATOM={atom:5}   L={l:3}\n    Most likely no ghostbands, but adjust Energy-parameters for this ATOM and L\n\n\n",
            f(test, 10, 5),
            f(energy, 10, 5)
        );
    }
    (
        w,
        if test < 2.0 {
            Linearization::Good
        } else if test < 15.0 {
            Linearization::Warning
        } else {
            Linearization::Ghostbands
        },
    )
}

/// The warning lines that end `case.scf2` when the share of the energy derivative is 2 percent or more.
pub fn warning(share: (f64, f64, usize, usize)) -> String {
    let (test, energy, atom, l) = share;
    format!(
        ":WARN : QTL-B value eq.{} in Band of energy {}  ATOM={atom:5}  L={l:3}\n:WARN : You should change the E-parameter for this atom and L-value in case.in1 (or try the -in1new switch)\n",
        f(test, 7, 2),
        f(energy, 9, 5)
    )
}

/// The head of `case.clmval`; `iteration` is the number in the first line of `case.vsp`.
pub fn density_head(iteration: i32) -> String {
    format!(
        "    VALENCE CHARGE DENSITY   IN  MT SPHERES     {iteration:3} ITERATION\n    NORM OF CLM(R) =          \n\n"
    )
}

/// The density of one sphere for `case.clmval`.
pub fn density(number: usize, charge: &SphereCharge) -> String {
    let mut w = format!("   ATOMNUMBER   {number:3}\n   NUMBER OF LM{:3}\n\n\n", charge.lm.len());
    for ((l, m), values) in charge.lm.iter().zip(&charge.density) {
        let _ = write!(w, "   CLM(R) FOR L{l:3}   M={m:2}\n\n{}\n\n", format_values(values));
    }
    w.push_str("\n\n\n\n");
    w
}
