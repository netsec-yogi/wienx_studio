//! Local density approximation: Slater exchange and Perdew-Wang 1992 correlation.

use std::f64::consts::PI;

/// Fit parameters `A, alpha1, beta1..beta4` of the three functions in Perdew and Wang 1992:
/// unpolarized gas, fully polarized gas, and minus the spin stiffness.
pub(crate) const FITS: [[f64; 6]; 3] = [
    [0.0310907, 0.21370, 7.5957, 3.5876, 1.6382, 0.49294],
    [0.01554535, 0.20548, 14.1189, 6.1977, 3.3662, 0.62517],
    [0.0168869, 0.11125, 10.357, 3.6231, 0.88026, 0.49671],
];

/// Constants of the spin interpolation. WIEN2k uses rounded ones in LDA and exact ones in GGA.
pub(crate) struct SpinInterpolation {
    pub gam: f64,
    pub fzz: f64,
    pub third: f64,
    pub four_thirds: f64,
}

/// Correlation energy per electron, its potentials, and derivatives by `rs` and `zeta`.
pub(crate) struct Correlation {
    pub energy: f64,
    pub potential: [f64; 2],
    pub by_rs: f64,
    pub by_zeta: f64,
}

/// Combine the three fits (value, derivative) for spin polarization `zeta`.
pub(crate) fn interpolate(rs: f64, zeta: f64, fits: [(f64, f64); 3], c: &SpinInterpolation) -> Correlation {
    let [(eu, eu_rs), (ep, ep_rs), (alfm, alfm_rs)] = fits;
    let (gam, fzz) = (c.gam, c.fzz);
    let f = ((1.0 + zeta).powf(c.four_thirds) + (1.0 - zeta).powf(c.four_thirds) - 2.0) / gam;
    let z2 = zeta * zeta;
    let z4 = z2 * z2;
    let energy = eu * (1.0 - f * z4) + ep * f * z4 - alfm * f * (1.0 - z4) / fzz;
    let by_rs = eu_rs * (1.0 - f * z4) + ep_rs * f * z4 - alfm_rs * f * (1.0 - z4) / fzz;
    let fz = c.four_thirds * ((1.0 + zeta).powf(c.third) - (1.0 - zeta).powf(c.third)) / gam;
    let by_zeta = 4.0 * (z2 * zeta) * f * (ep - eu + alfm / fzz) + fz * (z4 * ep - z4 * eu - (1.0 - z4) * alfm / fzz);
    let common = energy - rs * by_rs / 3.0 - zeta * by_zeta;
    Correlation {
        energy,
        potential: [common + by_zeta, common - by_zeta],
        by_rs,
        by_zeta,
    }
}

fn fit([a, a1, b1, b2, b3, b4]: [f64; 6], rs: f64) -> (f64, f64) {
    let q0 = -2.0 * a * (1.0 + a1 * rs);
    let rs12 = rs.sqrt();
    let rs32 = rs12 * rs12 * rs12;
    let q1 = 2.0 * a * (b1 * rs12 + b2 * rs + b3 * rs32 + b4 * rs * rs);
    let q2 = (1.0 + 1.0 / q1).ln();
    let q3 = a * (b1 / rs12 + 2.0 * b2 + 3.0 * b3 * rs12 + 2.0 * b4 * 2.0 * rs);
    (q0 * q2, -2.0 * a * a1 * q2 - q0 * q3 / (q1 * q1 + q1))
}

/// Correlation energy per electron and the potentials for spin up and down.
///
/// `rs` is the Wigner-Seitz radius, `zeta` the relative spin polarization.
pub fn correlation(rs: f64, zeta: f64) -> (f64, [f64; 2]) {
    let constants = SpinInterpolation {
        gam: 0.5198421,
        fzz: 1.709921,
        third: 0.333333333333,
        four_thirds: 1.333333333333,
    };
    let c = interpolate(rs, zeta, FITS.map(|p| fit(p, rs)), &constants);
    (c.energy, c.potential)
}

/// Exchange potential of one spin; `density_4pi` is 4 pi times the density of that spin.
///
/// The exchange energy per electron is 3/4 of it.
pub fn exchange_potential(density_4pi: f64) -> f64 {
    -(0.75 / PI / PI * 2.0 * density_4pi).powf(1.0 / 3.0)
}
