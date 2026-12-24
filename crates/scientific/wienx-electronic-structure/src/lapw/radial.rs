//! Radial functions inside a sphere (`OUTWINB`, `RINT13` of `lapw1`).

/// Solution of the scalar-relativistic radial equation at one energy.
#[derive(Debug, Clone, PartialEq)]
pub struct Radial {
    /// Large component times `r`.
    pub a: Vec<f64>,
    /// Small component times `r`, already multiplied by `c/2`.
    pub b: Vec<f64>,
    /// Value of the large component (without `r`) at the last mesh point.
    pub value: f64,
    /// Its radial derivative there.
    pub slope: f64,
    /// Number of sign changes of the large component.
    pub nodes: i32,
}

/// Speed of light in Hartree units as `lapw1` has it.
const LIGHT: f64 = 137.0359895;

/// Integrates the radial equation outwards from the nucleus.
///
/// `v` is `r V` in Hartree on the logarithmic mesh `r` with step `dh`, `eh` the energy in Hartree, `z` the nuclear
/// charge. Without `relativistic` the speed of light is taken as 1e10. The first three points come from the power
/// series, the fourth from a three-step and the others from a four-step Adams-Moulton formula, as in the original
/// with its default switches.
///
/// # Panics
/// If the mesh has fewer than four points or `v` is shorter than the mesh.
pub fn outwin(relativistic: bool, v: &[f64], r: &[f64], dh: f64, eh: f64, l: usize, z: f64) -> Radial {
    const R1: f64 = 1.0 / 9.0;
    const R2: f64 = -5.0 / 9.0;
    const R3: f64 = 19.0 / 9.0;
    const H83: f64 = 8.0 / 3.0;
    const R83SQ: f64 = 64.0 / 9.0;
    const E0: f64 = -19.0 / 251.0;
    const E1: f64 = 106.0 / 251.0;
    const E2: f64 = -264.0 / 251.0;
    const E3: f64 = 646.0 / 251.0;
    const E83: f64 = 720.0 / 251.0;
    const E83SQ: f64 = E83 * E83;
    let n = r.len();
    assert!(n >= 4 && v.len() >= n, "radial mesh too short");
    let e = eh * 2.0;
    let fl = l as f64;
    let zz = z + z;
    let c = if relativistic { 2.0 * LIGHT } else { 1.0e10 };
    let fllp1 = fl * (fl + 1.0);
    let (s, sf, f0) = if z < 0.9 {
        (fl + 1.0, fl, fl / c)
    } else {
        let aa = zz / c;
        let s = (fllp1 + 1.0 - aa * aa).sqrt();
        (s, s, (s - 1.0) / aa)
    };
    let (mut a, mut b) = (vec![0.0; n], vec![0.0; n]);
    let mut d = [[0.0; 3]; 2];
    for k in 0..3 {
        let drdi = dh * r[k];
        a[k] = r[k].powf(s);
        b[k] = r[k].powf(sf) * f0;
        d[0][k] = drdi * a[k] * s / r[k];
        d[1][k] = drdi * b[k] * sf / r[k];
    }
    let (mut dg0, mut dg1, mut dg2, mut dg3) = (0.0, d[0][0], d[0][1], d[0][2]);
    let (mut df0, mut df1, mut df2, mut df3) = (0.0, d[1][0], d[1][1], d[1][2]);
    let mut nodes = 0;
    for k in 3..n {
        let rk = r[k];
        let drdi = dh * rk;
        let phi = (e - 2.0 * v[k] / rk) * drdi / c;
        let u = drdi * c + phi;
        let x = -drdi / rk;
        let y = -fllp1 * x * x / u + phi;
        if k == 3 {
            let det = R83SQ - x * x + u * y;
            let b11 = a[k - 1] * H83 + R1 * dg1 + R2 * dg2 + R3 * dg3;
            let b22 = b[k - 1] * H83 + R1 * df1 + R2 * df2 + R3 * df3;
            a[k] = (b11 * (H83 - x) + b22 * u) / det;
            b[k] = (b22 * (H83 + x) - b11 * y) / det;
        } else {
            let det = E83SQ - x * x + u * y;
            let b11 = a[k - 1] * E83 + E0 * dg0 + E1 * dg1 + E2 * dg2 + E3 * dg3;
            let b22 = b[k - 1] * E83 + E0 * df0 + E1 * df1 + E2 * df2 + E3 * df3;
            a[k] = (b11 * (E83 - x) + b22 * u) / det;
            b[k] = (b22 * (E83 + x) - b11 * y) / det;
        }
        if a[k] * a[k - 1] < 0.0 {
            nodes += 1;
        }
        dg0 = dg1;
        dg1 = dg2;
        dg2 = dg3;
        dg3 = u * b[k] - x * a[k];
        df0 = df1;
        df1 = df2;
        df2 = df3;
        df3 = x * b[k] - y * a[k];
    }
    for x in &mut b {
        *x = *x * c / 2.0;
    }
    let value = a[n - 1] / r[n - 1];
    let slope = dg3 / (dh * r[n - 1]);
    Radial {
        a,
        b,
        value,
        slope: (slope - value) / r[n - 1],
        nodes,
    }
}

/// Weights of the large and small components in a radial integral (`CFEIN1`, `CFEIN2`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Weights(pub f64, pub f64);

impl Weights {
    /// For a relativistic or a non-relativistic calculation.
    pub fn new(relativistic: bool) -> Self {
        if relativistic {
            Self(1.0, 1.0 / (LIGHT * LIGHT))
        } else {
            Self(1.0, 1.0e-22)
        }
    }
}

/// Integral of the product of two radial functions, `(a, b)` and `(x, y)`, over the mesh `r` with step `dx`.
///
/// # Panics
/// If a function is shorter than the mesh.
pub fn integral(w: Weights, a: &[f64], b: &[f64], x: &[f64], y: &[f64], r: &[f64], dx: f64) -> f64 {
    let f: Vec<f64> = (0..r.len()).map(|j| a[j] * x[j] * w.0 + w.1 * b[j] * y[j]).collect();
    wienx_math::mesh::integrate(r, dx, &f)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mesh(r0: f64, rmt: f64, n: usize) -> (Vec<f64>, f64) {
        let dx = (rmt / r0).ln() / (n - 1) as f64;
        ((0..n).map(|j| r0 * (dx * j as f64).exp()).collect(), dx)
    }

    /// Without a potential and without relativity the solution is `r j_l(k r)`.
    #[test]
    fn free_particle_is_a_bessel_function() {
        let (r, dx) = mesh(1e-4, 2.0, 781);
        let v = vec![0.0; r.len()];
        let eh = 0.8f64;
        let k = (2.0 * eh).sqrt();
        for l in 0..4 {
            let u = outwin(false, &v, &r, dx, eh, l, 0.0);
            let j = |x: f64| wienx_math::bessel::spherical_bessel(l, x)[l];
            let scale = u.a[400] / (r[400] * j(k * r[400]));
            for i in (100..781).step_by(40) {
                let exact = scale * r[i] * j(k * r[i]);
                assert!(
                    (u.a[i] - exact).abs() < 1e-7 * scale.abs(),
                    "l={l} i={i}: {} {exact}",
                    u.a[i]
                );
            }
            let h = 1e-5;
            let slope = scale * (j(k * (2.0 + h)) - j(k * (2.0 - h))) / (2.0 * h);
            assert!(
                (u.slope - slope).abs() < 1e-5 * scale.abs(),
                "l={l}: {} {slope}",
                u.slope
            );
            assert!((u.value - scale * j(k * 2.0)).abs() < 1e-7 * scale.abs());
        }
    }

    /// The hydrogen 2s function has one node inside a large sphere, 1s none; the integral of 1s squared is its norm.
    #[test]
    fn hydrogen_nodes_and_norm() {
        let (r, dx) = mesh(1e-5, 12.0, 881);
        let v: Vec<f64> = r.iter().map(|_| -1.0).collect();
        let s1 = outwin(false, &v, &r, dx, -0.5, 0, 1.0);
        let s2 = outwin(false, &v, &r, dx, -0.125, 0, 1.0);
        assert_eq!((s1.nodes, s2.nodes), (0, 1));
        let w = Weights::new(false);
        let norm = integral(w, &s1.a, &s1.b, &s1.a, &s1.b, &r, dx);
        // u = r exp(-r) times a constant: the ratio at two points fixes it.
        let scale = s1.a[600] / (r[600] * (-r[600]).exp());
        assert!(
            (norm / (scale * scale) - 0.25).abs() < 1e-6,
            "{}",
            norm / (scale * scale)
        );
    }
}
