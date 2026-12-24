//! Wigner 3j symbols and Gaunt coefficients for integer angular momenta.

fn factorial(n: i32) -> f64 {
    (2..=n).map(f64::from).product()
}

/// Wigner 3j symbol for integer arguments, by the Racah formula. Zero if a selection rule fails.
///
/// Accurate to about 1e-13 for the angular momenta used in LAPW (`l <= 20`).
pub fn wigner_3j(l: [i32; 3], m: [i32; 3]) -> f64 {
    let [a, b, c] = l;
    if m.iter().sum::<i32>() != 0 || (0..3).any(|i| l[i] < 0 || m[i].abs() > l[i]) || c < (a - b).abs() || c > a + b {
        return 0.0;
    }
    let f = factorial;
    let triangle = f(a + b - c) * f(a - b + c) * f(b + c - a) / f(a + b + c + 1);
    let norm: f64 = (0..3).map(|i| f(l[i] + m[i]) * f(l[i] - m[i])).product();
    let (kmin, kmax) = (
        0.max(b - c - m[0]).max(a - c + m[1]),
        (a + b - c).min(a - m[0]).min(b + m[1]),
    );
    let sum: f64 = (kmin..=kmax)
        .map(|k| {
            sign(k)
                / (f(k)
                    * f(a + b - c - k)
                    * f(a - m[0] - k)
                    * f(b + m[1] - k)
                    * f(c - b + m[0] + k)
                    * f(c - a - m[1] + k))
        })
        .sum();
    sign(a - b - m[2]) * (triangle * norm).sqrt() * sum
}

fn sign(k: i32) -> f64 {
    if k.rem_euclid(2) == 0 {
        1.0
    } else {
        -1.0
    }
}

/// Gaunt coefficient: the integral of `conj(Y_l1m1) Y_l2m2 Y_l3m3` over the unit sphere.
pub fn gaunt(l: [i32; 3], m: [i32; 3]) -> f64 {
    let size: f64 = l.iter().map(|&x| f64::from(2 * x + 1)).product();
    sign(m[0]) * (size / (4.0 * std::f64::consts::PI)).sqrt() * wigner_3j(l, [0; 3]) * wigner_3j(l, [-m[0], m[1], m[2]])
}
