//! The Coulomb interaction within a shell from U and J (`Vcalc.f`, `t3j.f`): Slater integrals with fixed
//! ratios and the matrix `<m m2|V|m1 m3>` of Liechtenstein et al., Phys. Rev. B 52, R5467 (1995), eq. 6 and 7.

/// `<m, m2|V_ee|m1, m3>` with every index running over `m + l = 0..2l`.
pub type Interaction = Vec<Vec<Vec<Vec<f64>>>>;

fn factorial(n: i32) -> f64 {
    (2..=n).map(f64::from).product()
}

/// The 3j symbol as `t3j.f` computes it (formula 1.5 of Rotenberg et al.), in its order of operations.
/// Zero if the m do not add up to zero or the triangle rule fails.
pub fn three_j(j: [i32; 3], m: [i32; 3]) -> f64 {
    let [j1, j2, j3] = j;
    let [m1, m2, m3] = m;
    if m1 + m2 + m3 != 0 || j1 + j2 - j3 < 0 || j1 - j2 + j3 < 0 || -j1 + j2 + j3 < 0 {
        return 0.0;
    }
    if m.iter().zip(&j).any(|(m, j)| m.abs() > *j) {
        return 0.0;
    }
    let f = factorial;
    let product = f(j1 + j2 - j3)
        * f(j1 - j2 + j3)
        * f(-j1 + j2 + j3)
        * f(j1 + m1)
        * f(j1 - m1)
        * f(j2 + m2)
        * f(j2 - m2)
        * f(j3 + m3)
        * f(j3 - m3);
    let sign = |k: i32| if k.rem_euclid(2) == 0 { 1.0 } else { -1.0 };
    let c = sign(j1 - j2 - m3) * (product / f(j1 + j2 + j3 + 1)).sqrt();
    let low = 0.max(j2 - j3 - m1).max(j1 - j3 + m2);
    let high = (j1 - m1).min(j2 + m2).min(j1 + j2 - j3);
    let mut sum = 0.0;
    for k in low..=high {
        sum += sign(k)
            / (f(k)
                * f(j1 + j2 - j3 - k)
                * f(j1 - m1 - k)
                * f(j2 + m2 - k)
                * f(j3 - j2 + m1 + k)
                * f(j3 - j1 - m2 + k));
    }
    c * sum
}

/// The Slater integrals `F0, F2, F4, F6` (Ry) of a shell from U and J.
///
/// d: `F4/F2 = 0.625`, so `J = (F2 + F4)/14`. f: `F4/F2 = 451/675`, `F6/F2 = 1001/2025`, both in single
/// precision as the original has them, and `J = (286 F2 + 195 F4 + 250 F6)/6435`.
///
/// # Errors
/// For a shell other than d or f: the original has no ratios for them (for p it uses a number it never
/// set), so there is nothing to follow.
pub fn slater_integrals(l: usize, u: f64, j: f64) -> crate::Result<[f64; 4]> {
    match l {
        2 => {
            let r42 = 0.625;
            let f2 = 14.0 * j / (1.0 + r42);
            Ok([u, f2, f2 * r42, 0.0])
        }
        3 => {
            let r42 = f64::from(451.0f32 / 675.0f32);
            let r62 = f64::from(1001.0f32 / 2025.0f32);
            let f2 = 3.0 * j / (2.0 / 15.0 + 1.0 / 11.0 * r42 + 50.0 / 429.0 * r62);
            Ok([u, f2, f2 * r42, f2 * r62])
        }
        _ => Err(format!(
            "an orbital potential with U and J is available for d and f shells (l = 2, 3), not for l = {l}"
        )),
    }
}

/// The matrix of the interaction for the Slater integrals given.
pub fn interaction(l: usize, slater: [f64; 4]) -> Interaction {
    let li = i32::try_from(l).unwrap_or(0);
    let n = 2 * l + 1;
    let at = |index: usize| i32::try_from(index).unwrap_or(0) - li;
    let mut v = vec![vec![vec![vec![0.0; n]; n]; n]; n];
    for (a, plane) in v.iter_mut().enumerate() {
        for (b, block) in plane.iter_mut().enumerate() {
            for (c, row) in block.iter_mut().enumerate() {
                for (d, entry) in row.iter_mut().enumerate() {
                    let (m, m2, m1, m3) = (at(a), at(b), at(c), at(d));
                    let mut total = 0.0;
                    for (half, slater) in slater.iter().enumerate().take(l + 1) {
                        let k = 2 * i32::try_from(half).unwrap_or(0);
                        let t1 = three_j([li, k, li], [0, 0, 0]);
                        let mut ak = 0.0;
                        for q in -k..=k {
                            let sign = if (m + q + m2).rem_euclid(2) == 0 { 1.0 } else { -1.0 };
                            ak += sign * three_j([li, k, li], [-m, q, m1]) * three_j([li, k, li], [-m2, -q, m3]);
                        }
                        let ak = f64::from((2 * li + 1).pow(2)) * (t1 * t1) * ak;
                        total += ak * slater;
                    }
                    *entry = total;
                }
            }
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn three_j_symbols_have_their_known_values() {
        // (2 2 2; 0 0 0) = -sqrt(2/35), (2 4 2; 0 0 0) = sqrt(2/35), (1 1 0; 0 0 0) = -1/sqrt(3)
        assert!((three_j([2, 2, 2], [0, 0, 0]) + (2.0f64 / 35.0).sqrt()).abs() < 1e-15);
        assert!((three_j([2, 4, 2], [0, 0, 0]) - (2.0f64 / 35.0).sqrt()).abs() < 1e-15);
        assert!((three_j([1, 1, 0], [0, 0, 0]) + 1.0 / 3.0f64.sqrt()).abs() < 1e-15);
        assert_eq!(three_j([2, 2, 2], [1, 0, 0]), 0.0);
        assert_eq!(three_j([2, 5, 2], [0, 0, 0]), 0.0);
        // orthogonality: the sum over m1, m2 of the squares is 1/(2 j3 + 1)
        let sum: f64 = (-2..=2)
            .flat_map(|a| {
                (-3..=3).map(move |b| three_j([2, 3, 3], [a, b, -a - b]).powi(2) * f64::from(i32::from(a + b == 1)))
            })
            .sum();
        assert!((sum - 1.0 / 7.0).abs() < 1e-15);
    }

    #[test]
    fn u_and_j_are_the_averages_of_the_interaction() {
        for (l, u, j) in [(2usize, 0.5, 0.07), (3, 0.6, 0.05)] {
            let v = interaction(l, slater_integrals(l, u, j).expect("shell"));
            let n = 2 * l + 1;
            // U: the average of <m m'|V|m m'>; U - J: that of <m m'|V|m m'> - <m m'|V|m' m> over m != m'
            let direct: f64 = (0..n)
                .flat_map(|a| (0..n).map(move |b| (a, b)))
                .map(|(a, b)| v[a][b][a][b])
                .sum();
            assert!(
                (direct / (n * n) as f64 - u).abs() < 1e-12,
                "{}",
                direct / (n * n) as f64
            );
            let exchange: f64 = (0..n)
                .flat_map(|a| (0..n).map(move |b| (a, b)))
                .map(|(a, b)| v[a][b][a][b] - v[a][b][b][a])
                .sum();
            assert!(
                (exchange / (n * (n - 1)) as f64 - (u - j)).abs() < 1e-7,
                "{}",
                exchange / (n * (n - 1)) as f64
            );
        }
        // without J only the monopole is left
        let v = interaction(2, slater_integrals(2, 0.4, 0.0).expect("shell"));
        assert!((v[0][3][0][3] - 0.4).abs() < 1e-14 && v[0][3][3][0].abs() < 1e-14 && v[1][1][1][1] == v[4][4][4][4]);
        assert!(slater_integrals(1, 0.3, 0.0).is_err());
    }
}
