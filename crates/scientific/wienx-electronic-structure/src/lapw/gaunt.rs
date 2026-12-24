//! Gaunt coefficients as `lapw1` computes them (`GAUNT`, `T3J`, `T3J0`), and their combinations for the lattice
//! harmonics of the potential.

use num_complex::Complex64;

/// Factorials: `table()[n]` is `n!`.
fn table() -> [f64; 49] {
    let mut f = [1.0; 49];
    for i in 1..49 {
        f[i] = f[i - 1] * i as f64;
    }
    f
}

/// The table of the original holds `(i-1)!` at the odd index `2i-1`; all arguments here are twice an integer.
fn fct(f: &[f64; 49], index: i32) -> f64 {
    debug_assert!(index >= 1 && index % 2 == 1, "factorial index {index}");
    f[((index - 1) / 2) as usize]
}

fn ph(n: i32) -> f64 {
    if n.abs() % 4 == 0 {
        1.0
    } else {
        -1.0
    }
}

fn t3j0(j1: i32, j2: i32, j3: i32, f: &[f64; 49]) -> f64 {
    let j = j1 + j2 + j3;
    let f1 = (fct(f, j - 2 * j1 + 1) * fct(f, j - 2 * j2 + 1) * fct(f, j - 2 * j3 + 1) / fct(f, j + 3)).sqrt();
    let f2 = fct(f, j / 2 + 1) / fct(f, j / 2 - j1 + 1) / fct(f, j / 2 - j2 + 1) / fct(f, j / 2 - j3 + 1);
    ph(j / 2) * f1 * f2
}

fn t3j(j: [i32; 3], m: [i32; 3], f: &[f64; 49]) -> f64 {
    let ([j1, j2, j3], [m1, m2, m3]) = (j, m);
    let k0 = j1 + j2 - j3;
    let k1 = j1 - m1;
    let k2 = j2 + m2;
    let l1 = j2 - j3 - m1;
    let l2 = j1 - j3 + m2;
    let kmax = k1.min(k2).min(k0) + 1;
    let kmin = 0.max(l1).max(l2) + 1;
    let c = (fct(f, k0 + 1) * fct(f, j1 - j2 + j3 + 1) * fct(f, j2 - j1 + j3 + 1) / fct(f, j1 + j2 + j3 + 3)
        * fct(f, j1 + m1 + 1)
        * fct(f, k1 + 1)
        * fct(f, j2 - m2 + 1)
        * fct(f, k2 + 1)
        * fct(f, j3 + m3 + 1)
        * fct(f, j3 - m3 + 1))
    .sqrt();
    let mut sum = 0.0;
    let mut i = kmin;
    while i <= kmax {
        let k = i - 1;
        sum += c * ph(k)
            / fct(f, i)
            / fct(f, k0 - k + 1)
            / fct(f, k1 - k + 1)
            / fct(f, k2 - k + 1)
            / fct(f, i - l1)
            / fct(f, i - l2);
        i += 2;
    }
    ph(j1 - j2 - m3) * sum
}

/// Integral of `conj(Y_l1,m1) Y_l2,m2 Y_l3,m3` over the unit sphere.
///
/// The arguments must fulfil the selection rules (`m1 = m2 + m3`, triangle, even sum of `l`, `|m| <= l`): the
/// original reads outside its table of factorials otherwise.
pub fn gaunt(l: [i32; 3], m: [i32; 3]) -> f64 {
    let f = table();
    let j = [2 * l[0], 2 * l[1], 2 * l[2]];
    let mut fac = (f64::from((j[0] + 1) * (j[1] + 1) * (j[2] + 1)) / (4.0 * std::f64::consts::PI)).sqrt();
    if m[0] % 2 != 0 {
        fac = -fac;
    }
    fac * t3j0(j[0], j[1], j[2], &f) * t3j(j, [-2 * m[0], 2 * m[1], 2 * m[2]], &f)
}

/// True if [`gaunt`] may be called with these arguments.
pub fn allowed(l: [i32; 3], m: [i32; 3]) -> bool {
    (l[0] + l[1] + l[2]) % 2 == 0
        && l[0] + l[2] >= l[1]
        && l[0] + l[1] >= l[2]
        && l[1] + l[2] >= l[0]
        && m[0] == m[1] + m[2]
        && (0..3).all(|i| l[i] >= 0 && m[i].abs() <= l[i])
}

const I: Complex64 = Complex64::new(0.0, 1.0);

/// Gaunt coefficient with the factor that turns the harmonic `(lll, mm)` of the potential into its real or cubic
/// combination (`atom_gaunt`). `lll` is negative for the combinations with a sine; `cubic` is true for atoms with
/// cubic point symmetry.
pub fn atom_gaunt(l0: i32, lll: i32, lp: i32, m: i32, mm: i32, mp: i32, cubic: bool) -> Complex64 {
    if m != mm + mp {
        return Complex64::new(0.0, 0.0);
    }
    let ll = lll.abs();
    let g = Complex64::new(gaunt([l0, ll, lp], [m, mm, mp]), 0.0);
    if cubic {
        if matches!(ll, 3 | 5 | 7 | 9) {
            // Fortran reads `-gfac*one_imag` as -(gfac*one_imag); the signs of zeros reach `case.nsh`.
            if mm < 0 {
                g * I
            } else {
                -(g * I)
            }
        } else {
            g
        }
    } else if mm != 0 {
        let mut sign = Complex64::new(1.0, 0.0);
        if lll < 0 {
            sign = I;
            if mm % 2 == 0 && mm > 0 {
                sign = -I;
            }
        } else if mm % 2 == 1 && mm > 0 {
            sign = Complex64::new(-1.0, -0.0);
        }
        let p = sign * g;
        let s = 2f64.sqrt();
        // Complex divided by real as compiled: the real number is promoted and the division carried out with
        // the ratio of its parts (zero). The values are those of a division by parts; the signs of zeros, which
        // reach `case.nsh`, are not.
        Complex64::new((p.re + p.im * 0.0) / s, (p.im - p.re * 0.0) / s)
    } else {
        g
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn agrees_with_the_racah_formula() {
        let mut checked = 0;
        for l0 in 0..7 {
            for ll in 0..9 {
                for lp in 0..7 {
                    for m in -l0..=l0 {
                        for mm in -ll..=ll {
                            let mp = m - mm;
                            if !allowed([l0, ll, lp], [m, mm, mp]) {
                                continue;
                            }
                            let (a, b) = (
                                gaunt([l0, ll, lp], [m, mm, mp]),
                                wienx_math::coupling::gaunt([l0, ll, lp], [m, mm, mp]),
                            );
                            assert!((a - b).abs() < 1e-12, "{l0} {ll} {lp} {m} {mm} {mp}: {a} {b}");
                            checked += 1;
                        }
                    }
                }
            }
        }
        assert!(checked > 2000);
        let y00 = 1.0 / (4.0 * std::f64::consts::PI).sqrt();
        assert!((gaunt([3, 0, 3], [2, 0, 2]) - y00).abs() < 1e-15);
    }

    #[test]
    fn factors_of_the_lattice_harmonics() {
        let g = gaunt([2, 4, 2], [2, 4, -2]);
        let s = 2f64.sqrt();
        assert_eq!(atom_gaunt(2, 4, 2, 2, 4, -2, true), Complex64::new(g, 0.0));
        assert_eq!(atom_gaunt(2, 4, 2, 2, 4, -2, false), Complex64::new(g / s, 0.0));
        assert_eq!(atom_gaunt(2, -4, 2, 2, 4, -2, false).im, -g / s);
        let g = gaunt([2, 3, 1], [1, 2, -1]);
        assert_eq!(atom_gaunt(2, -3, 1, 1, 2, -1, true).im, -g);
        assert_eq!(atom_gaunt(2, -3, 1, -1, -2, 1, true).im, gaunt([2, 3, 1], [-1, -2, 1]));
        let g = gaunt([2, 3, 1], [0, 1, -1]);
        assert_eq!(atom_gaunt(2, 3, 1, 0, 1, -1, false).re, -g / s);
        assert_eq!(atom_gaunt(2, 3, 1, 0, 2, -1, false), Complex64::new(0.0, 0.0));
    }
}
