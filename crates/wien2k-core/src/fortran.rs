//! Number formatting that matches Fortran edit descriptors, for legacy file formats.

/// `Fw.d`. Returns `None` where Fortran would print asterisks, and for non-finite values.
///
/// Like Fortran, the zero before the decimal point is dropped when the field is one column short.
pub fn fixed(v: f64, width: usize, decimals: usize) -> Option<String> {
    let mut s = format!("{v:width$.decimals$}");
    if s.len() == width + 1 {
        if s.starts_with("0.") {
            s.remove(0);
        } else if s.starts_with("-0.") {
            s.remove(1);
        }
    }
    (s.len() <= width && v.is_finite()).then_some(s)
}

/// `Fw.d` for log files: prints asterisks on overflow, as Fortran does.
pub fn fixed_or_stars(v: f64, width: usize, decimals: usize) -> String {
    fixed(v, width, decimals).unwrap_or_else(|| "*".repeat(width))
}

/// `Iw` for log files: prints asterisks on overflow, as Fortran does.
pub fn int_or_stars(v: i64, width: usize) -> String {
    let s = format!("{v:width$}");
    if s.len() > width {
        "*".repeat(width)
    } else {
        s
    }
}

/// `ESw.d` with a two-digit exponent.
pub fn scientific(v: f64, width: usize, decimals: usize) -> String {
    let s = format!("{v:.decimals$e}");
    let (mantissa, exponent) = s.split_once('e').unwrap_or((&s, "0"));
    let e: i32 = exponent.parse().unwrap_or(0);
    let s = format!("{mantissa}E{}{:02}", if e < 0 { '-' } else { '+' }, e.abs());
    format!("{s:>width$}")
}

/// A `real*8` as gfortran's list-directed output writes it, including the leading separator.
pub fn list_real(v: f64) -> String {
    let a = v.abs();
    if a == 0.0 || (0.1..1e16).contains(&a) {
        let whole = if a < 1.0 { 0 } else { format!("{:.0}", a.trunc()).len() };
        let decimals = if a == 0.0 { 16 } else { 17 - whole };
        format!(" {v:20.decimals$}     ")
    } else {
        let s = format!("{v:.16e}");
        let (mantissa, exponent) = s.split_once('e').unwrap_or((&s, "0"));
        let e: i32 = exponent.parse().unwrap_or(0);
        let s = format!("{mantissa}E{}{:03}", if e < 0 { '-' } else { '+' }, e.abs());
        format!(" {s:>25}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_gfortran() {
        assert_eq!(fixed(0.25, 10, 8).unwrap(), "0.25000000");
        assert_eq!(fixed(-0.25, 10, 8).unwrap(), "-.25000000");
        assert_eq!(fixed(-1.25, 10, 8), None);
        assert_eq!(fixed(f64::NAN, 10, 8), None);
        assert_eq!(int_or_stars(1234, 3), "***");
        assert_eq!(
            scientific(1.0 / 6000.0, 20, 12),
            "  1.666666666667E-04"
        );
        assert_eq!(list_real(1.0), "   1.0000000000000000     ");
        assert_eq!(list_real(0.5), "  0.50000000000000000     ");
        assert_eq!(list_real(16.0), "   16.000000000000000     ");
        assert_eq!(list_real(1e-5), "   1.0000000000000001E-005");
    }
}
