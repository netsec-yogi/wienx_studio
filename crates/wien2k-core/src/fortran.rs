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

/// `ESw.d`, which is also `1PEw.d`. As in Fortran, a three-digit exponent takes the place of the `E`.
pub fn scientific(v: f64, width: usize, decimals: usize) -> String {
    let s = format!("{v:.decimals$e}");
    let (mantissa, exponent) = s.split_once('e').unwrap_or((&s, "0"));
    let e: i32 = exponent.parse().unwrap_or(0);
    format!("{:>width$}", format!("{mantissa}{}", exponent_field('E', e)))
}

fn exponent_field(letter: char, e: i32) -> String {
    let sign = if e < 0 { '-' } else { '+' };
    match e.abs() {
        e @ 0..=99 => format!("{letter}{sign}{e:02}"),
        e => format!("{sign}{e:03}"),
    }
}

/// `Ew.d` or `Dw.d` without scale factor: a mantissa between 0.1 and 1. `letter` is `E` or `D`.
pub fn exponential(v: f64, width: usize, decimals: usize, letter: char) -> String {
    let s = format!("{:.*e}", decimals.saturating_sub(1), v.abs());
    let (mantissa, exponent) = s.split_once('e').unwrap_or((&s, "0"));
    let e = if v == 0.0 { 0 } else { exponent.parse().unwrap_or(0) + 1 };
    let digits: String = mantissa.chars().filter(char::is_ascii_digit).collect();
    let sign = if v.is_sign_negative() { "-" } else { "" };
    let s = format!("{sign}0.{digits}{}", exponent_field(letter, e));
    // The zero before the point is optional.
    let s = if s.len() > width { s.replacen("0.", ".", 1) } else { s };
    format!("{s:>width$}")
}

/// `1PFw.d`: the value times ten, rounded only once.
pub fn fixed_times_ten(v: f64, width: usize, decimals: usize) -> String {
    let s = format!("{:.*}", decimals + 1, v.abs());
    let (whole, fraction) = s.split_once('.').unwrap_or((&s, "0"));
    let (first, rest) = fraction.split_at(1);
    let whole = format!("{whole}{first}");
    let whole = whole.trim_start_matches('0');
    let whole = if whole.is_empty() { "0" } else { whole };
    let sign = if v.is_sign_negative() { "-" } else { "" };
    let s = format!("{sign}{whole}.{rest}");
    if s.len() > width {
        "*".repeat(width)
    } else {
        format!("{s:>width$}")
    }
}

/// Numbers in fixed columns: `skip` columns, then `width` columns for each number.
///
/// Returns `None` if a field is not a number. Reads the `D` and the missing exponent letters of Fortran.
pub fn read_columns(line: &str, skip: usize, width: usize) -> Option<Vec<f64>> {
    let line = line.trim_end();
    let mut values = Vec::new();
    let mut at = skip;
    while at < line.len() {
        let field = line.get(at..line.len().min(at + width))?;
        values.push(read_real(field)?);
        at += width;
    }
    Some(values)
}

/// A real number as Fortran reads it: `1.0D-3`, `1.0-100` and embedded blanks are accepted.
pub fn read_real(text: &str) -> Option<f64> {
    let t: String = text
        .chars()
        .filter(|c| *c != ' ')
        .collect::<String>()
        .to_ascii_uppercase()
        .replace('D', "E");
    t.parse().ok().or_else(|| {
        let i = t.rfind(['+', '-']).filter(|&i| i > 0)?;
        format!("{}E{}", &t[..i], &t[i..]).parse().ok()
    })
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
        assert_eq!(scientific(1.0 / 6000.0, 20, 12), "  1.666666666667E-04");
        assert_eq!(list_real(1.0), "   1.0000000000000000     ");
        assert_eq!(list_real(0.5), "  0.50000000000000000     ");
        assert_eq!(list_real(16.0), "   16.000000000000000     ");
        assert_eq!(list_real(1e-5), "   1.0000000000000001E-005");
    }

    #[test]
    fn exponents_and_scale_factors() {
        assert_eq!(scientific(1.5e-100, 19, 12), " 1.500000000000-100");
        assert_eq!(exponential(1e-4, 12, 6, 'E'), "0.100000E-03");
        assert_eq!(exponential(0.0, 16, 9, 'D'), " 0.000000000D+00");
        assert_eq!(exponential(-1.0, 12, 6, 'E'), "-.100000E+01");
        assert_eq!(fixed_times_ten(-25.88369, 15, 5), "     -258.83690");
        assert_eq!(fixed_times_ten(0.0012, 10, 3), "     0.012");
        assert_eq!(
            read_columns("   -1.5E+00 2.0D-01 3.0-100", 3, 8),
            Some(vec![-1.5, 0.2, 3e-100])
        );
        assert_eq!(read_columns("   -1.5E+00 junk", 3, 8), None);
    }
}
