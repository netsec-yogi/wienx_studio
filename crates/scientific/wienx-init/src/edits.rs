//! The changes that `init_lapw` makes to the templates of the input files, each as the `sed` command of the
//! script acts: on a given line, the first match only, and nothing at all if the pattern is not found.

/// Applies `change` to line `number` (counted from one); other lines and the line ends stay as they are.
fn on_line(text: &str, number: usize, change: impl Fn(&str) -> Option<String>) -> String {
    let mut w = String::with_capacity(text.len() + 16);
    for (n, line) in text.split_inclusive('\n').enumerate() {
        let (body, end) = match line.strip_suffix('\n') {
            Some(b) => (b, "\n"),
            None => (line, ""),
        };
        match (n + 1 == number).then(|| change(body)).flatten() {
            Some(new) => w.push_str(&new),
            None => w.push_str(body),
        }
        w.push_str(end);
    }
    w
}

/// Replaces the first `count` characters of a line, if it has that many.
fn head(line: &str, count: usize, with: &str) -> Option<String> {
    let cut = line
        .char_indices()
        .nth(count)
        .map(|(i, _)| i)
        .or((line.chars().count() == count).then_some(line.len()))?;
    Some(format!("{with}{}", &line[cut..]))
}

/// `case.in1_st`, line 2: the first seven characters become the cutoff RKmax (`sed "2s/^......./ X /"`).
#[must_use]
pub fn rkmax(in1: &str, rkmax: &str) -> String {
    on_line(in1, 2, |l| head(l, 7, &format!(" {rkmax} ")))
}

/// `case.in1_st`, line 2: the largest angular momentum of the wave functions, where the template has ` 10 `.
#[must_use]
pub fn lmax(in1: &str, lmax: u32) -> String {
    on_line(in1, 2, |l| {
        l.contains(" 10 ").then(|| l.replacen(" 10 ", &format!(" {lmax} "), 1))
    })
}

/// `case.in1_st`, line 2: the largest angular momentum of the non-spherical potential, where the template has
/// ` 4 `.
#[must_use]
pub fn lvns(in1: &str, lvns: u32) -> String {
    on_line(in1, 2, |l| {
        l.contains(" 4 ").then(|| l.replacen(" 4 ", &format!(" {lvns} "), 1))
    })
}

/// `case.in2`, line 3: the tetrahedron method is replaced by a Fermi function (`word` is `TEMP` or `TEMPS`
/// with the blanks and the width that the script puts after it), if the line begins with `TETRA` and ten more
/// characters.
#[must_use]
pub fn smearing(in2: &str, replacement: &str) -> String {
    on_line(in2, 3, |l| {
        (l.starts_with("TETRA") && l.chars().count() >= 15)
            .then(|| head(l, 15, replacement))
            .flatten()
    })
}

/// `case.in2_st`: every line that holds `GMAX` becomes the new cutoff of the density.
#[must_use]
pub fn gmax(in2: &str, gmax: &str) -> String {
    let mut w = String::new();
    for line in in2.split_inclusive('\n') {
        if line.contains("GMAX") {
            w.push_str(&format!(" {gmax}          GMAX"));
            if line.ends_with('\n') {
                w.push('\n');
            }
        } else {
            w.push_str(line);
        }
    }
    w
}

/// `case.inm_st`, line 2: the first five characters become the mixing factor.
#[must_use]
pub fn mixing(inm: &str, factor: &str) -> String {
    on_line(inm, 2, |l| head(l, 5, &format!("{factor} ")))
}

/// `case.in0_std`, line 3: the first fifteen characters become the Fourier mesh (`-fft`), or `-1 -1 -1`
/// (`-autofft`, `None`).
#[must_use]
pub fn mesh(in0: &str, mesh: Option<[&str; 3]>) -> String {
    let with = match mesh {
        Some([a, b, c]) => format!("  {a}  {b}  {c}  "),
        None => "   -1   -1   -1".to_string(),
    };
    on_line(in0, 3, |l| head(l, 15, &with))
}

/// `case.in0_std`, line 3: the enhancement factor of the Fourier mesh, its fourth word, becomes `factor`.
/// The script searches for the old word as a pattern in which a point stands for any character, and changes
/// the first place where it fits, which need not be the fourth word.
#[must_use]
pub fn enhancement(in0: &str, factor: &str) -> String {
    on_line(in0, 3, |l| {
        let old: Vec<char> = l.split_whitespace().nth(3)?.chars().collect();
        let line: Vec<char> = l.chars().collect();
        let fits = |at: usize| old.iter().enumerate().all(|(i, c)| *c == '.' || line[at + i] == *c);
        let at = (0..=line.len().checked_sub(old.len())?).find(|at| fits(*at))?;
        let before: String = line[..at].iter().collect();
        let after: String = line[at + old.len()..].iter().collect();
        Some(format!("{before}{factor}{after}"))
    })
}

/// `case.in1_st` at the end of an initialisation without spin polarization: the number of bands in the line
/// of the k-vectors is halved. The script takes the fourth word from column 21 of the line with `K-VECTORS`
/// (the first such line without `red`), and replaces ` N   emin` by half of it in every line.
#[must_use]
pub fn half_the_bands(in1: &str) -> String {
    let words: Vec<&str> = in1
        .lines()
        .filter(|l| l.contains("K-VECTORS") && !l.contains("red"))
        .flat_map(|l| l.get(20..).unwrap_or("").split_whitespace())
        .collect();
    let Some(bands) = words.get(3).filter(|w| w.bytes().any(|b| b.is_ascii_digit())) else {
        return in1.to_string();
    };
    let Ok(number) = bands.parse::<i64>() else {
        return in1.to_string();
    };
    let (old, new) = (format!(" {bands}   emin"), format!(" {}   emin", number / 2));
    in1.split_inclusive('\n').map(|l| l.replacen(&old, &new, 1)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    const IN1: &str = "WFFIL  EF= 0.50000       (WFFIL, WFPRI, ENFIL, SUPWF)\n  7.00     10   4   ELPA pxq BL 64 (R-MT*K-MAX,MAX L IN WF,V-NMT,LIB)\n  0.30    2  0      (GLOBAL E-PARAMETER WITH n OTHER CHOICES, global APW/LAPW)\n 0    0.30     0.0000 CONT 1\nK-VECTORS FROM UNIT:4   -9.0       1.5    30   emin / de (emax=Ef+de) / nband\n";

    #[test]
    fn the_second_line_of_in1() {
        let t = lvns(&rkmax(IN1, "6.50"), 6);
        assert_eq!(
            t.lines().nth(1).unwrap(),
            " 6.50     10   6   ELPA pxq BL 64 (R-MT*K-MAX,MAX L IN WF,V-NMT,LIB)"
        );
        assert_eq!(
            lmax(IN1, 12).lines().nth(1).unwrap(),
            "  7.00     12   4   ELPA pxq BL 64 (R-MT*K-MAX,MAX L IN WF,V-NMT,LIB)"
        );
        assert_eq!(t.lines().next(), IN1.lines().next());
        assert_eq!(rkmax("a\nshort\n", "6.50"), "a\nshort\n");
    }

    #[test]
    fn bands_are_halved() {
        let t = half_the_bands(IN1);
        assert!(t.ends_with("K-VECTORS FROM UNIT:4   -9.0       1.5    15   emin / de (emax=Ef+de) / nband\n"));
        assert_eq!(half_the_bands("nothing\n"), "nothing\n");
    }

    #[test]
    fn in2_and_in0() {
        let in2 = "TOT             (TOT,FOR,STR,STRF,QTL,EFG,FERMI)\n   -12.0     8.0   0.50 0.05  1   EMIN, NE, ESEPERMIN, ESEPER0, iqtlsave\nTETRA    0.000      (GAUSS,ROOT,TEMP,TETRA,ALL      eval)\n  0 0  4 0\n 12.0          GMAX\nNOFILE\n";
        let t = gmax(&smearing(in2, "TEMP   0.002  "), "16.0");
        assert_eq!(
            t.lines().nth(2).unwrap(),
            "TEMP   0.002       (GAUSS,ROOT,TEMP,TETRA,ALL      eval)"
        );
        assert_eq!(t.lines().nth(4).unwrap(), " 16.0          GMAX");
        let in0 = "TOT  XC_PBE\nNR2V      IFFT      (R2V)\n   54   54   54    2.00  1 NCON 9  # min IFFT-parameters\n";
        assert_eq!(
            enhancement(in0, "3.00").lines().nth(2).unwrap(),
            "   54   54   54    3.00  1 NCON 9  # min IFFT-parameters"
        );
        assert_eq!(
            mesh(in0, None).lines().nth(2).unwrap(),
            "   -1   -1   -1    2.00  1 NCON 9  # min IFFT-parameters"
        );
        assert_eq!(
            mesh(in0, Some(["60", "60", "60"])).lines().nth(2).unwrap(),
            "  60  60  60      2.00  1 NCON 9  # min IFFT-parameters"
        );
        assert_eq!(
            mixing("MSR1   0.0   YES\n0.20            mixing FACTOR\n", "0.10")
                .lines()
                .nth(1)
                .unwrap(),
            "0.10            mixing FACTOR"
        );
    }
}
