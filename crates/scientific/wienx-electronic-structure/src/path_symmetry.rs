//! Lines that the usual path of a lattice lacks for a crystal of lower symmetry than its lattice.
//!
//! The usual paths are made for the full symmetry of the lattice (its holohedry): of all lines that this
//! symmetry turns into each other they hold one. The energies of a crystal have the symmetry of its own point
//! group, with the inversion added because E(k) = E(-k) without spin-orbit coupling (the Laue class). Where
//! that is a smaller group (m-3 in a cubic lattice, 4/m in a tetragonal one, 6/m, -3m and -3 in a hexagonal
//! one, -3 in a rhombohedral one, or a crystal whose cell happens to have the lengths of a lattice of higher
//! symmetry) lines that the lattice takes for one are different lines of the crystal.
//!
//! With H the symmetry of the lattice and G that of the energies, H is a union of cosets G h. For every coset
//! but G itself and every line of the path the image of the line by h is added, unless an operation of G and
//! a vector of the reciprocal lattice turn it into a line that is already there. All of this is done in the
//! units of `case.klist` with whole numbers and fractions.

use crate::bands::Corner;

type K = [(i64, i64); 3];
type M = [[i64; 3]; 3];
type F3 = [[f64; 3]; 3];

fn gcd(a: i64, b: i64) -> i64 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}

fn reduced(n: i64, d: i64) -> (i64, i64) {
    if n == 0 {
        return (0, 1);
    }
    let g = gcd(n, d).max(1) * d.signum();
    (n / g, d / g)
}

fn turned(m: &M, k: &K) -> K {
    [0, 1, 2].map(|r| {
        let (mut n, mut d) = (0i64, 1i64);
        for c in 0..3 {
            let (kn, kd) = k[c];
            (n, d) = reduced(n * kd + m[r][c] * kn * d, d * kd);
        }
        (n, d)
    })
}

fn value(k: &K) -> [f64; 3] {
    k.map(|(n, d)| n as f64 / d as f64)
}

fn product(a: &M, b: &M) -> M {
    [0, 1, 2].map(|r| [0, 1, 2].map(|c| (0..3).map(|i| a[r][i] * b[i][c]).sum()))
}

fn times(m: &F3, v: [f64; 3]) -> [f64; 3] {
    [0, 1, 2].map(|r| m[r][0] * v[0] + m[r][1] * v[1] + m[r][2] * v[2])
}

fn inverse(m: &F3) -> Option<F3> {
    let c = |i: usize, j: usize| {
        let (a, b) = ((i + 1) % 3, (i + 2) % 3);
        let (p, q) = ((j + 1) % 3, (j + 2) % 3);
        m[a][p] * m[b][q] - m[a][q] * m[b][p]
    };
    let det = m[0][0] * c(0, 0) + m[0][1] * c(0, 1) + m[0][2] * c(0, 2);
    (det.abs() > 1e-12).then(|| [0, 1, 2].map(|r| [0, 1, 2].map(|col| c(col, r) / det)))
}

/// What decides whether two k-points or two lines are the same for the energies.
struct Symmetry {
    /// The operations under which the energies are the same, on the units of `case.klist`.
    group: Vec<M>,
    /// From the units of `case.klist` to the primitive vectors of the reciprocal lattice.
    to_primitive: F3,
}

impl Symmetry {
    /// The vector from `b` to `a`, if it is one of the reciprocal lattice.
    fn shift(&self, a: &K, b: &K) -> Option<[f64; 3]> {
        let (a, b) = (value(a), value(b));
        let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        times(&self.to_primitive, d)
            .iter()
            .all(|x| (x - x.round()).abs() < 1e-9)
            .then_some(d)
    }

    /// Whether an operation and one vector of the reciprocal lattice turn the line `a` into the line `b`.
    fn same_line(&self, a: &(K, K), b: &(K, K)) -> bool {
        self.group.iter().any(|m| {
            let (p, q) = (turned(m, &a.0), turned(m, &a.1));
            [(&b.0, &b.1), (&b.1, &b.0)].iter().any(|(c, d)| {
                matches!((self.shift(&p, c), self.shift(&q, d)), (Some(s), Some(t))
                    if (0..3).all(|i| (s[i] - t[i]).abs() < 1e-9))
            })
        })
    }
}

/// The operations of the lattice on the units of `case.klist`: the matrices of -1, 0 and 1 that keep all
/// lengths and angles (`metric`) and turn vectors of the reciprocal lattice into such vectors.
fn of_lattice(metric: &F3, to_primitive: &F3) -> Vec<M> {
    let Some(back) = inverse(to_primitive) else {
        return Vec::new();
    };
    let size = metric.iter().flatten().fold(0.0f64, |a, b| a.max(b.abs()));
    let mut all = Vec::new();
    for code in 0..19683usize {
        let mut m = [[0i64; 3]; 3];
        let mut rest = code;
        for entry in m.iter_mut().flatten() {
            *entry = (rest % 3) as i64 - 1;
            rest /= 3;
        }
        let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
        if det.abs() != 1 {
            continue;
        }
        let f = m.map(|row| row.map(|x| x as f64));
        let keeps_metric = (0..3).all(|i| {
            (0..3).all(|j| {
                let mut sum = 0.0;
                for p in 0..3 {
                    for q in 0..3 {
                        sum += f[p][i] * metric[p][q] * f[q][j];
                    }
                }
                (sum - metric[i][j]).abs() < 1e-6 * size
            })
        });
        let keeps_lattice = keeps_metric
            && (0..3).all(|c| {
                let column = times(to_primitive, times(&f, [back[0][c], back[1][c], back[2][c]]));
                column.iter().all(|x| (x - x.round()).abs() < 1e-6)
            });
        if keeps_lattice {
            all.push(m);
        }
    }
    all
}

fn marked(name: &str, coset: usize) -> String {
    let marks = "'".repeat(coset);
    let room = 10usize.saturating_sub(marks.len());
    format!("{}{marks}", name.chars().take(room).collect::<String>())
}

/// The path with the lines added that the symmetry of the crystal makes different from those it has.
///
/// `basis` holds in its columns the Cartesian vectors of the three units of `case.klist`, `to_primitive`
/// turns these units into the primitive vectors of the reciprocal lattice, `rotations` are the matrices of the
/// symmetry operations of the struct file. A corner of an added line bears the name of the corner it is the
/// image of, with one `'` for each coset if it is another point of the reciprocal space. The path comes back
/// as it is if the crystal has the symmetry of its lattice, and if the operations are none of the lattice
/// that `basis` describes.
pub(crate) fn with_lines_of_the_crystal(
    path: &[Vec<Corner>],
    basis: &F3,
    to_primitive: &F3,
    rotations: &[[[i32; 3]; 3]],
) -> Vec<Vec<Corner>> {
    let unchanged = || path.to_vec();
    // k as a row vector times the matrix of an operation: the transposed matrix on the column; all
    // operations of the group are gone through, so that the inverse need not be taken
    let mut group: Vec<M> = Vec::new();
    for r in rotations {
        let t: M = [0, 1, 2].map(|i| [0, 1, 2].map(|j| i64::from(r[j][i])));
        for m in [t, t.map(|row| row.map(|x| -x))] {
            if !group.contains(&m) {
                group.push(m);
            }
        }
    }
    let metric: F3 = [0, 1, 2].map(|i| [0, 1, 2].map(|j| (0..3).map(|p| basis[p][i] * basis[p][j]).sum()));
    let lattice = of_lattice(&metric, to_primitive);
    if group.is_empty() || group.iter().any(|m| !lattice.contains(m)) || lattice.len() == group.len() {
        return unchanged();
    }
    let symmetry = Symmetry {
        group,
        to_primitive: *to_primitive,
    };
    let mut cosets: Vec<Vec<M>> = Vec::new();
    for h in &lattice {
        if symmetry.group.contains(h) || cosets.iter().any(|c| c.contains(h)) {
            continue;
        }
        cosets.push(symmetry.group.iter().map(|g| product(g, h)).collect());
    }
    let lines: Vec<(&Corner, &Corner)> = path.iter().flat_map(|p| p.windows(2).map(|w| (&w[0], &w[1]))).collect();
    let mut known: Vec<(K, K)> = lines.iter().map(|(a, b)| (a.k, b.k)).collect();
    let mut out = unchanged();
    for (index, coset) in cosets.iter().enumerate() {
        let mut pieces: Vec<Vec<Corner>> = Vec::new();
        for (a, b) in &lines {
            let image = |m: &M| (turned(m, &a.k), turned(m, &b.k));
            if known.iter().any(|line| symmetry.same_line(&image(&coset[0]), line)) {
                continue;
            }
            // of the images that are one line for the crystal: the one nearest to the corners it comes from
            let cost = |(p, q): &(K, K)| {
                let moved = usize::from(*p != a.k) + usize::from(*q != b.k);
                let other =
                    usize::from(symmetry.shift(p, &a.k).is_none()) + usize::from(symmetry.shift(q, &b.k).is_none());
                let all: Vec<f64> = value(p).into_iter().chain(value(q)).collect();
                let negative = all.iter().filter(|x| **x < 0.0).count();
                let size: f64 = all.iter().map(|x| x.abs()).sum();
                (moved, negative, other, size, all)
            };
            let Some((p, q)) = coset.iter().map(image).min_by(|x, y| {
                let (x, y) = (cost(x), cost(y));
                (x.0, x.1, x.2)
                    .cmp(&(y.0, y.1, y.2))
                    .then(x.3.total_cmp(&y.3))
                    .then_with(|| {
                        x.4.iter()
                            .zip(&y.4)
                            .map(|(u, v)| v.total_cmp(u))
                            .find(|o| o.is_ne())
                            .unwrap_or(std::cmp::Ordering::Equal)
                    })
            }) else {
                continue;
            };
            known.push((p, q));
            // a corner that is the point it comes from, but for a vector of the reciprocal lattice, keeps
            // its name; if both are, on another line between them, the one that was moved is marked
            let stays = |k: &K, from: &Corner| symmetry.shift(k, &from.k).is_some();
            let (mut keep_first, mut keep_second) = (stays(&p, a), stays(&q, b));
            if keep_first && keep_second {
                (keep_first, keep_second) = (p == a.k, p != a.k);
            }
            let named = |keep: bool, from: &Corner, k: K| Corner {
                name: if keep {
                    from.name.clone()
                } else {
                    marked(&from.name, index + 1)
                },
                k,
            };
            let (first, second) = (named(keep_first, a, p), named(keep_second, b, q));
            match pieces.last_mut() {
                Some(piece) if piece.last() == Some(&first) => piece.push(second),
                Some(piece) if piece.last() == Some(&second) => piece.push(first),
                _ => pieces.push(vec![first, second]),
            }
        }
        out.extend(pieces);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    const UNIT: F3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    const E: [[i32; 3]; 3] = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

    fn closed(generators: &[[[i32; 3]; 3]]) -> Vec<[[i32; 3]; 3]> {
        let mut all = vec![E];
        let mut at = 0;
        while at < all.len() {
            for g in generators {
                let p: [[i32; 3]; 3] =
                    [0, 1, 2].map(|r| [0, 1, 2].map(|c| (0..3).map(|i| all[at][r][i] * g[i][c]).sum()));
                if !all.contains(&p) {
                    all.push(p);
                }
            }
            at += 1;
        }
        all
    }

    fn at(name: &str, k: [(i64, i64); 3]) -> Corner {
        Corner { name: name.into(), k }
    }

    fn cubic_path() -> Vec<Vec<Corner>> {
        let (o, h) = ((0, 1), (1, 2));
        vec![vec![
            at("R", [h, h, h]),
            at("GAMMA", [o, o, o]),
            at("X", [h, o, o]),
            at("M", [h, h, o]),
            at("GAMMA", [o, o, o]),
        ]]
    }

    const THREEFOLD: [[i32; 3]; 3] = [[0, 0, 1], [1, 0, 0], [0, 1, 0]];
    const TWOFOLD_Z: [[i32; 3]; 3] = [[-1, 0, 0], [0, -1, 0], [0, 0, 1]];
    const TWOFOLD_X: [[i32; 3]; 3] = [[1, 0, 0], [0, -1, 0], [0, 0, -1]];
    const FOURFOLD_Z: [[i32; 3]; 3] = [[0, -1, 0], [1, 0, 0], [0, 0, 1]];

    #[test]
    fn a_crystal_with_the_symmetry_of_its_lattice_keeps_the_path() {
        let all = closed(&[THREEFOLD, FOURFOLD_Z]);
        assert_eq!(all.len(), 24);
        assert_eq!(
            with_lines_of_the_crystal(&cubic_path(), &UNIT, &UNIT, &all),
            cubic_path()
        );
        // operations that are none of the lattice described: nothing is done
        let stretched = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.3]];
        assert_eq!(
            with_lines_of_the_crystal(&cubic_path(), &stretched, &UNIT, &all),
            cubic_path()
        );
    }

    #[test]
    fn a_cubic_crystal_without_fourfold_axes() {
        // the point group T (pyrite has Th): the lines X - M along the first and along the second axis differ
        let all = closed(&[THREEFOLD, TWOFOLD_Z, TWOFOLD_X]);
        assert_eq!(all.len(), 12);
        let path = with_lines_of_the_crystal(&cubic_path(), &UNIT, &UNIT, &all);
        assert_eq!(path.len(), 2);
        assert_eq!(path[0], cubic_path()[0]);
        let (o, h) = ((0, 1), (1, 2));
        assert_eq!(path[1], vec![at("X", [h, o, o]), at("M'", [h, o, h])]);
    }

    #[test]
    fn a_tetragonal_crystal_without_twofold_axes_across() {
        // 4/m: the plane z = 0 has no mirror line, but every line of the path is turned into itself or into
        // its image by the fourfold axis, the inversion and a vector of the reciprocal lattice (X - M at
        // -u 1/2 0 by the twofold axis and 0 1 0): the energies differ off the lines only
        let (o, h) = ((0, 1), (1, 2));
        let path = vec![vec![
            at("GAMMA", [o, o, o]),
            at("X", [o, h, o]),
            at("M", [h, h, o]),
            at("GAMMA", [o, o, o]),
            at("Z", [o, o, h]),
            at("R", [o, h, h]),
            at("A", [h, h, h]),
            at("Z", [o, o, h]),
        ]];
        let cell = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 0.7]];
        assert_eq!(
            with_lines_of_the_crystal(&path, &cell, &UNIT, &closed(&[FOURFOLD_Z])),
            path
        );
        // an orthorhombic crystal in a cell with two equal lengths: the two axes are not the same
        let lower = with_lines_of_the_crystal(&path, &cell, &UNIT, &closed(&[TWOFOLD_Z, TWOFOLD_X]));
        let added: Vec<Vec<&str>> = lower[1..]
            .iter()
            .map(|p| p.iter().map(|c| c.name.as_str()).collect())
            .collect();
        assert_eq!(added, [vec!["GAMMA", "X'", "M"], vec!["Z", "R'", "A"]]);
        assert_eq!(lower[1][1].k, [h, o, o]);
        assert_eq!(lower[2][1].k, [h, o, h]);
    }

    #[test]
    fn a_hexagonal_lattice_with_a_trigonal_crystal() {
        // the units of case.klist of the lattice H: two reciprocal vectors at 60 degrees
        let s = 3.0f64.sqrt();
        let cell = [[2.0 / s, 1.0 / s, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 0.6]];
        let (o, h, t) = ((0, 1), (1, 2), (1, 3));
        let path = vec![
            vec![
                at("GAMMA", [o, o, o]),
                at("M", [h, o, o]),
                at("K", [t, t, o]),
                at("GAMMA", [o, o, o]),
                at("A", [o, o, h]),
                at("L", [h, o, h]),
                at("H", [t, t, h]),
                at("A", [o, o, h]),
            ],
            vec![at("L", [h, o, h]), at("M", [h, o, o])],
            vec![at("H", [t, t, h]), at("K", [t, t, o])],
        ];
        // on the lattice vectors: the sixfold axis, a twofold axis in the plane, the threefold axis
        let six = [[1, -1, 0], [1, 0, 0], [0, 0, 1]];
        let three = [[0, -1, 0], [1, -1, 0], [0, 0, 1]];
        let across = [[0, 1, 0], [1, 0, 0], [0, 0, -1]];
        let names = |p: &[Vec<Corner>]| -> Vec<String> {
            p.iter()
                .map(|x| x.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join(" "))
                .collect()
        };
        assert_eq!(closed(&[six, across]).len(), 12);
        assert_eq!(
            with_lines_of_the_crystal(&path, &cell, &UNIT, &closed(&[six, across])),
            path
        );
        // 6/m: as for 4/m no line of the path is another line
        assert_eq!(with_lines_of_the_crystal(&path, &cell, &UNIT, &closed(&[six])), path);
        // -3: the plane z = 0 is no mirror plane. In the planes z = 0 and z = 1/2 and on M - L nothing is
        // lost (the inversion and a vector of the reciprocal lattice do what the mirror plane did), but the
        // edge K - H has an image that is another line: from K down to the corner below, which is the other kind of corner
        let lower = with_lines_of_the_crystal(&path, &cell, &UNIT, &closed(&[three]));
        assert_eq!(lower[..3], path[..]);
        assert_eq!(names(&lower[3..]), ["H' K"]);
        assert_eq!(lower[3][0].k, [t, t, (-1, 2)]);
        assert_eq!(lower[3][1].k, [t, t, o]);
    }

    #[test]
    fn fractions_stay_fractions() {
        assert_eq!(
            turned(&[[0, -1, 0], [1, -1, 0], [0, 0, 1]], &[(1, 3), (2, 3), (1, 2)]),
            [(-2, 3), (-1, 3), (1, 2)]
        );
        assert_eq!(marked("GAMMA", 2), "GAMMA''");
        assert_eq!(marked("ABCDEFGHIJ", 1), "ABCDEFGHI'");
    }
}
