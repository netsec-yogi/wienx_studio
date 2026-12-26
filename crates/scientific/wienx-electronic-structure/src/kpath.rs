//! The usual paths of the lattices whose Brillouin zone depends on the cell: body-centred and face-centred
//! tetragonal and orthorhombic, base-centred orthorhombic, rhombohedral, monoclinic and triclinic.
//!
//! The corners and the paths are those of W. Setyawan and S. Curtarolo, Comput. Mater. Sci. 49, 299 (2010).
//! They give them for a standard cell (the axes in a certain order, the oblique angle below 90 degrees) in
//! the reciprocal vectors of its primitive cell; here the cell of the struct file is brought to the standard
//! one by an exchange of axes (in the oblique plane of a monoclinic cell by another choice of its two
//! vectors), and the corners are given back in the units of `case.klist` of the struct file as it is: the
//! reciprocal vectors of the conventional cell for the lattices F, B and C with right angles, those of the
//! primitive cell for R, for CXZ with an oblique angle (`lapw1` takes them so) and for P.
//!
//! The order of the paper for a monoclinic cell (b not longer than c, the angle between them below 90
//! degrees) does not settle the cell: the oblique plane has several pairs of vectors that keep it, and for a
//! centred lattice the table puts its corners on the Brillouin zone for some of them only, often for none
//! that keeps the order of the lengths. So the cell is chosen by what the table is for: every corner of the
//! path must lie in the first Brillouin zone ([`in_zone`]). The same is asked of every other table here
//! before a path is given.
//!
//! Many corners lie where the cell puts them, not at a fraction: they are rounded to 1/1000 of a reciprocal
//! vector, which is what the columns of `case.klist_band` leave room for.
//!
//! A triclinic cell has no corner of symmetry but the eight points that are their own inverse; its path are
//! the lines from GAMMA to the other seven, named by the axes of the struct file as it is (the names of the
//! paper belong to a reduced cell, which a struct file need not hold).

use crate::bands::Corner;

type Points = Vec<(&'static str, [f64; 3])>;
type Table = (Points, &'static str);

const G: (&str, [f64; 3]) = ("GAMMA", [0.0, 0.0, 0.0]);

fn same(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-6
}

/// Body-centred tetragonal, in the primitive vectors of the paper.
fn bct(a: f64, c: f64) -> Table {
    let (a2, c2) = (a * a, c * c);
    if c < a {
        let e = 0.25 * (1.0 + c2 / a2);
        (
            vec![
                G,
                ("M", [-0.5, 0.5, 0.5]),
                ("N", [0.0, 0.5, 0.0]),
                ("P", [0.25, 0.25, 0.25]),
                ("X", [0.0, 0.0, 0.5]),
                ("Z", [e, e, -e]),
                ("Z1", [-e, 1.0 - e, e]),
            ],
            "GAMMA X M GAMMA Z P N Z1 M | X P",
        )
    } else {
        let e = 0.25 * (1.0 + a2 / c2);
        let z = 0.5 * a2 / c2;
        (
            vec![
                G,
                ("N", [0.0, 0.5, 0.0]),
                ("P", [0.25, 0.25, 0.25]),
                ("SIGMA", [-e, e, e]),
                ("SIGMA1", [e, 1.0 - e, -e]),
                ("X", [0.0, 0.0, 0.5]),
                ("Y", [-z, z, 0.5]),
                ("Y1", [0.5, 0.5, -z]),
                ("Z", [0.5, 0.5, -0.5]),
            ],
            "GAMMA X Y SIGMA GAMMA Z SIGMA1 N P Y1 Z | X P",
        )
    }
}

/// Simple tetragonal (a centred lattice with two equal axes is one).
fn tet() -> Table {
    (
        vec![
            G,
            ("X", [0.0, 0.5, 0.0]),
            ("M", [0.5, 0.5, 0.0]),
            ("Z", [0.0, 0.0, 0.5]),
            ("R", [0.0, 0.5, 0.5]),
            ("A", [0.5, 0.5, 0.5]),
        ],
        "GAMMA X M GAMMA Z R A Z",
    )
}

/// Face-centred orthorhombic, a < b < c.
fn orcf(a: f64, b: f64, c: f64) -> Table {
    let (a2, b2, c2) = (a * a, b * b, c * c);
    let minus = 0.25 * (1.0 + a2 / b2 - a2 / c2);
    let plus = 0.25 * (1.0 + a2 / b2 + a2 / c2);
    let difference = 1.0 - a2 / b2 - a2 / c2;
    if difference > -1e-6 {
        let (z, e) = (minus, plus);
        let points = vec![
            G,
            ("A", [0.5, 0.5 + z, z]),
            ("A1", [0.5, 0.5 - z, 1.0 - z]),
            ("L", [0.5, 0.5, 0.5]),
            ("T", [1.0, 0.5, 0.5]),
            ("X", [0.0, e, e]),
            ("X1", [1.0, 1.0 - e, 1.0 - e]),
            ("Y", [0.5, 0.0, 0.5]),
            ("Z", [0.5, 0.5, 0.0]),
        ];
        if difference < 1e-6 {
            (points, "GAMMA Y T Z GAMMA X A1 Y | X A Z | L GAMMA")
        } else {
            (points, "GAMMA Y T Z GAMMA X A1 Y | T X1 | X A Z | L GAMMA")
        }
    } else {
        let p = 0.25 * (1.0 + c2 / b2 - c2 / a2);
        let d = 0.25 * (1.0 + b2 / a2 - b2 / c2);
        let e = minus;
        (
            vec![
                G,
                ("C", [0.5, 0.5 - e, 1.0 - e]),
                ("C1", [0.5, 0.5 + e, e]),
                ("D", [0.5 - d, 0.5, 1.0 - d]),
                ("D1", [0.5 + d, 0.5, d]),
                ("L", [0.5, 0.5, 0.5]),
                ("H", [1.0 - p, 0.5 - p, 0.5]),
                ("H1", [p, 0.5 + p, 0.5]),
                ("X", [0.0, 0.5, 0.5]),
                ("Y", [0.5, 0.0, 0.5]),
                ("Z", [0.5, 0.5, 0.0]),
            ],
            "GAMMA Y C D X GAMMA Z D1 H C | C1 Z | X H1 | H Y | L GAMMA",
        )
    }
}

/// Body-centred orthorhombic, a < b < c.
fn orci(a: f64, b: f64, c: f64) -> Table {
    let (a2, b2, c2) = (a * a, b * b, c * c);
    let z = 0.25 * (1.0 + a2 / c2);
    let e = 0.25 * (1.0 + b2 / c2);
    let d = 0.25 * (b2 - a2) / c2;
    let m = 0.25 * (a2 + b2) / c2;
    (
        vec![
            G,
            ("L", [-m, m, 0.5 - d]),
            ("L1", [m, -m, 0.5 + d]),
            ("L2", [0.5 - d, 0.5 + d, -m]),
            ("R", [0.0, 0.5, 0.0]),
            ("S", [0.5, 0.0, 0.0]),
            ("T", [0.0, 0.0, 0.5]),
            ("W", [0.25, 0.25, 0.25]),
            ("X", [-z, z, z]),
            ("X1", [z, 1.0 - z, -z]),
            ("Y", [e, -e, e]),
            ("Y1", [1.0 - e, e, -e]),
            ("Z", [0.5, 0.5, -0.5]),
        ],
        "GAMMA X L T W R X1 Z GAMMA Y S W | L1 Y | Y1 Z",
    )
}

/// Base-centred orthorhombic: the centred face holds a and b, a < b.
fn orcc(a: f64, b: f64) -> Table {
    let z = 0.25 * (1.0 + a * a / (b * b));
    (
        vec![
            G,
            ("A", [z, z, 0.5]),
            ("A1", [-z, 1.0 - z, 0.5]),
            ("R", [0.0, 0.5, 0.5]),
            ("S", [0.0, 0.5, 0.0]),
            ("T", [-0.5, 0.5, 0.5]),
            ("X", [z, z, 0.0]),
            ("X1", [-z, 1.0 - z, 0.0]),
            ("Y", [-0.5, 0.5, 0.0]),
            ("Z", [0.0, 0.0, 0.5]),
        ],
        "GAMMA X S R A Z GAMMA Y X1 A1 T Y | Z T",
    )
}

/// Rhombohedral, by the cosine of the angle between its primitive vectors.
fn rhl(cosine: f64) -> Table {
    if cosine > 0.0 {
        let e = (1.0 + 4.0 * cosine) / (2.0 + 4.0 * cosine);
        let n = 0.75 - 0.5 * e;
        (
            vec![
                G,
                ("B", [e, 0.5, 1.0 - e]),
                ("B1", [0.5, 1.0 - e, e - 1.0]),
                ("F", [0.5, 0.5, 0.0]),
                ("L", [0.5, 0.0, 0.0]),
                ("L1", [0.0, 0.0, -0.5]),
                ("P", [e, n, n]),
                ("P1", [1.0 - n, 1.0 - n, 1.0 - e]),
                ("P2", [n, n, e - 1.0]),
                ("Q", [1.0 - n, n, 0.0]),
                ("X", [n, 0.0, -n]),
                ("Z", [0.5, 0.5, 0.5]),
            ],
            "GAMMA L B1 | B Z GAMMA X | Q F P1 Z | L P",
        )
    } else {
        // 1 / (2 tan^2(alpha / 2))
        let e = (1.0 + cosine) / (2.0 * (1.0 - cosine));
        let n = 0.75 - 0.5 * e;
        (
            vec![
                G,
                ("F", [0.5, -0.5, 0.0]),
                ("L", [0.5, 0.0, 0.0]),
                ("P", [1.0 - n, -n, 1.0 - n]),
                ("P1", [n, n - 1.0, n - 1.0]),
                ("Q", [e, e, e]),
                ("Q1", [1.0 - e, -e, -e]),
                ("Z", [0.5, -0.5, 0.5]),
            ],
            "GAMMA P Z Q GAMMA F P1 Q1 L Z",
        )
    }
}

/// Simple monoclinic: a is the axis at right angles to b and c, b <= c, the angle between b and c below 90.
fn mcl(b: f64, c: f64, cosine: f64) -> Table {
    let sine2 = 1.0 - cosine * cosine;
    let e = (1.0 - b * cosine / c) / (2.0 * sine2);
    let n = 0.5 - e * c * cosine / b;
    (
        vec![
            G,
            ("A", [0.5, 0.5, 0.0]),
            ("C", [0.0, 0.5, 0.5]),
            ("D", [0.5, 0.0, 0.5]),
            ("D1", [0.5, 0.0, -0.5]),
            ("E", [0.5, 0.5, 0.5]),
            ("H", [0.0, e, 1.0 - n]),
            ("H1", [0.0, 1.0 - e, n]),
            ("H2", [0.0, e, -n]),
            ("M", [0.5, e, 1.0 - n]),
            ("M1", [0.5, 1.0 - e, n]),
            ("M2", [0.5, e, -n]),
            ("X", [0.0, 0.5, 0.0]),
            ("Y", [0.0, 0.0, 0.5]),
            ("Y1", [0.0, 0.0, -0.5]),
            ("Z", [0.5, 0.0, 0.0]),
        ],
        "GAMMA Y H C E M1 A X H1 | M D Z | Y D",
    )
}

/// Base-centred monoclinic: a at right angles to b and c, the face of a and b centred, b <= c, the angle
/// between b and c below 90.
fn mclc(a: f64, b: f64, c: f64, cosine: f64) -> Table {
    let (a2, b2) = (a * a, b * b);
    let sine2 = 1.0 - cosine * cosine;
    // the sign of the cosine of the angle between the first two reciprocal vectors of the primitive cell
    let k = 1.0 - b2 * sine2 / a2;
    if k < 1e-6 {
        let z = (2.0 - b * cosine / c) / (4.0 * sine2);
        let e = 0.5 + 2.0 * z * c * cosine / b;
        let s = 0.75 - a2 / (4.0 * b2 * sine2);
        let p = s + (0.75 - s) * b * cosine / c;
        let points = vec![
            G,
            ("N", [0.5, 0.0, 0.0]),
            ("N1", [0.0, -0.5, 0.0]),
            ("F", [1.0 - z, 1.0 - z, 1.0 - e]),
            ("F1", [z, z, e]),
            ("F2", [-z, -z, 1.0 - e]),
            ("F3", [1.0 - z, -z, 1.0 - e]),
            ("I", [p, 1.0 - p, 0.5]),
            ("I1", [1.0 - p, p - 1.0, 0.5]),
            ("L", [0.5, 0.5, 0.5]),
            ("M", [0.5, 0.0, 0.5]),
            ("X", [1.0 - s, s - 1.0, 0.0]),
            ("X1", [s, 1.0 - s, 0.0]),
            ("X2", [s - 1.0, -s, 0.0]),
            ("Y", [0.5, 0.5, 0.0]),
            ("Y1", [-0.5, -0.5, 0.0]),
            ("Z", [0.0, 0.0, 0.5]),
        ];
        return if k > -1e-6 {
            (points, "GAMMA Y F L I | I1 Z F1 | N GAMMA M")
        } else {
            (points, "GAMMA Y F L I | I1 Z F1 | Y X1 | X GAMMA N | M GAMMA")
        };
    }
    let which = b * cosine / c + b2 * sine2 / a2 - 1.0;
    if which < 1e-6 {
        let m = 0.25 * (1.0 + b2 / a2);
        let d = b * c * cosine / (2.0 * a2);
        let z = m - 0.25 + (1.0 - b * cosine / c) / (4.0 * sine2);
        let e = 0.5 + 2.0 * z * c * cosine / b;
        let p = 1.0 + z - 2.0 * m;
        let s = e - 2.0 * d;
        let points = vec![
            G,
            ("F", [1.0 - p, 1.0 - p, 1.0 - s]),
            ("F1", [p, p - 1.0, s]),
            ("F2", [1.0 - p, -p, 1.0 - s]),
            ("H", [z, z, e]),
            ("H1", [1.0 - z, -z, 1.0 - e]),
            ("H2", [-z, -z, 1.0 - e]),
            ("I", [0.5, -0.5, 0.5]),
            ("M", [0.5, 0.0, 0.5]),
            ("N", [0.5, 0.0, 0.0]),
            ("N1", [0.0, -0.5, 0.0]),
            ("X", [0.5, -0.5, 0.0]),
            ("Y", [m, m, d]),
            ("Y1", [1.0 - m, -m, -d]),
            ("Y2", [-m, -m, -d]),
            ("Y3", [m, m - 1.0, d]),
            ("Z", [0.0, 0.0, 0.5]),
        ];
        return if which > -1e-6 {
            (points, "GAMMA Y F H Z I | H1 Y1 X GAMMA N | M GAMMA")
        } else {
            (points, "GAMMA Y F H Z I F1 | H1 Y1 X GAMMA N | M GAMMA")
        };
    }
    let z = 0.25 * (b2 / a2 + (1.0 - b * cosine / c) / sine2);
    let e = 0.5 + 2.0 * z * c * cosine / b;
    let m = 0.5 * e + b2 / (4.0 * a2) - b * c * cosine / (2.0 * a2);
    let n = 2.0 * m - z;
    let w = (4.0 * n - 1.0 - b2 * sine2 / a2) * c / (2.0 * b * cosine);
    let d = z * c * cosine / b + w / 2.0 - 0.25;
    let r = 1.0 - z * a2 / b2;
    (
        vec![
            G,
            ("F", [n, n, w]),
            ("F1", [1.0 - n, 1.0 - n, 1.0 - w]),
            ("F2", [n, n - 1.0, w]),
            ("H", [z, z, e]),
            ("H1", [1.0 - z, -z, 1.0 - e]),
            ("H2", [-z, -z, 1.0 - e]),
            ("I", [r, 1.0 - r, 0.5]),
            ("I1", [1.0 - r, r - 1.0, 0.5]),
            ("L", [0.5, 0.5, 0.5]),
            ("M", [0.5, 0.0, 0.5]),
            ("N", [0.5, 0.0, 0.0]),
            ("N1", [0.0, -0.5, 0.0]),
            ("X", [0.5, -0.5, 0.0]),
            ("Y", [m, m, d]),
            ("Y1", [1.0 - m, -m, -d]),
            ("Y2", [-m, -m, -d]),
            ("Y3", [m, m - 1.0, d]),
            ("Z", [0.0, 0.0, 0.5]),
        ],
        "GAMMA Y F L I | I1 Z H F1 | H1 Y1 X GAMMA N | M GAMMA",
    )
}

/// The points that are their own inverse, in the vectors of the cell as it is.
fn tri() -> Table {
    (
        vec![
            G,
            ("X", [0.5, 0.0, 0.0]),
            ("Y", [0.0, 0.5, 0.0]),
            ("Z", [0.0, 0.0, 0.5]),
            ("L", [0.5, 0.5, 0.0]),
            ("M", [0.0, 0.5, 0.5]),
            ("N", [0.5, 0.0, 0.5]),
            ("R", [0.5, 0.5, 0.5]),
        ],
        "X GAMMA Y | L GAMMA Z | N GAMMA M | R GAMMA",
    )
}

/// From the reciprocal vectors of the primitive cell of the paper to those of its conventional cell.
fn from_body(f: [f64; 3]) -> [f64; 3] {
    [f[1] + f[2], f[0] + f[2], f[0] + f[1]]
}

fn from_face(f: [f64; 3]) -> [f64; 3] {
    [-f[0] + f[1] + f[2], f[0] - f[1] + f[2], f[0] + f[1] - f[2]]
}

/// A cell of twice the area, its two equal axes along the diagonals of the smaller one: from the smaller
/// cell to the larger.
fn from_diagonal(h: [f64; 3]) -> [f64; 3] {
    [h[0] + h[1], h[1] - h[0], h[2]]
}

/// A pair of vectors of the oblique plane: (m, n, p, q), the two lengths and the cosine of their angle.
type Pair = ([i64; 4], f64, f64, f64);

/// The two vectors of the oblique plane for the tables of the paper: b = m u + n v and c = p u + q v with an
/// angle below 90 degrees between them, for which `valid` holds. There are several such pairs; `valid` says
/// for each how many corners of its path fall together (a lattice between two kinds of the paper is of the
/// one kind in some cells and of the other, with corners fallen together, in others): the pair with the
/// fewest is taken, among those one with b not longer than c if there is one, and then the shortest.
/// `centred`: u lies in the centred face, which b must then do as well. Returns (m, n, p, q), the two
/// lengths and the cosine of the angle.
fn oblique(u: f64, v: f64, cosine: f64, centred: bool, valid: impl Fn(f64, f64, f64) -> Option<usize>) -> Option<Pair> {
    let mut found: Vec<(usize, bool, f64, Pair)> = Vec::new();
    let dot = u * v * cosine;
    for m in 0i64..=3 {
        for n in -3i64..=3 {
            if centred && (m % 2 == 0 || n % 2 != 0) {
                continue;
            }
            for p in -3i64..=3 {
                for q in -3i64..=3 {
                    if (m * q - n * p).abs() != 1 || (m == 0 && n < 0) {
                        continue;
                    }
                    let (mf, nf, pf, qf) = (m as f64, n as f64, p as f64, q as f64);
                    let b2 = mf * mf * u * u + nf * nf * v * v + 2.0 * mf * nf * dot;
                    let c2 = pf * pf * u * u + qf * qf * v * v + 2.0 * pf * qf * dot;
                    let bc = mf * pf * u * u + nf * qf * v * v + (mf * qf + nf * pf) * dot;
                    let cos = bc / (b2 * c2).sqrt();
                    if cos < 1e-7 {
                        continue;
                    }
                    let Some(together) = valid(b2.sqrt(), c2.sqrt(), cos) else {
                        continue;
                    };
                    let longer = b2 > c2 * (1.0 + 1e-9);
                    found.push((together, longer, b2 + c2, ([m, n, p, q], b2.sqrt(), c2.sqrt(), cos)));
                }
            }
        }
    }
    found.sort_by(|x, y| x.0.cmp(&y.0).then(x.1.cmp(&y.1)).then(x.2.total_cmp(&y.2)));
    found.first().map(|x| x.3)
}

type Cell = [[f64; 3]; 3];

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The reciprocal vectors (without the factor 2 pi) of a cell given by its three vectors.
fn reciprocal(cell: &Cell) -> Cell {
    let volume = dot(cell[0], cross(cell[1], cell[2]));
    [
        cross(cell[1], cell[2]).map(|x| x / volume),
        cross(cell[2], cell[0]).map(|x| x / volume),
        cross(cell[0], cell[1]).map(|x| x / volume),
    ]
}

/// Whether every corner on the path of a table lies in the first Brillouin zone of the primitive cell of
/// the paper (on its surface or inside): no point of the reciprocal lattice is nearer to it than the origin.
/// This is what tells a cell for which the table holds from one for which it does not. (The room of 1e-5
/// is for a cell between two kinds of a lattice, whose lengths a struct file holds to six decimals; a table
/// that does not hold is off by a hundredth and more.)
fn in_zone(table: &Table, cell: &Cell) -> bool {
    let b = reciprocal(cell);
    let at = |f: [f64; 3]| [0, 1, 2].map(|i| f[0] * b[0][i] + f[1] * b[1][i] + f[2] * b[2][i]);
    let scale = dot(b[0], b[0]).max(dot(b[1], b[1])).max(dot(b[2], b[2]));
    table.1.split_whitespace().filter(|name| *name != "|").all(|name| {
        let Some(point) = table.0.iter().find(|p| p.0 == name) else {
            return false;
        };
        let k = at(point.1);
        let own = dot(k, k);
        (-3i32..=3).all(|i| {
            (-3i32..=3).all(|j| {
                (-3i32..=3).all(|l| {
                    let g = at([f64::from(i), f64::from(j), f64::from(l)]);
                    let d = [k[0] - g[0], k[1] - g[1], k[2] - g[2]];
                    dot(d, d) > own - 1e-5 * scale
                })
            })
        })
    })
}

/// The primitive cells of the paper.
fn body_cell(a: f64, b: f64, c: f64) -> Cell {
    [
        [-a / 2.0, b / 2.0, c / 2.0],
        [a / 2.0, -b / 2.0, c / 2.0],
        [a / 2.0, b / 2.0, -c / 2.0],
    ]
}

fn face_cell(a: f64, b: f64, c: f64) -> Cell {
    [
        [0.0, b / 2.0, c / 2.0],
        [a / 2.0, 0.0, c / 2.0],
        [a / 2.0, b / 2.0, 0.0],
    ]
}

fn base_cell(a: f64, b: f64, c: f64) -> Cell {
    [[a / 2.0, -b / 2.0, 0.0], [a / 2.0, b / 2.0, 0.0], [0.0, 0.0, c]]
}

fn rhombohedral_cell(cosine: f64) -> Cell {
    let (c2, s2) = (((1.0 + cosine) / 2.0).sqrt(), ((1.0 - cosine) / 2.0).sqrt());
    let x = cosine / c2;
    [[c2, -s2, 0.0], [c2, s2, 0.0], [x, 0.0, (1.0 - x * x).sqrt()]]
}

fn mcl_cell(a: f64, b: f64, c: f64, cosine: f64) -> Cell {
    [
        [a, 0.0, 0.0],
        [0.0, b, 0.0],
        [0.0, c * cosine, c * (1.0 - cosine * cosine).sqrt()],
    ]
}

fn mclc_cell(a: f64, b: f64, c: f64, cosine: f64) -> Cell {
    [
        [a / 2.0, b / 2.0, 0.0],
        [-a / 2.0, b / 2.0, 0.0],
        [0.0, c * cosine, c * (1.0 - cosine * cosine).sqrt()],
    ]
}

/// From the coordinates along b and c of [`oblique`] to those along u and v.
fn from_oblique(t: [i64; 4], b: f64, c: f64) -> (f64, f64) {
    let [m, n, p, q] = t.map(|x| x as f64);
    let det = m * q - n * p;
    ((q * b - n * c) / det, (-p * b + m * c) / det)
}

fn fraction(x: f64) -> (i64, i64) {
    let n = (x * 1000.0).round() as i64;
    let g = gcd(n, 1000).max(1);
    (n / g, 1000 / g)
}

fn gcd(a: i64, b: i64) -> i64 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}

/// The table in the units of `case.klist`: `units` turns a point of the paper into them.
fn pieces(table: &Table, units: impl Fn([f64; 3]) -> [f64; 3]) -> Vec<Vec<Corner>> {
    let mut out = Vec::new();
    for piece in table.1.split('|') {
        let mut list: Vec<Corner> = Vec::new();
        for name in piece.split_whitespace() {
            let Some(point) = table.0.iter().find(|p| p.0 == name) else {
                continue;
            };
            let k = units(point.1).map(fraction);
            // where the cell makes two corners one point, the line between them is none
            if list.last().is_none_or(|last| last.k != k) {
                list.push(Corner { name: name.into(), k });
            }
        }
        if list.len() > 1 {
            out.push(list);
        }
    }
    out
}

/// For [`oblique`]: `None` if the table puts a corner outside the first Brillouin zone of this cell, else how
/// many corners of the path fall together with the one before them.
fn judged(table: &Table, cell: &Cell) -> Option<usize> {
    if !in_zone(table, cell) {
        return None;
    }
    let all = table.1.split_whitespace().filter(|name| *name != "|").count();
    let kept: usize = pieces(table, |f| f).iter().map(Vec::len).sum();
    Some(all - kept)
}

/// The usual path of the lattices this module knows; `None` for another one, and for a cell on which the
/// table of its lattice would put a corner outside the first Brillouin zone (none is known).
pub(crate) fn usual(lattice: &str, lengths: [f64; 3], angles: [f64; 3]) -> Option<Vec<Vec<Corner>>> {
    let right = angles.map(|a| same(a, 90.0));
    let all_right = right.iter().all(|r| *r);
    let equal: Vec<(usize, usize)> = [(0, 1), (0, 2), (1, 2)]
        .into_iter()
        .filter(|(i, j)| same(lengths[*i], lengths[*j]))
        .collect();
    // the axes from the shortest to the longest
    let mut order = [0, 1, 2];
    order.sort_by(|i, j| lengths[*i].total_cmp(&lengths[*j]));
    let place = |h: [f64; 3], axes: [usize; 3]| {
        let mut k = [0.0; 3];
        for (value, axis) in h.iter().zip(axes) {
            k[axis] = *value;
        }
        k
    };
    let third = |i: usize, j: usize| 3 - i - j;
    let cosine = |angle: f64| (angle * std::f64::consts::PI / 180.0).cos();
    let checked = |table: Table, cell: Cell| in_zone(&table, &cell).then_some(table);
    match lattice.trim() {
        "B" if all_right && equal.len() == 1 => {
            let (i, j) = equal[0];
            let w = third(i, j);
            let (a, c) = (lengths[i], lengths[w]);
            let table = checked(bct(a, c), body_cell(a, a, c))?;
            Some(pieces(&table, |f| place(from_body(f), [i, j, w])))
        }
        "B" if all_right && equal.is_empty() => {
            let [a, b, c] = order.map(|i| lengths[i]);
            let table = checked(orci(a, b, c), body_cell(a, b, c))?;
            Some(pieces(&table, |f| place(from_body(f), order)))
        }
        "F" if all_right && equal.len() == 1 => {
            // body-centred tetragonal on the diagonals of the two equal axes
            let (i, j) = equal[0];
            let w = third(i, j);
            let (a, c) = (lengths[i] / 2.0f64.sqrt(), lengths[w]);
            let table = checked(bct(a, c), body_cell(a, a, c))?;
            Some(pieces(&table, |f| place(from_diagonal(from_body(f)), [i, j, w])))
        }
        "F" if all_right && equal.is_empty() => {
            let [a, b, c] = order.map(|i| lengths[i]);
            let table = checked(orcf(a, b, c), face_cell(a, b, c))?;
            Some(pieces(&table, |f| place(from_face(f), order)))
        }
        "CXY" | "CXZ" | "CYZ" if all_right => {
            let (i, j) = match lattice.trim() {
                "CXY" => (0, 1),
                "CXZ" => (0, 2),
                _ => (1, 2),
            };
            let w = third(i, j);
            if same(lengths[i], lengths[j]) {
                // simple tetragonal on the diagonals of the two equal axes
                return Some(pieces(&tet(), |f| place(from_diagonal(f), [i, j, w])));
            }
            let (s, l) = if lengths[i] < lengths[j] { (i, j) } else { (j, i) };
            let table = checked(
                orcc(lengths[s], lengths[l]),
                base_cell(lengths[s], lengths[l], lengths[w]),
            )?;
            Some(pieces(&table, |f| place([f[0] + f[1], -f[0] + f[1], f[2]], [s, l, w])))
        }
        "CXZ" if right[0] && right[1] => {
            // the centred face holds the first and the third axis; the third is the one at right angles
            let a = lengths[2];
            let valid = |b: f64, c: f64, cos: f64| judged(&mclc(a, b, c, cos), &mclc_cell(a, b, c, cos));
            let (t, b, c, cos) = oblique(lengths[0], lengths[1], cosine(angles[2]), true, valid)?;
            Some(pieces(&mclc(a, b, c, cos), |f| {
                let (u, v) = from_oblique(t, f[0] + f[1], f[2]);
                let a = f[0] - f[1];
                [(u - a) / 2.0, v, (u + a) / 2.0]
            }))
        }
        "R" => {
            // the angle between the primitive vectors of the hexagonal cell (a, a, c)
            let (a2, c2) = (lengths[0] * lengths[0], lengths[2] * lengths[2]);
            let cos = (2.0 * c2 - 3.0 * a2) / (2.0 * (c2 + 3.0 * a2));
            let table = checked(rhl(cos), rhombohedral_cell(cos))?;
            Some(pieces(&table, |f| f))
        }
        "P" if right.iter().filter(|r| **r).count() == 2 => {
            // the axis at right angles to the other two is the one opposite to the oblique angle
            let w = right.iter().position(|r| !*r)?;
            let (i, j) = match w {
                0 => (1, 2),
                1 => (0, 2),
                _ => (0, 1),
            };
            let a = lengths[w];
            let valid = |b: f64, c: f64, cos: f64| judged(&mcl(b, c, cos), &mcl_cell(a, b, c, cos));
            let (t, b, c, cos) = oblique(lengths[i], lengths[j], cosine(angles[w]), false, valid)?;
            Some(pieces(&mcl(b, c, cos), |f| {
                let (u, v) = from_oblique(t, f[1], f[2]);
                place([f[0], u, v], [w, i, j])
            }))
        }
        "P" if !all_right => Some(pieces(&tri(), |f| f)),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The reciprocal vectors of the units of `case.klist` as `lapw1` takes them, and the points of the
    /// reciprocal lattice around the origin, both Cartesian: written down here from the lattice alone, with
    /// nothing of the tables.
    fn lattice(kind: &str, l: [f64; 3], angles: [f64; 3]) -> (Cell, Vec<[f64; 3]>) {
        let rad = |x: f64| x * std::f64::consts::PI / 180.0;
        let all_right = angles.iter().all(|a| same(*a, 90.0));
        let (units, rule): (Cell, fn(i32, i32, i32) -> bool) = match kind {
            "R" => {
                let s = 1.0 / 3.0f64.sqrt();
                (
                    [
                        [s / l[0], -1.0 / l[0], 1.0 / l[2]],
                        [s / l[0], 1.0 / l[0], 1.0 / l[2]],
                        [-2.0 * s / l[0], 0.0, 1.0 / l[2]],
                    ],
                    |_, _, _| true,
                )
            }
            "CXZ" if !all_right => {
                let g = rad(angles[2]);
                let (a, b, c) = (
                    [l[0] * g.sin(), l[0] * g.cos(), 0.0],
                    [0.0, l[1], 0.0],
                    [0.0, 0.0, l[2]],
                );
                let half = |x: [f64; 3], y: [f64; 3], sign: f64| [0, 1, 2].map(|i| (x[i] + sign * y[i]) / 2.0);
                (reciprocal(&[half(a, c, -1.0), b, half(a, c, 1.0)]), |_, _, _| true)
            }
            _ => {
                let (ca, cb, cg, sg) = (
                    rad(angles[0]).cos(),
                    rad(angles[1]).cos(),
                    rad(angles[2]).cos(),
                    rad(angles[2]).sin(),
                );
                let cx = cb;
                let cy = (ca - cb * cg) / sg;
                let cell = [
                    [l[0], 0.0, 0.0],
                    [l[1] * cg, l[1] * sg, 0.0],
                    [l[2] * cx, l[2] * cy, l[2] * (1.0 - cx * cx - cy * cy).sqrt()],
                ];
                let rule: fn(i32, i32, i32) -> bool = match kind {
                    "F" => |h, k, l| (h + k) % 2 == 0 && (h + l) % 2 == 0,
                    "B" => |h, k, l| (h + k + l) % 2 == 0,
                    "CXY" => |h, k, _| (h + k) % 2 == 0,
                    "CXZ" => |h, _, l| (h + l) % 2 == 0,
                    "CYZ" => |_, k, l| (k + l) % 2 == 0,
                    _ => |_, _, _| true,
                };
                (reciprocal(&cell), rule)
            }
        };
        let mut points = Vec::new();
        for h in -6i32..=6 {
            for k in -6i32..=6 {
                for m in -6i32..=6 {
                    if (h, k, m) != (0, 0, 0) && rule(h, k, m) {
                        points.push(at(&units, [f64::from(h), f64::from(k), f64::from(m)]));
                    }
                }
            }
        }
        (units, points)
    }

    fn at(units: &Cell, k: [f64; 3]) -> [f64; 3] {
        [0, 1, 2].map(|i| k[0] * units[0][i] + k[1] * units[1][i] + k[2] * units[2][i])
    }

    /// The names of a path, `|` where it jumps; and how far its worst corner lies outside the first
    /// Brillouin zone, as a part of the longest reciprocal vector of the units (0 for a corner in the zone).
    fn judge(kind: &str, l: [f64; 3], angles: [f64; 3]) -> (String, f64) {
        let path = usual(kind, l, angles).unwrap_or_else(|| panic!("no path for {kind} {l:?} {angles:?}"));
        let (units, points) = lattice(kind, l, angles);
        let scale = units.iter().map(|b| dot(*b, *b).sqrt()).fold(0.0, f64::max);
        let mut worst = 0.0f64;
        let mut names = Vec::new();
        for piece in &path {
            assert!(piece.len() > 1);
            for pair in piece.windows(2) {
                assert_ne!(
                    pair[0].k, pair[1].k,
                    "{kind} {l:?}: {} and {} are one point",
                    pair[0].name, pair[1].name
                );
            }
            for corner in piece {
                let k = at(&units, corner.k.map(|(n, d)| n as f64 / d as f64));
                let own = dot(k, k).sqrt();
                for g in &points {
                    let d = [k[0] - g[0], k[1] - g[1], k[2] - g[2]];
                    worst = worst.max((own - dot(d, d).sqrt()) / scale);
                }
            }
            names.push(piece.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join(" "));
        }
        (names.join(" | "), worst)
    }

    const RIGHT: [f64; 3] = [90.0, 90.0, 90.0];

    #[test]
    fn every_corner_lies_in_the_first_zone_of_its_lattice() {
        // corners are rounded to 1/1000 of a reciprocal vector
        let near = 3e-3;
        let mut seen = std::collections::BTreeSet::new();
        let lengths = [
            [7.0, 7.0, 5.0],
            [7.0, 7.0, 11.0],
            [7.0, 5.0, 7.0],
            [11.0, 7.0, 7.0],
            [5.0, 7.0, 9.0],
            [9.0, 5.0, 7.0],
            [7.0, 9.0, 5.0],
            [6.0, 12.0, 13.0],
            [12.5, 6.0, 7.0],
            [10.0, 10.5, 11.0],
            [4.0, 9.0, 6.5],
        ];
        for l in lengths {
            for kind in ["B", "F", "CXY", "CXZ", "CYZ"] {
                let (names, off) = judge(kind, l, RIGHT);
                assert!(off < near, "{kind} {l:?}: {names}: outside by {off}");
                seen.insert(names);
            }
            for angle in [48.0, 63.5, 77.0, 85.0, 95.0, 104.0, 118.0, 133.0] {
                for (kind, angles) in [
                    ("CXZ", [90.0, 90.0, angle]),
                    ("P", [90.0, 90.0, angle]),
                    ("P", [90.0, angle, 90.0]),
                    ("P", [angle, 90.0, 90.0]),
                ] {
                    let (names, off) = judge(kind, l, angles);
                    assert!(off < near, "{kind} {l:?} {angles:?}: {names}: outside by {off}");
                    seen.insert(names);
                }
            }
        }
        for c in [3.0, 5.0, 8.0, 12.0, 17.0, 25.0, 40.0] {
            let (names, off) = judge("R", [7.0, 7.0, c], [90.0, 90.0, 120.0]);
            assert!(off < near, "R {c}: {names}: outside by {off}");
            seen.insert(names);
        }
        // every path of the paper for these lattices but those of a cell between two kinds, which have
        // tests of their own (a cell near to one of those may have its path too, where two corners are less
        // than 1/1000 apart)
        for path in [
            "GAMMA X M GAMMA Z P N Z1 M | X P",
            "GAMMA X Y SIGMA GAMMA Z SIGMA1 N P Y1 Z | X P",
            "GAMMA Y T Z GAMMA X A1 Y | T X1 | X A Z | L GAMMA",
            "GAMMA Y C D X GAMMA Z D1 H C | C1 Z | X H1 | H Y | L GAMMA",
            "GAMMA X L T W R X1 Z GAMMA Y S W | L1 Y | Y1 Z",
            "GAMMA X S R A Z GAMMA Y X1 A1 T Y | Z T",
            "GAMMA X M GAMMA Z R A Z",
            "GAMMA L B1 | B Z GAMMA X | Q F P1 Z | L P",
            "GAMMA P Z Q GAMMA F P1 Q1 L Z",
            "GAMMA Y H C E M1 A X H1 | M D Z | Y D",
            "GAMMA Y F L I | I1 Z F1 | Y X1 | X GAMMA N | M GAMMA",
            "GAMMA Y F H Z I F1 | H1 Y1 X GAMMA N | M GAMMA",
            "GAMMA Y F L I | I1 Z H F1 | H1 Y1 X GAMMA N | M GAMMA",
        ] {
            assert!(seen.contains(path), "no cell of the test has the path {path}");
        }
    }

    #[test]
    fn corners_of_a_body_centred_tetragonal_lattice() {
        // c < a: eta = (1 + c^2 / a^2) / 4 = 13/36; Z = (0 0 2 eta), M = (1 0 0), X = (1/2 1/2 0), N = (1/2 0 1/2)
        let path = usual("B", [6.0, 6.0, 4.0], RIGHT).unwrap();
        let k = |name: &str| path.iter().flatten().find(|c| c.name == name).unwrap().k;
        assert_eq!(k("Z"), [(0, 1), (0, 1), (361, 500)]);
        assert_eq!(k("M"), [(1, 1), (0, 1), (0, 1)]);
        assert_eq!(k("X"), [(1, 2), (1, 2), (0, 1)]);
        assert_eq!(k("N"), [(1, 2), (0, 1), (1, 2)]);
        assert_eq!(k("P"), [(1, 2), (1, 2), (1, 2)]);
        // the fourfold axis along the first axis of the struct file: the same corners with the axes exchanged
        let turned = usual("B", [4.0, 6.0, 6.0], RIGHT).unwrap();
        let k = |name: &str| turned.iter().flatten().find(|c| c.name == name).unwrap().k;
        assert_eq!(k("Z"), [(361, 500), (0, 1), (0, 1)]);
        assert_eq!(k("X"), [(0, 1), (1, 2), (1, 2)]);
        // the same lattice given as a face-centred one on the diagonals: a' = a sqrt 2
        let face = usual("F", [72.0f64.sqrt(), 72.0f64.sqrt(), 4.0], RIGHT).unwrap();
        let k = |name: &str| face.iter().flatten().find(|c| c.name == name).unwrap().k;
        assert_eq!(k("Z"), [(0, 1), (0, 1), (361, 500)]);
        assert_eq!(k("M"), [(1, 1), (-1, 1), (0, 1)]);
        assert_eq!(k("X"), [(1, 1), (0, 1), (0, 1)]);
    }

    #[test]
    fn cells_between_two_kinds_of_a_lattice() {
        // face-centred orthorhombic with 1/a^2 = 1/b^2 + 1/c^2: T and X1 are one corner, their line is left out
        let a = (1.0f64 / 81.0 + 1.0 / 144.0).powf(-0.5);
        let (names, off) = judge("F", [(a * 1e6).round() / 1e6, 9.0, 12.0], RIGHT);
        assert_eq!(names, "GAMMA Y T Z GAMMA X A1 Y | X A Z | L GAMMA");
        assert!(off < 3e-3);
        // centred monoclinic with the first two reciprocal vectors of the primitive cell at right angles
        let sine = 70.0f64.to_radians().sin();
        let (names, off) = judge("CXZ", [7.0, 9.0, (7.0 * sine * 1e6).round() / 1e6], [90.0, 90.0, 70.0]);
        assert_eq!(names, "GAMMA Y F L I | I1 Z F1 | N GAMMA M");
        assert!(off < 3e-3);
        // and with b cos(alpha) / c + b^2 sin^2(alpha) / a^2 = 1
        let (sine, cosine) = (62.0f64.to_radians().sin(), 62.0f64.to_radians().cos());
        let c = 6.0 * sine / (1.0 - 6.0 * cosine / 11.0).sqrt();
        let (names, off) = judge("CXZ", [6.0, 11.0, (c * 1e6).round() / 1e6], [90.0, 90.0, 62.0]);
        assert_eq!(names, "GAMMA Y F H Z I | H1 Y1 X GAMMA N | M GAMMA");
        assert!(off < 3e-3);
    }

    #[test]
    fn a_triclinic_cell_and_lattices_without_a_path() {
        let (names, off) = judge("P", [5.0, 6.0, 7.0], [80.0, 95.0, 70.0]);
        assert_eq!(names, "X GAMMA Y | L GAMMA Z | N GAMMA M | R GAMMA");
        // a point that is its own inverse need not lie in the first zone of a cell that is not reduced
        assert!(off < 0.5);
        assert!(usual("B", [5.0, 5.0, 5.0], RIGHT).is_none());
        assert!(usual("CXY", [5.0, 6.0, 7.0], [90.0, 90.0, 80.0]).is_none());
        assert!(usual("X", [5.0, 6.0, 7.0], RIGHT).is_none());
    }

    #[test]
    fn the_cell_of_a_monoclinic_lattice_is_chosen_by_the_zone() {
        // b = 9, c = 7 at 75 degrees: the pair (b, c - b) keeps the order of the paper (b not longer than c),
        // but its table puts corners outside the zone; the cell as it is does not keep it and is the one
        let valid = |b: f64, c: f64, cos: f64| judged(&mclc(6.0, b, c, cos), &mclc_cell(6.0, b, c, cos));
        let cos = 75.0f64.to_radians().cos();
        let (t, b, c, _) = oblique(9.0, 7.0, cos, true, valid).unwrap();
        assert_eq!((t, b, c), ([1, 0, 0, 1], 9.0, 7.0));
        let other = (81.0 + 49.0 - 2.0 * 63.0 * cos).sqrt();
        let between = (81.0 - 63.0 * cos) / (9.0 * other);
        assert!(9.0 < other && between > 0.0);
        assert_eq!(valid(9.0, other, between), None);
    }
}
