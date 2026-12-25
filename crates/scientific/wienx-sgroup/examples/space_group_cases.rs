//! Writes a struct file for every space-group setting of the tables, for the
//! comparison with the original program (`validation/compare_sgroup.py`).
//!
//! usage: space_group_cases DIRECTORY
//!
//! Each structure has two sorts of atoms on general positions, written in a
//! lattice P with every atom on its own, so that lattice, centring and space
//! group all have to be found. Three variants: as tabulated; origin shifted;
//! axes permuted cyclically and origin shifted.

use std::fmt::Write as _;
use wienx_sgroup::lattice::Lattice::{self, *};
use wienx_sgroup::math::{add, mul_mv, V3};
use wienx_sgroup::tables::POINT_GROUPS;

/// Edges and angles that have no more symmetry than the lattice demands.
fn cell(lattice: Lattice) -> [f64; 6] {
    match lattice {
        CubicP | CubicI | CubicF => [9.1, 9.1, 9.1, 90., 90., 90.],
        TetragonalP | TetragonalI => [7.3, 7.3, 11.2, 90., 90., 90.],
        Hexagonal | Rhombohedral => [8.2, 8.2, 13.1, 90., 90., 120.],
        MonoclinicP | MonoclinicA | MonoclinicB => [7.3, 9.4, 12.1, 90., 90., 103.],
        Triclinic => [7.3, 9.4, 12.1, 82., 97., 105.],
        _ => [7.3, 9.4, 12.1, 90., 90., 90.],
    }
}

struct Random(u64);

impl Random {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
    }
    fn position(&mut self) -> V3 {
        // away from special positions and from the cell boundary
        [
            0.07 + 0.83 * self.next(),
            0.07 + 0.83 * self.next(),
            0.07 + 0.83 * self.next(),
        ]
    }
}

fn wrap(r: V3) -> V3 {
    r.map(|x| {
        let y = x - x.floor();
        if y > 0.999999995 {
            0.
        } else {
            y
        }
    })
}

fn main() {
    let directory = std::env::args().nth(1).expect("usage: space_group_cases DIRECTORY");
    std::fs::create_dir_all(&directory).expect("directory");
    let mut random = Random(20261225);
    let mut written = 0;
    for (g, group) in POINT_GROUPS.iter().enumerate() {
        for (s, space_group) in group.space_groups.iter().enumerate() {
            let centring = space_group.lattice.centring();
            let seeds = [
                (random.position(), "Si", 14.0),
                (random.position(), "Si", 14.0),
                (random.position(), "O ", 8.0),
            ];
            let shift = random.position();
            for variant in 0..3 {
                let mut atoms: Vec<(V3, &str, f64)> = Vec::new();
                for (seed, name, z) in seeds {
                    for (m, t) in group.matrices.iter().zip(space_group.translations) {
                        for c in &centring {
                            let mut r = add(&add(&mul_mv(m, &seed), t), c);
                            if variant > 0 {
                                r = add(&r, &shift);
                            }
                            let r = wrap(r);
                            let duplicate = atoms.iter().any(|(other, n, _)| {
                                *n == name
                                    && (0..3).all(|k| {
                                        let d = (other[k] - r[k]).abs();
                                        d < 1e-6 || (1. - d) < 1e-6
                                    })
                            });
                            if !duplicate {
                                atoms.push((r, name, z));
                            }
                        }
                    }
                }
                let mut a = cell(space_group.lattice);
                if variant == 2 {
                    // new axes (b, c, a): x' = y, y' = z, z' = x
                    for atom in &mut atoms {
                        atom.0 = [atom.0[1], atom.0[2], atom.0[0]];
                    }
                    a = [a[1], a[2], a[0], a[4], a[5], a[3]];
                }
                let mut text = String::new();
                let _ = writeln!(text, "{} / {} variant {variant}", group.name, space_group.name);
                let _ = writeln!(text, "P   LATTICE,NONEQUIV.ATOMS:{:3}", atoms.len());
                text.push_str("MODE OF CALC=RELA unit=bohr\n");
                for x in a {
                    let _ = write!(text, "{x:10.6}");
                }
                text.push('\n');
                for (i, (r, name, z)) in atoms.iter().enumerate() {
                    let _ = writeln!(
                        text,
                        "ATOM{:4}: X={:10.8} Y={:10.8} Z={:10.8}",
                        -(i as i64 + 1),
                        r[0],
                        r[1],
                        r[2]
                    );
                    text.push_str("          MULT= 1          ISPLIT= 8\n");
                    let _ = writeln!(text, "{name:<10} NPT=  781  R0=0.00010000 RMT=    1.0000   Z:{z:5.1}");
                    text.push_str("LOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000\n");
                    text.push_str("                     0.0000000 1.0000000 0.0000000\n");
                    text.push_str("                     0.0000000 0.0000000 1.0000000\n");
                }
                text.push_str("   0      NUMBER OF SYMMETRY OPERATIONS\n");
                let number = space_group.name.split(' ').next().unwrap_or("0");
                let file = format!("{directory}/g{number:0>3}_{g:02}_{s:02}_{variant}.struct");
                std::fs::write(&file, text).expect("write");
                written += 1;
            }
        }
    }
    println!("{written} struct files in {directory}");
}
