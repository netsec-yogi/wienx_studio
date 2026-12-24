//! Lattice, rotations of the equivalent atoms and the check for overlapping spheres, as `lapw1` sets them up
//! (`LATGEN`, `GBASS`, `ROTDEF`, `LOCDEF`, `NN`, `DIRLAT`).

use wienx_core::fortran::fixed_or_stars;
use wienx_core::{Error, Result};
use wienx_crystal::Structure;

/// 3×3 matrix, indexed `[i][j]` like the Fortran `(i+1, j+1)`.
pub type M3 = [[f64; 3]; 3];

/// Lattice and symmetry data of `lapw1`.
#[derive(Debug, Clone, PartialEq)]
pub struct Geometry {
    /// Lattice type of the struct file.
    pub lattice: String,
    /// Lattice constants, bohr.
    pub lengths: [f64; 3],
    /// Lattice angles, radians.
    pub angles: [f64; 3],
    /// `2π` over the lattice constants (`PIA`).
    pub pia: [f64; 3],
    /// Reciprocal vectors of the primitive cell as columns (`BR2`), bohr⁻¹.
    pub br2: M3,
    /// True where the original takes plane-wave indices in the conventional orthogonal cell (`ORTHO`): the
    /// lattice types F, B and C with right angles. Primitive lattices are never treated so.
    pub ortho: bool,
    /// One over the volume of the primitive cell (`VI`).
    pub inverse_volume: f64,
    /// Positions of all atoms in fractions of the conventional cell.
    pub positions: Vec<[f64; 3]>,
    /// Number of equivalent atoms of each inequivalent atom.
    pub multiplicity: Vec<usize>,
    /// Sphere radius of each inequivalent atom: its last mesh point, bohr.
    pub rmt: Vec<f64>,
    /// For every atom the rotation that maps the first atom of its set onto it (`ROTIJ`), in Cartesian
    /// coordinates where the original converts it.
    pub rotij: Vec<M3>,
    /// The translation that belongs to it (`TAUIJ`).
    pub tauij: Vec<[f64; 3]>,
    /// Local rotation matrix of each inequivalent atom (`ROTLOC`).
    pub rotloc: Vec<M3>,
    /// What the original prints to `case.output1` while setting this up.
    pub output: String,
}

/// Product of two matrices with the sums in the order of `MATMM`.
fn matmm(a: &M3, b: &M3) -> M3 {
    let mut c = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            c[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    c
}

/// `GBASS`: the inverse transpose of a matrix by cofactors.
fn gbass(r: &M3) -> M3 {
    let mut g = [[0.0; 3]; 3];
    g[0][0] = r[1][1] * r[2][2] - r[2][1] * r[1][2];
    g[1][0] = r[2][1] * r[0][2] - r[0][1] * r[2][2];
    g[2][0] = r[0][1] * r[1][2] - r[1][1] * r[0][2];
    g[0][1] = r[1][2] * r[2][0] - r[2][2] * r[1][0];
    g[1][1] = r[2][2] * r[0][0] - r[0][2] * r[2][0];
    g[2][1] = r[0][2] * r[1][0] - r[1][2] * r[0][0];
    g[0][2] = r[1][0] * r[2][1] - r[2][0] * r[1][1];
    g[1][2] = r[2][0] * r[0][1] - r[0][0] * r[2][1];
    g[2][2] = r[0][0] * r[1][1] - r[1][0] * r[0][1];
    let mut det = 0.0;
    for i in 0..3 {
        det += g[i][0] * r[i][0];
    }
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = g[j][i] / det;
        }
    }
    out
}

/// `ROTATE`: the matrix applied to a vector.
pub fn rotate(v: [f64; 3], m: &M3) -> [f64; 3] {
    let mut out = [0.0; 3];
    for (j, x) in out.iter_mut().enumerate() {
        let mut dot = 0.0;
        for k in 0..3 {
            dot += v[k] * m[j][k];
        }
        *x = dot;
    }
    out
}

fn modulo_one(x: f64, toler: f64) -> f64 {
    (x + toler) % 1.0 - toler
}

impl Geometry {
    /// From a struct file.
    ///
    /// # Errors
    /// If the lattice type is unknown, a radial mesh cannot be used, or an equivalent atom is not the image of
    /// the first atom of its set under any symmetry operation.
    pub fn new(structure: &Structure) -> Result<Self> {
        let lattice = structure.lattice.clone();
        let kind = lattice.chars().next().unwrap_or(' ');
        let centring: String = lattice.chars().skip(1).take(2).collect();
        let pi = 4.0 * 1f64.atan();
        let lengths = structure.lengths;
        let mut angles = structure.angles;
        for a in &mut angles {
            if *a == 0.0 {
                *a = 90.0;
            }
            *a = *a * pi / 180.0;
        }
        let pia = [2.0 * pi / lengths[0], 2.0 * pi / lengths[1], 2.0 * pi / lengths[2]];
        let mut output = String::new();
        // The original compares with the single-precision constant 0.0001.
        let limit = f64::from(0.0001f32);
        let right = |a: f64| (a - pi / 2.0).abs() <= limit;
        let s3 = 3f64.sqrt();
        let mut scale = true;
        let (unit, rvfac, ortho): (M3, f64, bool) = match kind {
            'H' => (
                [[2.0 / s3, 1.0 / s3, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                2.0 / s3,
                false,
            ),
            'S' | 'P' => {
                // The messages follow the nested tests of the original; the triclinic formula is used for all.
                let [alpha, beta, gamma] = [!right(angles[0]), !right(angles[1]), !right(angles[2])];
                'tests: {
                    if alpha {
                        output.push_str(" ALPHA NOT EQUAL 90\n");
                        if beta {
                            output.push_str(" BETA NOT EQUAL 90\n");
                            if gamma {
                                output.push_str(" GAMMA NOT EQUAL 90\n");
                            }
                            break 'tests;
                        }
                        if gamma {
                            output.push_str(" GAMMA NOT EQUAL 90\n");
                            break 'tests;
                        }
                    }
                    if beta {
                        output.push_str(" BETA NOT EQUAL 90\n");
                        if gamma {
                            output.push_str(" GAMMA NOT EQUAL 90\n");
                        }
                    }
                }
                let sinbc = angles[0].sin();
                let cosab = angles[2].cos();
                let cosac = angles[1].cos();
                let cosbc = angles[0].cos();
                let wurzel = (sinbc * sinbc - cosac * cosac - cosab * cosab + 2.0 * cosbc * cosac * cosab).sqrt();
                scale = false;
                (
                    [
                        [
                            sinbc / wurzel * pia[0],
                            (-cosab + cosbc * cosac) / (sinbc * wurzel) * pia[1],
                            (cosbc * cosab - cosac) / (sinbc * wurzel) * pia[2],
                        ],
                        [0.0, pia[1] / sinbc, -pia[2] * cosbc / sinbc],
                        [0.0, 0.0, pia[2]],
                    ],
                    1.0 / wurzel,
                    false,
                )
            }
            'F' => ([[-1.0, 1.0, 1.0], [1.0, -1.0, 1.0], [1.0, 1.0, -1.0]], 4.0, true),
            'B' => ([[0.0, 1.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 0.0]], 2.0, true),
            'C' if centring == "XZ" => {
                if (angles[2] - pi / 2.0).abs() < limit {
                    ([[1.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 1.0]], 2.0, true)
                } else {
                    output.push_str(" gamma not equal 90\n");
                    let (sinab, cosab) = (angles[2].sin(), angles[2].cos());
                    scale = false;
                    (
                        [
                            [pia[0] * 1.0 / sinab, -pia[1] * cosab / sinab, pia[0] * 1.0 / sinab],
                            [0.0, pia[1] * 1.0, 0.0],
                            [-pia[2] * 1.0, 0.0, pia[2] * 1.0],
                        ],
                        2.0 / sinab,
                        false,
                    )
                }
            }
            'C' if centring == "YZ" => ([[1.0, 0.0, 0.0], [0.0, 1.0, 1.0], [0.0, -1.0, 1.0]], 2.0, true),
            'C' => ([[1.0, 1.0, 0.0], [-1.0, 1.0, 0.0], [0.0, 0.0, 1.0]], 2.0, true),
            'R' => (
                [[1.0 / s3, 1.0 / s3, -2.0 / s3], [-1.0, 1.0, 0.0], [1.0, 1.0, 1.0]],
                6.0 / s3,
                false,
            ),
            _ => {
                return Err(Error::Invalid(format!(
                    "lattice type '{lattice}' is not known to lapw1"
                )))
            }
        };
        let mut br2 = unit;
        if scale {
            for (i, row) in br2.iter_mut().enumerate() {
                for x in row.iter_mut() {
                    *x *= pia[i];
                }
            }
        }
        let mut gbas = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                gbas[i][j] = br2[i][j] / 2.0 / pi;
            }
        }
        let rbas = gbass(&gbas);
        for m in [&gbas, &rbas] {
            for j in 0..3 {
                for i in 0..3 {
                    output.push_str(&fixed_or_stars(m[i][j], 10, 5));
                }
                output.push('\n');
            }
        }
        // ROTDEF
        let (mut positions, mut multiplicity, mut rmt, mut rotloc) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for site in &structure.sites {
            let points = site.mesh_points;
            if points < 8 || !(site.r0 > 0.0 && site.rmt > site.r0) || site.positions.is_empty() {
                return Err(Error::Invalid(format!(
                    "atom {}: the radial mesh cannot be used",
                    site.name
                )));
            }
            let dx = (site.rmt / site.r0).ln() / (points - 1) as f64;
            rmt.push(site.r0 * (dx * (points - 1) as f64).exp());
            multiplicity.push(site.positions.len());
            positions.extend(site.positions.iter().copied());
            let mut r = [[0.0; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    r[i][j] = site.local_rotation[j][i];
                }
            }
            snap_rotation(&mut r);
            rotloc.push(r);
        }
        let (toler, toler2) = (1.0e-7, 1.5 * 1.0e-7);
        let (mut rotij, mut tauij) = (Vec::new(), Vec::new());
        let mut first = 0;
        for (jatom, &mult) in multiplicity.iter().enumerate() {
            for index in first..first + mult {
                let mut found = None;
                'operations: for op in &structure.operations {
                    let mut x = [0.0; 3];
                    for (a, xa) in x.iter_mut().enumerate() {
                        let mut sum = 0.0;
                        for b in 0..3 {
                            sum += f64::from(op.rotation[a][b]) * positions[first][b];
                        }
                        *xa = sum + op.translation[a];
                    }
                    let mut x1 = [0.0; 3];
                    for a in 0..3 {
                        x1[a] = modulo_one((x[a] - positions[index][a]).abs(), toler);
                    }
                    let small = |v: &[f64; 3]| v.iter().fold(0.0f64, |m, y| m.max(y.abs())) < toler2;
                    if small(&x1) {
                        found = Some(op);
                        break;
                    }
                    let shifts: &[&[usize]] = match (kind, centring.as_str()) {
                        ('B', _) => &[&[0, 1, 2]],
                        ('F', _) => &[&[0, 1], &[0, 2], &[1, 2]],
                        ('C', "XY") => &[&[0, 1]],
                        ('C', "XZ") => &[&[0, 2]],
                        ('C', "YZ") => &[&[1, 2]],
                        _ => &[],
                    };
                    for components in shifts {
                        let mut y = x1;
                        for &c in *components {
                            y[c] = modulo_one(y[c] + 0.5, toler);
                        }
                        if small(&y) {
                            found = Some(op);
                            break 'operations;
                        }
                    }
                }
                let Some(op) = found else {
                    return Err(Error::Invalid(format!(
                        "no symmetry operation maps the first atom of set {} onto atom {} of the cell",
                        jatom + 1,
                        index + 1
                    )));
                };
                let mut r = [[0.0; 3]; 3];
                for a in 0..3 {
                    for b in 0..3 {
                        r[a][b] = f64::from(op.rotation[b][a]);
                    }
                }
                if !ortho && lattice.get(0..3) != Some("CXZ") {
                    // LOCDEF: to Cartesian coordinates
                    r = matmm(&matmm(&gbas, &r), &rbas);
                }
                rotij.push(r);
                tauij.push(op.translation);
            }
            first += mult;
        }
        Ok(Self {
            lattice,
            lengths,
            angles,
            pia,
            br2,
            ortho,
            inverse_volume: rvfac / (lengths[0] * lengths[1] * lengths[2]),
            positions,
            multiplicity,
            rmt,
            rotij,
            tauij,
            rotloc,
            output,
        })
    }

    /// The check of `lapw1` for overlapping spheres (`NN`): neighbours within the shortest lattice constant, in
    /// the cells up to two lattice vectors away.
    ///
    /// # Errors
    /// With the message of the original if two spheres overlap.
    pub fn check_spheres(&self) -> Result<()> {
        let kind = self.lattice.chars().next().unwrap_or(' ');
        let cxz = self.lattice.get(0..3) == Some("CXZ");
        let pi = 4.0 * 1f64.atan();
        let [alph, beta, gamma] = self.angles;
        let cosg1 = (gamma.cos() - alph.cos() * beta.cos()) / alph.sin() / beta.sin();
        let gamma1 = cosg1.acos();
        // DIRLAT; some constants of the original are single precision.
        let h = 0.5;
        let brnn: M3 = match kind {
            'H' => [
                [f64::from(3f32.sqrt() / 2.0), -0.5, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ],
            'S' | 'P' => [
                [
                    1.0 * gamma1.sin() * beta.sin(),
                    1.0 * gamma1.cos() * beta.sin(),
                    1.0 * beta.cos(),
                ],
                [0.0, 1.0 * alph.sin(), 1.0 * alph.cos()],
                [0.0, 0.0, 1.0],
            ],
            'B' => [[-h, h, h], [h, -h, h], [h, h, -h]],
            'F' => [[0.0, h, h], [h, 0.0, h], [h, h, 0.0]],
            'C' if cxz => {
                if (gamma - pi / 2.0).abs() < f64::from(0.0001f32) {
                    [[h, 0.0, -h], [0.0, 1.0, 0.0], [h, 0.0, h]]
                } else {
                    let (s, c) = (gamma.sin(), gamma.cos());
                    [[h * s, h * c, -h], [0.0, 1.0, 0.0], [h * s, h * c, h]]
                }
            }
            'C' if self.lattice.get(1..3) == Some("YZ") => [[1.0, 0.0, 0.0], [0.0, h, h], [0.0, -h, h]],
            'C' => [[h, -h, 0.0], [h, h, 0.0], [0.0, 0.0, 1.0]],
            'R' => {
                let s3 = 3f64.sqrt();
                [
                    [1.0 / 2.0 / s3, -1.0 / 2.0, 1.0 / 3.0],
                    [1.0 / 2.0 / s3, 1.0 / 2.0, 1.0 / 3.0],
                    [-1.0 / s3, 0.0, 1.0 / 3.0],
                ]
            }
            _ => return Err(Error::Invalid("wrong lattice.".into())),
        };
        let (cosgam, singam) = (gamma.cos(), gamma.sin());
        let a = self.lengths;
        let rlarge = a[0].min(a[1]).min(a[2]) + f64::from(0.01f32);
        let owner: Vec<usize> = self
            .multiplicity
            .iter()
            .enumerate()
            .flat_map(|(j, &m)| std::iter::repeat_n(j, m))
            .collect();
        for (index, xx) in self.positions.iter().enumerate() {
            let jatom = owner[index];
            let mut near: Vec<(f64, usize)> = Vec::new();
            for i1 in -2..=2 {
                for i2 in -2..=2 {
                    for i3 in -2..=2 {
                        let (f1, f2, f3) = (f64::from(i1), f64::from(i2), f64::from(i3));
                        let p = if self.ortho {
                            [
                                f1 * brnn[0][0] + f2 * brnn[1][0] + f3 * brnn[2][0],
                                f1 * brnn[0][1] + f2 * brnn[1][1] + f3 * brnn[2][1],
                                f1 * brnn[0][2] + f2 * brnn[1][2] + f3 * brnn[2][2],
                            ]
                        } else if cxz {
                            [f1 * 0.5 + f3 * 0.5, f2, -f1 * 0.5 + f3 * 0.5]
                        } else {
                            [f1, f2, f3]
                        };
                        for (k, pos) in self.positions.iter().enumerate() {
                            let mut dif = [0.0; 3];
                            for l in 0..3 {
                                dif[l] = xx[l] - (pos[l] + p[l]);
                            }
                            if !self.ortho {
                                let hlp = dif;
                                if kind == 'R' {
                                    for l in 0..3 {
                                        dif[l] = hlp[0] * brnn[0][l] + hlp[1] * brnn[1][l] + hlp[2] * brnn[2][l];
                                    }
                                } else if cxz {
                                    dif[0] = hlp[0] * singam;
                                    dif[1] = (hlp[0] * cosgam * a[0] + hlp[1] * a[1]) / a[1];
                                    dif[2] = hlp[2];
                                } else {
                                    for l in 0..3 {
                                        dif[l] = (hlp[0] * brnn[0][l] * a[0]
                                            + hlp[1] * brnn[1][l] * a[1]
                                            + hlp[2] * brnn[2][l] * a[2])
                                            / a[l];
                                    }
                                }
                            }
                            let mut dist = 0.0;
                            for l in 0..3 {
                                dist += dif[l] * dif[l] * a[l] * a[l];
                            }
                            let dist = dist.sqrt();
                            if dist > rlarge || dist < f64::from(0.001f32) {
                                continue;
                            }
                            near.push((dist, owner[k]));
                        }
                    }
                }
            }
            near.sort_by(|x, y| x.0.total_cmp(&y.0));
            for (dist, other) in near {
                let sum = self.rmt[jatom] + self.rmt[other];
                if sum > dist {
                    return Err(Error::Invalid(format!(
                        "overlapping spheres: RMT({:2})={} AND RMT({:2})={} SUMS TO{} GT NNN-DIST={}",
                        jatom + 1,
                        fixed_or_stars(self.rmt[jatom], 7, 5),
                        other + 1,
                        fixed_or_stars(self.rmt[other], 7, 5),
                        fixed_or_stars(sum, 8, 5),
                        fixed_or_stars(dist, 8, 5)
                    )));
                }
            }
        }
        Ok(())
    }
}

/// `SymmRot`: entries of a local rotation matrix within 1e-6 of a common irrational value are set to it.
fn snap_rotation(rotation: &mut M3) {
    let targets = (2..=6)
        .map(|n| 1.0 / f64::from(n).sqrt())
        .chain([0.75f64.sqrt(), (2.0f64 / 3.0).sqrt()]);
    for t in targets {
        for x in rotation.iter_mut().flatten() {
            if (x.abs() - t).abs() < 1e-6 {
                *x = t.copysign(*x);
            }
        }
    }
}
