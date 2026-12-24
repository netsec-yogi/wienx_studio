//! Nearest neighbours, coordination shells and equivalence of atoms (program `nn`).

use crate::bond_valence;
use crate::lattice::{Kind, Lattice};
use wien2k_core::constants::legacy::BOHR_ANGSTROM;
use wien2k_core::{Error, Result};
use wien2k_crystal::{Site, Structure};

/// Most shells kept per atom.
const MAX_SHELLS: usize = 100;

/// Settings of the neighbour search.
#[derive(Debug, Clone, PartialEq)]
pub struct Options {
    /// Neighbours are listed up to this multiple of the nearest distance.
    pub bond_factor: f64,
    /// Distances closer than this belong to one shell, bohr.
    pub shell_tolerance: f64,
    /// Search radius in bohr. By default the larger of 20 and 1.11 times the longest lattice constant.
    pub max_distance: Option<f64>,
    /// Include bond-valence parameters that are normally excluded (`x nn -add`).
    pub all_bonds: bool,
    /// Ratio of calculated to true bond lengths, for the second bond-valence sum (`.latcalib`).
    pub length_scale: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            bond_factor: 2.0,
            shell_tolerance: 1e-5,
            max_distance: None,
            all_bonds: false,
            length_scale: 1.01,
        }
    }
}

/// One neighbour of an atom.
#[derive(Debug, Clone, PartialEq)]
pub struct Neighbour {
    /// Index of the neighbour's inequivalent site.
    pub site: usize,
    /// Position in lattice coordinates.
    pub position: [f64; 3],
    /// Distance, bohr.
    pub distance: f64,
}

/// Atoms at the same distance.
#[derive(Debug, Clone, PartialEq)]
pub struct Shell {
    /// Distance, bohr.
    pub distance: f64,
    /// Number of atoms per species, in order of appearance. See [`Analysis::species`].
    pub members: Vec<(usize, f64)>,
}

/// Surroundings of one atom of the unit cell.
#[derive(Debug, Clone, PartialEq)]
pub struct Environment {
    /// Index of the inequivalent site.
    pub site: usize,
    /// Index among the equivalent atoms of the site.
    pub member: usize,
    /// All neighbours within the search radius, nearest first.
    pub neighbours: Vec<Neighbour>,
    /// Shells found, nearest first.
    pub shells: Vec<Shell>,
    /// Number of shells that are complete enough to compare atoms. The last one is not compared.
    pub usable_shells: usize,
    /// Bond-valence sum with the given and with the rescaled bond lengths.
    pub bond_valence: [f64; 2],
}

/// Result of comparing two atoms. Indices count all atoms of the cell from zero.
#[derive(Debug, Clone, PartialEq)]
pub enum Comparison {
    /// Same surroundings.
    Equivalent,
    /// Different number of shells.
    ShellCount(usize, usize),
    /// Different distance of the given shell.
    Distance(usize, f64, f64),
    /// Different atoms in the given shell: (count, species) of both, and the distance.
    Members(usize, (usize, f64), (usize, f64), f64),
}

/// Complete result of the neighbour search.
#[derive(Debug, Clone, PartialEq)]
pub struct Analysis {
    /// Search radius used, bohr.
    pub max_distance: f64,
    /// Effective muffin-tin radius of every site.
    pub radii: Vec<f64>,
    /// Number that distinguishes species: the nuclear charge, or 1000 + site number for sites whose
    /// name has a third character, which are never merged with others.
    pub species: Vec<f64>,
    /// One entry per atom of the cell.
    pub atoms: Vec<Environment>,
    /// Comparisons made, in order: (first atom, second atom, result).
    pub comparisons: Vec<(usize, usize, Comparison)>,
    /// Atoms grouped by equivalence.
    pub groups: Vec<Vec<usize>>,
    /// Structure with corrected equivalent atoms, if the input groups them wrongly.
    pub regrouped: Option<Structure>,
}

impl Analysis {
    /// Pairs of sites whose spheres overlap: (site, neighbour site, distance). Each pair is
    /// reported once per site.
    pub fn overlaps(&self) -> Vec<(usize, usize, f64)> {
        let mut found: Vec<(usize, usize, f64)> = Vec::new();
        for atom in self.atoms.iter().filter(|a| a.member == 0) {
            for n in &atom.neighbours {
                if self.radii[atom.site] + self.radii[n.site] > n.distance
                    && !found.iter().any(|f| (f.0, f.1) == (atom.site, n.site))
                {
                    found.push((atom.site, n.site, n.distance));
                }
            }
        }
        found
    }
}

/// Number of cells to search in each direction.
fn cell_range(lattice: &Lattice, sites: usize, dfac: f64, dmax: f64) -> [i32; 3] {
    let a = lattice.lengths;
    let nint = |x: f64| x.round() as i32;
    let mut n = [5; 3];
    if matches!(lattice.kind, Kind::Primitive | Kind::Hexagonal) {
        n = a.map(|a| nint(dfac + 1.0).min(nint(dmax / a)) + 1);
    }
    if sites > 1 {
        // Column i needs offset 3 along c, a legacy safety margin.
        for (i, margin) in [1, 1, 3].into_iter().enumerate() {
            while n[i] > 1 && f64::from(n[i] - margin) * a[i] > 2.0 * dmax {
                n[i] -= 1;
            }
        }
    }
    match lattice.kind {
        Kind::BaseXy => [n[0].max(n[1]), n[0].max(n[1]), n[2]],
        Kind::BaseXz => [n[0].max(n[2]), n[1], n[0].max(n[2])],
        _ => n,
    }
}

fn find_neighbours(
    s: &Structure,
    lattice: &Lattice,
    site: usize,
    x: [f64; 3],
    range: [i32; 3],
    dmax: f64,
) -> Vec<Neighbour> {
    let a = lattice.lengths;
    let mut found = Vec::new();
    for i in -range[0]..=range[0] {
        for j in -range[1]..=range[1] {
            for k in -range[2]..=range[2] {
                let t = lattice.translation([i, j, k]);
                for (other, o) in s.sites.iter().enumerate() {
                    for p in &o.positions {
                        let position: [f64; 3] = std::array::from_fn(|l| p[l] + t[l]);
                        let d = lattice.scaled_cartesian(std::array::from_fn(|l| x[l] - position[l]));
                        let distance = (0..3).map(|l| d[l] * d[l] * a[l] * a[l]).sum::<f64>().sqrt();
                        if distance <= dmax && !(distance < 0.001 && other == site) {
                            found.push(Neighbour {
                                site: other,
                                position,
                                distance,
                            });
                        }
                    }
                }
            }
        }
    }
    found.sort_by(|a, b| a.distance.total_cmp(&b.distance));
    found
}

fn shells(neighbours: &[Neighbour], species: &[f64], tolerance: f64) -> Vec<Shell> {
    let mut shells: Vec<Shell> = Vec::new();
    for n in neighbours {
        if shells.len() == MAX_SHELLS {
            break; // The last shell stays incomplete; it is never compared.
        }
        let z = species[n.site];
        match shells.last_mut() {
            Some(s) if n.distance - s.distance <= tolerance => match s.members.iter_mut().find(|m| m.1 == z) {
                Some(m) => m.0 += 1,
                None => s.members.push((1, z)),
            },
            _ => shells.push(Shell {
                distance: n.distance,
                members: vec![(1, z)],
            }),
        }
    }
    shells
}

fn bond_valence(s: &Structure, site: usize, neighbours: &[Neighbour], o: &Options) -> [f64; 2] {
    let z = |i: usize| s.sites[i].z.round() as u32;
    let mut sum = [0.0; 2];
    for n in neighbours {
        if let Some(p) = bond_valence::parameters(z(site), z(n.site), o.all_bonds) {
            let r = n.distance * BOHR_ANGSTROM;
            sum[0] += ((p.length - r) / p.softness).exp();
            sum[1] += ((p.length - r / o.length_scale) / p.softness).exp();
        }
    }
    sum
}

fn compare(a: &Environment, b: &Environment, tolerance: f64, far: f64) -> Comparison {
    if a.usable_shells != b.usable_shells {
        return Comparison::ShellCount(a.usable_shells, b.usable_shells);
    }
    let compared = a.usable_shells.saturating_sub(1);
    for (i, (s, t)) in a.shells.iter().zip(&b.shells).take(compared).enumerate() {
        if (s.distance - t.distance).abs() > tolerance && s.distance < far {
            return Comparison::Distance(i, s.distance, t.distance);
        }
        if s.distance > far {
            continue;
        }
        if let Some(m) = s.members.iter().find(|m| !t.members.contains(m)) {
            return Comparison::Members(i, *m, *t.members.last().unwrap_or(&(0, 0.0)), s.distance);
        }
    }
    Comparison::Equivalent
}

/// Finds the surroundings of every atom and checks which atoms are really equivalent.
///
/// # Errors
/// If the structure is invalid, two atoms coincide, or an atom has no neighbour within the search
/// radius.
pub fn analyse(s: &Structure, o: &Options) -> Result<Analysis> {
    let lattice = Lattice::new(s)?;
    let longest = lattice.lengths.into_iter().fold(0.0, f64::max);
    let dmax = o.max_distance.unwrap_or((1.11 * longest).max(20.0));
    if !(o.bond_factor > 0.0 && o.shell_tolerance > 0.0 && dmax > 0.0 && o.length_scale > 0.0) {
        return Err(Error::Invalid(format!(
            "neighbour search settings must be positive: {o:?}"
        )));
    }
    let range = cell_range(&lattice, s.sites.len(), o.bond_factor, dmax);
    // Same rounding as nn, which decides whether touching spheres count as overlapping.
    let radii: Vec<f64> = s
        .sites
        .iter()
        .map(|t| {
            let intervals = (t.mesh_points - 1) as f64;
            t.r0 * ((t.rmt / t.r0).ln() / intervals * intervals).exp()
        })
        .collect();
    let species: Vec<f64> = s
        .sites
        .iter()
        .enumerate()
        .map(|(i, t)| match t.name.as_bytes().get(2) {
            Some(c) if *c != b' ' => (1001 + i) as f64,
            _ => t.z,
        })
        .collect();

    let mut atoms = Vec::with_capacity(s.atom_count());
    for (site, t) in s.sites.iter().enumerate() {
        for (member, x) in t.positions.iter().enumerate() {
            let neighbours = find_neighbours(s, &lattice, site, *x, range, dmax);
            let Some(nearest) = neighbours.first() else {
                return Err(Error::Invalid(format!(
                    "atom {} has no neighbour within {dmax} bohr",
                    site + 1
                )));
            };
            if nearest.distance < 1e-4 {
                return Err(Error::Invalid(format!(
                    "atoms {} and {} sit at identical positions",
                    site + 1,
                    nearest.site + 1
                )));
            }
            let shells = shells(&neighbours, &species, o.shell_tolerance);
            let usable_shells = shells
                .iter()
                .position(|h| h.distance > dmax - dmax / 3.0)
                .map_or(shells.len(), |i| i + 1);
            atoms.push(Environment {
                site,
                member,
                bond_valence: bond_valence(s, site, &neighbours, o),
                neighbours,
                shells,
                usable_shells,
            });
        }
    }

    let mut comparisons = Vec::new();
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut used = vec![false; atoms.len()];
    for i in 0..atoms.len() {
        if used[i] {
            continue;
        }
        let mut group = Vec::new();
        for j in i..atoms.len() {
            if species[atoms[i].site] != species[atoms[j].site] {
                continue;
            }
            let c = compare(&atoms[i], &atoms[j], o.shell_tolerance, 2.0 * longest);
            if c == Comparison::Equivalent {
                used[j] = true;
                group.push(j);
            }
            comparisons.push((i, j, c));
        }
        groups.push(group);
    }

    // The input is right if atom by atom the group number equals the site number.
    let consistent = groups.len() == s.sites.len()
        && groups.iter().enumerate().all(|(g, atoms_in)| {
            atoms_in.len() == s.sites[g].positions.len() && atoms_in.iter().all(|&a| atoms[a].site == g)
        });
    let regrouped = (!consistent).then(|| regroup(s, &atoms, &groups));
    Ok(Analysis {
        max_distance: dmax,
        radii,
        species,
        atoms,
        comparisons,
        groups,
        regrouped,
    })
}

fn regroup(s: &Structure, atoms: &[Environment], groups: &[Vec<usize>]) -> Structure {
    let sites = groups.iter().enumerate().map(|(g, members)| {
        let first = &s.sites[atoms[members[0]].site];
        let element: String = format!("{:<2}", first.name).chars().take(2).collect();
        Site {
            index: -(g as i32 + 1),
            positions: members
                .iter()
                .map(|&a| s.sites[atoms[a].site].positions[atoms[a].member])
                .collect(),
            isplit: 8,
            name: format!("{element}{}", g + 1),
            local_rotation: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            ..first.clone()
        }
    });
    Structure {
        sites: sites.collect(),
        operations: Vec::new(),
        ..s.clone()
    }
}

/// Angle in degrees between two neighbours as seen from position `x`.
pub fn angle(lattice: &Lattice, x: [f64; 3], a: &Neighbour, b: &Neighbour) -> f64 {
    let vector = |n: &Neighbour| lattice.cartesian(std::array::from_fn(|i| n.position[i] - x[i]));
    let (u, v) = (vector(a), vector(b));
    let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    // The small term keeps the argument inside [-1, 1] despite rounding.
    (dot(u, v) / (dot(u, u).sqrt() * dot(v, v).sqrt() + 1e-14)).acos() / std::f64::consts::PI * 180.0
}
