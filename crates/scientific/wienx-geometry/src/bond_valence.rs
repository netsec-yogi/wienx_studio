//! Bond-valence parameters (`bvan.f`).

use std::collections::HashMap;
use std::sync::OnceLock;

/// Parameters of one pair: valence = `exp((length - R) / softness)`, `R` in angstrom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pair {
    /// `b`, angstrom.
    pub softness: f64,
    /// `R0`, angstrom.
    pub length: f64,
}

fn table() -> &'static HashMap<(u32, u32), Pair> {
    static TABLE: OnceLock<HashMap<(u32, u32), Pair>> = OnceLock::new();
    TABLE.get_or_init(|| {
        include_str!("bond_valence.txt")
            .lines()
            .filter(|l| !l.starts_with('#'))
            .filter_map(|l| {
                let mut f = l.split_whitespace();
                let key = (f.next()?.parse().ok()?, f.next()?.parse().ok()?);
                let (softness, length) = (f.next()?.parse().ok()?, f.next()?.parse().ok()?);
                Some((key, Pair { softness, length }))
            })
            .collect()
    })
}

/// Parameters for nuclear charges `z1`, `z2`, or `None` if the pair is unknown or excluded.
///
/// Unless `all` is set, bonds between equal atoms (except B–B and C–C) and most bonds of hydrogen
/// to metals are excluded, as in WIEN2k.
pub fn parameters(z1: u32, z2: u32, all: bool) -> Option<Pair> {
    let pair = *table().get(&(z1, z2))?;
    let excluded = if z1 == 1 || z2 == 1 {
        matches!(z1 * z2, 19..=30 | 37..=48 | 55..=80 | 87..)
    } else {
        z1 == z2 && z1 != 5 && z1 != 6
    };
    (all || !excluded).then_some(pair)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_is_complete_and_filtered() {
        assert_eq!(table().len(), include_str!("bond_valence.txt").lines().count() - 3);
        assert_eq!(
            parameters(1, 5, false),
            Some(Pair {
                softness: 0.370,
                length: 1.140
            })
        );
        assert_eq!(parameters(1, 20, false), None);
        assert!(parameters(1, 20, true).is_some());
        assert_eq!(parameters(2, 3, true), None);
        assert_eq!(parameters(0, 200, true), None);
    }
}
