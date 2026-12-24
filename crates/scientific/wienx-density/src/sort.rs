//! `sortag.f`: Singleton's quicksort of single-precision keys with a tag array.
//!
//! The order in which equal keys end up depends on the algorithm, and the order of plane waves
//! in the density file depends on that order, so the routine is transcribed step by step.

/// Sort `a` ascending and apply the same exchanges to `tag`.
///
/// # Panics
/// If the slices differ in length.
pub fn sortag(a: &mut [f32], tag: &mut [i32]) {
    assert_eq!(a.len(), tag.len());
    let n = a.len();
    if n < 2 {
        return;
    }
    // One-based views, as in the original.
    macro_rules! a {
        ($i:expr) => {
            a[$i - 1]
        };
    }
    macro_rules! swap_tag {
        ($i:expr, $j:expr) => {
            tag.swap($i - 1, $j - 1)
        };
    }
    #[derive(Clone, Copy)]
    enum At {
        L5,
        L10,
        L30,
        L40,
        L70,
        L80,
        L90,
    }
    let (mut il, mut iu) = ([0usize; 64], [0usize; 64]);
    let (mut m, mut i, mut j) = (1usize, 1usize, n);
    let (mut k, mut l) = (0usize, 0usize);
    let (mut t, mut tt) = (0f32, 0f32);
    let mut at = At::L5;
    loop {
        match at {
            At::L5 => at = if i >= j { At::L70 } else { At::L10 },
            At::L10 => {
                k = i;
                let ij = (j + i) / 2;
                t = a!(ij);
                if a!(i) > t {
                    a!(ij) = a!(i);
                    a!(i) = t;
                    t = a!(ij);
                    swap_tag!(ij, i);
                }
                l = j;
                if a!(j) < t {
                    a!(ij) = a!(j);
                    a!(j) = t;
                    t = a!(ij);
                    swap_tag!(ij, j);
                    if a!(i) > t {
                        a!(ij) = a!(i);
                        a!(i) = t;
                        t = a!(ij);
                        swap_tag!(ij, i);
                    }
                }
                at = At::L40;
            }
            At::L30 => {
                a!(l) = a!(k);
                a!(k) = tt;
                swap_tag!(l, k);
                at = At::L40;
            }
            At::L40 => {
                loop {
                    l -= 1;
                    if a!(l) <= t {
                        break;
                    }
                }
                tt = a!(l);
                loop {
                    k += 1;
                    if a!(k) >= t {
                        break;
                    }
                }
                if k <= l {
                    at = At::L30;
                } else {
                    if l - i <= j - k {
                        il[m] = k;
                        iu[m] = j;
                        j = l;
                    } else {
                        il[m] = i;
                        iu[m] = l;
                        i = k;
                    }
                    m += 1;
                    at = At::L80;
                }
            }
            At::L70 => {
                m -= 1;
                if m == 0 {
                    return;
                }
                i = il[m];
                j = iu[m];
                at = At::L80;
            }
            At::L80 => {
                at = if j > i {
                    At::L10
                } else if i == 1 {
                    At::L5
                } else {
                    i -= 1;
                    At::L90
                }
            }
            At::L90 => {
                i += 1;
                if i == j {
                    at = At::L70;
                    continue;
                }
                t = a!(i + 1);
                if a!(i) <= t {
                    continue;
                }
                let tg = tag[i];
                k = i;
                loop {
                    a!(k + 1) = a!(k);
                    tag[k] = tag[k - 1];
                    k -= 1;
                    if t >= a!(k) {
                        break;
                    }
                }
                a!(k + 1) = t;
                tag[k] = tg;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keys_end_up_sorted_with_their_tags() {
        let mut state = 12345u64;
        for n in [2usize, 3, 7, 50, 1000] {
            let keys: Vec<f32> = (0..n)
                .map(|_| {
                    state = state
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    ((state >> 40) % 37) as f32
                })
                .collect();
            let mut a = keys.clone();
            let mut tag: Vec<i32> = (1..=n as i32).collect();
            sortag(&mut a, &mut tag);
            assert!(a.windows(2).all(|w| w[0] <= w[1]));
            let mut seen = tag.clone();
            seen.sort_unstable();
            assert_eq!(seen, (1..=n as i32).collect::<Vec<_>>());
            assert!(a.iter().zip(&tag).all(|(x, t)| keys[*t as usize - 1] == *x));
        }
    }
}
