//! Times a forward and a backward transform: `cargo run --release -p wienx-fft --example
//! time_transform [N1 N2 N3]...` (default: meshes of the sizes `dstart` proposes for small and
//! medium cells).

use std::time::Instant;
use wienx_fft::{Complex64, Direction, Fast, Grid, Transform};

fn main() {
    let numbers: Vec<usize> = std::env::args().skip(1).filter_map(|a| a.parse().ok()).collect();
    let meshes: Vec<[usize; 3]> = if numbers.len() >= 3 {
        numbers.as_chunks::<3>().0.to_vec()
    } else {
        vec![[54, 54, 54], [120, 120, 120], [160, 160, 320]]
    };
    for size in meshes {
        let values = (0..size[0] * size[1] * size[2])
            .map(|i| Complex64::new((i % 17) as f64 - 8.0, (i % 5) as f64))
            .collect();
        let Ok(original) = Grid::from_values(size, values) else {
            println!("{size:?}: not a grid");
            continue;
        };
        let mut grid = original.clone();
        let start = Instant::now();
        Fast.transform(&mut grid, Direction::Forward);
        Fast.transform(&mut grid, Direction::Backward);
        let seconds = start.elapsed().as_secs_f64();
        grid.scale(1.0 / grid.len() as f64);
        let error = grid
            .values()
            .iter()
            .zip(original.values())
            .fold(0.0f64, |m, (a, b)| m.max((a - b).norm()));
        println!(
            "{:4}×{:4}×{:4}  forward + backward {seconds:8.3} s   round-trip error {error:.1e}",
            size[0], size[1], size[2]
        );
    }
}
