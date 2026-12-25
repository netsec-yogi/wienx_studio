//! Prints what the state files of the multisecant mixer hold: `dump_broyd CASE` reads `CASE.broyd1`,
//! `CASE.broyd2` and the files of the single iterations next to them.

fn list(values: &[f64]) -> String {
    values.iter().map(|v| format!("{v:.4e}")).collect::<Vec<_>>().join(" ")
}

use wienx_mixing::multisecant::state::{read_step, step_file, Histories, Main};

fn main() {
    let case = std::env::args().nth(1).expect("usage: dump_broyd CASE");
    let read = |name: String| std::fs::read(name).unwrap_or_default();
    match Main::read(&read(format!("{case}.broyd1"))) {
        Some(m) => {
            let s = &m.scalars;
            println!(
                "greed {:.6e} iteration {} waves {} version {}",
                s.greed,
                s.iteration,
                s.waves,
                String::from_utf8_lossy(&s.version)
            );
            println!(
                "beta {:.6e} xtrust {:.6e} predicted {:.6e} flags {:?}",
                s.beta, s.trust_factor, s.predicted, s.flags
            );
            println!("bounds {}", list(&s.bounds));
            println!("predictions {}", list(&s.predictions));
            println!("residual {:.10e} memories {}", s.residual, s.memories);
            println!(
                "vectors of {} and {} numbers",
                m.unpredicted.len(),
                m.predicted_step.len()
            );
        }
        None => println!("no complete {case}.broyd1"),
    }
    let h = Histories::read(&read(format!("{case}.broyd2")));
    for (name, values) in ["Dmix", "Dmixt", "Red", "Pred", "Step", "Lambda", "MagAbs", "Beta"]
        .iter()
        .zip(&h.0)
    {
        println!("{name:7}{}", list(values));
    }
    for n in 1..=999 {
        let bytes = read(step_file(&format!("{case}.broyd2"), n));
        if bytes.is_empty() {
            break;
        }
        match read_step(&bytes) {
            Ok((p, y)) => {
                let norm = y.iter().map(|v| v * v).sum::<f64>().sqrt();
                println!("iteration {n}: {} numbers, |F| = {norm:.10e}", p.len());
            }
            Err(e) => println!("iteration {n}: {e}"),
        }
    }
}
