//! Timing harness of the F7 benches.
//!
//! Variants are interleaved: one round runs each once, and the starting variant
//! moves every round, so no variant always follows the same neighbour. One
//! round of warm-up is thrown away. A variant returns its own time in ms, so it
//! can leave checks and drops outside the timed part.
//!
//! `taffeta-seq` and `taffeta` include this file by path.

#![allow(dead_code)]

use std::time::Instant;

/// Times `f` in ms and hands its result back, so the caller drops it untimed.
pub fn time_ms<T>(f: impl FnOnce() -> T) -> (f64, T) {
    let start = Instant::now();
    let out = std::hint::black_box(f());
    (start.elapsed().as_secs_f64() * 1e3, out)
}

/// One named thing to time.
pub type Variant<'a> = (String, Box<dyn FnMut() -> f64 + Send + 'a>);

/// Median, minimum and maximum in ms.
#[derive(Debug, Clone, Copy)]
pub struct Spread {
    pub median: f64,
    pub min: f64,
    pub max: f64,
}

/// Runs the variants for `rounds` interleaved rounds and prints one line each,
/// `BENCH <label> | <name> median_ms=.. min_ms=.. max_ms=.. rounds=..`.
pub fn interleave(label: &str, rounds: usize, mut variants: Vec<Variant<'_>>) -> Vec<Spread> {
    let count = variants.len();
    let mut times = vec![Vec::with_capacity(rounds); count];
    for round in 0..=rounds {
        for step in 0..count {
            let k = (round + step) % count;
            let ms = (variants[k].1)();
            if round > 0 {
                times[k].push(ms);
            }
        }
    }
    variants
        .iter()
        .zip(times)
        .map(|((name, _), mut ms)| {
            ms.sort_by(f64::total_cmp);
            let n = ms.len();
            let spread = Spread {
                median: 0.5 * (ms[(n - 1) / 2] + ms[n / 2]),
                min: ms[0],
                max: ms[n - 1],
            };
            println!(
                "BENCH {label} | {name} median_ms={:.3} min_ms={:.3} max_ms={:.3} rounds={n}",
                spread.median, spread.min, spread.max
            );
            spread
        })
        .collect()
}
