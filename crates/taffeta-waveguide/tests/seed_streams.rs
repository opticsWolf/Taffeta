//! Source and roulette random streams under one seed.
//!
//! `Sequence::Pseudo` draws source point `i` from its own stream. Roulette draws
//! ray `i` from `Rng::stream_seed(seed, i)`. The two must not give the same
//! numbers when a caller passes one seed to both.
//!
//! Sobol points and roulette streams must not move at all, so a digest and a few
//! values of them are pinned here.

use std::collections::HashSet;

use taffeta_core::sampling::Sequence;
use taffeta_waveguide::Rng;

const SEEDS: [u64; 4] = [0, 1, 0x5EED_0001, u64::MAX];
const RAYS: u32 = 4096;
/// A source point uses five numbers.
const DIMS: usize = 5;

/// The first `DIMS` draws of roulette ray `i` under `seed`, as bits.
fn roulette(seed: u64, i: u32) -> [u64; DIMS] {
    let mut rng = Rng::new(Rng::stream_seed(seed, u64::from(i)));
    std::array::from_fn(|_| rng.next_f64().to_bits())
}

fn source(seed: u64, i: u32) -> [u64; DIMS] {
    Sequence::Pseudo.point::<DIMS>(i, seed).map(f64::to_bits)
}

/// Numbers of the source that roulette also draws, for any pair of rays.
fn shared_numbers(seed: u64) -> (usize, usize) {
    let drawn: HashSet<u64> = (0..RAYS).flat_map(|i| roulette(seed, i)).collect();
    let same_ray = (0..RAYS)
        .map(|i| {
            source(seed, i)
                .iter()
                .zip(roulette(seed, i))
                .filter(|(a, b)| **a == *b)
                .count()
        })
        .sum();
    let any_ray = (0..RAYS)
        .flat_map(|i| source(seed, i))
        .filter(|v| drawn.contains(v))
        .count();
    (same_ray, any_ray)
}

#[test]
fn pseudo_source_and_roulette_share_no_numbers() {
    // The sampled estimator trains its roulette guide on source rays drawn under
    // `pilot`, and gives pilot ray `i` the stream `stream_seed(pilot, i)`. So it
    // uses one seed for both without the caller doing so.
    let pilots = SEEDS.map(|s| Rng::stream_seed(s, u64::MAX));
    let mut failures = Vec::new();
    for seed in SEEDS.into_iter().chain(pilots) {
        let (same_ray, any_ray) = shared_numbers(seed);
        if same_ray != 0 || any_ray != 0 {
            failures.push(format!(
                "seed {seed:#018x}: {same_ray} of {} numbers equal the same ray's roulette draw, {any_ray} equal some roulette draw",
                RAYS as usize * DIMS
            ));
        }
    }
    let first = (source(0x5EED_0001, 0), roulette(0x5EED_0001, 0));
    assert!(
        failures.is_empty(),
        "{}\nray 0 source   {:?}\nray 0 roulette {:?}",
        failures.join("\n"),
        first.0.map(f64::from_bits),
        first.1.map(f64::from_bits)
    );
}

/// FNV-1a over 64-bit words.
fn fnv(digest: &mut u64, word: u64) {
    for byte in word.to_le_bytes() {
        *digest = (*digest ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3);
    }
}

#[test]
fn sobol_points_and_roulette_streams_are_unchanged() {
    let mut sobol = 0xcbf2_9ce4_8422_2325_u64;
    let mut roul = sobol;
    let mut iter = sobol;
    for seed in SEEDS {
        for i in 0..RAYS {
            for x in Sequence::Sobol.point::<32>(i, seed) {
                fnv(&mut sobol, x.to_bits());
            }
            for x in roulette(seed, i) {
                fnv(&mut roul, x);
            }
        }
        // The sequential iterators, both families.
        for sequence in [Sequence::Sobol, Sequence::Pseudo] {
            for p in sequence.iter::<DIMS>(seed).take(RAYS as usize) {
                for x in p {
                    fnv(&mut iter, x.to_bits());
                }
            }
        }
    }
    let values = [
        Sequence::Sobol.point::<2>(5, 0x5EED_0001).map(f64::to_bits),
        [roulette(0x5EED_0001, 5)[0], roulette(0x5EED_0001, 5)[4]],
    ];
    assert_eq!(
        (sobol, roul, iter, values),
        (
            1_845_089_997_994_635_981,
            2_141_323_006_153_031_395,
            1_547_033_624_074_640_057,
            [
                [0x3FCD_0402_1580_0000, 0x3FCC_E6EC_9080_0000],
                [0x3FEB_4DA5_2503_6849, 0x3FCD_C31C_2EDF_BA50],
            ],
        ),
        "sobol, roulette, iter, values"
    );
}
