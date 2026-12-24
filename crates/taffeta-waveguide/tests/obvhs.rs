//! The `obvhs` wide tree against the reference scan on a generated scene.
//!
//! `tests/broad_phase.rs` holds the wide tree to the crate's own fixtures; this
//! holds it to a scene with hundreds of surfaces, which is where a tree that
//! leaves out a box — or prunes one a rounding error too early — has room to do
//! it. The scene and the ray bundles are the benchmark's own
//! (`examples/obvhs_bench/scene.rs`), pulled in by path so the equivalence check
//! and the measurement cannot drift apart.
//!
//! The check is the same one the crate makes of [`Bvh`]: the same hit, the same
//! ties, the same ledger, bit for bit — but here over a bundle of rays scattered
//! *through* the slab as well as the launch bundle, so a query starts inside the
//! geometry and in every direction rather than all from one face.

#![cfg(feature = "obvhs")]

#[path = "../examples/obvhs_bench/scene.rs"]
mod scene;

use taffeta_core::{Ray, Vec3};
use taffeta_waveguide::{
    BroadPhase, Bvh, LinearScan, ObvhsBroadPhase, Rng, Scene, TraceConfig, TraceResult, Tracer, WideBvh,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// The seed everything here is generated from.
const SEED: u64 = 0x0B7F_5EED;

/// Facets in the scene the exhaustive checks run on.
///
/// Enough to be several hundred surfaces — a tree with real depth and leaves
/// spread over the slab — and few enough that a debug build walks every ray of
/// every fixture in a second or two.
const FACETS: usize = 250;

/// Facets in the scene the `#[ignore]`d soak runs on.
const SOAK_FACETS: usize = 2500;

/// The `t_min` values every comparison is made at.
///
/// A negative one puts hits behind the origin in play, which is where the wide
/// tree's own parameter floor has to be held off; zero and the tracer's own floor
/// are the cases a trace actually uses.
const T_MINS: [f64; 3] = [-5.0, 0.0, 1e-9];

/// Rays scattered through the slab: a uniform point of the scene's box, and a
/// uniform direction, so a query can start anywhere and point anywhere.
fn scattered(slab: &scene::Slab, count: usize, seed: u64) -> Vec<Ray> {
    let mut rng = Rng::new(seed);
    let mut rays = Vec::with_capacity(count);
    for _ in 0..count {
        let origin = Vec3::new(
            within(&mut rng, slab.half_width),
            within(&mut rng, slab.half_height),
            rng.next_f64() * slab.thickness,
        );
        let direction = Vec3::new(
            rng.next_f64() * 2.0 - 1.0,
            rng.next_f64() * 2.0 - 1.0,
            rng.next_f64() * 2.0 - 1.0,
        );
        if let Ok(ray) = Ray::new(origin, direction, 550.0, 1.0) {
            rays.push(ray);
        }
    }
    rays
}

/// A uniform number in `[-half, half)`.
fn within(rng: &mut Rng, half: f64) -> f64 {
    (rng.next_f64() * 2.0 - 1.0) * half
}

/// Installs `search` — the scan, our tree or the wide one — over the scene,
/// whatever its size, so no comparison is quietly answered by the scan twice.
fn install(scene: &mut Scene, search: &str) {
    let expected = match search {
        "scan" => {
            scene.use_linear_scan();
            "linear scan"
        }
        "bvh" => {
            let tree = Bvh::with_min_surfaces(scene.surfaces(), 0);
            scene.set_broad_phase(Box::new(tree));
            "bvh"
        }
        "wide4" => {
            let tree = WideBvh::<4>::with_min_surfaces(scene.surfaces(), 0);
            scene.set_broad_phase(Box::new(tree));
            "wide bvh"
        }
        "wide8" => {
            let tree = WideBvh::<8>::with_min_surfaces(scene.surfaces(), 0);
            scene.set_broad_phase(Box::new(tree));
            "wide bvh"
        }
        "obvhs-wide" => {
            let tree = ObvhsBroadPhase::with_span_split(scene.surfaces(), 0);
            scene.set_broad_phase(Box::new(tree));
            "obvhs"
        }
        _ => {
            let tree = ObvhsBroadPhase::with_min_surfaces(scene.surfaces(), 0);
            scene.set_broad_phase(Box::new(tree));
            "obvhs"
        }
    };
    assert_eq!(
        scene.broad_phase().name(),
        expected,
        "the search under test is installed"
    );
}

/// The energy buckets of a result, as the bit patterns they are.
fn ledger(result: &TraceResult) -> [u64; 6] {
    [
        result.input.to_bits(),
        result.delivered.to_bits(),
        result.absorbed.to_bits(),
        result.edge.to_bits(),
        result.cutoff.to_bits(),
        result.escaped.to_bits(),
    ]
}

/// Every search answers with the same surface, at the same `t`, on every ray.
fn agree_on_every_ray(facets: usize, rays: usize) -> TestResult {
    let slab = scene::Slab::new(facets, SEED)?;
    let mut probes = slab.rays(rays, SEED)?;
    probes.extend(scattered(&slab, rays, SEED ^ 0x5EED));
    let mut indexed = slab.scene;
    let mut scratch = Vec::new();
    for t_min in T_MINS {
        install(&mut indexed, "scan");
        let scanned: Vec<_> = probes
            .iter()
            .map(|ray| indexed.nearest(ray, t_min, &mut scratch))
            .collect::<core::result::Result<Vec<_>, _>>()?;
        let hits = scanned.iter().filter(|hit| hit.is_some()).count();
        assert!(
            hits > probes.len() / 2,
            "{facets} facets at t_min {t_min}: only {hits} of {} probes hit",
            probes.len()
        );
        for search in ["bvh", "obvhs", "obvhs-wide", "wide4", "wide8"] {
            install(&mut indexed, search);
            for (index, ray) in probes.iter().enumerate() {
                let found = indexed.nearest(ray, t_min, &mut scratch)?;
                match (&scanned[index], &found) {
                    (None, None) => {}
                    (Some((want_id, want_hit)), Some((got_id, got_hit))) => {
                        assert_eq!(
                            *want_id, *got_id,
                            "{facets} facets at t_min {t_min}: {search} met a different surface on probe {index}"
                        );
                        assert_eq!(
                            want_hit.global.t.to_bits(),
                            got_hit.global.t.to_bits(),
                            "{facets} facets at t_min {t_min}: {search} met surface {want_id} at a different t"
                        );
                        assert_eq!(
                            want_hit, got_hit,
                            "{facets} facets at t_min {t_min}: {search} hit differs on probe {index}"
                        );
                    }
                    (want, got) => panic!(
                        "{facets} facets at t_min {t_min}: {search} disagreed on probe {index}: scan {want:?}, {search} {got:?}"
                    ),
                }
            }
        }
    }
    Ok(())
}

#[test]
fn the_wide_tree_answers_a_generated_slab_exactly() -> TestResult {
    agree_on_every_ray(FACETS, 192)
}

/// A hit the scan finds must be in the wide tree's candidate list, which is the
/// promise the trait makes of every implementation.
///
/// The list is a half-line's worth — a ray is a half-line — so the check stops at
/// `t_min` of zero. A hit *behind* the origin is not a hit of the ray, and the
/// wide tree answers that case only through `nearest_avoiding`, which is handed
/// the caller's `t_min` and shifts the ray to cover it.
#[test]
fn the_wide_tree_never_leaves_a_hit_out_of_its_candidates() -> TestResult {
    let slab = scene::Slab::new(FACETS, SEED)?;
    let mut probes = slab.rays(96, SEED)?;
    probes.extend(scattered(&slab, 96, SEED ^ 0x5EED));
    let mut indexed = slab.scene;
    let mut scratch = Vec::new();
    let mut candidates = Vec::new();
    for t_min in T_MINS {
        install(&mut indexed, "scan");
        let scanned: Vec<_> = probes
            .iter()
            .map(|ray| indexed.nearest(ray, t_min, &mut scratch))
            .collect::<core::result::Result<Vec<_>, _>>()?;
        install(&mut indexed, "obvhs");
        for (index, ray) in probes.iter().enumerate() {
            let Some((want_id, _)) = &scanned[index] else {
                continue;
            };
            if t_min < 0.0 {
                continue;
            }
            indexed.broad_phase().candidates(indexed.len(), ray, &mut candidates);
            assert!(
                candidates.contains(want_id),
                "at t_min {t_min}: probe {index} met surface {want_id}, which the wide tree did not offer in {} candidates",
                candidates.len()
            );
            // And a candidate list of *every* surface is the scan's own answer.
            let mut all = Vec::new();
            LinearScan.candidates(indexed.len(), ray, &mut all);
            assert_eq!(all.len(), indexed.len());
        }
    }
    Ok(())
}

/// The full trace of the slab books the same ledger under the wide tree.
#[test]
fn the_ledger_of_a_generated_slab_is_bitwise_the_same() -> TestResult {
    let slab = scene::Slab::new(FACETS, SEED)?;
    let rays = slab.rays(128, SEED)?;
    let mut indexed = slab.scene;
    let config = TraceConfig::deterministic();
    install(&mut indexed, "scan");
    let scanned = Tracer::new(&indexed, &config).trace(&rays)?;
    install(&mut indexed, "obvhs");
    let traced = Tracer::new(&indexed, &config).trace(&rays)?;
    assert_eq!(scanned.len(), traced.len());
    let mut delivered = 0.0;
    for (index, (linear, wide)) in scanned.iter().zip(&traced).enumerate() {
        assert_eq!(
            ledger(linear),
            ledger(wide),
            "ray {index} booked a different ledger under the wide tree\n{linear:?}\n{wide:?}"
        );
        assert_eq!(linear.interactions, wide.interactions, "ray {index} interactions");
        delivered += wide.delivered;
    }
    assert!(delivered > 0.0, "nothing reached the detector");
    Ok(())
}

/// The soak: the same exactness on thousands of surfaces, where the tree is deep
/// and its boxes are compressed hardest. Ignored by default because a debug build
/// spends a minute generating the scene.
///
/// ```text
/// cargo test -p taffeta-waveguide --features obvhs --test obvhs -- --ignored --nocapture
/// ```
#[test]
#[ignore = "minutes in a debug build; run with --release --ignored"]
fn the_wide_tree_answers_a_large_generated_slab_exactly() -> TestResult {
    agree_on_every_ray(SOAK_FACETS, 128)
}
