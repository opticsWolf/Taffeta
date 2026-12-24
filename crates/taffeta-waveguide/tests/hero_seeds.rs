//! Random streams of the hero batch traces.
//!
//! Ray `i` of a batch with base seed `s` draws from `Rng::stream_seed(s, i)`,
//! as the scalar batch trace does. Before this rule, ray `i` of base `s` had
//! the stream of ray `i - 1` of base `s + 0x9E37_79B9_7F4A_7C15`.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::sync::Arc;

use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, Refractive};
use taffeta_core::material::Constant;
use taffeta_core::polarization::JonesVector;
use taffeta_core::sampling::HeroWavelengths;
use taffeta_core::{Aperture, Frame, Material, Surface, Vec3};
use taffeta_waveguide::{
    AdjointImportance, HeroConfig, HeroRay, HeroTraceResult, ImportanceQuery, Rng, Scene, SceneSurface, SurfaceRole,
    TraceConfig, Tracer, WeightWindowConfig,
};

/// The step of the old per-ray seed rule.
const STEP: u64 = 0x9E37_79B9_7F4A_7C15;
const SEEDS: [u64; 3] = [0, 0x5EED_0001, u64::MAX - 5];
const RAYS: usize = 1024;

fn air() -> Arc<dyn Material> {
    Arc::new(Constant::real("air", 1.0))
}

fn glass() -> Arc<dyn Material> {
    Arc::new(Constant::real("glass", 1.5))
}

/// Four uncoated glass plates in a row, then an absorbing detector. Every face
/// is a random reflect-or-transmit choice in roulette mode.
fn plate_stack() -> Scene {
    let mut scene = Scene::new();
    for k in 0..8 {
        let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 1.0 + f64::from(k))).unwrap())
            .with_aperture(Aperture::rectangular(20.0, 20.0));
        let (before, after) = if k % 2 == 0 { (air(), glass()) } else { (glass(), air()) };
        scene.push(SceneSurface::new(surface, before, after));
    }
    let detector = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 10.0)).unwrap())
        .with_aperture(Aperture::rectangular(20.0, 20.0));
    scene.push(SceneSurface::new(detector, air(), air()).with_role(SurfaceRole::Detector));
    scene
}

/// The same ray many times, so only the random stream tells the rays apart.
fn rays() -> Vec<HeroRay<4>> {
    let wavelengths = HeroWavelengths::<4>::monochromatic(550.0);
    let ray = HeroRay::new(Vec3::zeros(), Vec3::new(0.2, 0.0, 1.0), wavelengths, [0.25; 4]).unwrap();
    vec![ray; RAYS]
}

fn roulette(seed: u64) -> TraceConfig {
    TraceConfig::roulette(seed)
}

/// How many `i >= 1` have `a[i] != b[i - 1]`.
fn shifted_mismatches<const N: usize>(a: &[HeroTraceResult<N>], b: &[HeroTraceResult<N>]) -> usize {
    (1..a.len()).filter(|&i| a[i] != b[i - 1]).count()
}

#[test]
fn neighbouring_base_seeds_do_not_shift_the_ray_streams() {
    let scene = plate_stack();
    let rays = rays();
    let hero = HeroConfig::for_colour();
    let input = JonesVector::linear_horizontal();
    for seed in SEEDS {
        let cfg_a = roulette(seed);
        let cfg_b = roulette(seed.wrapping_add(STEP));
        let a = Tracer::new(&scene, &cfg_a);
        let b = Tracer::new(&scene, &cfg_b);
        let scalar = shifted_mismatches(
            &a.trace_hero(&rays, &hero).unwrap(),
            &b.trace_hero(&rays, &hero).unwrap(),
        );
        let polarized = shifted_mismatches(
            &a.trace_hero_polarized(&rays, &input, &hero).unwrap(),
            &b.trace_hero_polarized(&rays, &input, &hero).unwrap(),
        );
        // Independent streams disagree on a large share of the rays.
        assert!(
            scalar > RAYS / 10 && polarized > RAYS / 10,
            "seed {seed:#018x}: {scalar} scalar and {polarized} polarized rays differ from their shifted partner"
        );
    }
}

#[test]
fn a_batch_ray_uses_the_stream_of_its_index() {
    let scene = plate_stack();
    let rays = rays();
    let hero = HeroConfig::for_colour();
    let input = JonesVector::linear_horizontal();
    let seed = 0x5EED_0001;
    let cfg = roulette(seed);
    let tracer = Tracer::new(&scene, &cfg);
    let scalar = tracer.trace_hero(&rays, &hero).unwrap();
    let polarized = tracer.trace_hero_polarized(&rays, &input, &hero).unwrap();
    for (i, ray) in rays.iter().enumerate() {
        let own = Rng::stream_seed(seed, i as u64);
        assert_eq!(
            scalar[i],
            tracer.trace_one_hero(ray, &hero, own).unwrap(),
            "scalar ray {i}"
        );
        assert_eq!(
            polarized[i],
            tracer.trace_one_hero_polarized(ray, &input, &hero, own).unwrap(),
            "polarized ray {i}"
        );
    }
}

/// The same importance everywhere, high enough that the window splits.
#[derive(Debug)]
struct Flat;

impl AdjointImportance for Flat {
    fn importance(&self, _: &ImportanceQuery) -> Option<f64> {
        Some(40.0)
    }

    fn launch_importance(&self) -> Option<f64> {
        Some(1.0)
    }
}

#[test]
fn both_states_of_an_unpolarized_ray_use_one_stream_with_splitting() {
    let scene = plate_stack();
    let rays = rays();
    let hero = HeroConfig::for_colour();
    let window = WeightWindowConfig::new(Arc::new(Flat));
    let cfg = roulette(0x5EED_0001);
    let tracer = Tracer::new(&scene, &cfg).with_weight_window(&window);

    let pairs = tracer.trace_hero_polarized_unpolarized(&rays, &hero).unwrap();
    let halves: Vec<HeroRay<4>> = rays
        .iter()
        .map(|r| {
            let mut half = *r;
            half.weights = half.weights.map(|w| 0.5 * w);
            half
        })
        .collect();
    let [h, v] = JonesVector::orthogonal_pair();
    let alone_h = tracer.trace_hero_polarized(&halves, &h, &hero).unwrap();
    let alone_v = tracer.trace_hero_polarized(&halves, &v, &hero).unwrap();
    assert!(
        pairs.iter().any(|p| p[0].split_stats.split_events > 0),
        "the window never split"
    );
    for (i, pair) in pairs.iter().enumerate() {
        assert_eq!(pair[0], alone_h[i], "horizontal ray {i}");
        assert_eq!(pair[1], alone_v[i], "vertical ray {i}");
    }
}
