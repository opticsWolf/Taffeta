//! Laser gain in the non-sequential tracer: the plate as an amplifier.
//!
//! The reference is the plate itself. A lossless plate with interface
//! reflectance `R` and a factor `G` per crossing sends out
//!
//! ```text
//! T = (1 − R)² G / (1 − R² G²)        R_total = R + (1 − R)² R G² / (1 − R² G²)
//! ```
//!
//! (sum of the incoherent bounces), and it runs away once `R G ≥ 1`. The Fresnel
//! reflectances are computed here from Snell's law, not taken from the tracer.

#![allow(clippy::expect_used, clippy::unwrap_used)]

mod support;

use std::collections::BTreeMap;
use std::sync::Arc;

use support::{LAMBDA_NM, air, n_glass};
use taffeta_core::coating::IdealCoating;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, Refractive};
use taffeta_core::polarization::JonesVector;
use taffeta_core::sampling::HeroWavelengths;
use taffeta_core::{Aperture, Frame, Material, Ray, Surface, Vec3};
use taffeta_gain::{GainError, GainMedium, HostLoss, PlacedGain, Scenario};
use taffeta_waveguide::{
    AdjointImportance, CutoffPolicy, Error, GainBody, HeroConfig, HeroRay, ImportanceQuery, Scene, SceneGain,
    SceneSurface, Side, TraceConfig, TraceResult, Tracer, WeightWindowConfig,
};

const N: f64 = 1.5;
const LENGTH: f64 = 4.0;

/// An endless plate `0 < z < LENGTH`; `split` coats both faces.
fn plate(split: Option<f64>) -> Scene {
    let glass = n_glass(N);
    let mut scene = Scene::new();
    for (z, front, back) in [(0.0, air(), glass.clone()), (LENGTH, glass, air())] {
        let mut surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z)).unwrap());
        if let Some(r) = split {
            surface = surface.with_coating(Arc::new(IdealCoating::splitter(r)));
        }
        scene.push(SceneSurface::new(surface, front, back));
    }
    scene
}

/// The plate with an absorbing detector 10 mm behind it.
fn plate_with_eye(split: Option<f64>) -> Scene {
    let mut scene = plate(split);
    scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, LENGTH + 10.0)).unwrap())
                .with_aperture(Aperture::rectangular(1e5, 1e5)),
            air(),
            air(),
        )
        .detector(),
    );
    scene
}

/// Glass of index `N` with an extinction coefficient.
#[derive(Debug)]
struct Doped(f64);

impl Material for Doped {
    fn nk(&self, _: f64) -> taffeta_core::fresnel::Index {
        taffeta_core::fresnel::Index::new(N, self.0)
    }
    fn name(&self) -> &str {
        "doped"
    }
}

const INSIDE: [(usize, Side); 2] = [(0, Side::Back), (1, Side::Front)];

fn pumped(scene: &Scene, factor: f64) -> SceneGain {
    let medium = GainMedium::per_pass(factor).unwrap();
    SceneGain::new(scene)
        .fill(PlacedGain::new("rod", Arc::new(medium), Frame::identity()), &INSIDE)
        .unwrap()
}

fn ray(degrees: f64) -> Ray {
    let t = degrees.to_radians();
    Ray::new(
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(t.sin(), 0.0, t.cos()),
        LAMBDA_NM,
        1.0,
    )
    .unwrap()
}

/// Four live slots of one wavelength.
fn four_slots() -> HeroWavelengths<4> {
    HeroWavelengths {
        wavelengths_nm: [LAMBDA_NM; 4],
        inv_pdf: [1.0; 4],
        terminated: false,
    }
}

/// `(R_s, R_p)` of one face.
fn fresnel(degrees: f64) -> (f64, f64) {
    let ci = degrees.to_radians().cos();
    let ct = (1.0 - (degrees.to_radians().sin() / N).powi(2)).sqrt();
    let s = (ci - N * ct) / (ci + N * ct);
    let p = (N * ci - ct) / (N * ci + ct);
    (s * s, p * p)
}

/// `(transmitted, reflected)` of the pumped plate.
fn series(r: f64, g: f64) -> (f64, f64) {
    let t = 1.0 - r;
    let d = 1.0 - (r * g).powi(2);
    (t * t * g / d, r + t * t * r * g * g / d)
}

/// What a series of bounces takes from the medium: every pass of energy `e`
/// adds `e (G − 1)`.
fn series_gained(r: f64, g: f64) -> f64 {
    (1.0 - r) * (g - 1.0) / (1.0 - r * g)
}

fn deterministic() -> TraceConfig {
    TraceConfig::deterministic()
        .with_energy_cutoff(1e-18)
        .with_max_depth(400)
}

fn is_divergence<T: core::fmt::Debug>(result: Result<T, Error>) -> bool {
    matches!(result, Err(Error::Gain(GainError::Diverges(_))))
}

#[test]
fn a_pumped_plate_follows_the_bounce_series_for_scalar_and_both_polarizations() {
    let scene = plate_with_eye(None);
    let cfg = deterministic();
    for factor in [0.5, 1.0, 2.0, 8.0] {
        let gain = pumped(&scene, factor);
        let tracer = Tracer::new(&scene, &cfg).with_gain(&gain);
        for degrees in [0.0, 30.0, 70.0] {
            let (rs, rp) = fresnel(degrees);
            if rs * factor >= 1.0 {
                continue;
            }
            // `launch_basis` puts the first component along p or s; tell by R.
            let one = tracer
                .trace_one_polarized(&ray(degrees), &JonesVector::linear_horizontal(), 1)
                .unwrap();
            let two = tracer
                .trace_one_polarized(&ray(degrees), &JonesVector::linear_vertical(), 1)
                .unwrap();
            let mut found = [one.trace.delivered, two.trace.delivered];
            let mut want = [series(rs, factor).0, series(rp, factor).0];
            found.sort_by(f64::total_cmp);
            want.sort_by(f64::total_cmp);
            for (found, want) in found.iter().zip(want) {
                assert!(
                    (found - want).abs() < 1e-12 * want,
                    "G {factor}, {degrees}°: {found} {want}"
                );
            }
            for result in [&one.trace, &two.trace] {
                assert!(result.imbalance().abs() < 1e-12 * result.accounted());
            }

            // Scalar light averages the two reflectances at every face.
            let r = 0.5 * (rs + rp);
            let scalar = tracer.trace_one(&ray(degrees), 1).unwrap();
            let (transmitted, reflected) = series(r, factor);
            assert!((scalar.delivered - transmitted).abs() < 1e-12 * transmitted);
            assert!((scalar.escaped - reflected).abs() < 1e-12 * reflected.max(1.0));
            let net = scalar.gained - scalar.absorbed;
            assert!((net - series_gained(r, factor)).abs() < 1e-12 * factor.max(1.0));
            assert!(scalar.imbalance().abs() < 1e-12 * scalar.accounted());
        }
    }
}

#[test]
fn gain_leaves_the_state_of_polarization_alone() {
    let scene = plate_with_eye(None);
    let cfg = deterministic();
    let gain = pumped(&scene, 3.0);
    let input = JonesVector::circular_right();
    let hit = |tracer: Tracer<'_>| {
        let out = tracer.trace_one_polarized(&ray(50.0), &input, 1).unwrap();
        (out.trace.detector_hits[0].stokes.unwrap(), out.jones())
    };
    let (cold, cold_jones) = hit(Tracer::new(&scene, &cfg));
    let (hot, hot_jones) = hit(Tracer::new(&scene, &cfg).with_gain(&gain));
    for (a, b) in [
        (cold.s0, hot.s0),
        (cold.s1, hot.s1),
        (cold.s2, hot.s2),
        (cold.s3, hot.s3),
    ] {
        assert!((3.0 * a - b).abs() < 1e-12, "{a} {b}");
    }
    assert_eq!(cold_jones.is_some(), hot_jones.is_some());
}

fn same(a: &TraceResult, b: &TraceResult) {
    assert_eq!(a.delivered.to_bits(), b.delivered.to_bits());
    assert_eq!(a.escaped.to_bits(), b.escaped.to_bits());
    assert_eq!(a.absorbed.to_bits(), b.absorbed.to_bits());
    assert_eq!(a.cutoff.to_bits(), b.cutoff.to_bits());
    assert_eq!(a.roulette_adjustment.to_bits(), b.roulette_adjustment.to_bits());
    assert_eq!(a.interactions, b.interactions);
    assert_eq!(b.gained, 0.0);
}

/// The gain loops with nothing pumped are the passive loops, bit for bit.
#[test]
fn a_scenario_that_pumps_nothing_changes_no_bit() {
    let scene = plate_with_eye(Some(0.4));
    let empty = SceneGain::new(&scene);
    for mode in [TraceConfig::deterministic(), TraceConfig::roulette(5)] {
        // Look-ahead books a branch bound for an edge early; without an eyebox
        // both loops draw alike.
        let cold = Tracer::new(&scene, &mode);
        let hot = Tracer::new(&scene, &mode).with_gain(&empty);
        for seed in 0..50 {
            let ray = ray(f64::from(seed as u32));
            same(
                &cold.trace_one(&ray, seed).unwrap(),
                &hot.trace_one(&ray, seed).unwrap(),
            );
            let state = JonesVector::linear_at(0.7);
            same(
                &cold.trace_one_polarized(&ray, &state, seed).unwrap().trace,
                &hot.trace_one_polarized(&ray, &state, seed).unwrap().trace,
            );
        }
    }
}

#[test]
fn hero_slots_agree_with_one_wavelength_at_a_time() {
    let scene = plate_with_eye(None);
    let cfg = deterministic();
    let gain = pumped(&scene, 3.0);
    let tracer = Tracer::new(&scene, &cfg).with_gain(&gain);
    let wavelengths = four_slots();
    let weights = [0.4, 0.3, 0.2, 0.1];
    let start = ray(35.0);
    let bundle = HeroRay::new(start.origin, start.direction, wavelengths, weights).unwrap();
    let hero = HeroConfig::for_colour();

    let scalar = tracer.trace_one(&start, 1).unwrap();
    let state = JonesVector::linear_horizontal();
    let polarized = tracer.trace_one_polarized(&start, &state, 1).unwrap().trace;
    for (reference, result) in [
        (&scalar, tracer.trace_one_hero(&bundle, &hero, 1).unwrap()),
        (
            &polarized,
            tracer.trace_one_hero_polarized(&bundle, &state, &hero, 1).unwrap(),
        ),
    ] {
        for k in 0..4 {
            let close = |found: f64, want: f64| (found - weights[k] * want).abs() < 1e-11;
            assert!(close(result.delivered[k], reference.delivered), "slot {k}");
            assert!(close(result.gained[k], reference.gained), "slot {k}");
            assert!(close(result.escaped[k], reference.escaped), "slot {k}");
            let out = result.delivered[k] + result.escaped[k] + result.absorbed[k] + result.cutoff[k];
            assert!((weights[k] + result.gained[k] - out).abs() < 1e-12);
        }
    }
}

#[test]
fn ray_differentials_carry_the_gain() {
    let scene = plate_with_eye(None);
    let cfg = deterministic();
    let gain = pumped(&scene, 3.0);
    let plain = Tracer::new(&scene, &cfg).with_gain(&gain);
    let wide = Tracer::new(&scene, &cfg)
        .with_gain(&gain)
        .with_differential_cell_area(0.01);
    let a = plain.trace_one(&ray(20.0), 1).unwrap();
    let b = wide.trace_one(&ray(20.0), 1).unwrap();
    assert_eq!(a.delivered.to_bits(), b.delivered.to_bits());
    assert_eq!(a.gained.to_bits(), b.gained.to_bits());
    assert_eq!(b.detector_footprints().len(), b.detector_hits.len());
    let state = JonesVector::linear_horizontal();
    let a = plain.trace_one_polarized(&ray(20.0), &state, 1).unwrap().trace;
    let b = wide.trace_one_polarized(&ray(20.0), &state, 1).unwrap().trace;
    assert_eq!(a.delivered.to_bits(), b.delivered.to_bits());
    assert_eq!(a.gained.to_bits(), b.gained.to_bits());
}

#[derive(Debug)]
struct Flat;

impl AdjointImportance for Flat {
    fn importance(&self, _: &ImportanceQuery) -> Option<f64> {
        Some(1.0)
    }
    fn launch_importance(&self) -> Option<f64> {
        Some(1.0)
    }
}

/// Mean and standard error over seeds.
fn mean(values: &[f64]) -> (f64, f64) {
    let n = values.len() as f64;
    let mean = values.iter().sum::<f64>() / n;
    let var = values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0);
    (mean, (var / n).sqrt())
}

#[test]
fn roulette_and_weight_windows_stay_unbiased_while_the_light_grows() {
    let scene = plate_with_eye(Some(0.4));
    let window = WeightWindowConfig::new(Arc::new(Flat))
        .with_target_contribution(0.5)
        .with_window_size(4.0);
    let cfg = TraceConfig::roulette(11).with_energy_cutoff(1e-3).with_max_depth(2000);
    let state = JonesVector::linear_horizontal();
    let hero = HeroConfig::for_flux();
    let start = ray(0.0);
    let bundle = HeroRay::new(start.origin, start.direction, four_slots(), [0.25; 4]).unwrap();
    // Without a window the variance exists only while R G² < 1, which 1.8 breaks.
    for (windowed, factor) in [(false, 1.3), (true, 1.3), (true, 1.8)] {
        let gain = pumped(&scene, factor);
        let want = series(0.4, factor).0;
        let mut tracer = Tracer::new(&scene, &cfg).with_gain(&gain);
        if windowed {
            tracer = tracer.with_weight_window(&window);
        }
        let mut found: [Vec<f64>; 4] = Default::default();
        for seed in 0..20_000 {
            let a = tracer.trace_one(&start, seed).unwrap();
            let b = tracer.trace_one_polarized(&start, &state, seed).unwrap().trace;
            for r in [&a, &b] {
                assert!(r.imbalance().abs() < 1e-9 * (1.0 + r.gained), "{}", r.imbalance());
            }
            let c = tracer.trace_one_hero(&bundle, &hero, seed).unwrap();
            let d = tracer.trace_one_hero_polarized(&bundle, &state, &hero, seed).unwrap();
            for (list, value) in
                found
                    .iter_mut()
                    .zip([a.delivered, b.delivered, c.total_delivered(), d.total_delivered()])
            {
                list.push(value);
            }
        }
        for (kind, values) in found.iter().enumerate() {
            let (m, se) = mean(values);
            assert!(se > 0.0 && se < 0.05 * want);
            assert!(
                (m - want).abs() < 4.0 * se,
                "kind {kind}, window {windowed}: {m} ± {se}, want {want}"
            );
        }
    }
}

#[test]
fn a_round_trip_gain_of_one_or_more_is_an_error() {
    let scene = plate_with_eye(Some(0.5));
    let det = deterministic();
    let state = JonesVector::linear_horizontal();
    let hero = HeroConfig::for_flux();
    let start = ray(0.0);
    let bundle = HeroRay::new(start.origin, start.direction, four_slots(), [0.25; 4]).unwrap();
    for factor in [2.0, 2.5, 1e6] {
        let gain = pumped(&scene, factor);
        let tracer = Tracer::new(&scene, &det).with_gain(&gain);
        assert!(is_divergence(tracer.trace_one(&start, 1)), "{factor}");
        assert!(is_divergence(tracer.trace_one_polarized(&start, &state, 1)), "{factor}");
        assert!(is_divergence(tracer.trace_one_hero(&bundle, &hero, 1)), "{factor}");
        assert!(
            is_divergence(tracer.trace_one_hero_polarized(&bundle, &state, &hero, 1)),
            "{factor}"
        );
    }
    // Just below threshold the series is finite and the tracer finds it.
    let gain = pumped(&scene, 1.9);
    let below = Tracer::new(&scene, &det.clone().with_max_depth(2000))
        .with_gain(&gain)
        .trace_one(&start, 1)
        .unwrap();
    let want = series(0.5, 1.9).0;
    assert!((below.delivered - want).abs() < 1e-11 * want);

    // Roulette would need 2^64 rays to meet the closed path at the depth limit;
    // the probe in front of every batch meets it at once.
    let gain = pumped(&scene, 2.5);
    let cfg = TraceConfig::roulette(3);
    let tracer = Tracer::new(&scene, &cfg).with_gain(&gain);
    let (rays, bundles) = (vec![start; 5], vec![bundle; 5]);
    assert!(tracer.trace_one(&start, 1).is_ok());
    assert!(is_divergence(tracer.trace(&rays)));
    assert!(is_divergence(tracer.trace_polarized(&rays, &state)));
    assert!(is_divergence(tracer.trace_hero(&bundles, &hero)));
    assert!(is_divergence(tracer.trace_hero_polarized(&bundles, &state, &hero)));
    assert!(is_divergence(tracer.trace_hero_polarized_unpolarized(&bundles, &hero)));

    // The work limit is a different fault: nothing is known about the rest.
    let gain = pumped(&scene, 1.9);
    let mut short = deterministic();
    short.max_interactions = 10;
    let result = Tracer::new(&scene, &short).with_gain(&gain).trace_one(&start, 1);
    assert!(matches!(result, Err(Error::Gain(GainError::Unfinished(_)))));
}

/// Light caught by total reflection in a plate that is not pumped is a trapped
/// rest, not a runaway, even if it was amplified on the way there.
#[test]
fn light_trapped_in_a_passive_part_does_not_diverge() {
    let scene = plate(None);
    let gain = SceneGain::new(&scene);
    let inside = Ray::new(Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.9, 0.0, 0.3), LAMBDA_NM, 1.0).unwrap();
    let cfg = deterministic();
    let trapped = Tracer::new(&scene, &cfg)
        .with_gain(&gain)
        .trace_one(&inside, 1)
        .unwrap();
    assert!((trapped.cutoff - 1.0).abs() < 1e-12);
    // The same light in a pumped plate runs away, with the least of gains.
    let gain = pumped(&scene, 1.0 + 1e-3);
    assert!(is_divergence(
        Tracer::new(&scene, &cfg).with_gain(&gain).trace_one(&inside, 1)
    ));
}

#[test]
fn the_cutoff_headroom_keeps_a_weak_ghost_that_is_about_to_be_amplified() {
    let scene = plate_with_eye(None);
    let cfg = TraceConfig::deterministic()
        .with_energy_cutoff(0.04)
        .with_max_depth(400)
        .with_cutoff_policy(CutoffPolicy::Truncate);
    let start = ray(0.0);
    // 4 % reflect at the exit face; the way back multiplies them by 20. With
    // the input dimmed to 0.05 the ghost waits at 0.05·0.96·20·0.04 = 0.0384.
    let dim = Ray { energy: 0.05, ..start };
    let gain = pumped(&scene, 20.0);
    let cut = Tracer::new(&scene, &cfg).with_gain(&gain).trace_one(&dim, 1).unwrap();
    // The front face alone sends back 0.05·0.04, which is cut as well.
    assert!(
        (cut.cutoff - 0.05 * 0.04 * (1.0 + 0.96 * 20.0)).abs() < 1e-12,
        "{}",
        cut.cutoff
    );
    let roomy = pumped(&scene, 20.0).with_cutoff_headroom(1e9).unwrap();
    let kept = Tracer::new(&scene, &cfg).with_gain(&roomy).trace_one(&dim, 1).unwrap();
    let want = 0.05 * series(0.04, 20.0).0;
    assert!((kept.delivered - want).abs() < 1e-7 * want, "{} {want}", kept.delivered);
    assert!(pumped(&scene, 2.0).with_cutoff_headroom(0.5).is_err());
}

#[test]
fn the_hosts_absorption_acts_on_the_same_pass() {
    let k = 2e-6;
    let absorbing: Arc<dyn Material> = Arc::new(Doped(k));
    let mut scene = Scene::new();
    for (z, front, back) in [(0.0, air(), absorbing.clone()), (LENGTH, absorbing, air())] {
        let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z)).unwrap())
            .with_coating(Arc::new(IdealCoating::splitter(0.0)));
        scene.push(SceneSurface::new(surface, front, back));
    }
    let alpha = 4.0 * core::f64::consts::PI * k / (LAMBDA_NM * 1e-6);
    let cfg = deterministic();
    let body = GainBody::of_material(&scene, "doped", Frame::identity()).unwrap();
    assert_eq!(body.sides, INSIDE);
    let bodies = BTreeMap::from([("rod".to_owned(), body)]);
    let run = |medium: GainMedium| {
        let gain = SceneGain::from_scenario(&scene, &Scenario::new().with("rod", medium), &bodies).unwrap();
        Tracer::new(&scene, &cfg)
            .with_gain(&gain)
            .trace_one(&ray(0.0), 1)
            .unwrap()
    };
    let both = run(GainMedium::per_pass(3.0).unwrap());
    let want = 3.0 * (-alpha * LENGTH).exp();
    assert!((both.escaped - want).abs() < 1e-13 * want);
    // The two ledger entries are ∫g·E ds and ∫α·E ds.
    let x = 3f64.ln() - alpha * LENGTH;
    let mean = x.exp_m1() / x;
    assert!((both.gained - 3f64.ln() * mean).abs() < 1e-13);
    assert!((both.absorbed - alpha * LENGTH * mean).abs() < 1e-13);

    let without = run(GainMedium::per_pass(3.0)
        .unwrap()
        .with_host_loss(HostLoss::None)
        .unwrap());
    assert!((without.escaped - 3.0).abs() < 1e-14);
    // A plate without a scenario entry stays as it always was: the tracer knows
    // no bulk loss.
    let passive = Tracer::new(&scene, &cfg).trace_one(&ray(0.0), 1).unwrap();
    assert_eq!(passive.escaped, 1.0);
}

#[test]
fn unsupported_or_wrong_setups_are_refused() {
    let scene = plate_with_eye(None);
    let cfg = deterministic();
    let gain = pumped(&scene, 2.0);
    let tracer = Tracer::new(&scene, &cfg).with_gain(&gain);

    // Control variates: their expectation knows nothing of the gain.
    let message = tracer
        .trace_one_cv(&ray(0.0), &JonesVector::linear_horizontal(), 1)
        .unwrap_err()
        .to_string();
    assert!(message.contains("control variates"), "{message}");

    // A gain made for another scene.
    let other = plate(None);
    assert!(
        Tracer::new(&other, &cfg)
            .with_gain(&gain)
            .trace_one(&ray(0.0), 1)
            .is_err()
    );

    // A pumped body whose exit face is missing.
    let mut open = Scene::new();
    open.push(plate(None).surfaces()[0].clone());
    let medium = Arc::new(GainMedium::per_pass(2.0).unwrap());
    let gain = SceneGain::new(&open)
        .fill(
            PlacedGain::new("rod", medium.clone(), Frame::identity()),
            &[(0, Side::Back)],
        )
        .unwrap();
    for result in [
        Tracer::new(&open, &cfg).with_gain(&gain).trace_one(&ray(0.0), 1).err(),
        Tracer::new(&open, &cfg)
            .with_gain(&gain)
            .trace_one_polarized(&ray(0.0), &JonesVector::linear_horizontal(), 1)
            .err(),
    ] {
        let message = result.unwrap().to_string();
        assert!(
            message.contains("'rod'") && message.contains("do not close"),
            "{message}"
        );
    }

    // Sides that do not exist, are used twice, or an unknown element.
    let placed = PlacedGain::new("rod", medium, Frame::identity());
    assert!(SceneGain::new(&scene).fill(placed.clone(), &[]).is_err());
    assert!(
        SceneGain::new(&scene)
            .fill(placed.clone(), &[(9, Side::Front)])
            .is_err()
    );
    assert!(pumped(&scene, 2.0).fill(placed, &[(0, Side::Back)]).is_err());
    let scenario = Scenario::new().with("disk", GainMedium::per_pass(2.0).unwrap());
    assert!(SceneGain::from_scenario(&scene, &scenario, &BTreeMap::new()).is_err());
    assert!(GainBody::of_material(&scene, "sapphire", Frame::identity()).is_err());
}
