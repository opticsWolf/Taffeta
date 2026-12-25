//! Media that absorb along the path, in the non-sequential tracer.
//!
//! The reference is the plate. With interface reflectance `R` and a factor
//! `G = exp(−4πk·L/λ)` per crossing it sends out
//!
//! ```text
//! T = (1 − R)² G / (1 − R² G²)        R_total = R + (1 − R)² R G² / (1 − R² G²)
//! ```
//!
//! and keeps the rest.

#![allow(clippy::expect_used, clippy::unwrap_used)]

mod support;

use std::sync::Arc;

use support::{LAMBDA_NM, air};
use taffeta_core::coating::IdealCoating;
use taffeta_core::fresnel::Index;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, Refractive};
use taffeta_core::polarization::JonesVector;
use taffeta_core::sampling::HeroWavelengths;
use taffeta_core::{Aperture, Frame, Material, Ray, Surface, Vec3};
use taffeta_gain::{GainError, GainMedium, HostLoss, PlacedGain};
use taffeta_waveguide::{
    Error, HeroConfig, HeroRay, Scene, SceneGain, SceneSurface, Side, TraceConfig, TraceResult, Tracer,
};

const N: f64 = 1.5;
const LENGTH: f64 = 4.0;
const R: f64 = 0.4;

/// Glass with a real index and a bulk that absorbs in proportion to the
/// wavelength's distance from 400 nm.
#[derive(Debug)]
struct Measured(f64);

impl Material for Measured {
    fn nk(&self, _: f64) -> Index {
        Index::new(N, 0.0)
    }
    fn bulk_extinction(&self, wavelength_nm: f64) -> f64 {
        self.0 * (wavelength_nm - 400.0) / (LAMBDA_NM - 400.0)
    }
    fn name(&self) -> &str {
        "measured"
    }
}

/// A plate with faces of reflectance [`R`] and a detector behind it.
fn plate(k: f64) -> Scene {
    let glass: Arc<dyn Material> = Arc::new(Measured(k));
    let mut scene = Scene::new();
    for (z, front, back) in [(0.0, air(), glass.clone()), (LENGTH, glass, air())] {
        let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z)).unwrap())
            .with_coating(Arc::new(IdealCoating::splitter(R)));
        scene.push(SceneSurface::new(surface, front, back));
    }
    let eye = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, LENGTH + 10.0)).unwrap())
        .with_aperture(Aperture::rectangular(1e5, 1e5));
    scene.push(SceneSurface::new(eye, air(), air()).detector());
    scene
}

fn ray(degrees: f64) -> Ray {
    let t = degrees.to_radians();
    let direction = Vec3::new(t.sin(), 0.0, t.cos());
    Ray::new(Vec3::new(0.0, 0.0, -1.0), direction, LAMBDA_NM, 1.0).unwrap()
}

/// The part one crossing lets through.
fn crossing(material: &Measured, degrees: f64, wavelength_nm: f64) -> f64 {
    let length = LENGTH / (1.0 - (degrees.to_radians().sin() / N).powi(2)).sqrt();
    let k = material.bulk_extinction(wavelength_nm);
    (-4.0 * std::f64::consts::PI * k * 1e6 / wavelength_nm * length).exp()
}

/// `(transmitted, reflected)`.
fn series(g: f64) -> (f64, f64) {
    let t = 1.0 - R;
    let d = 1.0 - (R * g).powi(2);
    (t * t * g / d, R + t * t * R * g * g / d)
}

fn deterministic() -> TraceConfig {
    TraceConfig::deterministic()
        .with_energy_cutoff(1e-18)
        .with_max_depth(400)
}

fn near(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() < 1e-12, "{what}: {got} against {want}");
}

fn same(a: &TraceResult, b: &TraceResult) {
    assert_eq!(format!("{a:?}"), format!("{b:?}"));
}

#[test]
fn a_plate_follows_the_bounce_series_in_every_trace() {
    let state = JonesVector::linear_at(0.3);
    let cfg = deterministic().with_bulk_absorption();
    for k in [1e-6, 1e-5, 1e-3] {
        let scene = plate(k);
        let tracer = Tracer::new(&scene, &cfg);
        for degrees in [0.0, 30.0, 70.0] {
            let (transmitted, reflected) = series(crossing(&Measured(k), degrees, LAMBDA_NM));
            let start = ray(degrees);
            let wide = Tracer::new(&scene, &cfg).with_differential_cell_area(0.01);
            for result in [
                tracer.trace_one(&start, 1).unwrap(),
                wide.trace_one(&start, 1).unwrap(),
                tracer.trace_one_polarized(&start, &state, 1).unwrap().trace,
                wide.trace_one_polarized(&start, &state, 1).unwrap().trace,
            ] {
                near(result.delivered, transmitted, "transmitted");
                near(result.escaped, reflected, "reflected");
                near(result.absorbed, 1.0 - transmitted - reflected, "absorbed");
                near(result.imbalance(), 0.0, "ledger");
                assert_eq!(result.gained.to_bits(), 0.0_f64.to_bits());
            }
        }
    }
}

#[test]
fn every_hero_wavelength_has_its_own_loss() {
    let k = 2e-5;
    let scene = plate(k);
    let cfg = deterministic().with_bulk_absorption();
    let tracer = Tracer::new(&scene, &cfg);
    let wavelengths_nm = [450.0, 500.0, 550.0, 650.0];
    let wavelengths = HeroWavelengths {
        wavelengths_nm,
        inv_pdf: [1.0; 4],
        terminated: false,
    };
    let weights = [0.4, 0.3, 0.2, 0.1];
    let start = ray(35.0);
    let bundle = HeroRay::new(start.origin, start.direction, wavelengths, weights).unwrap();
    let state = JonesVector::linear_at(0.3);
    let hero = HeroConfig::for_colour();
    for result in [
        tracer.trace_one_hero(&bundle, &hero, 1).unwrap(),
        tracer.trace_one_hero_polarized(&bundle, &state, &hero, 1).unwrap(),
    ] {
        for (slot, (weight, nm)) in weights.iter().zip(wavelengths_nm).enumerate() {
            let (transmitted, reflected) = series(crossing(&Measured(k), 35.0, nm));
            near(result.delivered[slot], weight * transmitted, "transmitted");
            near(result.escaped[slot], weight * reflected, "reflected");
            near(
                result.absorbed[slot],
                weight * (1.0 - transmitted - reflected),
                "absorbed",
            );
        }
    }
}

#[test]
fn roulette_stays_unbiased() {
    let k = 2e-5;
    let scene = plate(k);
    let cfg = TraceConfig::roulette(7).with_energy_cutoff(1e-3).with_bulk_absorption();
    let tracer = Tracer::new(&scene, &cfg);
    let want = series(crossing(&Measured(k), 20.0, LAMBDA_NM)).0;
    let n = 40_000_u32;
    let (mut sum, mut squares) = (0.0, 0.0);
    for seed in 0..n {
        let result = tracer.trace_one(&ray(20.0), u64::from(seed)).unwrap();
        assert!(result.imbalance().abs() < 1e-12);
        sum += result.delivered;
        squares += result.delivered * result.delivered;
    }
    let n = f64::from(n);
    let mean = sum / n;
    let error = ((squares / n - mean * mean) / n).sqrt();
    assert!(error > 0.0 && error < 0.01 * want);
    assert!((mean - want).abs() < 4.0 * error, "{mean} ± {error} against {want}");
}

#[test]
fn off_is_the_trace_without_loss_and_a_clear_medium_changes_no_bit() {
    for mode in [TraceConfig::deterministic(), TraceConfig::roulette(5)] {
        let on = mode.clone().with_bulk_absorption();
        let (dark, clear) = (plate(1e-5), plate(0.0));
        for seed in 0..30 {
            let ray = ray(f64::from(u32::try_from(seed).unwrap()));
            let state = JonesVector::linear_at(0.7);
            let want = Tracer::new(&clear, &mode).trace_one(&ray, seed).unwrap();
            same(&want, &Tracer::new(&dark, &mode).trace_one(&ray, seed).unwrap());
            same(&want, &Tracer::new(&clear, &on).trace_one(&ray, seed).unwrap());
            let polarized = |scene, mode| Tracer::new(scene, mode).trace_one_polarized(&ray, &state, seed);
            let want = polarized(&clear, &mode).unwrap().trace;
            same(&want, &polarized(&dark, &mode).unwrap().trace);
            same(&want, &polarized(&clear, &on).unwrap().trace);
        }
    }
}

#[test]
fn a_pumped_element_loses_its_host_loss_once() {
    let k = 1e-5;
    let scene = plate(k);
    let cfg = deterministic().with_bulk_absorption();
    let loss = crossing(&Measured(k), 0.0, LAMBDA_NM);
    for (host, factor) in [(HostLoss::Material, 1.5 * loss), (HostLoss::None, 1.5)] {
        let medium = GainMedium::per_pass(1.5).unwrap().with_host_loss(host).unwrap();
        let gain = SceneGain::new(&scene)
            .fill(
                PlacedGain::new("plate", Arc::new(medium), Frame::identity()),
                &[(0, Side::Back), (1, Side::Front)],
            )
            .unwrap();
        let result = Tracer::new(&scene, &cfg)
            .with_gain(&gain)
            .trace_one(&ray(0.0), 1)
            .unwrap();
        near(result.delivered, series(factor).0, "transmitted");
        near(result.imbalance(), 0.0, "ledger");
    }
}

#[test]
fn control_variates_refuse_absorption() {
    let scene = plate(1e-5);
    let cfg = deterministic().with_bulk_absorption();
    let result = Tracer::new(&scene, &cfg).trace_cv(&[ray(0.0)], &JonesVector::linear_horizontal());
    assert!(matches!(result, Err(Error::Gain(GainError::Unsupported(_)))));
}
