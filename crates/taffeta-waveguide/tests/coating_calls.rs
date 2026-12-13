// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! How many times a waveguide hit asks its coating (Phase H, H1).
//!
//! A coated refracting hit used to ask the coating twice: once in the
//! interaction, for the powers that make the branch weights, and once in
//! [`branch_amplitudes`](taffeta_core::polarization::branch_amplitudes), for the
//! field — per branch, so a splitting face paid it twice over. The fused door
//! answers both in one evaluation, and the polarized trace says so up front, so
//! a hit costs one.
//!
//! A total internal reflection is the other half of the story: it needs no
//! powers at all (its weight is one), so a *scalar* trace never asks a coating
//! about it, and only the polarization trace does — once.

mod support;

use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

use support::{LAMBDA_NM, air, n_glass};

use taffeta_core::coating::Coating;
use taffeta_core::fresnel::{Amplitudes, Index, Power};
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, Refractive};
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Aperture, Frame, Ray, Surface, Vec3};
use taffeta_waveguide::{EdgeWalls, Error, Plate, Scene, SceneSurface, SlabBuilder, TraceConfig, Tracer};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// A coating that counts what it was asked.
///
/// It answers through the fused door — one evaluation for the powers and, when
/// the trace says it will read them, the amplitudes — the way `FresnelCoating`,
/// `NavetteCoating` and `CoatingLut` all do.
#[derive(Debug, Default)]
struct CountingCoating {
    evaluations: AtomicUsize,
    amplitudes_asked: AtomicUsize,
}

impl CountingCoating {
    fn evaluations(&self) -> usize {
        self.evaluations.load(Ordering::Relaxed)
    }

    fn amplitudes_asked(&self) -> usize {
        self.amplitudes_asked.load(Ordering::Relaxed)
    }

    fn reset(&self) {
        self.evaluations.store(0, Ordering::Relaxed);
        self.amplitudes_asked.store(0, Ordering::Relaxed);
    }

    /// The powers and amplitudes of one hit. The reflection pair differs in
    /// phase, so a zig-zag through the plate really does carry one.
    fn answer_now(&self) -> (Power, Amplitudes) {
        self.evaluations.fetch_add(1, Ordering::Relaxed);
        let phased = |magnitude: f64, phase: f64| Index::new(magnitude, 0.0) * Index::new(0.0, phase).exp();
        (
            Power {
                rs: 0.81,
                rp: 0.64,
                ts: 0.19,
                tp: 0.36,
            },
            Amplitudes {
                rs: phased(0.9, 0.0),
                rp: phased(0.8, 0.5),
                ts: phased(0.435_889_989_4, 0.0),
                tp: phased(0.6, -0.3),
                cos_t: Index::new(1.0, 0.0),
            },
        )
    }
}

impl Coating for CountingCoating {
    fn response(&self, _cos_i: f64, _wavelength_nm: f64, _n1: Index, _n2: Index, _front: bool) -> Power {
        self.answer_now().0
    }

    fn amplitudes(&self, _cos_i: f64, _wavelength_nm: f64, _n1: Index, _n2: Index, _front: bool) -> Option<Amplitudes> {
        self.amplitudes_asked.fetch_add(1, Ordering::Relaxed);
        Some(self.answer_now().1)
    }

    fn answer(
        &self,
        _cos_i: f64,
        _wavelength_nm: f64,
        _n1: Index,
        _n2: Index,
        _front: bool,
        out: &mut Option<Amplitudes>,
    ) -> Power {
        let (power, amplitudes) = self.answer_now();
        self.amplitudes_asked.fetch_add(1, Ordering::Relaxed);
        *out = Some(amplitudes);
        power
    }
}

/// A slab whose two faces carry `coating`: every hit on them is a total internal
/// reflection, so the trace is a zig-zag of coated hits and nothing else.
fn coated_slab(coating: Arc<dyn Coating>) -> core::result::Result<Plate, Error> {
    SlabBuilder::new(n_glass(1.8), air(), 0.5)?
        .size(6.0, 12.0)?
        .walls(EdgeWalls::open())
        .coat_faces(coating)
        .build()
}

/// A plate face that splits the beam, and a detector behind it: one coated
/// refracting hit and one surface that is not an interface at all.
fn one_split_face(coating: Arc<dyn Coating>) -> core::result::Result<Scene, Error> {
    let mut scene = Scene::new();
    let face = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
        .with_coating(coating)
        .with_aperture(Aperture::circular(20.0))
        .with_frame(Frame::translation(Vec3::zeros())?);
    scene.push(SceneSurface::new(face, air(), n_glass(1.5)));
    let detector = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 3.0))?);
    let _ = scene.push(SceneSurface::new(detector, air(), air()).detector());
    Ok(scene)
}

#[test]
fn a_splitting_face_asks_the_coating_once() -> TestResult {
    // Two branches leave this hit and both read the same answer: the hit is one
    // evaluation, and the polarized trace gets the field out of it instead of
    // asking again — per branch, which is what it used to cost.
    let counting = Arc::new(CountingCoating::default());
    let scene = one_split_face(Arc::clone(&counting) as Arc<dyn Coating>)?;
    let config = TraceConfig::deterministic();
    let tracer = Tracer::new(&scene, &config);
    let theta = 30.0_f64.to_radians();
    let ray = Ray::new(
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(theta.sin(), 0.0, theta.cos()),
        LAMBDA_NM,
        1.0,
    )?;

    let scalar = tracer.trace_one(&ray, 0)?;
    assert_eq!(scalar.interactions, 2, "the split and the detector");
    assert_eq!(counting.evaluations(), 1, "scalar: one evaluation for the split");
    assert_eq!(counting.amplitudes_asked(), 0, "scalar: no field asked for");

    counting.reset();
    let polarized = tracer.trace_one_polarized(&ray, &JonesVector::linear_45(), 1)?;
    assert_eq!(polarized.trace.interactions, 2);
    assert_eq!(counting.evaluations(), 1, "polarized: still one evaluation");
    assert_eq!(counting.amplitudes_asked(), 1, "polarized: the field came with it");
    Ok(())
}

#[test]
fn a_total_internal_reflection_asks_the_coating_once_in_polarized_mode_only() -> TestResult {
    // A TIR needs no powers — its weight is one — so a scalar trace never asks
    // the coating about it at all, and the polarization trace asks once for the
    // phase it does need (twice, before the fused door).
    let counting = Arc::new(CountingCoating::default());
    let plate = coated_slab(Arc::clone(&counting) as Arc<dyn Coating>)?;
    let config = TraceConfig::deterministic();
    let tracer = Tracer::new(&plate.scene, &config);
    // 72° from the face normal in n = 1.8, well past the critical angle, from
    // near the launch end of a 12 mm plate 0.5 mm thick: a long zig-zag.
    let ray = Ray::new(
        Vec3::new(-5.5, 0.0, 0.25),
        Vec3::new(0.95, 0.0, 0.312_249_899_9),
        LAMBDA_NM,
        1.0,
    )?;

    let scalar = tracer.trace_one(&ray, 0)?;
    assert!(scalar.interactions > 3, "the zig-zag bounces: {}", scalar.interactions);
    assert_eq!(counting.evaluations(), 0, "scalar: a TIR asks nothing");

    counting.reset();
    let polarized = tracer.trace_one_polarized(&ray, &JonesVector::linear_45(), 1)?;
    assert_eq!(
        polarized.trace.interactions, scalar.interactions,
        "the two modes follow the same path here"
    );
    assert_eq!(
        counting.evaluations(),
        polarized.trace.interactions as usize,
        "polarized: one evaluation per hit"
    );
    assert_eq!(
        counting.amplitudes_asked(),
        polarized.trace.interactions as usize,
        "polarized: every hit carries a field"
    );
    Ok(())
}
