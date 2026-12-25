//! The two tracers on the same pumped plate.
//!
//! The non-sequential tracer finds its own way: light that is reflected inside
//! the plate crosses it three, five, seven times before it leaves. The
//! sequential tracer gets each of these paths written out as a system of its
//! own. Every path must agree in place, energy and state of polarization.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use std::sync::Arc;

use taffeta_core::coating::{Coating, FresnelCoating};
use taffeta_core::fresnel::{Amplitudes, Index, Power};
use taffeta_core::interaction::{Absorbing, PassThrough, Reflective, Refractive};
use taffeta_core::material::{Constant, Vacuum};
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Conic, Frame, Material, Ray, Surface, Vec3};
use taffeta_gain::{Across, Along, GainMedium, PlacedGain, Pump, VoxelGrid};
use taffeta_seq::system::{SeqSurface, SequentialSystem};
use taffeta_seq::{SystemGain, trace_polarized_with_gain, trace_with_gain};
use taffeta_waveguide::{Scene, SceneGain, SceneSurface, Side, TraceConfig, Tracer};

const NM: f64 = 1064.0;
const LENGTH: f64 = 6.0;
const EYE: f64 = 9.0;

fn doped() -> Arc<dyn Material> {
    Arc::new(Constant {
        name: "doped".into(),
        index: Index::new(1.82, 3e-6),
    })
}

/// The bare face seen from inside. The written-out row is a mirror between two
/// gaps of glass, so its own media do not say that there is vacuum behind it.
#[derive(Debug)]
struct FaceToVacuum;

impl Coating for FaceToVacuum {
    fn response(&self, cos_i: f64, nm: f64, n1: Index, _: Index, front: bool) -> Power {
        // The door a bare face uses, which keeps the imaginary part of `n1`.
        FresnelCoating.answer(cos_i, nm, n1, Index::new(1.0, 0.0), front, &mut None)
    }
    fn amplitudes(&self, cos_i: f64, nm: f64, n1: Index, _: Index, front: bool) -> Option<Amplitudes> {
        FresnelCoating.amplitudes(cos_i, nm, n1, Index::new(1.0, 0.0), front)
    }
}

fn ray() -> Ray {
    Ray::new(Vec3::new(0.2, -0.1, -2.0), Vec3::new(0.5, 0.3, 1.0), NM, 1.0).unwrap()
}

/// The plate as a sequential system whose light crosses it `crossings` times.
fn written_out(crossings: usize) -> taffeta_seq::ResolvedSystem {
    let mut system = SequentialSystem::vacuum();
    let plane = || Arc::new(Conic::plane());
    let refract = |medium: Arc<dyn Material>, gap: f64| {
        SeqSurface::new(Surface::new(plane(), Arc::new(Refractive::default())), medium, gap)
    };
    system.push(refract(doped(), LENGTH));
    let mut gap = LENGTH;
    for _ in 1..crossings {
        gap = -gap;
        let mirror = Surface::new(plane(), Arc::new(Reflective::default())).with_coating(Arc::new(FaceToVacuum));
        system.push(SeqSurface::new(mirror, doped(), gap));
    }
    system.push(refract(Arc::new(Vacuum), EYE - LENGTH));
    system.push(SeqSurface::new(
        Surface::new(plane(), Arc::new(PassThrough)),
        Arc::new(Vacuum),
        0.0,
    ));
    system.resolve().unwrap()
}

fn agree(medium: GainMedium) {
    let medium = Arc::new(medium);
    let placed = || PlacedGain::new("plate", medium.clone(), Frame::identity());

    let mut scene = Scene::new();
    let at = |z: f64| Frame::translation(Vec3::new(0.0, 0.0, z)).unwrap();
    let air = || -> Arc<dyn Material> { Arc::new(Vacuum) };
    let split = || Arc::new(Refractive { branching: true });
    let plane = || Arc::new(Conic::plane());
    scene.push(SceneSurface::new(Surface::new(plane(), split()), air(), doped()));
    scene.push(SceneSurface::new(
        Surface::new(plane(), split()).with_frame(at(LENGTH)),
        doped(),
        air(),
    ));
    scene.push(
        SceneSurface::new(
            Surface::new(plane(), Arc::new(Absorbing)).with_frame(at(EYE)),
            air(),
            air(),
        )
        .detector(),
    );
    let pumped = SceneGain::new(&scene)
        .fill(placed(), &[(0, Side::Back), (1, Side::Front)])
        .unwrap();
    let config = TraceConfig::deterministic();
    let tracer = Tracer::new(&scene, &config).with_gain(&pumped);
    let state = JonesVector::from_sp(Index::new(0.6, 0.1), Index::new(-0.2, 0.7)).normalized();
    let scalar = tracer.trace_one(&ray(), 1).unwrap();
    let polarized = tracer.trace_one_polarized(&ray(), &state, 1).unwrap();

    for crossings in [1, 3, 5, 7] {
        let system = written_out(crossings);
        let gaps: Vec<usize> = (0..crossings).collect();
        let gain = SystemGain::new(&system).fill(placed(), &gaps).unwrap();
        // Two faces and the reflections in between.
        let depth = u32::try_from(crossings).unwrap() + 1;

        let one = trace_with_gain(&system, &ray(), &gain).unwrap();
        assert_eq!(one.passes.len(), crossings);
        let hit = scalar.detector_hits.iter().find(|h| h.depth == depth).unwrap();
        assert!((hit.point - one.trace.last_point().unwrap()).norm() < 1e-11);
        let (a, b) = (hit.energy, one.trace.exit.energy);
        assert!((a - b).abs() < 1e-12 * b, "{crossings} crossings: {a} {b}");

        let two = trace_polarized_with_gain(&system, &ray(), &state, &gain).unwrap();
        let hit = polarized.trace.detector_hits.iter().find(|h| h.depth == depth).unwrap();
        let (a, b) = (hit.energy, two.trace.power());
        assert!((a - b).abs() < 1e-12 * b, "{crossings} crossings: {a} {b}");
        // The state, up to the common phase: |⟨a, b⟩|² = |a|²·|b|².
        let field = hit.field.unwrap();
        let overlap: Index = field
            .iter()
            .zip(two.trace.field.iter())
            .map(|(x, y)| x.conj() * y)
            .sum();
        assert!((overlap.norm_sqr() - a * b).abs() < 1e-12 * a * b);
    }
}

#[test]
fn sequential_and_non_sequential_traces_agree_on_a_pumped_plate() {
    agree(GainMedium::per_pass(2.5).unwrap());
    // A small pump off the axis, absorbed along the plate: every crossing sees
    // another part of it.
    let bell = Pump::shape(
        Across::SuperGaussian {
            radius_mm: 3.0,
            order: 4.0,
            centre_mm: [2.0, 1.0],
        },
        Along::BeerLambert {
            absorption_per_mm: 0.1,
            direction: Vec3::z(),
            entrance_mm: Vec3::zeros(),
        },
    )
    .unwrap();
    let grid = VoxelGrid::sampled(Vec3::new(-2.0, -2.0, 0.0), Vec3::new(1.0, 1.0, 2.0), [8, 8, 3], |p| {
        bell.at(p)
    })
    .unwrap();
    agree(GainMedium::small_signal(0.15, bell).unwrap());
    agree(GainMedium::small_signal(0.15, Pump::Grid(grid)).unwrap());
}
