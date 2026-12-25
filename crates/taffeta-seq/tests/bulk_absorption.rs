//! Media that absorb along the path, in every sequential trace.
//!
//! The reference is Beer and Lambert's law with the lengths worked out by hand.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use std::sync::Arc;

use taffeta_core::coating::IdealCoating;
use taffeta_core::differential::RayDifferential;
use taffeta_core::fresnel::Index;
use taffeta_core::interaction::{PassThrough, Reflective, Refractive};
use taffeta_core::irradiance::TubeMesh;
use taffeta_core::material::{Constant, MaterialLibrary, Vacuum};
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Conic, Material, Ray, Surface, Vec3};
use taffeta_gain::{GainMedium, HostLoss, PlacedGain, Pump, Saturation};
use taffeta_seq::analysis::{GhostAnalysis, GhostOptions, GhostPath, GhostScreen, RouteAnalysis, ghost_system};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::system::{SeqSurface, SequentialSystem};
use taffeta_seq::trace::TraceResult;
use taffeta_seq::{
    BundleOptions, GapBody, PacketProgram, Pulse, SystemGain, amplify, pumped_stores, trace, trace_bundle,
    trace_differential, trace_differential_with_gain, trace_polarized, trace_polarized_bundle,
    trace_polarized_field_bundle, trace_polarized_recording, trace_polarized_with_gain, trace_with_gain,
};

const NM: f64 = 500.0;
const N: f64 = 1.5;
const K: f64 = 1e-6;

/// A glass whose index is real and whose bulk absorbs, as a catalogue glass.
#[derive(Debug)]
struct Measured(f64);

impl Material for Measured {
    fn nk(&self, _: f64) -> Index {
        Index::new(N, 0.0)
    }
    fn bulk_extinction(&self, _: f64) -> f64 {
        self.0
    }
    fn name(&self) -> &str {
        "measured"
    }
}

fn glass() -> Arc<dyn Material> {
    Arc::new(Measured(K))
}

/// `4πk/λ` per mm.
fn alpha() -> f64 {
    4.0 * std::f64::consts::PI * K / (NM * 1e-6)
}

/// A flat face that lets everything through.
fn face(medium: Arc<dyn Material>, gap: f64) -> SeqSurface {
    let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
        .with_coating(Arc::new(IdealCoating::splitter(0.0)));
    SeqSurface::new(surface, medium, gap)
}

fn plane(medium: Arc<dyn Material>, gap: f64) -> SeqSurface {
    SeqSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(PassThrough)),
        medium,
        gap,
    )
}

fn mirror(gap: f64) -> SeqSurface {
    // A perfect mirror; its row names what is behind it, which stays dark.
    let coating = IdealCoating {
        reflectance: 1.0,
        transmittance: 0.0,
    };
    let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Reflective::default()));
    SeqSurface::new(surface.with_coating(Arc::new(coating)), Arc::new(Vacuum), gap)
}

fn stack(object: Arc<dyn Material>, rows: Vec<SeqSurface>) -> SequentialSystem {
    let mut system = SequentialSystem::new(object, taffeta_seq::system::Conjugate::Infinite);
    for row in rows {
        system.push(row);
    }
    system
}

fn in_air(rows: Vec<SeqSurface>) -> SequentialSystem {
    stack(Arc::new(Vacuum), rows)
}

fn slanted() -> Ray {
    Ray::new(Vec3::new(0.3, 0.0, -10.0), Vec3::new(0.05, 0.02, 1.0), NM, 2.0).unwrap()
}

/// Length per mm of depth inside the glass for [`slanted`].
fn slope() -> f64 {
    let z = slanted().direction.z;
    let sine2 = (1.0 - z * z) / (N * N);
    1.0 / (1.0 - sine2).sqrt()
}

fn near(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() <= 1e-12 * want.abs(), "{what}: {got} against {want}");
}

/// Equal in every bit: `{:?}` writes an `f64` so that it reads back the same.
fn same<T: std::fmt::Debug>(a: &T, b: &T) {
    assert_eq!(format!("{a:?}"), format!("{b:?}"));
}

/// Every trace of `system` lets the part `through` of the passive light pass, on
/// the passive path.
fn check(system: &SequentialSystem, through: f64) {
    let ray = slanted();
    let state = JonesVector::linear_at(0.6);
    let cold = system.resolve().unwrap();
    let dark = system.clone().with_bulk_absorption().resolve().unwrap();
    assert!(!cold.bulk_absorption() && dark.bulk_absorption());

    let passive = trace::trace(&cold, &ray).unwrap();
    assert!(passive.blocked.is_none());
    let path = |clear: &TraceResult, absorbing: &TraceResult| {
        assert_eq!(absorbing.records, clear.records);
        assert_eq!(absorbing.opl_mm.to_bits(), clear.opl_mm.to_bits());
        near(absorbing.throughput, clear.throughput * through, "throughput");
        near(absorbing.exit.energy, clear.exit.energy * through, "energy");
    };
    path(&passive, &trace::trace(&dark, &ray).unwrap());

    let differential = RayDifferential::collimated_isotropic(&ray.direction, 0.01);
    if !cold.surfaces().iter().any(|s| s.medium_after.gradient().is_some()) {
        let a = trace_differential(&cold, &ray, differential).unwrap();
        let b = trace_differential(&dark, &ray, differential).unwrap();
        path(&a.trace, &b.trace);
        same(&a.surface_footprints, &b.surface_footprints);
    }

    let a = trace_polarized_recording(&cold, &ray, &state).unwrap();
    let b = trace_polarized_recording(&dark, &ray, &state).unwrap();
    near(b.power(), a.power() * through, "power");
    near(b.power_in(), a.power_in(), "launched power");
    near(b.transmission(), a.transmission() * through, "transmission");
    near(b.scalar_power(), a.scalar_power() * through, "scalar power");
    near(b.steps.last().unwrap().power_after, b.power(), "last step");
    let last = b.fields.last().unwrap();
    near(last.iter().map(|z| z.norm_sqr()).sum(), b.power(), "last field");
    assert!((a.prt * Index::new(through.sqrt(), 0.0) - b.prt).norm() < 1e-12);
    assert!((a.field * Index::new(through.sqrt(), 0.0) - b.field).norm() < 1e-12);
    let plain = trace_polarized(&dark, &ray, &state).unwrap();
    assert_eq!(plain.field, b.field);

    let rays = [ray; 5];
    let mut bundle = Vec::new();
    for force_scalar in [false, true] {
        let options = BundleOptions {
            force_scalar,
            ..BundleOptions::default()
        };
        trace_bundle(&dark, &rays, options, &mut bundle).unwrap();
        for traced in &bundle {
            near(traced.summary.throughput, passive.throughput * through, "bundle");
        }
        let mut polarized = Vec::new();
        trace_polarized_bundle(&dark, &rays, &state, force_scalar, &mut polarized).unwrap();
        for traced in &polarized {
            near(traced.power(), a.power() * through, "polarized bundle");
            near(
                traced.summary.throughput,
                passive.throughput * through,
                "its throughput",
            );
            assert!((traced.prt() - b.prt).norm() < 1e-12);
            assert!((traced.field - b.field).norm() < 1e-12);
        }
    }
}

#[test]
fn a_slab_follows_beer_and_lambert() {
    let slab = in_air(vec![
        face(glass(), 30.0),
        face(Arc::new(Vacuum), 5.0),
        plane(Arc::new(Vacuum), 0.0),
    ]);
    check(&slab, (-alpha() * 30.0 * slope()).exp());

    // A plane inside the glass splits the run and changes nothing.
    let split = in_air(vec![
        face(glass(), 12.0),
        plane(glass(), 18.0),
        face(Arc::new(Vacuum), 5.0),
        plane(Arc::new(Vacuum), 0.0),
    ]);
    check(&split, (-alpha() * 30.0 * slope()).exp());
}

#[test]
fn the_imaginary_part_of_an_index_is_the_same_loss() {
    let constant: Arc<dyn Material> = Arc::new(Constant {
        name: "dark".into(),
        index: Index::new(N, K),
    });
    let slab = in_air(vec![face(constant, 30.0), face(Arc::new(Vacuum), 0.0)]);
    check(&slab, (-alpha() * 30.0 * slope()).exp());
}

#[test]
fn a_folded_path_pays_for_every_crossing() {
    let double = in_air(vec![
        face(glass(), 30.0),
        face(Arc::new(Vacuum), 5.0),
        mirror(-5.0),
        face(glass(), -30.0),
        face(Arc::new(Vacuum), -5.0),
        plane(Arc::new(Vacuum), 0.0),
    ]);
    check(&double, (-alpha() * 60.0 * slope()).exp());

    // A mirror on the glass keeps the light in it.
    let backed = in_air(vec![
        face(glass(), 30.0),
        mirror(-30.0),
        face(Arc::new(Vacuum), -5.0),
        plane(Arc::new(Vacuum), 0.0),
    ]);
    check(&backed, (-alpha() * 60.0 * slope()).exp());
}

#[test]
fn a_virtual_gap_takes_back_what_was_charged_too_much() {
    let virtual_gap = in_air(vec![
        face(glass(), 30.0),
        plane(glass(), -8.0),
        face(Arc::new(Vacuum), 20.0),
        plane(Arc::new(Vacuum), 0.0),
    ]);
    check(&virtual_gap, (-alpha() * 22.0 * slope()).exp());
}

#[test]
fn a_ray_that_starts_in_the_medium_pays_from_its_start() {
    // 10 mm in front of the first plane, at the slope of the launched ray.
    let immersed = stack(glass(), vec![plane(glass(), 7.0), plane(glass(), 0.0)]);
    let direction = slanted().direction.z;
    check(&immersed, (-alpha() * 17.0 / direction).exp());
}

#[test]
fn a_medium_without_loss_keeps_every_bit() {
    let clear: Arc<dyn Material> = Arc::new(Measured(0.0));
    let system = in_air(vec![face(clear, 30.0), face(Arc::new(Vacuum), 5.0)]);
    let cold = system.resolve().unwrap();
    let on = system.with_bulk_absorption().resolve().unwrap();
    let state = JonesVector::circular_right();
    same(
        &trace::trace(&cold, &slanted()).unwrap(),
        &trace::trace(&on, &slanted()).unwrap(),
    );
    same(
        &trace_polarized(&cold, &slanted(), &state).unwrap(),
        &trace_polarized(&on, &slanted(), &state).unwrap(),
    );
}

/// A lens of measured glass, a steep one, so that some rays leave the packets
/// and some are reflected totally.
#[test]
fn packets_carry_the_loss_and_hand_it_on_to_the_scalar_loop() {
    let lens = |radius: f64, medium: Arc<dyn Material>, gap: f64| {
        let shape = Arc::new(Conic::sphere(radius).unwrap());
        SeqSurface::new(Surface::new(shape, Arc::new(Refractive::default())), medium, gap)
    };
    let system = in_air(vec![
        lens(8.0, glass(), 6.0),
        lens(-9.0, Arc::new(Vacuum), 4.0),
        lens(20.0, Arc::new(Measured(3e-6)), 3.0),
        lens(-7.0, Arc::new(Vacuum), 5.0),
        plane(Arc::new(Vacuum), 0.0),
    ])
    .with_bulk_absorption()
    .resolve()
    .unwrap();
    let program = PacketProgram::compile(&system, NM).expect("absorbing glass keeps its packets");
    let rays: Vec<Ray> = (0..403)
        .map(|i| {
            let (r, phi) = (8.0 * f64::from(i) / 403.0, 2.4 * f64::from(i));
            let origin = Vec3::new(r * phi.cos(), r * phi.sin(), -5.0);
            Ray::new(origin, Vec3::new(0.05, -0.02, 1.0), NM, 1.5).unwrap()
        })
        .collect();
    let mut fast = Vec::new();
    program.trace(&rays, BundleOptions::default(), &mut fast).unwrap();
    let state = JonesVector::circular_right();
    let mut light = Vec::new();
    program.trace_polarized(&rays, &state, &mut light).unwrap();
    let mut fields = Vec::new();
    trace_polarized_field_bundle(&system, &rays, &state, false, &mut fields).unwrap();
    let (mut turned, mut stopped) = (0, 0);
    for (((ray, fast), light), field) in rays.iter().zip(&fast).zip(&light).zip(&fields) {
        let slow = trace::trace(&system, ray).unwrap();
        turned += slow.total_internal_reflections;
        stopped += usize::from(slow.blocked.is_some());
        assert_eq!(slow.blocked, fast.summary.blocked);
        assert!((slow.throughput - fast.summary.throughput).abs() < 1e-12);
        assert!((slow.exit.energy - fast.summary.exit.energy).abs() < 1e-12);
        let slow = trace_polarized(&system, ray, &state).unwrap();
        assert!((slow.power() - light.power()).abs() < 1e-12);
        assert!((slow.power_in() - light.power_in()).abs() < 1e-12);
        assert!((slow.field - light.field).norm() < 1e-12);
        assert!((slow.prt - light.prt()).norm() < 1e-12);
        assert!((slow.field - field.field).norm() < 1e-12);
        assert!((slow.trace.throughput - field.summary.throughput).abs() < 1e-12);
    }
    assert!(turned > 0 && stopped > 0, "{turned} turned, {stopped} stopped");
}

fn rod(system: &SequentialSystem, medium: GainMedium, gaps: &[usize]) -> SystemGain {
    let resolved = system.resolve().unwrap();
    let body = GapBody::at_entrance(&resolved, gaps).unwrap();
    SystemGain::new(&resolved)
        .fill(PlacedGain::new("rod", Arc::new(medium), body.frame), gaps)
        .unwrap()
}

/// A pumped rod with a passive window of the same glass behind it.
fn rod_and_window() -> SequentialSystem {
    in_air(vec![
        face(glass(), 30.0),
        face(Arc::new(Vacuum), 5.0),
        face(glass(), 10.0),
        face(Arc::new(Vacuum), 5.0),
        plane(Arc::new(Vacuum), 0.0),
    ])
}

#[test]
fn a_pumped_rod_and_a_passive_window_each_lose_once_and_the_ledger_closes() {
    let system = rod_and_window().with_bulk_absorption();
    let resolved = system.resolve().unwrap();
    let ray = slanted();
    let state = JonesVector::linear_at(0.6);
    for (host, inside) in [(HostLoss::Material, 30.0), (HostLoss::None, 0.0)] {
        let medium = GainMedium::per_pass(3.0).unwrap().with_host_loss(host).unwrap();
        let gain = rod(&system, medium, &[0]);
        let want = 3.0 * (-alpha() * (inside + 10.0) * slope()).exp();
        let hot = trace_with_gain(&resolved, &ray, &gain).unwrap();
        near(hot.trace.throughput, want, "throughput");
        let left = ray.energy + hot.gained - hot.absorbed - hot.trace.exit.energy;
        assert!(left.abs() < 1e-12, "{left}");

        let polarized = trace_polarized_with_gain(&resolved, &ray, &state, &gain).unwrap();
        near(polarized.trace.power(), want, "power");
        let left = 1.0 + polarized.gained - polarized.absorbed - polarized.trace.power();
        assert!(left.abs() < 1e-12, "{left}");

        let differential = RayDifferential::collimated_isotropic(&ray.direction, 0.01);
        let wide = trace_differential_with_gain(&resolved, &ray, differential, &gain).unwrap();
        near(wide.trace.trace.throughput, want, "differential");
        near(wide.absorbed, hot.absorbed, "absorbed");
    }
}

#[test]
fn a_pulse_loses_light_in_the_media_between_its_elements() {
    let run = |system: SequentialSystem| {
        let medium = GainMedium::small_signal(0.05, Pump::flat())
            .unwrap()
            .with_host_loss(HostLoss::None)
            .unwrap()
            .with_saturation(Saturation {
                fluence_j_per_mm2: Some(0.02),
                corner_mm: Vec3::new(-2.0, -2.0, 0.0),
                cell_mm: Vec3::new(1.0, 1.0, 6.0),
                counts: [4, 4, 5],
            })
            .unwrap();
        let gain = rod(&system, medium, &[0]);
        let resolved = system.resolve().unwrap();
        let rays = (0..9)
            .map(|v| {
                Ray::new(
                    Vec3::new(f64::from(v % 3) - 1.0, f64::from(v / 3) - 1.0, -3.0),
                    Vec3::z(),
                    NM,
                    1.0,
                )
            })
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        let pulse = Pulse::new(rays, &TubeMesh::rectangular(3, 3), |_| 1e-3).unwrap();
        let mut stores = pumped_stores(&resolved, &gain, NM).unwrap();
        amplify(&resolved, &pulse, &gain, &mut stores).unwrap()
    };
    let clear = run(rod_and_window());
    let dark = run(rod_and_window().with_bulk_absorption());
    near(dark.extracted, clear.extracted, "extracted");
    near(dark.output, clear.output * (-alpha() * 10.0).exp(), "output");
    let left = dark.input + dark.extracted - dark.output - dark.absorbed - dark.surfaces - dark.clipped;
    assert!(left.abs() < 1e-15, "{left}");
}

/// Three lenses of absorbing glass.
fn triplet() -> SequentialSystem {
    let mut system = SystemBuilder::new()
        .row(Row::new(30.0189, 4.0).index(1.62041))
        .row(Row::new(-63.0945, 4.21698))
        .row(Row::new(-18.2466, 4.0).index(1.62004))
        .row(Row::new(31.338, 2.17393).semi_diameter(4.0).stop())
        .row(Row::new(623.507, 4.0).index(1.62041))
        .row(Row::new(-16.4225, 43.5928))
        .build(&MaterialLibrary::new())
        .unwrap()
        .with_image_plane(43.5928, None)
        .unwrap();
    for surface in &mut system.surfaces {
        let n = surface.medium_after.n(NM);
        if n > 1.1 {
            surface.medium_after = Arc::new(Constant {
                name: "dark".into(),
                index: Index::new(n, 2e-6),
            });
        }
    }
    system
}

/// The way through each lens as a pumped element that only absorbs is a second,
/// independent bookkeeping of the same loss.
#[test]
fn ghosts_lose_light_on_every_crossing() {
    let system = triplet();
    let resolved = system.resolve().unwrap();
    let mut gain = SystemGain::new(&resolved);
    for gap in [0, 2, 4] {
        let body = GapBody::at_entrance(&resolved, &[gap]).unwrap();
        let idle = Arc::new(GainMedium::per_pass(1.0).unwrap());
        gain = gain
            .fill(PlacedGain::new(format!("lens {gap}"), idle, body.frame), &[gap])
            .unwrap();
    }
    let dark = system.clone().with_bulk_absorption();
    for polarization in [None, Some(JonesVector::linear_at(0.4))] {
        let options = GhostOptions {
            polarization,
            top_k: usize::MAX,
            fourth_order_top_k: 5,
            rings: 4,
            grid: 16,
            ..GhostOptions::default()
        };
        let clear = GhostAnalysis::compute(&system, NM, &options).unwrap();
        let want = GhostAnalysis::compute_with_gain(&system, NM, &options, &gain).unwrap();
        let got = GhostAnalysis::compute(&dark, NM, &options).unwrap();
        assert_ne!(clear.traced, got.traced);
        assert_eq!(want.traced.len(), got.traced.len());
        for ghost in &want.traced {
            let other = got
                .traced
                .iter()
                .find(|g| g.path == ghost.path && g.again == ghost.again)
                .unwrap();
            assert_eq!(ghost.image.is_some(), other.image.is_some());
            if let (Some(a), Some(b)) = (&ghost.image, &other.image) {
                near(b.power, a.power, "image");
            }
            assert_eq!(ghost.stations.len(), other.stations.len());
        }
        for (a, b) in want.screen.ghosts.iter().zip(&got.screen.ghosts) {
            assert_eq!(a.path, b.path);
            near(b.gain, a.gain, "screened loss");
            assert!(b.gain < 1.0);
        }

        let routes = GhostOptions {
            fourth_order_top_k: 0,
            ..options
        };
        let want = RouteAnalysis::compute_with_gain(&system, NM, &routes, &gain).unwrap();
        let got = RouteAnalysis::compute(&dark, NM, &routes).unwrap();
        assert_eq!(want.screened.len(), got.screened.len());
        for ghost in &want.screened {
            let other = got.screened.iter().find(|g| g.route == ghost.route).unwrap();
            near(other.power.unwrap(), ghost.power.unwrap(), "route");
        }
    }
    let screen = GhostScreen::new(&dark, NM).unwrap();
    assert!(screen.ghosts.iter().all(|ghost| ghost.gain < 1.0));

    // The ghost written out as a system of its own absorbs as well.
    let path = GhostPath { first: 1, second: 0 };
    assert!(ghost_system(&dark, path).unwrap().bulk_absorption);
    assert!(!ghost_system(&system, path).unwrap().bulk_absorption);
}

/// The Cooke triplet's shapes in measured glass, through packets and one ray at
/// a time, with the absorption off and on.
#[ignore = "release timing on a quiet machine"]
#[test]
fn absorption_release_cost() {
    let mut system = triplet();
    for surface in &mut system.surfaces {
        if surface.medium_after.n(NM) > 1.1 {
            surface.medium_after = glass();
        }
    }
    let systems = [system.clone(), system.with_bulk_absorption()].map(|s| s.resolve().unwrap());
    let rays: Vec<Ray> = (0..721)
        .map(|i| {
            let (r, phi) = (3.0 * (f64::from(i) / 721.0).sqrt(), 2.4 * f64::from(i));
            Ray::new(Vec3::new(r * phi.cos(), r * phi.sin(), -5.0), Vec3::z(), NM, 1.0).unwrap()
        })
        .collect();
    let state = JonesVector::linear_45();
    let (mut plain, mut light) = (Vec::new(), Vec::new());
    let mut best = [f64::INFINITY; 8];
    for round in 0..64 {
        let case = (round + round / 8) % 8;
        let (system, force_scalar, polarized) = (&systems[case & 1], case & 2 != 0, case & 4 != 0);
        let start = std::time::Instant::now();
        for _ in 0..100 {
            if polarized {
                trace_polarized_bundle(system, &rays, &state, force_scalar, &mut light).unwrap();
                std::hint::black_box(&light);
            } else {
                let options = BundleOptions {
                    force_scalar,
                    ..BundleOptions::default()
                };
                trace_bundle(system, &rays, options, &mut plain).unwrap();
                std::hint::black_box(&plain);
            }
        }
        best[case] = best[case].min(start.elapsed().as_secs_f64() / 72_100.0 * 1e9);
    }
    for (name, i) in [
        ("packet", 0),
        ("one ray at a time", 2),
        ("polarized packet", 4),
        ("polarized, one ray at a time", 6),
    ] {
        println!(
            "{name}: {:.1} ns per ray clear, {:.1} ns absorbing, {:.3}x",
            best[i],
            best[i + 1],
            best[i + 1] / best[i]
        );
    }
}

#[test]
fn a_perturbed_system_still_absorbs() {
    let system = rod_and_window().with_bulk_absorption();
    let moved = system.perturbed(&[]);
    assert!(moved.bulk_absorption);
}
