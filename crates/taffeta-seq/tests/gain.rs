//! Laser gain in sequential traces: which gaps count, what is booked, and what
//! is refused.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use std::collections::BTreeMap;
use std::sync::Arc;

use taffeta_core::coating::IdealCoating;
use taffeta_core::differential::RayDifferential;
use taffeta_core::fresnel::Index;
use taffeta_core::interaction::{PassThrough, Reflective, Refractive};
use taffeta_core::material::{Constant, Vacuum};
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Conic, Frame, Material, Ray, Surface, Vec3};
use taffeta_gain::{GainMedium, HostLoss, PlacedGain, Pump, Saturation, Scenario};
use taffeta_seq::pulse::pumped_stores;
use taffeta_seq::system::{ResolvedSystem, SeqSurface, SequentialSystem, SurfaceRole};
use taffeta_seq::{
    GapBody, SeqError, SystemGain, trace, trace_differential, trace_differential_with_gain, trace_polarized_recording,
    trace_polarized_with_gain, trace_with_gain,
};

const NM: f64 = 1064.0;
const K: f64 = 1e-6;
const ROD: f64 = 30.0;

fn doped() -> Arc<dyn Material> {
    Arc::new(Constant {
        name: "doped".into(),
        index: Index::new(1.82, K),
    })
}

fn face(medium: Arc<dyn Material>, gap: f64) -> SeqSurface {
    let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
        .with_coating(Arc::new(IdealCoating::splitter(0.01)));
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
    SeqSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(Reflective::default())),
        Arc::new(Vacuum),
        gap,
    )
}

fn resolved(rows: Vec<SeqSurface>) -> ResolvedSystem {
    let mut system = SequentialSystem::vacuum();
    for row in rows {
        system.push(row);
    }
    system.resolve().unwrap()
}

/// Out through the rod, a mirror 5 mm behind it, and back.
fn double_pass() -> ResolvedSystem {
    resolved(vec![
        face(doped(), ROD),
        face(Arc::new(Vacuum), 5.0),
        mirror(-5.0),
        face(doped(), -ROD),
        face(Arc::new(Vacuum), -5.0),
        plane(Arc::new(Vacuum), 0.0),
    ])
}

fn gain(system: &ResolvedSystem, medium: GainMedium, gaps: &[usize]) -> SystemGain {
    let bodies = BTreeMap::from([("rod".to_owned(), GapBody::at_entrance(system, gaps).unwrap())]);
    SystemGain::from_scenario(system, &Scenario::new().with("rod", medium), &bodies).unwrap()
}

/// Equal in every bit: `{:?}` writes an `f64` so that it reads back the same.
fn same(a: &trace::TraceResult, b: &trace::TraceResult) {
    assert_eq!(format!("{a:?}"), format!("{b:?}"));
}

fn slanted() -> Ray {
    Ray::new(Vec3::new(0.3, 0.0, -10.0), Vec3::new(0.05, 0.02, 1.0), NM, 2.0).unwrap()
}

#[test]
fn every_crossing_counts_and_the_ledger_closes() {
    let system = double_pass();
    let hot = gain(&system, GainMedium::per_pass(3.0).unwrap(), &[0, 3]);
    let passive = trace::trace(&system, &slanted()).unwrap();
    assert!(passive.blocked.is_none());
    let pumped = trace_with_gain(&system, &slanted(), &hot).unwrap();

    // The path is the passive one, bit for bit.
    assert_eq!(pumped.trace.records, passive.records);
    assert_eq!(pumped.trace.opl_mm.to_bits(), passive.opl_mm.to_bits());

    // Two crossings of length `d`, and the host's 4πk/λ along each.
    let direction = slanted().direction;
    let sine = (1.0 - direction.z * direction.z).sqrt() / 1.82;
    let length = ROD / (1.0 - sine * sine).sqrt();
    let alpha = 4.0 * core::f64::consts::PI * K / (NM * 1e-6);
    let factor = 9.0 * (-2.0 * alpha * length).exp();
    assert_eq!(pumped.passes.len(), 2);
    assert!((pumped.factor() - factor).abs() < 1e-12 * factor);
    assert!((pumped.trace.throughput - 0.99f64.powi(4) * factor).abs() < 1e-12 * factor);
    assert!((pumped.trace.exit.energy - 2.0 * pumped.trace.throughput).abs() < 1e-12 * factor);

    // The faces take 1 % each at the energy that reaches them.
    let first = &pumped.passes[0];
    let second = &pumped.passes[1];
    assert!((first.energy - 2.0 * 0.99).abs() < 1e-15);
    assert!((second.energy - first.booked.energy * 0.99 * 0.99).abs() < 1e-13);
    let faces = 0.01 * (2.0 + first.booked.energy + first.booked.energy * 0.99 + second.booked.energy);
    let left = 2.0 + pumped.gained - pumped.absorbed - faces - pumped.trace.exit.energy;
    assert!(left.abs() < 1e-12, "{left}");
}

/// A rod whose far face is a mirror. The row of a mirror may name what is behind
/// it, which the light never enters.
#[test]
fn a_mirror_on_the_rod_keeps_the_light_in_the_host() {
    let coated = |behind: Arc<dyn Material>| {
        let mirror = Surface::new(Arc::new(Conic::plane()), Arc::new(Reflective::default())).with_coating(Arc::new(
            IdealCoating {
                reflectance: 1.0,
                transmittance: 0.0,
            },
        ));
        resolved(vec![
            face(doped(), ROD),
            SeqSurface::new(mirror, behind, -ROD),
            face(Arc::new(Vacuum), -5.0),
            plane(Arc::new(Vacuum), 0.0),
        ])
    };
    let metal = || -> Arc<dyn Material> {
        Arc::new(Constant {
            name: "metal".into(),
            index: Index::new(1.3, 10.0),
        })
    };
    let ray = Ray::new(Vec3::new(0.0, 0.0, -1.0), Vec3::z(), NM, 1.0).unwrap();
    let alpha = 4.0 * core::f64::consts::PI * K / (NM * 1e-6);
    let expected = 9.0 * (-2.0 * alpha * ROD).exp();
    for behind in [doped(), metal()] {
        let system = coated(behind);
        let hot = gain(&system, GainMedium::per_pass(3.0).unwrap(), &[0, 1]);
        let traced = trace_with_gain(&system, &ray, &hot).unwrap();
        assert!((traced.factor() - expected).abs() < 1e-12 * expected);
        let state = JonesVector::linear_at(0.3);
        let traced = trace_polarized_with_gain(&system, &ray, &state, &hot).unwrap();
        assert!((traced.factor() - expected).abs() < 1e-12 * expected);

        let saturating = GainMedium::small_signal(0.01, Pump::flat())
            .unwrap()
            .with_saturation(Saturation {
                fluence_j_per_mm2: Some(0.01),
                corner_mm: Vec3::new(-1.0, -1.0, 0.0),
                cell_mm: Vec3::new(1.0, 1.0, ROD),
                counts: [2, 2, 1],
            })
            .unwrap();
        assert!(pumped_stores(&system, &gain(&system, saturating, &[0, 1]), NM).is_ok());
    }
}

#[test]
fn the_polarized_trace_scales_and_keeps_the_state() {
    let system = double_pass();
    let hot = gain(&system, GainMedium::per_pass(3.0).unwrap(), &[0, 3]);
    let state = JonesVector::from_sp(Index::new(0.6, 0.1), Index::new(-0.2, 0.7));
    let cold = trace_polarized_recording(&system, &slanted(), &state).unwrap();
    let pumped = trace_polarized_with_gain(&system, &slanted(), &state, &hot).unwrap();
    let scalar = trace_with_gain(&system, &slanted(), &hot).unwrap();
    let factor = scalar.factor();
    assert!((pumped.factor() - factor).abs() < 1e-14 * factor);
    assert!((pumped.trace.trace.exit.energy - scalar.trace.exit.energy).abs() < 1e-13 * factor);
    let close = |a: Index, b: Index| (a - b).norm() < 1e-13 * factor;
    for (a, b) in pumped.trace.field.iter().zip(cold.field.iter()) {
        assert!(close(*a, b * factor.sqrt()));
    }
    for (a, b) in pumped.trace.prt.iter().zip(cold.prt.iter()) {
        assert!(close(*a, b * factor.sqrt()));
    }
    assert!((pumped.trace.transmission() - factor * cold.transmission()).abs() < 1e-13 * factor);
    for (step, field) in pumped.trace.steps.iter().zip(&pumped.trace.fields) {
        let power: f64 = field.iter().map(|z| z.norm_sqr()).sum();
        assert!((power - step.power_after).abs() < 1e-13 * factor);
    }
    let taken: f64 = pumped.trace.steps.iter().map(|s| s.power_before - s.power_after).sum();
    let left = pumped.trace.power_in() + pumped.gained - pumped.absorbed - taken - pumped.trace.power();
    assert!(left.abs() < 1e-12, "{left}");
}

#[test]
fn nothing_pumped_is_the_passive_trace_bit_for_bit() {
    let system = double_pass();
    let empty = SystemGain::new(&system);
    let ray = slanted();
    let cold = trace::trace(&system, &ray).unwrap();
    let hot = trace_with_gain(&system, &ray, &empty).unwrap();
    same(&cold, &hot.trace);
    assert_eq!((hot.gained, hot.absorbed, hot.passes.len()), (0.0, 0.0, 0));
    let state = JonesVector::linear_at(0.4);
    let cold = trace_polarized_recording(&system, &ray, &state).unwrap();
    let hot = trace_polarized_with_gain(&system, &ray, &state, &empty).unwrap().trace;
    assert_eq!((cold.field, cold.prt, cold.steps), (hot.field, hot.prt, hot.steps));
    same(&cold.trace, &hot.trace);
}

#[test]
fn a_reference_plane_inside_the_rod_does_not_make_two_passes() {
    let whole = resolved(vec![face(doped(), ROD), face(Arc::new(Vacuum), 1.0)]);
    let cut = resolved(vec![
        face(doped(), 10.0),
        plane(doped(), 20.0).with_role(SurfaceRole::Dummy),
        face(Arc::new(Vacuum), 1.0),
    ]);
    let medium = || GainMedium::per_pass(3.0).unwrap();
    let a = trace_with_gain(&whole, &slanted(), &gain(&whole, medium(), &[0])).unwrap();
    let b = trace_with_gain(&cut, &slanted(), &gain(&cut, medium(), &[0, 1])).unwrap();
    assert_eq!((a.passes.len(), b.passes.len()), (1, 2));
    assert!((a.factor() - b.factor()).abs() < 1e-14 * a.factor());
}

#[test]
fn differentials_keep_their_footprints() {
    let system = double_pass();
    let hot = gain(&system, GainMedium::per_pass(3.0).unwrap(), &[0, 3]);
    let ray = slanted();
    let start = RayDifferential::collimated_isotropic(&ray.direction, 0.01);
    let cold = trace_differential(&system, &ray, start).unwrap();
    let pumped = trace_differential_with_gain(&system, &ray, start, &hot).unwrap();
    let scalar = trace_with_gain(&system, &ray, &hot).unwrap();
    same(&pumped.trace.trace, &scalar.trace);
    assert_eq!(pumped.trace.surface_footprints, cold.surface_footprints);
}

#[test]
fn what_cannot_be_followed_is_refused() {
    let system = double_pass();
    let medium = Arc::new(GainMedium::per_pass(2.0).unwrap());
    let placed = PlacedGain::new("rod", medium, Frame::identity());
    let empty = SystemGain::new(&system);
    assert!(empty.clone().fill(placed.clone(), &[]).is_err());
    assert!(empty.clone().fill(placed.clone(), &[17]).is_err());
    assert!(empty.clone().fill(placed.clone(), &[0, 0]).is_err());

    // Made for another system.
    let short = resolved(vec![face(doped(), ROD), face(Arc::new(Vacuum), 1.0)]);
    let hot = empty.fill(placed.clone(), &[0]).unwrap();
    assert!(matches!(
        trace_with_gain(&short, &slanted(), &hot),
        Err(SeqError::Gain(_))
    ));

    // A gap that runs against the light.
    let backwards = resolved(vec![
        plane(Arc::new(Vacuum), -4.0),
        face(doped(), ROD),
        face(Arc::new(Vacuum), 1.0),
    ]);
    let hot = SystemGain::new(&backwards).fill(placed, &[0]).unwrap();
    let message = trace_with_gain(&backwards, &slanted(), &hot).unwrap_err().to_string();
    assert!(message.contains("against the light"), "{message}");
}

/// A negative extinction coefficient is the same medium written differently.
#[test]
fn a_negative_extinction_coefficient_is_the_same_gain() {
    let g = 0.04;
    let k = -g * NM * 1e-6 / (4.0 * core::f64::consts::PI);
    let active: Arc<dyn Material> = Arc::new(Constant {
        name: "active".into(),
        index: Index::new(1.82, k),
    });
    let system = resolved(vec![face(active, ROD), face(Arc::new(Vacuum), 1.0)]);
    let through = trace_with_gain(
        &system,
        &slanted(),
        &gain(&system, GainMedium::per_pass(1.0).unwrap(), &[0]),
    )
    .unwrap();
    let length = (through.passes[0].to - through.passes[0].from).norm();
    let stated = GainMedium::per_pass((g * length).exp())
        .unwrap()
        .with_host_loss(HostLoss::None)
        .unwrap();
    let named = trace_with_gain(&system, &slanted(), &gain(&system, stated, &[0])).unwrap();
    assert!((through.factor() - named.factor()).abs() < 1e-13 * named.factor());
    assert!((through.gained - named.gained).abs() < 1e-12 * named.gained);
    assert_eq!(through.absorbed, 0.0);
}
