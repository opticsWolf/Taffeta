// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Rays aimed at the very edge of the stop pass it, in every tracer.

use taffeta_core::Aperture;
use taffeta_core::differential::RayDifferential;
use taffeta_core::material::MaterialLibrary;
use taffeta_core::polarization::JonesVector;
use taffeta_core::types::{Ray, Vec3};
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::{GhostAnalysis, GhostOptions, PupilPattern};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::{Field, Pupil};
use taffeta_seq::polarized::trace_polarized;
use taffeta_seq::system::{Conjugate, ResolvedSystem, SequentialSystem};
use taffeta_seq::trace::{BlockReason, trace, trace_differential};
use taffeta_seq::{BundleOptions, trace_bundle, trace_polarized_bundle};

const NM: f64 = 587.5618;
const RINGS: usize = 12;
/// Radii that are not round in binary, and some that are.
const RADII: [f64; 5] = [1.5, 2.3, 5.0, 7.3, 0.7];

/// A singlet of about 100 mm focal length, with the stop on a plane 10 mm in front
/// of it, on its front or on its back.
fn singlet(stop: usize, aperture: Aperture, conjugate: Conjugate) -> SequentialSystem {
    let mut rows = [
        Row::new(f64::INFINITY, 10.0).index(1.0),
        Row::new(61.0, 4.0).index(1.5168),
        Row::new(-320.0, 95.0),
    ];
    rows[stop] = rows[stop].clone().aperture(aperture).stop();
    let builder = rows.into_iter().fold(SystemBuilder::new(), SystemBuilder::row);
    builder
        .with_conjugate(conjugate)
        .build(&MaterialLibrary::new())
        .expect("builds")
        .with_image_plane(95.0, None)
        .expect("image")
}

/// Which rays pass, checked to be the same in every tracer.
fn passes(system: &ResolvedSystem, rays: &[Ray]) -> Vec<bool> {
    let jones = JonesVector::linear_vertical();
    let scalar: Vec<_> = rays.iter().map(|r| trace(system, r).expect("traces").blocked).collect();
    for (ray, &blocked) in rays.iter().zip(&scalar) {
        let polarized = trace_polarized(system, ray, &jones).expect("traces");
        assert_eq!(polarized.trace.blocked, blocked, "polarized");
        let differential = RayDifferential::collimated(Vec3::x() * 1e-3, Vec3::y() * 1e-3, &ray.direction);
        let differential = trace_differential(system, ray, differential).expect("traces");
        assert_eq!(differential.trace.blocked, blocked, "differential");
    }
    for force_scalar in [false, true] {
        let options = BundleOptions {
            force_scalar,
            reference: None,
        };
        let mut bundle = Vec::new();
        trace_bundle(system, rays, options, &mut bundle).expect("traces");
        assert_eq!(bundle.len(), rays.len());
        for (ray, &blocked) in bundle.iter().zip(&scalar) {
            assert_eq!(ray.summary.blocked, blocked, "packet, scalar {force_scalar}");
        }
    }
    scalar.iter().map(Option::is_none).collect()
}

/// The launcher's rays through `pupils`.
fn launch(launcher: &Launcher<'_>, field: Field, pupils: &[Pupil]) -> Vec<Ray> {
    let launches = launcher.for_field(field).expect("the field fits");
    pupils.iter().map(|&p| launches.launch(p).expect("launches")).collect()
}

#[test]
fn a_ray_aimed_at_the_edge_passes_in_every_tracer() {
    let pupils = PupilPattern::hexapolar(RINGS).points();
    let finite = Conjugate::Finite { distance_mm: 300.0 };
    for (stop, mode, conjugate) in [
        (0, AimingMode::Paraxial, Conjugate::Infinite),
        (0, AimingMode::Paraxial, finite),
        (0, AimingMode::RealIterative, Conjugate::Infinite),
        (1, AimingMode::RealIterative, Conjugate::Infinite),
        (2, AimingMode::RealIterative, Conjugate::Infinite),
        (2, AimingMode::RealIterative, finite),
    ] {
        for radius in RADII {
            let system = singlet(stop, Aperture::circular(radius), conjugate)
                .resolve()
                .expect("resolves");
            let launcher = Launcher::new(&system, NM).expect("launcher").with_mode(mode);
            for angle in [0.0, 5.0, 14.0] {
                let field = match conjugate {
                    Conjugate::Infinite => Field::angle(0.3 * angle, angle),
                    Conjugate::Finite { .. } => Field::height(0.5 * angle, 3.0 * angle),
                };
                let rays = launch(&launcher, field, &pupils);
                let lost = passes(&system, &rays).iter().filter(|&&passed| !passed).count();
                assert_eq!(
                    lost, 0,
                    "stop {stop}, {mode:?}, {conjugate:?}, radius {radius}, {angle}°"
                );
                // Still within the tolerance of the point asked for.
                for (ray, pupil) in rays.iter().zip(&pupils) {
                    let hit = trace(&system, ray)
                        .expect("traces")
                        .record(stop)
                        .expect("the stop")
                        .local;
                    let miss = (hit.x - pupil.px * radius).hypot(hit.y - pupil.py * radius);
                    assert!(miss < 1e-9, "stop {stop}, {mode:?}: {miss:e} mm");
                }
            }
        }
    }
}

#[test]
fn polarized_packets_agree() {
    let system = singlet(2, Aperture::circular(7.3), Conjugate::Infinite)
        .resolve()
        .expect("resolves");
    let launcher = Launcher::new(&system, NM)
        .expect("launcher")
        .with_mode(AimingMode::RealIterative);
    let rays = launch(&launcher, Field::angle_y(5.0), &PupilPattern::hexapolar(RINGS).points());
    for force_scalar in [false, true] {
        let mut out = Vec::new();
        trace_polarized_bundle(&system, &rays, &JonesVector::linear_vertical(), force_scalar, &mut out)
            .expect("traces");
        assert_eq!(out.len(), rays.len());
        assert!(out.iter().all(|ray| ray.summary.blocked.is_none()));
    }
}

#[test]
fn both_edges_of_a_ring_shaped_stop_pass() {
    let system = singlet(2, Aperture::annular(2.3, 7.3), Conjugate::Infinite)
        .resolve()
        .expect("resolves");
    let launcher = Launcher::new(&system, NM)
        .expect("launcher")
        .with_mode(AimingMode::RealIterative);
    let circle = |share: f64| -> Vec<Pupil> {
        (0..90)
            .map(|i| f64::from(i).to_radians() * 4.0)
            .map(|a| Pupil::new(share * a.cos(), share * a.sin()))
            .collect()
    };
    for (share, pass) in [(1.0, true), (2.3 / 7.3, true), (0.5, true), (0.3, false), (0.0, false)] {
        let rays = launch(&launcher, Field::angle_y(3.0), &circle(share));
        assert!(
            passes(&system, &rays).iter().all(|&passed| passed == pass),
            "at {share}"
        );
    }
}

#[test]
fn a_ray_that_misses_by_more_is_still_blocked() {
    let blocked = Some(BlockReason::Aperture { surface: 2 });
    let system = singlet(2, Aperture::circular(7.3), Conjugate::Infinite)
        .resolve()
        .expect("resolves");
    let real = Launcher::new(&system, NM)
        .expect("launcher")
        .with_mode(AimingMode::RealIterative);
    // Ten tolerances outside.
    for angle in 0..90 {
        let (sin, cos) = (f64::from(angle) * 4.0).to_radians().sin_cos();
        let share = 1.0 + 1e-8 / 7.3;
        let ray = real
            .launch(Field::on_axis(), Pupil::new(share * cos, share * sin))
            .expect("launches");
        assert_eq!(trace(&system, &ray).expect("traces").blocked, blocked);
    }
    // A paraxial launch at the edge that aberration carries outside.
    let paraxial = Launcher::new(&system, NM).expect("launcher");
    let mut outside = 0;
    for pupil in PupilPattern::hexapolar(RINGS).points() {
        let ray = paraxial.launch(Field::angle_y(10.0), pupil).expect("launches");
        let result = trace(&system, &ray).expect("traces");
        let hit = result.record(2).expect("the stop").local;
        let beyond = hit.x.hypot(hit.y) - 7.3;
        assert_eq!(result.blocked, if beyond > 0.0 { blocked } else { None });
        outside += usize::from(beyond > 1e-6);
    }
    assert!(outside > 10, "{outside}");
}

#[test]
fn a_ghost_keeps_the_light_of_the_edge() {
    // The same rays through a stop that is a little too wide lose nothing.
    let power = |radius: f64, clear: f64, field: Field| {
        let options = GhostOptions {
            field: Some(field),
            pupil_radius_mm: Some(radius),
            top_k: 1,
            rings: RINGS,
            ..GhostOptions::default()
        };
        let system = singlet(0, Aperture::circular(clear), Conjugate::Infinite);
        let ghosts = GhostAnalysis::compute(&system, NM, &options).expect("traces");
        ghosts.traced[0].image.expect("light").power
    };
    for radius in RADII {
        for angle in [0.0, 5.0] {
            let field = Field::angle(0.3 * angle, angle);
            let (got, want) = (power(radius, radius, field), power(radius, 1.01 * radius, field));
            assert!(
                (got / want - 1.0).abs() < 1e-12,
                "radius {radius}, {angle}°: {got} against {want}"
            );
        }
    }
}
