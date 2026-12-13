// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Object-space telecentric launching: the entrance pupil is at infinity.
//!
//! A relay whose stop sits in the back focal plane of the lens in front of it
//! has no entrance pupil to aim at — its image in object space is at infinity —
//! and a chief ray leaves the object **parallel to the axis**. A pupil
//! coordinate then cannot name a point on any plane in front of the system: it
//! names the point on the *stop* it must cross, and the object-space direction is
//! what the launch solves for.
//!
//! The prescription is two thick biconvex lenses of index 1.5 with a 2 mm
//! centre thickness, `R = ±50` and `R = ±100`, so every first-order number
//! below is exact arithmetic on `φ = 2(n−1)/R − (t/n)·((n−1)/R)²`:
//!
//! ```text
//! f₁ = 50.33557046979866 mm     f₂ = 100.3344481605351 mm
//! BFL₁ = f₁(1 − t·φ₁ₛ/n) = 49.66442953020134 mm   ← the stop, 49.6644 mm after L1
//! FFL₂ = f₂(1 − t·φ₂ₛ/n) = 99.66555183946488 mm   ← L2, 99.6656 mm after the stop
//! m = −f₂/f₁ = −1.9933110367892976               ← the chief ray's image height
//! ```
//!
//! The object sits at L1's front focal distance, so the light between the
//! lenses is collimated, L1 and L2 form an afocal pair, and the image lands on
//! L2's back focal plane. The stop is at both focal planes, which is exactly
//! what makes the system telecentric in object space (and in image space too:
//! the chief ray leaves L2 parallel to the axis).

mod common;

use taffeta_seq::aiming::{AimPath, AimingMode, Launcher};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::{Field, Pupil};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::system::{Conjugate, SequentialSystem};

/// The index of both lenses, at every wavelength: the first-order arithmetic
/// above is only worth pinning to 1e-12 if the optics is this simple.
const INDEX: f64 = 1.5;

/// The clear semi-diameter of the stop, which is also the telecentric launch's
/// pupil radius.
const STOP_RADIUS_MM: f64 = 2.0;

/// Times L1's own focal length from a surface radius.
fn focal_length(radius_mm: f64) -> f64 {
    let surface = (INDEX - 1.0) / radius_mm;
    let power = 2.0 * surface - (2.0 / INDEX) * surface * surface;
    1.0 / power
}

/// Distance from a lens's back vertex to its back focal point, in mm.
fn back_focal_distance(radius_mm: f64) -> f64 {
    let surface = (INDEX - 1.0) / radius_mm;
    focal_length(radius_mm) * (1.0 - 2.0 * surface / INDEX)
}

/// The stop's distance after L1's back vertex: L1's back focal point.
fn stop_gap_mm() -> f64 {
    back_focal_distance(50.0)
}

/// The stop's distance before L2's front vertex, and L2's back vertex to the
/// image: L2's front and back focal distances, which agree for a symmetric
/// lens.
fn relay_gap_mm() -> f64 {
    back_focal_distance(100.0)
}

/// The telecentric relay: L1, the stop at L1's back focus, L2 at the stop's own
/// focal distance, and the image plane at L2's back focus.
fn relay() -> SequentialSystem {
    SystemBuilder::new()
        // The object at L1's front focal point, which is what makes the pair
        // afocal; the telecentricity itself comes from the stop's position.
        .with_conjugate(Conjugate::Finite {
            distance_mm: stop_gap_mm(),
        })
        .row(Row::new(50.0, 2.0).index(INDEX).semi_diameter(9.0))
        .row(Row::new(-50.0, stop_gap_mm()).semi_diameter(9.0))
        .row(Row::new(0.0, relay_gap_mm()).semi_diameter(STOP_RADIUS_MM))
        .row(Row::new(100.0, 2.0).index(INDEX).semi_diameter(20.0))
        .row(Row::new(-100.0, relay_gap_mm()).semi_diameter(20.0))
        .with_stop(2)
        .build(&common::catalogue())
        .expect("the relay builds")
        .with_image_plane(relay_gap_mm(), Some(30.0))
        .expect("the image plane is added")
}

#[test]
fn the_stop_in_the_back_focal_plane_puts_the_entrance_pupil_at_infinity() {
    let system = relay();
    let resolved = system.resolve().expect("the relay resolves");
    let paraxial = ParaxialSystem::new(&resolved, common::D_LINE).expect("the paraxial model");

    // The layout the hand calculation above prescribes.
    common::assert_close(stop_gap_mm(), 49.66442953020134, 1e-12, "L1's back focal distance");
    common::assert_close(relay_gap_mm(), 99.66555183946488, 1e-12, "L2's front focal distance");

    // A stop in the back focal plane has no entrance pupil image short of
    // infinity, which is the definition of an object-space telecentric system.
    let pupil = paraxial.entrance_pupil_position().expect("the system declares a stop");
    assert!(
        pupil.is_infinite(),
        "the entrance pupil position must be infinite, got {pupil}"
    );
    assert!(
        paraxial.entrance_pupil().is_err(),
        "an entrance pupil at infinity has no size to report"
    );

    let launcher = Launcher::new(&resolved, common::D_LINE).expect("the launcher builds");
    assert!(
        launcher.is_telecentric_object_space(),
        "the launch has to see the telecentric case"
    );
    assert!(launcher.pupil_position_mm().is_some_and(f64::is_infinite));
    // With no entrance pupil to measure, the stop scales the coordinates.
    common::assert_close(
        launcher.pupil_radius().expect("the stop defines the pupil"),
        STOP_RADIUS_MM,
        1e-15,
        "the telecentric pupil radius",
    );
}

#[test]
fn a_telecentric_chief_ray_leaves_the_object_parallel_to_the_axis() {
    let resolved = relay().resolve().expect("the relay resolves");
    let launcher = Launcher::new(&resolved, common::D_LINE)
        .expect("the launcher builds")
        .with_mode(AimingMode::Paraxial);
    for height in [0.0_f64, 1.0, 2.0, 5.0, -3.0] {
        let outcome = launcher
            .aim(Field::height(0.0, height), Pupil::on_axis())
            .expect("the aim");
        assert_eq!(outcome.path, AimPath::Paraxial, "a paraxial launch does not iterate");
        let direction = outcome.ray.direction;
        println!(
            "height {height}: chief direction ({:.3e}, {:.3e}, {:.3e})",
            direction.x, direction.y, direction.z
        );
        // Parallel to the axis, which is the whole point: an object-space
        // telecentric launch has no pupil plane to lean on.
        assert!(direction.x.abs() < 1e-12, "x slope {} for height {height}", direction.x);
        assert!(direction.y.abs() < 1e-12, "y slope {} for height {height}", direction.y);
        assert!((direction.z - 1.0).abs() < 1e-15, "the ray has to run along +z");
        // It starts at the object point, on the object plane.
        assert!((outcome.ray.origin.y - height).abs() < 1e-15, "the object height");
        common::assert_close(outcome.ray.origin.z, -stop_gap_mm(), 1e-15, "the object plane");
    }
}

#[test]
fn the_telecentric_relay_images_at_minus_f2_over_f1() {
    let resolved = relay().resolve().expect("the relay resolves");
    let paraxial = ParaxialSystem::new(&resolved, common::D_LINE).expect("the paraxial model");
    let f1 = focal_length(50.0);
    let f2 = focal_length(100.0);
    let magnification = -f2 / f1;
    println!("f1 {f1} f2 {f2} magnification {magnification}");
    common::assert_close(magnification, -1.9933110367892976, 1e-12, "the relay magnification");

    let launcher = Launcher::new(&resolved, common::D_LINE).expect("the launcher builds");
    for height in [2.0_f64, 5.0, -3.0] {
        // The hand value: an afocal relay of magnification m puts the image of
        // an object at height h at m·h.
        let hand = magnification * height;
        // The paraxial model's chief ray, launched at the first vertex at the
        // object height with no slope — the ray the telecentric launch builds.
        let (model, slope) = paraxial.trace(height, 0.0).last().copied().expect("an image surface");
        common::assert_close(model, hand, 1e-12, "the paraxial image height");
        assert!(slope.abs() < 1e-12, "image space is telecentric too, slope {slope}");

        // And the real ray of that same launch, which is the number a designer
        // reads: it differs from the paraxial one by the relay's own aberration.
        let aimed = launcher
            .aim(Field::height(0.0, height), Pupil::on_axis())
            .expect("the aim");
        let traced = taffeta_seq::trace::trace(&resolved, &aimed.ray).expect("the trace runs");
        let image = traced
            .record_at_image(&resolved)
            .expect("the chief ray reaches the image");
        println!(
            "height {height}: hand {hand:.12} paraxial {model:.12} real {:.12}",
            image.local.y
        );
        assert!(traced.blocked.is_none(), "the chief ray must clear the stack");
        // A part in a thousand: what is left is the relay's own spherical
        // aberration and pupil distortion, which is a ray-trace result and not
        // a first-order one. (At 5 mm it is 0.0078 mm, 0.08 %.)
        let error = (image.local.y - hand).abs();
        assert!(
            error <= 1e-3 * hand.abs(),
            "the real chief ray is {error:.6} mm from the hand value {hand:.6}"
        );
    }
}

#[test]
fn a_telecentric_pupil_point_names_a_point_on_the_stop() {
    // With the pupil at infinity a pupil coordinate can only mean a stop point,
    // so the aimed launch has to land there exactly.
    let resolved = relay().resolve().expect("the relay resolves");
    let launcher = Launcher::new(&resolved, common::D_LINE)
        .expect("the launcher builds")
        .with_mode(AimingMode::RealIterative);
    let stop = launcher.stop_index().expect("the system declares a stop");
    for (height, pupil) in [
        (0.0_f64, Pupil::on_axis()),
        (0.0, Pupil::new(0.0, 1.0)),
        (0.0, Pupil::new(-0.7, 0.0)),
        (2.0, Pupil::new(0.0, 0.5)),
        (5.0, Pupil::new(0.4, -0.8)),
        (-3.0, Pupil::new(0.9, 0.1)),
    ] {
        let outcome = launcher.aim(Field::height(0.0, height), pupil).expect("the aim runs");
        let traced = taffeta_seq::trace::trace(&resolved, &outcome.ray).expect("the trace runs");
        let hit = traced.record(stop).expect("the ray reaches the stop");
        let target = (pupil.px * STOP_RADIUS_MM, pupil.py * STOP_RADIUS_MM);
        let residual = (hit.local.x - target.0).hypot(hit.local.y - target.1);
        println!(
            "height {height} pupil {pupil:?}: {} iterations, residual {residual:.3e} mm, \
             object-space slope {:.3e}",
            outcome.iterations,
            outcome.ray.direction.y / outcome.ray.direction.z
        );
        assert!(outcome.converged, "the aim for {pupil:?} must converge");
        assert!(residual < 1e-9, "residual {residual:e} mm is above the tolerance");
    }
}
