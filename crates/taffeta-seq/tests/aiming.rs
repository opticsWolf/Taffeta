// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Ray aiming: the real stop is the target, not the paraxial entrance pupil.
//!
//! OpticsLab launched from the estimated entrance pupil, so its "aimed" rays hit
//! the stop wherever pupil aberration put them. Here the Newton iteration solves
//! for the launch that makes the *real* ray cross the stop at the requested
//! point, which is what a pupil coordinate means.

mod common;

use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::field::{Field, Pupil};
use taffeta_seq::presets;

/// The Cooke triplet plus an image plane, so a trace reaches the end.
fn cooke() -> taffeta_seq::ResolvedSystem {
    let catalogue = common::catalogue();
    presets::cooke_triplet_50mm(&catalogue)
        .expect("the Cooke triplet builds")
        .with_image_plane(43.5928, Some(20.0))
        .expect("the image plane is added")
        .resolve()
        .expect("the prescription resolves")
}

/// Where a ray crosses the stop, in the stop's local `(x, y)`.
fn stop_hit(
    system: &taffeta_seq::ResolvedSystem,
    ray: &taffeta_core::types::Ray,
    stop: usize,
) -> Option<(f64, f64)> {
    let result = taffeta_seq::trace::trace(system, ray).ok()?;
    result.record(stop).map(|r| (r.local.x, r.local.y))
}

#[test]
fn the_aimed_chief_ray_hits_the_stop_centre() {
    let resolved = cooke();
    for field in [Field::on_axis(), Field::angle_y(5.0), Field::angle_y(10.0), Field::angle(3.0, 8.0)] {
        let launcher = Launcher::new(&resolved, common::D_LINE)
            .expect("the launcher builds")
            .with_mode(AimingMode::RealIterative);
        let stop = launcher.stop_index().expect("the system declares a stop");
        let outcome = launcher.aim(field, Pupil::on_axis()).expect("the aim runs");
        let hit = stop_hit(&resolved, &outcome.ray, stop).expect("the ray reaches the stop");
        println!(
            "chief {field:?}: residual {:.3e} mm after {} iterations, stop hit ({:.3e}, {:.3e})",
            outcome.residual_mm.unwrap_or(f64::NAN),
            outcome.iterations,
            hit.0,
            hit.1
        );
        assert!(outcome.converged, "the chief ray for {field:?} must converge");
        assert!(hit.0.abs() < 1e-9, "the chief ray must hit the stop centre, got {}", hit.0);
        assert!(hit.1.abs() < 1e-9, "the chief ray must hit the stop centre, got {}", hit.1);
    }
}

#[test]
fn an_aimed_pupil_ray_hits_its_stop_point() {
    let resolved = cooke();
    let launcher = Launcher::new(&resolved, common::D_LINE)
        .expect("the launcher builds")
        .with_mode(AimingMode::RealIterative);
    let stop = launcher.stop_index().expect("the system declares a stop");
    let radius = launcher.stop_radius().expect("the stop has a radius");
    for (pupil, field) in [
        (Pupil::new(0.0, 0.0), Field::angle_y(10.0)),
        // The declared 6 mm semi-diameters clip a beam that fills the stop (the
        // marginal ray reaches 6.04 mm at surface 2), so the usable pupil stays
        // inside the rim - see the spot test for the same effect.
        (Pupil::new(0.75, 0.0), Field::on_axis()),
        (Pupil::new(0.0, -0.75), Field::on_axis()),
        (Pupil::new(0.5, 0.4), Field::on_axis()),
        (Pupil::new(0.4, 0.0), Field::angle_y(5.0)),
        (Pupil::new(0.0, 0.7), Field::angle_y(10.0)),
        (Pupil::new(0.3, -0.3), Field::angle_y(-7.0)),
    ] {
        let outcome = launcher.aim(field, pupil).expect("the aim runs");
        let hit = stop_hit(&resolved, &outcome.ray, stop).expect("the ray reaches the stop");
        let target = (pupil.px * radius, pupil.py * radius);
        let residual = (hit.0 - target.0).hypot(hit.1 - target.1);
        println!(
            "pupil {pupil:?} field {field:?}: residual {residual:.3e} mm, {} iterations",
            outcome.iterations
        );
        assert!(outcome.converged, "the aim for {pupil:?} must converge");
        assert!(residual < 1e-9, "residual {residual:e} mm is above the tolerance");
    }
}

#[test]
fn paraxial_aiming_is_measurably_off_the_stop_in_a_wide_field() {
    // The point of real aiming: the paraxial entrance pupil is not the stop.
    let resolved = cooke();
    let launcher = Launcher::new(&resolved, common::D_LINE)
        .expect("the launcher builds")
        .with_mode(AimingMode::Paraxial);
    let stop = launcher.stop_index().expect("the system declares a stop");
    let radius = launcher.stop_radius().expect("the stop has a radius");
    let pupil = Pupil::new(0.0, 1.0);
    let field = Field::angle_y(15.0);
    let paraxial = launcher.launch(field, pupil).expect("the paraxial launch");
    let hit = stop_hit(&resolved, &paraxial, stop).expect("the ray reaches the stop");
    let target = (pupil.px * radius, pupil.py * radius);
    let paraxial_miss = (hit.0 - target.0).hypot(hit.1 - target.1);
    println!("paraxial launch misses the stop point by {paraxial_miss:.6} mm");

    let real = Launcher::new(&resolved, common::D_LINE)
        .expect("the launcher builds")
        .with_mode(AimingMode::RealIterative)
        .aim(field, pupil)
        .expect("the aim runs");
    let real_hit = stop_hit(&resolved, &real.ray, stop).expect("the ray reaches the stop");
    let real_miss = (real_hit.0 - target.0).hypot(real_hit.1 - target.1);
    println!("real aiming misses the stop point by {real_miss:.3e} mm");
    assert!(
        paraxial_miss > 1e-3,
        "the paraxial aim must be measurably off, got {paraxial_miss:e}"
    );
    assert!(real_miss < 1e-9);
    assert!(real_miss < paraxial_miss);
}

#[test]
fn aiming_a_finite_object_moves_the_direction_instead() {
    // With an object at a finite distance the launch point is the object point,
    // so the iteration solves for the direction.
    let catalogue = common::catalogue();
    let system = presets::plano_convex(&catalogue, 51.68, 12.5, 4.0, "N-BK7", 95.0)
        .expect("the singlet builds");
    let mut system = system.with_stop(0).expect("the stop is in the stack");
    system.conjugate = taffeta_seq::Conjugate::Finite { distance_mm: 300.0 };
    let resolved = system.resolve().expect("the singlet resolves");
    let launcher = Launcher::new(&resolved, common::D_LINE)
        .expect("the launcher builds")
        .with_mode(AimingMode::RealIterative);
    let radius = launcher.stop_radius().expect("the stop has a radius");
    for pupil in [Pupil::on_axis(), Pupil::new(0.0, 0.9), Pupil::new(-0.8, 0.2)] {
        let field = Field::height(1.0, 2.0);
        let outcome = launcher.aim(field, pupil).expect("the aim runs");
        let target = (pupil.px * radius, pupil.py * radius);
        let hit = stop_hit(&resolved, &outcome.ray, 0).expect("the ray reaches the stop");
        let residual = (hit.0 - target.0).hypot(hit.1 - target.1);
        println!("finite-conjugate pupil {pupil:?}: residual {residual:.3e} mm");
        assert!(residual < 1e-9, "residual {residual:e} mm");
        // The ray starts at the object point, whatever the pupil.
        common::assert_close(outcome.ray.origin.y, 2.0, 1e-12, "the object height");
    }
}
