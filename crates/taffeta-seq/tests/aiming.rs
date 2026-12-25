// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Ray aiming: the real stop is the target, not the paraxial entrance pupil.
//!
//! OpticsLab launched from the estimated entrance pupil, so its "aimed" rays hit
//! the stop wherever pupil aberration put them. Here the Newton iteration solves
//! for the launch that makes the *real* ray cross the stop at the requested
//! point, which is what a pupil coordinate means.

mod common;

use taffeta_seq::Conjugate;
use taffeta_seq::aiming::{AimPath, AimingMode, Launcher};
use taffeta_seq::builder::{Row, SystemBuilder};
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
fn stop_hit(system: &taffeta_seq::ResolvedSystem, ray: &taffeta_core::types::Ray, stop: usize) -> Option<(f64, f64)> {
    let result = taffeta_seq::trace::trace(system, ray).ok()?;
    result.record(stop).map(|r| (r.local.x, r.local.y))
}

#[test]
fn the_aimed_chief_ray_hits_the_stop_centre() {
    let resolved = cooke();
    for field in [
        Field::on_axis(),
        Field::angle_y(5.0),
        Field::angle_y(10.0),
        Field::angle(3.0, 8.0),
    ] {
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
        assert!(
            hit.0.abs() < 1e-9,
            "the chief ray must hit the stop centre, got {}",
            hit.0
        );
        assert!(
            hit.1.abs() < 1e-9,
            "the chief ray must hit the stop centre, got {}",
            hit.1
        );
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
    let system = presets::plano_convex(&catalogue, 51.68, 12.5, 4.0, "N-BK7", 95.0).expect("the singlet builds");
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

/// US 10,203,487 B2 Example 1, transcribed from Optiland's
/// `tests/test_ray_aiming_finite_wide_angle.py`: a stereographic fisheye
/// projection lens, `f = 1.726 mm`, `F/2.0`, half field 80°, with the object
/// (a screen) 300 mm in front of the first surface.
///
/// The glasses are constant indices at the patent's `n_d`: this test is about
/// where the rays go, and a dispersion model changes nothing about that. Aperture
/// stops are left off every row but the stop itself, again as in the reference,
/// so no clear aperture clips the bundle the aimer is chasing.
///
/// The patent gives field *angles*; ours are object heights, so a field of θ is
/// the screen point `300·tan θ` off the axis. Both name the same object point.
fn fisheye_projection_lens() -> taffeta_seq::SequentialSystem {
    // Radius, thickness to the next surface, index after this one.
    let rows: [(f64, f64, Option<f64>); 20] = [
        (18.365, 1.000, Some(1.81600)),
        (7.127, 2.687, None),
        (12.942, 0.900, Some(1.81600)),
        (6.256, 1.951, None),
        (20.963, 0.800, Some(1.80610)),
        (5.569, 2.103, None),
        (-25.048, 0.900, Some(1.83481)),
        (7.323, 3.500, Some(1.82115)),
        (-7.101, 3.056, None),
        (33.957, 1.544, Some(1.56883)),
        (-6.554, 0.000, None),
        (0.0, 0.812, None),
        (-4.737, 0.700, Some(1.84666)),
        (6.000, 2.147, Some(1.61800)),
        (-5.448, 0.100, None),
        (12.972, 2.800, Some(1.59201)),
        (-4.762, 1.000, None),
        (0.0, 1.800, Some(1.51633)),
        (0.0, 3.000, None),
        (0.0, 0.0, None),
    ];
    // Table 2: conic constant and the (r⁴, r⁶) terms of the even aspheres.
    let aspheres = [
        (8usize, -1.0434, 1.6161e-04, -1.0469e-05),
        (15, -0.9870, -1.9356e-03, 0.0),
        (16, 0.0, 4.4369e-04, 9.9655e-07),
    ];
    let mut builder = SystemBuilder::new().with_conjugate(Conjugate::Finite { distance_mm: 300.0 });
    for (index, (radius, thickness, index_after)) in rows.into_iter().enumerate() {
        let mut row = Row::new(radius, thickness);
        if let Some(index) = index_after {
            row = row.index(index);
        }
        if let Some((_, conic, a4, a6)) = aspheres.iter().find(|(at, _, _, _)| *at == index) {
            row = row.conic(*conic).even_asphere(vec![0.0, *a4, *a6]);
        }
        if index == FISHEYE_STOP {
            row = row.semi_diameter(0.5);
        }
        builder = builder.row(row);
    }
    builder
        .with_stop(FISHEYE_STOP)
        .build(&common::catalogue())
        .expect("the fisheye builds")
}

/// The stop row of [`fisheye_projection_lens`] (surface 12 of the patent, whose
/// surface 0 is the object plane).
const FISHEYE_STOP: usize = 11;

/// The object height of an 80°-half-field fisheye launch: the screen point
/// `300·tan θ`, with the object 300 mm in front.
fn fisheye_field(degrees: f64) -> Field {
    Field::height(0.0, 300.0 * degrees.to_radians().tan())
}

#[test]
fn the_fisheye_aims_at_80_degrees_only_with_the_fallback() {
    let resolved = fisheye_projection_lens().resolve().expect("the fisheye resolves");
    let launcher = Launcher::new(&resolved, common::D_LINE)
        .expect("the launcher builds")
        .with_mode(AimingMode::RealIterative);

    // The ordinary fields: the damped Gauss-Newton from the paraxial start, no
    // fallback, and the iteration counts this crate has always recorded.
    for (degrees, iterations) in [(0.0_f64, 1usize), (20.0, 4), (40.0, 5), (60.0, 9)] {
        let outcome = launcher
            .aim(fisheye_field(degrees), Pupil::on_axis())
            .expect("the aim runs");
        assert_eq!(outcome.path, AimPath::Newton, "{degrees}° must not need a fallback");
        assert!(outcome.converged, "{degrees}° must converge");
        assert_eq!(outcome.iterations, iterations, "{degrees}° iteration count");
    }

    // From about 60° the paraxial start is metres off — the launch misses the
    // front element altogether — and the Gauss-Newton alone gives up.
    for degrees in [70.0_f64, 80.0] {
        let direct = launcher
            .clone()
            .with_multi_start(false)
            .aim(fisheye_field(degrees), Pupil::on_axis())
            .expect("the aim runs");
        println!(
            "{degrees}° without the fallback: converged {}, {} iterations, residual {:?}",
            direct.converged, direct.iterations, direct.residual_mm
        );
        assert!(
            !direct.converged,
            "{degrees}° is supposed to defeat the plain Gauss-Newton"
        );
        assert_eq!(
            direct.residual_mm, None,
            "the seed misses the stop entirely at {degrees}°"
        );

        let aimed = launcher
            .aim(fisheye_field(degrees), Pupil::on_axis())
            .expect("the aim runs");
        println!(
            "{degrees}° with the fallback: converged {}, {:?}, {} iterations, residual {:?}",
            aimed.converged, aimed.path, aimed.iterations, aimed.residual_mm
        );
        assert!(aimed.converged, "{degrees}° must converge with the fallback");
        assert!(aimed.used_fallback(), "{degrees}° has to report the fallback path");
        let residual = aimed.residual_mm.expect("a converged aim has a residual");
        assert!(
            residual <= 1e-9,
            "{degrees}° residual {residual:e} mm is above the tolerance"
        );

        // And the ray really does cross the stop where it was asked to: the
        // residual is measured at the stop, so this is the same statement made
        // through the public trace.
        let hit = stop_hit(&resolved, &aimed.ray, FISHEYE_STOP).expect("the ray reaches the stop");
        let miss = hit.0.hypot(hit.1);
        assert!(miss <= 1e-9, "{degrees}° lands {miss:e} mm from the stop centre");
        common::assert_close(miss, residual, 1e-12, "the stop hit matches the residual");
    }
}

/// A paraboloid mirror hollow towards the light, itself the stop.
fn primary_mirror(focal_length_mm: f64, semi_diameter_mm: f64) -> taffeta_seq::ResolvedSystem {
    SystemBuilder::new()
        .row(
            Row::new(-2.0 * focal_length_mm, 0.0)
                .conic(-1.0)
                .mirror()
                .semi_diameter(semi_diameter_mm),
        )
        .with_stop(0)
        .build(&common::catalogue())
        .expect("the mirror builds")
        .resolve()
        .expect("the mirror resolves")
}

#[test]
fn rays_start_in_front_of_the_rim_of_a_concave_front_surface() {
    // The rim of a 200 mm f/5 paraboloid is 100²/(4·1000) = 2.5 mm in front of its vertex, farther
    // than the 1 mm at which rays start by default.
    let resolved = primary_mirror(1000.0, 100.0);
    let rim_z = -2.5;
    for mode in [AimingMode::Paraxial, AimingMode::RealIterative] {
        let launcher = Launcher::new(&resolved, common::D_LINE)
            .expect("the launcher builds")
            .with_mode(mode);
        for field in [Field::on_axis(), Field::angle_y(0.25)] {
            for pupil in [(0.99, 0.0), (-0.99, 0.0), (0.0, 0.99), (0.0, -0.99), (0.7, 0.7)] {
                let pupil = Pupil::new(pupil.0, pupil.1);
                let ray = launcher.launch(field, pupil).expect("the launch runs");
                assert!(
                    ray.origin.z < rim_z,
                    "{mode:?} {field:?} {pupil:?} starts at z = {}, behind the rim",
                    ray.origin.z
                );
                let hit = stop_hit(&resolved, &ray, 0).expect("the ray hits the mirror");
                let miss = (hit.0 - 100.0 * pupil.px).hypot(hit.1 - 100.0 * pupil.py);
                // A paraxial launch aims at the plane of the vertex, up to 2.5 mm · tan 0.25° away.
                assert!(miss < 0.02, "{mode:?} {field:?} {pupil:?} misses by {miss} mm");
            }
        }
    }
}

#[test]
fn a_shallow_concave_front_surface_keeps_its_launch_plane() {
    // Here the rim is only 20²/(4·1000) = 0.1 mm in front of the vertex.
    let resolved = primary_mirror(1000.0, 20.0);
    let launcher = Launcher::new(&resolved, common::D_LINE).expect("the launcher builds");
    let ray = launcher
        .launch(Field::on_axis(), Pupil::new(0.99, 0.0))
        .expect("the launch runs");
    common::assert_close(ray.origin.z, -1.0, 1e-12, "the launch plane stays 1 mm in front");
}
