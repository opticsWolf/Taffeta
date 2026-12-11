// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The paraxial model against closed-form optics and against the real trace.
//!
//! Gates:
//! - a paraxial EFL and a real-ray EFL agree to 1e-6 relative on a singlet;
//! - a plano-convex N-BK7 lens matches the analytic thick-lens focal length and
//!   back focal distance;
//! - the object-space index enters the trace (an immersed surface focuses where
//!   `n'R/(n'−n)` says it does).

mod common;

use std::sync::Arc;

use taffeta_core::material::{Constant, Vacuum};
use taffeta_core::types::{Ray, Vec3};
use taffeta_core::{Aperture, Conic, interaction, Surface};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::presets;
use taffeta_seq::system::{Conjugate, SeqSurface, SequentialSystem};
use taffeta_seq::trace;

/// The real-ray EFL: a ray parallel to the axis at height `height_mm`, and the
/// launch height divided by its slope at the image surface.
///
/// The slope is measured in the image surface's own frame, so a folded or tilted
/// system measures it in the frame the ray leaves through.
fn real_efl(system: &taffeta_seq::ResolvedSystem, height_mm: f64, wavelength_nm: f64) -> f64 {
    let frame = system.surfaces()[0].frame();
    let local = Ray::new(Vec3::new(0.0, height_mm, -10.0), Vec3::z(), wavelength_nm, 1.0)
        .expect("the launch ray is valid");
    let ray = frame.to_global_ray(&local).expect("the launch ray localizes");
    let result = trace::trace(system, &ray).expect("the real trace runs");
    assert!(result.blocked.is_none(), "the marginal ray was blocked: {:?}", result.blocked);
    let record = result.image_record().expect("the ray reached the image");
    let surface = &system.surfaces()[record.index];
    let direction = surface.frame().to_local_direction(record.direction);
    -height_mm / (direction.y / direction.z)
}

#[test]
fn the_paraxial_and_real_focal_lengths_agree_on_a_singlet() {
    let catalogue = common::dispersive_catalogue();
    let system = SystemBuilder::new()
        .row(Row::new(51.68, 4.0).glass("N-BK7").semi_diameter(12.5))
        .row(Row::new(-51.68, 95.0).semi_diameter(12.5))
        .build(&catalogue)
        .expect("the singlet builds");
    let system = system.with_image_plane(95.0, Some(12.5)).expect("the image plane is added");
    let resolved = system.resolve().expect("the singlet resolves");
    let paraxial =
        ParaxialSystem::new(&resolved, common::D_LINE).expect("the paraxial model builds");
    let efl = paraxial.efl().expect("the singlet focuses");

    // A height small enough that the third-order spherical aberration is far
    // below the tolerance, but large enough that the slope keeps its digits.
    let real = real_efl(&resolved, 1e-4, common::D_LINE);
    let relative = (real - efl).abs() / efl.abs();
    println!("paraxial EFL {efl:.12} mm, real-ray EFL {real:.12} mm, relative {relative:e}");
    assert!(relative < 1e-6, "paraxial {efl} mm vs real {real} mm: relative {relative:e}");
}

#[test]
fn a_plano_convex_lens_matches_the_thick_lens_formula() {
    let catalogue = common::dispersive_catalogue();
    let n = common::index_of(&catalogue, "N-BK7", common::D_LINE);
    // f = R/(n−1) at the d line, so R follows from the wanted 100 mm.
    let radius = 100.0 * (n - 1.0);
    let thickness = 4.0;
    let system = presets::plano_convex(&catalogue, radius, 12.5, thickness, "N-BK7", 95.0)
        .expect("the plano-convex builds");
    let resolved = system.resolve().expect("it resolves");
    let paraxial =
        ParaxialSystem::new(&resolved, common::D_LINE).expect("the paraxial model builds");
    let efl = paraxial.efl().expect("it focuses");
    // 1/f = (n−1)[1/R₁ − 1/R₂ + (n−1)d/(n R₁ R₂)] with R₂ infinite.
    let analytic = radius / (n - 1.0);
    println!("plano-convex EFL traced {efl:.12} mm, analytic {analytic:.12} mm");
    common::assert_close(efl, analytic, 1e-9 * analytic, "plano-convex EFL");
    common::assert_close(efl, 100.0, 1e-6, "plano-convex EFL target");

    // The back focal distance is the one place the centre thickness shows up:
    // BFL = R/(n−1) − d/n, measured from the flat back surface.
    let bfl = paraxial.focus_distance_from(1).expect("the back surface is measurable");
    let analytic_bfl = analytic - thickness / n;
    common::assert_close(bfl, analytic_bfl, 1e-9 * analytic_bfl, "plano-convex BFL");
    common::assert_close(bfl, 97.363, 0.01, "plano-convex BFL target");
}

#[test]
fn the_object_space_index_enters_the_trace() {
    // One refracting surface from n = 1.5 into n' = 1.7 with R = 50 mm has a
    // focal length of n'R/(n'−n) = 425 mm; with n = 1.0 it would be 121.4 mm.
    let surface = Surface::new(
        Arc::new(Conic::sphere(50.0).expect("a sphere")),
        Arc::new(interaction::Refractive::default()),
    )
    .with_aperture(Aperture::circular(6.0));
    let mut system = SequentialSystem::new(
        Arc::new(Constant::real("immersion", 1.5)),
        Conjugate::Infinite,
    );
    system.push(SeqSurface::new(
        surface,
        Arc::new(Constant::real("glass", 1.7)),
        0.0,
    ));
    let resolved = system.resolve().expect("the surface resolves");
    let paraxial =
        ParaxialSystem::new(&resolved, common::D_LINE).expect("the paraxial model builds");
    common::assert_close(paraxial.object_index(), 1.5, 0.0, "object index");
    let efl = paraxial.efl().expect("it focuses");
    common::assert_close(efl, 425.0, 1e-9, "immersed surface EFL");

    // The same surface seen from air is the other number, so the check above
    // really tests the object-space index.
    let mut air = SequentialSystem::new(Arc::new(Vacuum), Conjugate::Infinite);
    air.push(SeqSurface::new(
        Surface::new(
            Arc::new(Conic::sphere(50.0).expect("a sphere")),
            Arc::new(interaction::Refractive::default()),
        ),
        Arc::new(Constant::real("glass", 1.7)),
        0.0,
    ));
    let air = ParaxialSystem::new(&air.resolve().expect("resolves"), common::D_LINE)
        .expect("the paraxial model builds");
    let air_efl = air.efl().expect("it focuses");
    common::assert_close(air_efl, 1.7 * 50.0 / 0.7, 1e-6, "surface in air");
    assert!((air_efl - efl).abs() > 100.0, "the two indices must differ");
}

#[test]
fn a_finite_conjugate_images_at_the_analytic_distance() {
    // A thin plano-convex lens used at 1:1..: object at 2f, image at 2f.
    let catalogue = common::dispersive_catalogue();
    let n = common::index_of(&catalogue, "N-BK7", common::D_LINE);
    let radius = 100.0 * (n - 1.0);
    let mut system = presets::plano_convex(&catalogue, radius, 12.5, 1e-9, "N-BK7", 200.0)
        .expect("the thin lens builds");
    system.conjugate = Conjugate::Finite { distance_mm: 2.0 * radius / (n - 1.0) };
    let resolved = system.resolve().expect("it resolves");
    let paraxial =
        ParaxialSystem::new(&resolved, common::D_LINE).expect("the paraxial model builds");
    // Object at 2f gives an image at 2f behind the lens: magnification −1.
    let magnification = paraxial.magnification().expect("a finite conjugate has one");
    common::assert_close(magnification, -1.0, 0.02, "1:1 magnification");
    let image = paraxial.bfl().expect("the image distance exists");
    common::assert_close(image, 200.0, 2.0, "image distance");
}
