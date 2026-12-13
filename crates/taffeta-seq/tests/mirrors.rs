// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Mirrors and coordinate breaks: the axis folds, a sphere focuses at `R/2`, and
//! a break plus its reverse is the identity.
//!
//! These are the defects the collected OpticsLab loop could not express at all:
//! it had no reflective action, so a "mirror" only changed the Fresnel numbers,
//! and it baked coordinate breaks into a resolved frame string-matched on a
//! material name.

mod common;

use std::sync::Arc;

use taffeta_core::material::{Constant, Vacuum};
use taffeta_core::types::{Ray, Vec3};
use taffeta_core::{Aperture, Conic, CoordinateBreak, Surface, interaction};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::system::{SeqSurface, SequentialSystem};
use taffeta_seq::trace;

/// A flat folding mirror at `z` mm, tilted `tilt_deg` about x, `thickness_mm`
/// to the next vertex along the reflected axis.
fn fold_mirror(z: f64, tilt_deg: f64, thickness_mm: f64) -> SeqSurface {
    let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::Reflective::default()))
        .with_aperture(Aperture::circular(20.0));
    SeqSurface::new(surface, Arc::new(Vacuum), thickness_mm).with_break(CoordinateBreak::new(
        Vec3::new(0.0, 0.0, z),
        Vec3::new(tilt_deg, 0.0, 0.0),
    ))
}

/// An inert plane, for marking a vertex.
fn dummy_plane(thickness_mm: f64) -> SeqSurface {
    SeqSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough)),
        Arc::new(Vacuum),
        thickness_mm,
    )
}

/// A spherical mirror of the given signed radius plus an image plane at `focal`.
fn spherical_mirror(radius_mm: f64, semi_diameter_mm: f64, distance_mm: f64) -> SequentialSystem {
    let mut system = SequentialSystem::vacuum();
    let mirror = Surface::new(
        Arc::new(Conic::sphere(radius_mm).expect("a sphere")),
        Arc::new(interaction::Reflective::default()),
    )
    .with_aperture(Aperture::circular(semi_diameter_mm));
    system.push(SeqSurface::new(mirror, Arc::new(Vacuum), distance_mm));
    system.push(dummy_plane(0.0));
    system
}

#[test]
fn a_45_degree_mirror_sends_the_beam_to_plus_y_and_the_image_lands_there() {
    let mut system = SequentialSystem::vacuum();
    system.push(fold_mirror(10.0, 45.0, 20.0));
    system.push(dummy_plane(0.0));
    let resolved = system.resolve().expect("the folded system resolves");

    // The image plane sits 20 mm along +y from the mirror vertex.
    let image_frame = *resolved.surfaces()[1].frame();
    let vertex = image_frame.origin();
    common::assert_close(vertex.z, 10.0, 1e-12, "image vertex z");
    common::assert_close(vertex.y, 20.0, 1e-12, "image vertex y");
    common::assert_close(image_frame.axis().y, 1.0, 1e-12, "image plane normal");

    let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), common::D_LINE, 1.0).expect("the launch ray");
    let result = trace::trace(&resolved, &ray).expect("the folded trace runs");
    assert!(result.blocked.is_none(), "{:?}", result.blocked);
    assert_eq!(result.records.len(), 2);

    // The mirror reflects into +y.
    let mirror = result.record(0).expect("the mirror hit");
    assert_eq!(mirror.kind, Some(taffeta_core::BranchKind::Reflected));
    common::assert_close(mirror.direction.x, 0.0, 1e-12, "reflected x");
    common::assert_close(mirror.direction.y, 1.0, 1e-12, "reflected y");
    common::assert_close(mirror.direction.z, 0.0, 1e-12, "reflected z");

    // ... and the image plane is where the folded axis puts it.
    let image = result.record(1).expect("the image hit");
    common::assert_close(
        (image.point - Vec3::new(0.0, 20.0, 10.0)).norm(),
        0.0,
        1e-12,
        "image point",
    );
    // The optical path is the 15 mm to the mirror plus the 20 mm after it.
    common::assert_close(result.opl_mm, 35.0, 1e-12, "optical path");
    common::assert_close(result.path_mm, 35.0, 1e-12, "geometric path");
}

#[test]
fn a_spherical_mirror_focuses_at_half_its_radius() {
    // Core's convention: a negative curvature is the concave mirror that faces
    // the incoming beam, and its paraxial power is −2nc, so the focal length is
    // |R|/2 measured from the vertex along the reflected axis.
    for radius in [-100.0_f64, -50.0] {
        let focal = radius.abs() / 2.0;
        let system = spherical_mirror(radius, 10.0, focal);
        let resolved = system.resolve().expect("the mirror resolves");
        let paraxial = ParaxialSystem::new(&resolved, common::D_LINE).expect("the paraxial model builds");
        common::assert_close(
            paraxial.efl().expect("the mirror focuses"),
            focal,
            1e-9,
            "mirror EFL = |R|/2",
        );
        common::assert_close(
            paraxial.focus_distance_from(0).expect("the mirror focuses"),
            focal,
            1e-9,
            "mirror BFL",
        );

        // Real parallel rays also land on the axis at the image plane, up to the
        // spherical aberration of a sphere at that height.
        for height in [1.0_f64, 2.0] {
            let ray = Ray::new(Vec3::new(0.0, height, -5.0), Vec3::z(), common::D_LINE, 1.0).expect("the launch ray");
            let result = trace::trace(&resolved, &ray).expect("the mirror trace runs");
            assert!(result.blocked.is_none(), "{:?}", result.blocked);
            let image = result.record(1).expect("the image hit");
            let miss = image.local.x.hypot(image.local.y);
            assert!(miss < 2e-3, "height {height} misses the focus by {miss} mm");
        }
    }
}

#[test]
fn a_mirror_at_normal_incidence_folds_the_axis_backwards() {
    let system = spherical_mirror(-100.0, 10.0, 50.0);
    let resolved = system.resolve().expect("the system resolves");
    // A 180° fold keeps the vertex and turns +z onto −z.
    let image = *resolved.surfaces()[1].frame();
    common::assert_close(image.origin().z, -50.0, 1e-12, "the image is in front");
    common::assert_close(image.axis().z, -1.0, 1e-12, "the axis turned around");
}

#[test]
fn a_paraboloid_mirror_has_no_spherical_aberration() {
    // k = −1 on a mirror of |R| = 100 gives a perfect on-axis image at 50 mm.
    let mut system = SequentialSystem::vacuum();
    let mirror = Surface::new(
        Arc::new(Conic::from_radius(-100.0, -1.0).expect("a paraboloid")),
        Arc::new(interaction::Reflective::default()),
    )
    .with_aperture(Aperture::circular(10.0));
    system.push(SeqSurface::new(mirror, Arc::new(Vacuum), 50.0));
    system.push(dummy_plane(0.0));
    let resolved = system.resolve().expect("the system resolves");
    for height in [1.0_f64, 5.0, 9.0] {
        let ray = Ray::new(Vec3::new(0.0, height, -5.0), Vec3::z(), common::D_LINE, 1.0).expect("the launch ray");
        let result = trace::trace(&resolved, &ray).expect("the trace runs");
        let image = result.record(1).expect("the image hit");
        let miss = image.local.x.hypot(image.local.y);
        assert!(miss < 1e-9, "height {height} lands {miss} mm off the focus");
    }
}

#[test]
fn a_tilt_and_its_reversed_break_cancel_at_the_same_vertex() {
    // A break and the reversed break at one vertex are the identity, so a ray
    // through the pair is the ray through the plain stack.
    let plain = SequentialSystem::vacuum()
        .with(dummy_plane(0.0))
        .with(dummy_plane(10.0));
    let tilt = CoordinateBreak::new(Vec3::new(0.7, -0.4, 0.0), Vec3::new(5.0, 3.0, 2.0));
    let broken = SequentialSystem::vacuum()
        .with(dummy_plane(0.0).with_break(tilt))
        .with(dummy_plane(10.0).with_break(tilt.reversed().expect("the reversed break")));
    let plain = plain.resolve().expect("resolves");
    let broken = broken.resolve().expect("resolves");
    // The broken stack's *first* surface is moved by its break, as intended;
    // the surface after the reversed break must be back where it was.
    assert!(
        (plain.surfaces()[0].frame().origin() - broken.surfaces()[0].frame().origin()).norm() > 0.1,
        "the break has to move its own surface"
    );
    let a = plain.surfaces()[1].frame();
    let b = broken.surfaces()[1].frame();
    common::assert_close((a.origin() - b.origin()).norm(), 0.0, 1e-12, "frame origin");
    common::assert_close(
        (a.rotation_matrix() - b.rotation_matrix()).norm(),
        0.0,
        1e-12,
        "frame rotation",
    );

    // The ray through the break's own vertex, so that it meets both surfaces at
    // the same point and the pair is a genuine single-vertex sandwich.
    let ray = Ray::new(Vec3::new(0.7, -0.4, -2.0), Vec3::z(), common::D_LINE, 1.0).expect("the launch ray");
    let first = trace::trace(&plain, &ray).expect("the plain trace");
    let second = trace::trace(&broken, &ray).expect("the broken trace");
    let hit_a = first
        .record(1)
        .unwrap_or_else(|| panic!("the plain hit is missing: {:?}", first.blocked));
    let hit_b = second
        .record(1)
        .unwrap_or_else(|| panic!("the broken hit is missing: blocked at {:?}", second.blocked));
    common::assert_close((hit_a.point - hit_b.point).norm(), 0.0, 1e-12, "hit point");
    common::assert_close((hit_a.direction - hit_b.direction).norm(), 0.0, 1e-12, "direction");
}

#[test]
fn a_decentered_element_returns_to_the_parent_frame() {
    // A pure decenter commutes with the thickness, so the return break puts the
    // following surface exactly where the unbroken stack has it.
    let decenter = Vec3::new(1.5, -0.75, 0.0);
    let plain = SequentialSystem::vacuum()
        .with(dummy_plane(12.0))
        .with(dummy_plane(0.0));
    let decentered = SequentialSystem::vacuum()
        .with(dummy_plane(12.0).with_break(CoordinateBreak::new(decenter, Vec3::zeros())))
        .with(
            dummy_plane(0.0).with_break(
                CoordinateBreak::new(decenter, Vec3::zeros())
                    .reversed()
                    .expect("the reversed break"),
            ),
        );
    let plain = plain.resolve().expect("resolves");
    let decentered = decentered.resolve().expect("resolves");
    common::assert_close(
        (plain.surfaces()[1].frame().origin() - decentered.surfaces()[1].frame().origin()).norm(),
        0.0,
        1e-12,
        "the return break restores the vertex",
    );

    // The decentered plane is the same infinite plane, so the rays are too.
    let ray = Ray::new(Vec3::new(0.4, -0.2, -2.0), Vec3::z(), common::D_LINE, 1.0).expect("the launch ray");
    let a = trace::trace(&plain, &ray).expect("the plain trace");
    let b = trace::trace(&decentered, &ray).expect("the decentered trace");
    assert_eq!(a.records.len(), 2);
    assert_eq!(b.records.len(), 2);
    common::assert_close(
        (a.record(1).expect("plain").point - b.record(1).expect("decentered").point).norm(),
        0.0,
        1e-12,
        "the ray is unchanged",
    );
}

#[test]
fn a_tilted_glass_plate_shifts_the_beam_without_turning_it() {
    // A plane-parallel plate tilted by 30° displaces the ray by
    // t·sin(θ−θ′)/cos θ′ with sin θ′ = sin θ / n, and leaves its direction alone.
    let plate = 5.0_f64;
    let n = 1.5_f64;
    let theta = 30.0_f64.to_radians();
    let theta_prime = (theta.sin() / n).asin();
    let shift = plate * (theta - theta_prime).sin() / theta_prime.cos();

    let mut system = SequentialSystem::vacuum();
    system.push(
        SeqSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::Refractive::default()))
                .with_aperture(Aperture::circular(20.0)),
            Arc::new(Constant::real("glass", n)),
            plate,
        )
        .with_break(CoordinateBreak::new(Vec3::zeros(), Vec3::new(30.0, 0.0, 0.0))),
    );
    // The back face inherits the tilted frame, so the plate stays parallel.
    system.push(SeqSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::Refractive::default()))
            .with_aperture(Aperture::circular(20.0)),
        Arc::new(Vacuum),
        0.0,
    ));
    let resolved = system.resolve().expect("the plate resolves");
    let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), common::D_LINE, 1.0).expect("the ray");
    let result = trace::trace(&resolved, &ray).expect("the plate trace runs");
    assert!(result.blocked.is_none(), "{:?}", result.blocked);

    // The exit ray keeps the launch direction and is displaced in y. A positive
    // tilt about x leans the plate's normal toward −y, so the beam follows it.
    let exit = result.exit;
    common::assert_close(
        (exit.direction - Vec3::z()).norm(),
        0.0,
        1e-12,
        "the beam is not turned",
    );
    let shift_y = exit.origin.y;
    assert!(shift_y.abs() > 1e-6, "the beam must be displaced, got {shift_y}");
    common::assert_close(shift_y, -shift, 1e-9, "plate displacement");
}
