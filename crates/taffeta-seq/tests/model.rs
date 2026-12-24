// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The model and the builder: rows, validation, and the block reasons.

mod common;

use std::sync::Arc;

use taffeta_core::material::{Constant, Vacuum};
use taffeta_core::types::{Ray, Vec3};
use taffeta_core::{Aperture, Conic, InteractionKind, Surface, interaction};
use taffeta_seq::builder::{MediumSpec, Row, SystemBuilder};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::presets;
use taffeta_seq::system::{Conjugate, SeqSurface, SequentialSystem, SurfaceRole};
use taffeta_seq::trace;
use taffeta_seq::{BlockReason, SeqError};

#[test]
fn a_row_builder_places_surfaces_and_resolves_glasses() {
    let catalogue = common::dispersive_catalogue();
    let system = SystemBuilder::new()
        .row(Row::new(51.68, 4.0).glass("N-BK7").semi_diameter(12.5).conic(0.0))
        .row(Row::new(-51.68, 95.0).semi_diameter(12.5))
        .row(Row::new(0.0, 0.0).semi_diameter(12.5))
        .with_stop(1)
        .build(&catalogue)
        .expect("the prescription builds");
    assert_eq!(system.len(), 3);
    assert_eq!(system.stop_index(), Some(1));
    // The vertices are at z = 0, 4 and 99.
    let frames = system.frames().expect("the frames resolve");
    let z: Vec<f64> = frames.iter().map(|f| f.origin().z).collect();
    common::assert_close(z[0], 0.0, 1e-12, "vertex 0");
    common::assert_close(z[1], 4.0, 1e-12, "vertex 1");
    common::assert_close(z[2], 99.0, 1e-12, "vertex 2");
    // The glass is the catalogue's, not a name.
    let n = system.surfaces[0].medium_after.n(common::D_LINE);
    common::assert_close(
        n,
        common::index_of(&catalogue, "N-BK7", common::D_LINE),
        0.0,
        "the glass",
    );
}

#[test]
fn a_mirror_row_folds_and_is_reflective() {
    let catalogue = common::dispersive_catalogue();
    let system = SystemBuilder::new()
        .row(
            Row::new(-100.0, 50.0)
                .mirror()
                .semi_diameter(10.0)
                .tilt_deg(Vec3::zeros()),
        )
        .row(Row::new(0.0, 0.0).semi_diameter(10.0))
        .build(&catalogue)
        .expect("the mirror builds");
    assert_eq!(system.surfaces[0].surface.interaction.kind(), InteractionKind::Reflect);
    assert!(system.surfaces[0].surface.interaction.is_reflective());
    let resolved = system.resolve().expect("resolves");
    // A normal-incidence mirror folds the axis, so the image plane is in front.
    common::assert_close(resolved.surfaces()[1].frame().origin().z, -50.0, 1e-12, "the fold");
    // The mirror kept the object medium (vacuum) after it.
    common::assert_close(
        system.surfaces[0].medium_after.n(common::D_LINE),
        1.0,
        0.0,
        "air after a mirror",
    );
}

#[test]
fn an_unknown_glass_is_reported_with_a_suggestion() {
    let catalogue = common::dispersive_catalogue();
    let error = SystemBuilder::new()
        .row(Row::new(51.68, 4.0).glass("N-BK77"))
        .build(&catalogue)
        .err();
    match error {
        Some(SeqError::UnknownGlass { name, suggestion }) => {
            assert_eq!(name, "N-BK77");
            assert_eq!(suggestion.as_deref(), Some("N-BK7"));
        }
        other => panic!("expected an unknown glass, got {other:?}"),
    }
}

#[test]
fn a_constant_index_row_needs_no_catalogue() {
    let system = SystemBuilder::new()
        .row(Row::new(50.0, 5.0).index(1.6).semi_diameter(10.0))
        .row(Row::new(-50.0, 0.0).semi_diameter(10.0))
        .build(&taffeta_core::material::MaterialLibrary::new())
        .expect("a constant index builds without a catalogue");
    let n = system.surfaces[0].medium_after.n(500.0);
    common::assert_close(n, 1.6, 0.0, "the constant index");
    // The row spec keeps what was asked for, so a prescription round-trips.
    assert_eq!(Row::new(50.0, 5.0).index(1.6).medium, MediumSpec::Index(1.6));
    assert_eq!(
        Row::new(50.0, 5.0).glass("N-BK7").medium,
        MediumSpec::Glass("N-BK7".into())
    );
}

#[test]
fn validation_rejects_a_malformed_prescription() {
    let catalogue = common::dispersive_catalogue();
    // A non-positive semi-diameter.
    let error = SystemBuilder::new()
        .row(Row::new(50.0, 4.0).semi_diameter(-1.0))
        .build(&catalogue)
        .err();
    assert!(
        matches!(error, Some(SeqError::InvalidSurface { index: 0, .. })),
        "{error:?}"
    );

    // A stop index outside the stack.
    let error = SystemBuilder::new()
        .row(Row::new(50.0, 4.0).semi_diameter(10.0))
        .with_stop(4)
        .build(&catalogue)
        .err();
    assert!(
        matches!(error, Some(SeqError::IndexOutOfRange { index: 4, count: 1 })),
        "{error:?}"
    );

    // A thickness before the last surface that is no number. A negative one
    // is legal: it is a virtual gap.
    let two_planes = |thickness_mm: f64| {
        let mut system = SequentialSystem::vacuum();
        for thickness_mm in [thickness_mm, 0.0] {
            system.push(SeqSurface::new(
                Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough)),
                Arc::new(Vacuum),
                thickness_mm,
            ));
        }
        system
    };
    for thickness_mm in [f64::NAN, f64::INFINITY] {
        let error = two_planes(thickness_mm).validate().err();
        assert!(
            matches!(error, Some(SeqError::InvalidSurface { index: 0, .. })),
            "{thickness_mm}: {error:?}"
        );
    }
    assert_eq!(two_planes(-1.0).validate(), Ok(()));

    // Two stops: a role is a single position in the stack.
    let mut system = SequentialSystem::vacuum();
    for _ in 0..2 {
        system.push(
            SeqSurface::new(
                Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough)),
                Arc::new(Vacuum),
                0.0,
            )
            .with_role(SurfaceRole::Stop),
        );
    }
    let error = system.validate().err();
    assert!(
        matches!(error, Some(SeqError::InvalidSurface { index: 1, .. })),
        "{error:?}"
    );

    // An empty stack.
    assert_eq!(SequentialSystem::vacuum().validate().err(), Some(SeqError::NoSurfaces));
}

#[test]
fn an_absorbing_surface_blocks_the_ray_with_a_reason() {
    let mut system = SequentialSystem::vacuum();
    system.push(SeqSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::Absorbing)).with_aperture(Aperture::circular(5.0)),
        Arc::new(Vacuum),
        10.0,
    ));
    system.push(SeqSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough)),
        Arc::new(Vacuum),
        0.0,
    ));
    let resolved = system.resolve().expect("resolves");
    let ray = Ray::new(Vec3::new(0.0, 1.0, -5.0), Vec3::z(), common::D_LINE, 1.0).expect("the ray");
    let result = trace::trace(&resolved, &ray).expect("the trace runs");
    assert_eq!(result.blocked, Some(BlockReason::Absorbed { surface: 0 }));
    assert_eq!(result.records.len(), 1);
    assert_eq!(result.records[0].kind, None, "an absorber produces no branch");
    common::assert_close(result.opl_mm, 5.0, 1e-12, "the path to the absorber");
}

#[test]
fn a_ray_that_misses_is_reported_as_a_miss() {
    // A strong sphere: a ray far off the axis never meets it.
    let mut system = SequentialSystem::vacuum();
    system.push(SeqSurface::new(
        Surface::new(
            Arc::new(Conic::sphere(5.0).expect("a small sphere")),
            Arc::new(interaction::Refractive::default()),
        ),
        Arc::new(Constant::real("glass", 1.5)),
        10.0,
    ));
    let resolved = system.resolve().expect("resolves");
    let ray = Ray::new(Vec3::new(20.0, 0.0, -5.0), Vec3::z(), common::D_LINE, 1.0).expect("the ray");
    let result = trace::trace(&resolved, &ray).expect("the trace runs");
    assert_eq!(result.blocked, Some(BlockReason::Miss { surface: 0 }));
    assert!(result.records.is_empty());
    common::assert_close(result.opl_mm, 0.0, 0.0, "nothing was traversed");
}

#[test]
fn a_finite_conjugate_needs_an_object_height() {
    let catalogue = common::dispersive_catalogue();
    let system = SystemBuilder::new()
        .row(Row::new(51.68, 4.0).glass("N-BK7").semi_diameter(12.5))
        .row(Row::new(0.0, 95.0).semi_diameter(12.5))
        .with_conjugate(Conjugate::Finite { distance_mm: 200.0 })
        .build(&catalogue)
        .expect("builds");
    let resolved = system.resolve().expect("resolves");
    let launcher = taffeta_seq::aiming::Launcher::new(&resolved, common::D_LINE).expect("launcher");
    // An angle field with a finite object is refused, not silently reinterpreted.
    let error = launcher
        .launch(taffeta_seq::Field::angle_y(2.0), taffeta_seq::Pupil::on_axis())
        .err();
    assert!(
        matches!(error, Some(SeqError::FieldConjugateMismatch { .. })),
        "{error:?}"
    );
    // A height field launches from the object plane.
    let ray = launcher
        .launch(taffeta_seq::Field::height(1.0, -2.0), taffeta_seq::Pupil::on_axis())
        .expect("the object ray launches");
    common::assert_close(ray.origin.y, -2.0, 1e-12, "the object height");
}

#[test]
fn roles_declare_the_stop_and_the_image_surface() {
    let catalogue = common::catalogue();
    let system = presets::double_gauss_100mm(&catalogue).expect("the prescription builds");
    // The stop is a role now, and the builder's index lands on a row.
    assert_eq!(system.stop_index(), Some(6));
    assert_eq!(system.surfaces[6].role, SurfaceRole::Stop);
    assert_eq!(system.image_index(), None, "a plain stack declares no image");
    let resolved = system.resolve().expect("resolves");
    assert_eq!(resolved.stop_index(), Some(6));
    assert_eq!(resolved.effective_stop(), Some(6));
    // With no image row, the image surface is the last one, as before.
    assert_eq!(resolved.image_index(), resolved.last_index());
    assert_eq!(
        resolved.surfaces()[6].role,
        SurfaceRole::Stop,
        "resolution keeps the role"
    );
    assert_eq!(resolved.surfaces()[0].kind(), InteractionKind::Refract);
}

#[test]
fn an_image_role_does_not_move_the_back_focal_distance() {
    let catalogue = common::catalogue();
    let published = presets::double_gauss_100mm(&catalogue).expect("the prescription builds");
    let bfl_bare = ParaxialSystem::new(&published.resolve().expect("resolves"), common::D_LINE)
        .expect("the paraxial model builds")
        .bfl()
        .expect("the lens focuses");

    // The same prescription with its image plane 5 mm behind the last glass:
    // the plane is where an analysis reads, not where the back focus is.
    let with_image = presets::double_gauss_100mm(&catalogue)
        .expect("the prescription builds")
        .with_image_plane(5.0, Some(23.0))
        .expect("the image plane is added");
    let resolved = with_image.resolve().expect("resolves");
    let image = resolved.image().expect("there is an image surface");
    assert_eq!(image.role, SurfaceRole::Image);
    assert_eq!(resolved.image_index(), resolved.last_index());
    let paraxial = ParaxialSystem::new(&resolved, common::D_LINE).expect("the paraxial model builds");
    let bfl = paraxial.bfl().expect("the lens focuses");
    common::assert_close(bfl, bfl_bare, 1e-12, "the back focal distance with an image plane");
    common::assert_close(bfl, 61.418, 0.01, "the published back focal distance");
    // The image row itself is not an optical surface, so it cannot be the
    // surface a focus is measured from.
    assert_eq!(resolved.last_optical_index(), Some(resolved.len() - 2));
}

#[test]
fn an_undefined_index_is_an_error_not_nan_geometry() {
    /// A material with no index at any wavelength, as a formula outside its
    /// range would be.
    #[derive(Debug)]
    struct Undefined;

    impl taffeta_core::Material for Undefined {
        fn nk(&self, _wavelength_nm: f64) -> taffeta_core::fresnel::Index {
            taffeta_core::nalgebra::Complex::new(f64::NAN, 0.0)
        }

        fn name(&self) -> &str {
            "undefined"
        }
    }

    let mut system = SequentialSystem::vacuum();
    system.push(SeqSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::Refractive::default()))
            .with_aperture(Aperture::circular(5.0)),
        Arc::new(Undefined),
        10.0,
    ));
    system.push(SeqSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough)),
        Arc::new(Vacuum),
        0.0,
    ));
    let resolved = system.resolve().expect("resolves");
    let ray = Ray::new(Vec3::new(0.0, 1.0, -5.0), Vec3::z(), common::D_LINE, 1.0).expect("the ray");
    let error = trace::trace(&resolved, &ray).err();
    match error {
        Some(SeqError::Core(taffeta_core::Error::InvalidParameter(reason))) => {
            assert!(reason.contains("index"), "{reason}");
        }
        other => panic!("expected an invalid index, got {other:?}"),
    }
}
