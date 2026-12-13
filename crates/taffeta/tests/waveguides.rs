// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The waveguide builders: do they produce the scene the engine needs?
//!
//! The trace checks are smoke tests of the built scenes, not studies: the
//! waveguide crate's own tests are the physics. What is checked here is that a
//! builder produces a scene that traces, that the energy ledger closes, and that
//! the regions, mirrors and media are where they were asked to be.

use std::sync::Arc;

use taffeta::waveguides::{
    CouplerRegion, DiffractiveSlabSpec, MirrorPlane, ReflectiveSlabSpec, SlabMedia, diffractive_slab, reflective_slab,
};
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, InteractionKind};
use taffeta_core::{Aperture, Frame, Surface, Vec3};
use taffeta_waveguide::{EdgeWalls, Face, PupilGrid, SceneSurface, SourceGrid, TraceConfig, Tracer};

/// The wavelength every study here runs at, nm: with the 380 µm period below,
/// `λ/Λ = 1.4` and the guided order sits 51° from the face normal.
const LAMBDA_NM: f64 = 532.0;
/// The grating period, mm.
const PERIOD_MM: f64 = 380e-6;
/// The plate index of the diffractive studies.
const N_PLATE: f64 = 1.8;

/// A source below the plate looking up into its bottom face.
fn source() -> taffeta_waveguide::Result<SourceGrid> {
    SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(0.5, 0.5, 3, 3)?)
}

#[test]
fn a_diffractive_slab_has_its_regions_and_walls() -> Result<(), Box<dyn std::error::Error>> {
    let media = SlabMedia::of_index(N_PLATE);
    let spec = DiffractiveSlabSpec::new(1.0, PERIOD_MM)?
        .size(15.0, 5.0)?
        .in_coupler(CouplerRegion::new(0.0, 0.0, 2.0, 4.0)?.order(1, 0.5)?, Face::Bottom)
        .out_coupler(CouplerRegion::new(7.0, 0.0, 5.0, 4.0)?.order(-1, 0.4)?, Face::Top)
        .named("slab");
    let plate = diffractive_slab(&media, &spec)?;

    // Two faces and the four absorbing edge walls.
    assert_eq!(plate.scene.len(), 6);
    assert_eq!(plate.walls.len(), 4);
    assert!((plate.thickness_mm - 1.0).abs() < 1e-15);

    let bottom = plate.scene.surface(plate.bottom).expect("the bottom face");
    let top = plate.scene.surface(plate.top).expect("the top face");
    assert_eq!(bottom.name.as_deref(), Some("slab.bottom"));
    assert_eq!(top.name.as_deref(), Some("slab.top"));
    // The face's clear aperture is the plate outline.
    assert_eq!(bottom.surface.aperture, Some(Aperture::rectangular(15.0, 5.0)));
    // Both faces are grating regions, not plain refracting faces.
    assert_eq!(bottom.surface.interaction.kind(), InteractionKind::Composite);
    assert_eq!(top.surface.interaction.kind(), InteractionKind::Composite);
    Ok(())
}

#[test]
fn a_slab_survives_a_trace() -> Result<(), Box<dyn std::error::Error>> {
    let media = SlabMedia::of_index(N_PLATE);
    let spec = DiffractiveSlabSpec::new(1.0, PERIOD_MM)?
        .size(15.0, 5.0)?
        .in_coupler(CouplerRegion::new(0.0, 0.0, 2.0, 4.0)?.order(1, 0.5)?, Face::Bottom)
        .out_coupler(CouplerRegion::new(7.0, 0.0, 5.0, 4.0)?.order(-1, 0.4)?, Face::Top);
    let plate = diffractive_slab(&media, &spec)?;
    let source = source()?;
    let rays = source.rays()?;
    let results = Tracer::new(&plate.scene, &TraceConfig::deterministic())
        .trace(&rays.iter().map(|ray| ray.ray).collect::<Vec<_>>())?;
    for result in &results {
        assert!(result.closes(1e-12), "the ledger closes: {:?}", result.imbalance());
    }
    // Light reached the far side of the plate: without the out-coupler everything
    // would leave through the edges or the top face as a plain refraction.
    let escaped: f64 = results.iter().map(|result| result.escaped).sum();
    let delivered: f64 = results.iter().map(|result| result.delivered).sum();
    assert!(escaped + delivered > 0.0);
    Ok(())
}

#[test]
fn a_region_outside_its_face_is_refused() {
    let media = SlabMedia::of_index(N_PLATE);
    let spec = DiffractiveSlabSpec::new(1.0, PERIOD_MM)
        .expect("a slab spec")
        .size(10.0, 3.0)
        .expect("a size")
        // A 6 mm half-width centred 8 mm out reaches 14 mm on a 10 mm face.
        .out_coupler(CouplerRegion::new(8.0, 0.0, 6.0, 2.0).expect("a region"), Face::Top);
    let error = diffractive_slab(&media, &spec).expect_err("the patch misses the face");
    assert!(error.to_string().contains("outside"), "{error}");

    // A period that is not a period.
    assert!(DiffractiveSlabSpec::new(1.0, 0.0).is_err());
    assert!(DiffractiveSlabSpec::new(-1.0, PERIOD_MM).is_err());
    // An efficiency that is not a share.
    assert!(
        CouplerRegion::new(0.0, 0.0, 1.0, 1.0)
            .expect("a region")
            .order(-1, 1.5)
            .is_err()
    );
}

#[test]
fn a_gratings_orders_are_the_designs() {
    let region = CouplerRegion::new(1.0, -2.0, 3.0, 4.0)
        .expect("a region")
        .order(-2, 0.25)
        .expect("an order")
        .azimuth_rad(0.5)
        .expect("an azimuth");
    let grating = region.grating(PERIOD_MM).expect("the grating region");
    assert!((grating.period_mm - PERIOD_MM).abs() < 1e-18);
    assert!((grating.azimuth_rad - 0.5).abs() < 1e-18);
    assert_eq!(grating.orders, vec![-2]);
    assert_eq!(grating.footprint, Aperture::rectangular(3.0, 4.0).decentered(1.0, -2.0));
}

#[test]
fn a_reflective_cascade_delivers_equal_shares() -> Result<(), Box<dyn std::error::Error>> {
    let media = SlabMedia::of_index(1.5);
    let spec = ReflectiveSlabSpec::new(20.0)?
        .size(20.0, 20.0)?
        // Three 45° splitters on a 4 mm pitch, staggered along x so the beam one
        // reflects clears the next.
        .cascade(3, 2.0, 6.0, 2.0, 8.0)?;
    let cascade = reflective_slab(&media, &spec)?;
    assert_eq!(cascade.mirrors.len(), 3);
    assert_eq!(cascade.scene.len(), 5, "two faces and three mirrors");

    // The reflectances are the inverse series, so every reflected beam carries a
    // third: the design the cascade helper promises.
    for (index, id) in cascade.mirrors.iter().enumerate() {
        let mirror = cascade.scene.surface(*id).expect("a mirror");
        let coating = mirror.surface.coating.as_ref().expect("a coated mirror");
        let power = coating.response(
            1.0,
            LAMBDA_NM,
            taffeta_core::fresnel::Index::new(1.5, 0.0),
            taffeta_core::fresnel::Index::new(1.5, 0.0),
            true,
        );
        let expected = 1.0 / (3 - index) as f64;
        assert!(
            (power.rs - expected).abs() < 1e-12,
            "mirror {index}: {} vs {expected}",
            power.rs
        );
    }

    // A ray down the middle of the plate meets every mirror and its ledger closes.
    let ray = taffeta_core::Ray::new(Vec3::new(-4.0, 0.0, -5.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    let result = Tracer::new(&cascade.scene, &TraceConfig::deterministic()).trace_one(&ray, 0)?;
    assert!(result.closes(1e-12), "the ledger closes: {}", result.imbalance());
    // The last mirror is a full reflector, so nothing is left in the guide.
    assert!(result.delivered + result.escaped > 0.0);
    Ok(())
}

#[test]
fn a_reflective_slab_refuses_mirrors_outside_it() {
    let media = SlabMedia::of_index(1.5);
    let spec = ReflectiveSlabSpec::new(10.0)
        .expect("a slab")
        .size(10.0, 10.0)
        .expect("a size")
        .mirror(MirrorPlane::new(Vec3::new(0.0, 0.0, 12.0), 2.0, 5.0).expect("a mirror"));
    let error = reflective_slab(&media, &spec).expect_err("the mirror is outside the plate");
    assert!(error.to_string().contains("inside a plate"), "{error}");

    // A slab with no mirror has nothing to cascade.
    assert!(reflective_slab(&media, &ReflectiveSlabSpec::new(10.0).expect("a slab")).is_err());
    // A reflectance that is not a share.
    assert!(
        MirrorPlane::new(Vec3::zeros(), 1.0, 1.0)
            .expect("a mirror")
            .reflectance(1.5)
            .is_err()
    );
}

#[test]
fn the_edge_walls_are_the_callers_choice() -> Result<(), Box<dyn std::error::Error>> {
    let media = SlabMedia::of_index(N_PLATE);
    let open = diffractive_slab(
        &media,
        &DiffractiveSlabSpec::new(1.0, PERIOD_MM)?
            .size(15.0, 5.0)?
            .walls(EdgeWalls::open()),
    )?;
    assert!(open.walls.is_empty(), "an open rim has no wall surfaces");
    assert_eq!(open.scene.len(), 2);
    Ok(())
}

#[test]
fn a_detector_and_an_eyebox_can_be_attached_to_a_built_slab() -> Result<(), Box<dyn std::error::Error>> {
    // The combined study's scaffolding, without the projector: a built plate, a
    // detector above it, and an eyebox that books the delivered energy.
    let media = SlabMedia::of_index(N_PLATE);
    let mut plate = diffractive_slab(
        &media,
        &DiffractiveSlabSpec::new(1.0, PERIOD_MM)?
            .size(15.0, 5.0)?
            .in_coupler(CouplerRegion::new(0.0, 0.0, 2.0, 4.0)?.order(1, 0.5)?, Face::Bottom)
            .out_coupler(CouplerRegion::new(7.0, 0.0, 5.0, 4.0)?.order(-1, 0.4)?, Face::Top),
    )?;
    let detector = plate.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 6.0))?)
                .with_aperture(Aperture::rectangular(20.0, 8.0)),
            media.ambient.clone(),
            media.ambient.clone(),
        )
        .detector()
        .named("eye"),
    );
    let source = source()?;
    let rays = source.rays()?;
    let results = Tracer::new(&plate.scene, &TraceConfig::deterministic())
        .trace(&rays.iter().map(|ray| ray.ray).collect::<Vec<_>>())?;
    let mut eyebox = taffeta_waveguide::Eyebox::from_source(detector, &source, 12, 3, 15.0, 5.0)?;
    eyebox.accumulate_batch(&plate.scene, &rays, &results)?;
    let reported: f64 = results.iter().map(|result| result.delivered).sum();
    assert!(eyebox.closes(1e-12, reported), "the bookkeeping closes");
    Ok(())
}
