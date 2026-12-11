// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Lens + waveguide: a projector's output as a source at a slab's in-coupler, end
//! to end.

use std::sync::Arc;

use taffeta::Error;
use taffeta::lenses::{Singlet, SingletSpec};
use taffeta::projector::{ProjectorPlacement, projector_source};
use taffeta::waveguides::{CouplerRegion, DiffractiveSlabSpec, SlabMedia, diffractive_slab};
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Absorbing;
use taffeta_core::{Aperture, Frame, Surface, Vec3};
use taffeta_materials::presets;
use taffeta_seq::{Field, FieldGroup};
use taffeta_waveguide::{Eyebox, Face, SceneSurface, TraceConfig, Tracer};

/// The wavelength everything runs at, nm; `λ/Λ = 1.4` with the period below.
const LAMBDA_NM: f64 = 532.0;
/// The in-/out-coupler period, mm.
const PERIOD_MM: f64 = 380e-6;
/// The plate index.
const N_PLATE: f64 = 1.8;
/// The plate thickness, mm.
const THICKNESS_MM: f64 = 1.0;

/// A projector: a 60 mm plano-convex N-BK7 singlet, the stop on its front
/// surface, no image plane so nothing vignettes the fields before the exit
/// pupil.
fn projector() -> taffeta::Result<taffeta_seq::SequentialSystem> {
    let catalogue = presets();
    let singlet = Singlet::design(
        &SingletSpec::new(60.0, "N-BK7")
            .expect("a singlet spec")
            .bending(1.0)
            .thickness_mm(6.0)
            .semi_diameter_mm(8.0)
            .without_image_plane(),
        &catalogue,
    )?;
    let system = singlet.build(&catalogue)?;
    Ok(system.with_stop(0)?)
}

#[test]
fn a_projector_becomes_a_source_at_the_in_coupler() -> Result<(), Box<dyn std::error::Error>> {
    let fields = FieldGroup::new(vec![
        Field::angle(0.0, 0.0),
        Field::angle(0.0, 3.0),
        Field::angle(0.0, 6.0),
        Field::angle(3.0, 0.0),
    ]);
    // The in-coupler sits at the plate's bottom face origin and the projector
    // looks up into it from 6 mm below.
    let placement = ProjectorPlacement::new(Vec3::zeros(), Vec3::z()).exit_pupil_gap_mm(6.0);
    let projected = projector_source(&projector()?, &fields, LAMBDA_NM, 2, &placement)?;

    // The field grid is the product of the distinct x and y field coordinates.
    assert_eq!(projected.grid.n_fields(), 2 * 3);
    assert_eq!(projected.grid.n_wavelengths(), 1);
    // Two rings of a disc: the centre plus 6 and 12 points.
    assert_eq!(projected.grid.n_pupil(), 19);
    assert!((projected.exit_pupil_distance_mm - 6.0).abs() < 1e-12);
    assert!(projected.exit_pupil_diameter_mm > 0.0);
    // The source launches from 6 mm in front of the in-coupler, in front meaning
    // against the projector's direction.
    assert!((projected.grid.origin - Vec3::new(0.0, 0.0, -6.0)).norm() < 1e-12);

    let (x_angles, y_angles) = projected.beam_angles_rad.clone();
    assert_eq!(x_angles.len(), 2);
    assert_eq!(y_angles.len(), 3);
    // This projector's stop sits on the only powered surface — the singlet's
    // curved front — so its chief ray is undeviated and the beam angles are the
    // field angles exactly. That is the ideal a projector is asked for.
    for (field, beam) in [(0.0_f64, y_angles[0]), (3.0, y_angles[1]), (6.0, y_angles[2])] {
        assert!(
            (beam.to_degrees() - field).abs() < 1e-12,
            "the {field}° field leaves at {}°",
            beam.to_degrees()
        );
    }
    assert!(x_angles[0].abs() < 1e-15);
    assert!((x_angles[1].to_degrees() - 3.0).abs() < 1e-12);
    Ok(())
}

#[test]
fn a_projector_without_a_stop_is_refused() {
    let catalogue = presets();
    // No surface carries an aperture, so nothing defines a pupil at all.
    let singlet = Singlet::design(
        &SingletSpec::new(60.0, "N-BK7")
            .expect("a spec")
            .without_image_plane(),
        &catalogue,
    )
    .expect("the singlet solves");
    let system = singlet.build(&catalogue).expect("the singlet builds");
    assert!(system.effective_stop().is_none());
    let fields = FieldGroup::new(vec![Field::on_axis()]);
    let placement = ProjectorPlacement::new(Vec3::zeros(), Vec3::z()).exit_pupil_gap_mm(6.0);
    // Without a stop there is no exit pupil, so there is no launch plane.
    assert!(projector_source(&system, &fields, LAMBDA_NM, 1, &placement).is_err());
}

#[test]
fn a_projector_source_needs_a_usable_placement() {
    let fields = FieldGroup::new(vec![Field::on_axis()]);
    let system = projector().expect("the projector builds");
    // Up parallel to forward.
    let bad = ProjectorPlacement::new(Vec3::zeros(), Vec3::z()).up(Vec3::z());
    assert!(projector_source(&system, &fields, LAMBDA_NM, 1, &bad).is_err());
    // A degenerate forward axis.
    let degenerate = ProjectorPlacement::new(Vec3::zeros(), Vec3::zeros());
    assert!(projector_source(&system, &fields, LAMBDA_NM, 1, &degenerate).is_err());
    // A negative gap.
    let negative = ProjectorPlacement::new(Vec3::zeros(), Vec3::z()).exit_pupil_gap_mm(-1.0);
    assert!(projector_source(&system, &fields, LAMBDA_NM, 1, &negative).is_err());
    // An empty field list.
    assert!(projector_source(&system, &FieldGroup::new(Vec::new()), LAMBDA_NM, 1, &negative).is_err());
}

#[test]
fn the_projector_drives_the_slab_end_to_end() -> Result<(), Box<dyn std::error::Error>> {
    // The projector, its fields, and the source they make at the in-coupler.
    let fields = FieldGroup::new(vec![
        Field::angle(0.0, 0.0),
        Field::angle(0.0, 2.0),
        Field::angle(0.0, 4.0),
    ]);
    let placement = ProjectorPlacement::new(Vec3::zeros(), Vec3::z()).exit_pupil_gap_mm(8.0);
    let projected = projector_source(&projector()?, &fields, LAMBDA_NM, 2, &placement)?;

    // The slab: in-coupler on the bottom face under the projector, out-coupler
    // over to +x on the top face, and an eye 5 mm above it.
    let media = SlabMedia::of_index(N_PLATE);
    let mut plate = diffractive_slab(
        &media,
        &DiffractiveSlabSpec::new(THICKNESS_MM, PERIOD_MM)?
            .size(15.0, 5.0)?
            .in_coupler(CouplerRegion::new(0.0, 0.0, 2.5, 4.5)?.order(1, 0.5)?, Face::Bottom)
            .out_coupler(CouplerRegion::new(7.0, 0.0, 5.0, 4.5)?.order(-1, 0.4)?, Face::Top),
    )?;
    let detector = plate.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(
                    0.0,
                    0.0,
                    THICKNESS_MM + 5.0,
                ))?)
                .with_aperture(Aperture::rectangular(20.0, 8.0)),
            media.ambient.clone(),
            media.ambient.clone(),
        )
        .detector()
        .named("eye"),
    );

    // The rays the projector delivers, traced through the plate.
    let source = &projected.grid;
    let rays = source.rays()?;
    assert_eq!(
        rays.len(),
        source.n_fields() * source.n_pupil() * source.n_wavelengths()
    );
    let results = Tracer::new(&plate.scene, &TraceConfig::deterministic())
        .trace(&rays.iter().map(|ray| ray.ray).collect::<Vec<_>>())?;
    // The eyebox window is wider than the detector's own aperture, so every hit
    // the eye admits lands in it: `Eyebox::outside` stays zero and the bins book
    // exactly what the traces delivered.
    let mut eyebox = Eyebox::from_source(detector, source, 16, 4, 25.0, 10.0)?;
    eyebox.accumulate_batch(&plate.scene, &rays, &results)?;

    // Every ray's energy is accounted for, and the eyebox bins agree with what
    // the traces delivered.
    for result in &results {
        assert!(
            result.closes(1e-12),
            "one ray's ledger: {:?}",
            result.imbalance()
        );
    }
    let reported: f64 = results.iter().map(|result| result.delivered).sum();
    assert_eq!(eyebox.outside(), 0.0, "the window covers the eye's aperture");
    assert!(
        eyebox.closes(1e-12, reported),
        "the eyebox books {reported} delivered"
    );

    // Light arrives at the eye. This fixture's eye plane spans the whole plate,
    // so the delivered flux is the out-coupled beams plus the light that crossed
    // the plate undeviated; the floor is only "a substantial share of the
    // projector's flux ends up where the eye can see it".
    let efficiency = eyebox.efficiency_all();
    assert!(
        efficiency > 2.0 / 8.0,
        "the projector reaches the eye: efficiency {efficiency}"
    );
    assert!(efficiency <= 1.0, "no gain: {efficiency}");
    assert!(
        eyebox.delivered(1, 0)? > 0.0,
        "the off-axis field reaches the eye too"
    );
    // Some light is guided past the out-coupler and leaves through the rim.
    assert!(eyebox.efficiency(0, 0)? > 0.0);
    Ok(())
}

#[test]
fn a_projector_with_an_unreachable_field_is_refused() {
    // A field the lens cannot carry: the chief ray is aimed at the stop edge of a
    // tiny aperture, so the trace is blocked and the source says which field.
    let catalogue = presets();
    let singlet = Singlet::design(
        &SingletSpec::new(60.0, "N-BK7")
            .expect("a spec")
            .bending(1.0)
            .thickness_mm(6.0)
            // A 1 mm clear semi-diameter clips a wide field at the front surface.
            .semi_diameter_mm(1.0)
            .without_image_plane(),
        &catalogue,
    )
    .expect("the singlet solves");
    let system = singlet.build(&catalogue).expect("the singlet builds");
    let system = system.with_stop(0).expect("the stop");
    let fields = FieldGroup::new(vec![Field::angle(0.0, 40.0)]);
    let placement = ProjectorPlacement::new(Vec3::zeros(), Vec3::z()).exit_pupil_gap_mm(1.0);
    match projector_source(&system, &fields, LAMBDA_NM, 1, &placement) {
        Err(Error::InvalidParameter(message)) => {
            assert!(message.contains("does not carry the field"), "{message}");
        }
        other => panic!("expected a refused field, got {other:?}"),
    }
}
