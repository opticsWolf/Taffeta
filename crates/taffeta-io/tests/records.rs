// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The records the reader knows, one case each.
//!
//! `tests/units.rs`, `tests/errors.rs` and `tests/tpt_zmx.rs` cover the cases
//! inherited from upstream; this file covers the rest of the operand table, so
//! that every branch of the reader is exercised by something.

mod common;

use taffeta_core::aperture::ApertureShape;
use taffeta_core::geometry::Shape;
use taffeta_io::model::{FieldType, FormatFieldType, SurfaceType};
use taffeta_io::{WarningKind, zmx};

#[test]
fn a_legacy_wavl_column_is_a_list_of_wavelengths() {
    // The old header form: one record, one wavelength per number, with the
    // weights in a WWGT record.
    let system = common::parse(b"MODE SEQ\nWAVL 0.4861327 0.5875618 0.6562725\nWWGT 1 0.5 2\nSURF 0\nCURV 0\n");
    assert_eq!(system.wavelengths.len(), 3);
    common::assert_near(system.wavelengths[0].nanometres, 486.1327, 1e-4);
    common::assert_near(system.wavelengths[1].nanometres, 587.5618, 1e-4);
    common::assert_near(system.wavelengths[2].nanometres, 656.2725, 1e-4);
    assert_eq!(
        system.wavelengths.iter().map(|w| w.weight).collect::<Vec<_>>(),
        [1.0, 0.5, 2.0]
    );
    common::round_trip(&system);
}

#[test]
fn a_wavl_pair_is_one_wavelength_and_its_weight() {
    let system = common::parse(b"MODE SEQ\nWAVL 0.5875618 1.0000\nWAVL 0.4861327 0.5\nSURF 0\nCURV 0\n");
    assert_eq!(system.wavelengths.len(), 2);
    common::assert_near(system.wavelengths[0].nanometres, 587.5618, 1e-4);
    assert_eq!(system.wavelengths[0].weight, 1.0);
    common::assert_near(system.wavelengths[1].nanometres, 486.1327, 1e-4);
    assert_eq!(system.wavelengths[1].weight, 0.5);
    common::round_trip(&system);
}

#[test]
fn wavm_slots_fill_the_gaps_a_wavl_column_leaves() {
    let text = "\
MODE SEQ
WAVL 0.4861327 0.5875618
WAVM 3 0.6562725 1
WAVM 2 0.5500000 0.25
PWAV 2
SURF 0
CURV 0
";
    let system = common::parse(text.as_bytes());
    assert_eq!(system.wavelengths.len(), 3);
    common::assert_near(system.wavelengths[0].nanometres, 486.1327, 1e-4);
    common::assert_near(system.wavelengths[1].nanometres, 550.0, 1e-4);
    common::assert_near(system.wavelengths[2].nanometres, 656.2725, 1e-4);
    assert_eq!(system.wavelengths[1].weight, 0.25);
    assert_eq!(system.primary_wavelength, Some(1));
    common::round_trip(&system);
}

#[test]
fn a_wavm_list_form_fills_slots_in_order() {
    // No slot number, no weight: the old list form.
    let system = common::parse(b"MODE SEQ\nWAVM 0.4861327 0.5875618\nSURF 0\nCURV 0\n");
    assert_eq!(system.wavelengths.len(), 2);
    common::assert_near(system.wavelengths[1].nanometres, 587.5618, 1e-4);
}

#[test]
fn a_field_count_of_zero_means_not_declared() {
    // OpticStudio writes zeros in FTYP for a file it has not configured; the
    // reader must not then read zero fields and zero wavelengths.
    let text = "MODE SEQ\nFTYP 0 0 0 0 0 0 0\nYFLN 0 5\nWAVM 1 0.55 1\nSURF 0\nCURV 0\n";
    let system = common::parse(text.as_bytes());
    assert_eq!(system.fields.len(), 2);
    assert_eq!(system.wavelengths.len(), 1);
    assert_eq!(
        system.field_type.as_ref().map(|f| f.kind.clone()),
        Some(FieldType::Angle)
    );
    common::round_trip(&system);
}

#[test]
fn a_dangling_primary_wavelength_is_reported_not_moved() {
    let system = common::parse(b"MODE SEQ\nWAVM 1 0.55 1\nPWAV 4\nSURF 0\nCURV 0\n");
    assert_eq!(system.primary_wavelength, None);
    assert!(
        system
            .warnings
            .iter()
            .any(|warning| warning.kind == WarningKind::DanglingIndex),
        "{:?}",
        system.warnings
    );
}

#[test]
fn every_clear_aperture_shape_is_read_and_written_back() {
    let text = "\
MODE SEQ
SURF 0
  CURV 0
  SQAP 4 2
SURF 1
  CURV 0
  ELAP 3 1.5
SURF 2
  CURV 0
  OBSC 2 8
SURF 3
  CURV 0
  ELOB 3 1.5
SURF 4
  CURV 0
  SQOB 4 2
";
    let system = common::parse(text.as_bytes());
    let shapes: Vec<ApertureShape> = system
        .surfaces
        .iter()
        .filter_map(|surface| surface.aperture.as_ref().map(|a| a.shape.clone()))
        .collect();
    assert_eq!(
        shapes,
        [
            ApertureShape::Rectangular {
                half_width_mm: 4.0,
                half_height_mm: 2.0
            },
            ApertureShape::Elliptical {
                semi_axis_x_mm: 3.0,
                semi_axis_y_mm: 1.5
            },
            ApertureShape::Annular {
                inner_radius_mm: 2.0,
                outer_radius_mm: 8.0
            },
            ApertureShape::Elliptical {
                semi_axis_x_mm: 3.0,
                semi_axis_y_mm: 1.5
            },
            ApertureShape::Rectangular {
                half_width_mm: 4.0,
                half_height_mm: 2.0
            },
        ]
    );
    // OBSC and ELOB block inside the shape; the others pass inside it.
    let obscurations: Vec<bool> = system
        .surfaces
        .iter()
        .filter_map(|surface| surface.aperture.as_ref().map(|a| a.is_obscuration))
        .collect();
    assert_eq!(obscurations, [false, false, true, true, true]);
    let reread = common::round_trip(&system);
    for (before, after) in system.surfaces.iter().zip(&reread.surfaces) {
        assert_eq!(before.aperture, after.aperture);
    }
}

#[test]
fn an_aperture_decenter_without_an_aperture_is_kept_and_flagged() {
    let system = common::parse(b"MODE SEQ\nSURF 0\nCURV 0\nOBDC 1 -2\n");
    assert!(system.surfaces[0].aperture.is_none());
    assert_eq!(system.surfaces[0].extra_lines, ["OBDC 1 -2"]);
    assert!(
        system
            .warnings
            .iter()
            .any(|warning| warning.kind == WarningKind::UnmodelledOperand),
        "{:?}",
        system.warnings
    );
    common::round_trip(&system);
}

#[test]
fn a_solve_record_is_preserved_and_flagged() {
    let text = "MODE SEQ\nSOLVES 1 2 3\nSURF 0\nCURV 0\nPICKUP 3 1\n";
    let system = common::parse(text.as_bytes());
    // A SOLVES record before the first surface belongs to the system; a PICKUP
    // inside a block belongs to the surface.
    assert_eq!(system.extra_lines, ["SOLVES 1 2 3"]);
    assert_eq!(system.surfaces[0].extra_lines, ["PICKUP 3 1"]);
    let kinds: Vec<WarningKind> = system.warnings.iter().map(|w| w.kind).collect();
    assert_eq!(
        kinds,
        [WarningKind::SolveNotInterpreted, WarningKind::PickupNotInterpreted]
    );
    common::round_trip(&system);
}

#[test]
fn a_note_before_the_first_surface_is_kept() {
    let system = common::parse(b"MODE SEQ\nCOMM system note\nSURF 0\nCOMM surface note\nCURV 0\n");
    assert_eq!(system.extra_lines, ["COMM system note"]);
    assert_eq!(system.surfaces[0].comment.as_deref(), Some("surface note"));
    common::round_trip(&system);
}

#[test]
fn toroidal_forbes_and_zernike_surfaces_keep_their_parameters() {
    let text = "\
MODE SEQ
UNIT MM
SURF 0
  TYPE TOROIDAL
  CURV 0.02
  PARM 1 12.5
  PARM 2 0.5
SURF 1
  TYPE QED_TYPE
  CURV 0.01
  CONI -1
  XDAT 1 1
  XDAT 2 1
  XDAT 3 10
  XDAT 4 0
  XDAT 5 1e-5
SURF 2
  TYPE QED_TYPE
  CURV 0.01
  XDAT 1 0
  XDAT 2 0
  XDAT 3 10
  XDAT 4 2e-5
SURF 3
  TYPE SZERNSAG
  CURV 0
  PARM 0 1
  XDAT 1 4
  XDAT 2 10
  XDAT 6 0.25
";
    let system = common::parse(text.as_bytes());
    assert_eq!(system.surfaces[0].surface_type, SurfaceType::Toroidal);
    assert_eq!(system.surfaces[1].surface_type, SurfaceType::QType);
    assert_eq!(system.surfaces[2].surface_type, SurfaceType::QType);
    assert_eq!(system.surfaces[3].surface_type, SurfaceType::ZernikeStandardSag);
    // The toroid's PARMs are resolved into its sweep (rotation radius from
    // PARM 1, the y polynomial from PARM 2 onwards); the Forbes and Zernike
    // surfaces keep theirs verbatim.
    let toroidal = system.surfaces[0].toroidal.as_ref().expect("a resolved toroid");
    assert_eq!(toroidal.rotation_radius_mm, 12.5);
    assert_eq!(toroidal.base_radius_mm, 50.0);
    assert_eq!(toroidal.y_polynomial, [0.5]);
    assert_eq!(system.surfaces[1].extra_data[&5], 1e-5);
    assert_eq!(system.surfaces[3].extra_data[&6], 0.25);
    // And each one is a shape of its own, not its conic base.
    let shape = |index: usize| system.surfaces[index].profile().expect("a profile").shape;
    assert!(matches!(shape(0), Shape::Toroidal(_)));
    assert!(matches!(shape(1), Shape::ForbesQcon(_)));
    assert!(matches!(shape(2), Shape::ForbesQbfs(_)));
    assert!(matches!(shape(3), Shape::Zernike(_)));
    common::round_trip(&system);
}

#[test]
fn ideal_lenses_diffractive_lenses_and_gradients_are_read() {
    let text = "\
MODE SEQ
UNIT MM
SURF 0
  TYPE PARAXIAL
  CURV 0
  PARM 1 100
  PARM 2 1
SURF 1
  TYPE BINARY_2
  CURV 0.01
  PARM 0 1
  XDAT 1 2
  XDAT 2 10
  XDAT 3 -30
  XDAT 4 0.5
SURF 2
  TYPE GRINSUR1
  CURV 0
  PARM 1 1
  PARM 2 1.6
  PARM 3 -0.002
SURF 3
  TYPE FRESNELS
  CURV 0.02
  CONI -1
";
    let system = common::parse(text.as_bytes());
    let profile = |index: usize| system.surfaces[index].profile().expect("a profile");
    assert_eq!(profile(0).thin_lens_mm, Some(100.0));
    let (phase, order) = profile(1).diffractive_lens.expect("a diffractive lens");
    assert_eq!(
        (phase.coefficients, phase.norm_radius_mm, order),
        (vec![-30.0, 0.5], 10.0, 1)
    );
    let (index, gradient) = profile(2).gradient.expect("a gradient");
    assert_eq!((index, gradient.radial_even), (1.6, vec![-0.002]));
    assert!(matches!(profile(3).shape, Shape::Fresnel(_)));
    common::round_trip(&system);
}

#[test]
fn a_biconicx_surface_resolves_both_meridians() {
    // Zemax BICONICX layout: CURV/CONI are the y meridian, PARM 1 the x
    // radius (0 = infinite) and PARM 2 the x conic — the anamorphic-adapter
    // form, flat in y and cylindrical in x.
    let text = "\
MODE SEQ
UNIT MM
SURF 0
  TYPE BICONICX
  CURV 0
  PARM 1 42.117
  PARM 2 0
SURF 1
  TYPE BICONIC
  CURV -0.02
  CONI 0.5
  PARM 1 33.3
  PARM 2 -1.25
  PARM 5 4.2
";
    let system = common::parse(text.as_bytes());
    assert_eq!(system.surfaces[0].surface_type, SurfaceType::Biconic);
    let first = system.surfaces[0].biconic.expect("a resolved biconic");
    assert_eq!(first.radius_x_mm, 42.117);
    assert_eq!(first.conic_x, 0.0);
    assert!(first.radius_y_mm.is_infinite(), "flat in y: {}", first.radius_y_mm);
    let second = system.surfaces[1].biconic.expect("a resolved biconic");
    assert_eq!(second.radius_x_mm, 33.3);
    assert_eq!(second.conic_x, -1.25);
    assert_eq!(second.radius_y_mm, -50.0);
    assert_eq!(second.conic_y, 0.5);
    // Aperture parameters past PARM 2 stay verbatim for the round trip.
    assert_eq!(system.surfaces[1].parameters[&5], 4.2);
    common::round_trip(&system);
}

#[test]
fn a_coordinate_break_order_is_kept() {
    let text = "MODE SEQ\nSURF 0\nTYPE COORDBRK\nCURV 0\nPARM 1 1.5\nPARM 3 10\nPARM 6 1\n";
    let system = common::parse(text.as_bytes());
    let coordinate_break = system.surfaces[0].coordinate_break.expect("coordinate break");
    assert_eq!(coordinate_break.decenter_x_mm, 1.5);
    assert_eq!(coordinate_break.tilt_x_deg, 10.0);
    assert_eq!(
        coordinate_break.order,
        taffeta_io::model::CoordinateBreakOrder::TiltThenDecenter
    );
    let reread = common::round_trip(&system);
    assert_eq!(reread.surfaces[0].coordinate_break, Some(coordinate_break));
}

#[test]
fn a_field_column_writes_the_mnemonic_its_type_needs() {
    // An object-height field is written with XFLD/YFLD; an angular one with
    // XFLN/YFLN. Both read back the same way.
    let mut system = taffeta_io::model::FormatOpticalSystem::default();
    system.surfaces.push(taffeta_io::model::FormatSurface::new(0));
    system.fields.push(taffeta_io::model::FormatField { x: 1.0, y: 2.0 });
    let heights = zmx::write(&system);
    assert!(heights.contains("XFLD 1\n"), "{heights}");
    assert!(heights.contains("YFLD 2\n"), "{heights}");
    system.field_type = Some(FormatFieldType {
        kind: FieldType::ObjectHeight,
        arguments: Vec::new(),
    });
    let heights = zmx::write(&system);
    // FTYP 1 is the object-height code, so the columns stay Fld.
    assert!(heights.contains("FTYP 1\n"), "{heights}");
    assert!(heights.contains("XFLD 1\n"), "{heights}");
    system.field_type = Some(FormatFieldType {
        kind: FieldType::Angle,
        arguments: Vec::new(),
    });
    let angles = zmx::write(&system);
    assert!(angles.contains("XFLN 1\n"), "{angles}");
    assert_eq!(zmx::read(&angles).expect("reads").fields, system.fields);
}

#[test]
fn the_surface_index_may_be_absent_but_never_goes_backwards() {
    let system = common::parse(b"MODE SEQ\nSURF\nCURV 0.01\nSURF\nCURV 0.02\n");
    assert_eq!(system.surfaces[0].index, None);
    assert_eq!(system.surfaces[1].index, None);
    assert!(zmx::write(&system).contains("SURF\n"));
    common::round_trip(&system);
}
