// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Real OpticStudio files, from Optiland's test set.
//!
//! Source: `Optiland @ 031cca3`, `tests/zemax_files/` (MIT, © 2024 Kramer
//! Harrison), copied unchanged into `tests/fixtures/`. They are the cases that
//! OpticsLab and tpt-optics never saw: UTF-16 files, `.zmx` records written by
//! OpticStudio rather than by a port, an offset aperture, inactive wavelengths,
//! mirrors with coordinate breaks, and surface solvers.

mod common;

use taffeta_core::aperture::ApertureShape;

const LENS1: &[u8] = include_bytes!("fixtures/lens1.zmx");
const LENS2: &[u8] = include_bytes!("fixtures/lens2.zmx");
const LENS_OFFSET_APERTURE: &[u8] = include_bytes!("fixtures/lens_offset_aperture.zmx");
const INACTIVE_WAVELENGTHS: &[u8] = include_bytes!("fixtures/inactive_wavelengths.zmx");
const SIMPLE_FOLD_MIRROR_UP: &[u8] = include_bytes!("fixtures/simple_fold_mirror_up.zmx");
const ONE_MIRROR_UP_45DEG: &[u8] = include_bytes!("fixtures/one_mirror_up_45deg.zmx");
const LENS_FLOA: &[u8] = include_bytes!("fixtures/lens_floa.zmx");
const CIRCULAR_APERTURE: &[u8] = include_bytes!("fixtures/circular_aperture_example_with_aperture.zmx");
const FLAT_TRANSMISSION_GRATING: &[u8] = include_bytes!("fixtures/flat_transmission_grating.zmx");

#[test]
fn lens1_reads_glass_hints_and_display_units() {
    let system = common::parse(LENS1);
    assert_eq!(system.surfaces.len(), 9);
    common::assert_near(
        system.entrance_pupil_diameter_mm.expect("ENPD"),
        8.333333969116211,
        1e-12,
    );
    assert_eq!(system.glass_catalogs, ["SCHOTT"]);
    // WAVM slots, in micrometres in the file and nanometres in the model.
    assert_eq!(system.wavelengths.len(), 3);
    common::assert_near(system.wavelengths[0].nanometres, 486.1327, 1e-4);
    common::assert_near(system.wavelengths[1].nanometres, 587.5618, 1e-4);
    common::assert_near(system.wavelengths[2].nanometres, 656.2725, 1e-4);
    assert_eq!(system.primary_wavelength, Some(1));
    let glass = system.surfaces[1].glass.as_ref().expect("glass");
    assert_eq!(glass.name, "N-SK16");
    common::assert_near(glass.index_hint().expect("nd"), 1.6207046508789062, 1e-12);
    common::assert_near(glass.abbe_hint().expect("vd"), 60.27947998046875, 1e-12);
    // The records this crate does not read, in the order the file gives them.
    assert_eq!(
        system.extra_lines,
        ["ZVCY 0.0 0.0 0.0", "ZVDY 0.0 0.0 0.0", "ZVCX 0. 0. 0.", "ZVDX 0. 0. 0."]
    );
    // Three angular fields.
    assert_eq!(system.fields.len(), 3);
    common::assert_near(system.fields[1].y, 8.485281610363037, 1e-12);
    common::round_trip(&system);
}

#[test]
fn lens2_is_utf16_and_carries_an_asphere_and_a_floating_aperture() {
    // A UTF-16 LE file with a byte-order mark: decoding has to happen before
    // the parser ever sees a line.
    let system = common::parse(LENS2);
    assert_eq!(system.surfaces.len(), 4);
    let front = &system.surfaces[1];
    assert!(front.is_stop);
    assert_eq!(front.surface_type, taffeta_io::model::SurfaceType::EvenAsphere);
    // CURV 7.544322897019992147E-02 and CONI -2.3641429999999999, exactly as
    // the file writes them.
    assert_eq!(front.curvature_per_mm, 0.07544322897019992);
    assert_eq!(front.conic_constant, -2.364143);
    let coefficients = front.even_asphere_coefficients();
    // PARM 1 is zero in the file, PARM 2 is the r⁴ term and PARM 3 the r⁶ term.
    assert_eq!(coefficients[0], 0.0);
    assert_eq!(coefficients[1], 9.556697e-05);
    assert_eq!(coefficients[2], -2.609526e-07);
    assert_eq!(
        common::aperture_shape(front),
        Some(ApertureShape::Circular { radius_mm: 6.75 })
    );
    // Every surface of the file carries a fixed semi-diameter solve
    // (`DIAM 6.75 1 0 0 1 ""`), which is preserved and flagged.
    assert!(!front.solves.semi_diameter.is_empty());
    assert!(
        system
            .warnings
            .iter()
            .any(|w| w.kind == taffeta_io::WarningKind::SolveNotInterpreted)
    );
    common::round_trip(&system);
}

#[test]
fn an_offset_aperture_is_read_with_its_decenter() {
    // CLAP 1.5 12.5 0 with OBDC 2.25 -3.5: an annulus, decentered.
    let system = common::parse(LENS_OFFSET_APERTURE);
    assert_eq!(system.surfaces.len(), 3);
    let stop = &system.surfaces[1];
    assert!(stop.is_stop);
    let aperture = stop.aperture.as_ref().expect("aperture");
    assert!(!aperture.is_obscuration);
    common::assert_near(aperture.decenter_x_mm, 2.25, 0.0);
    common::assert_near(aperture.decenter_y_mm, -3.5, 0.0);
    assert_eq!(
        aperture.shape,
        ApertureShape::Annular {
            inner_radius_mm: 1.5,
            outer_radius_mm: 12.5
        }
    );
    // The two radii are the ones the file gives, decenter and all; how a
    // central hole blocks a ray is a question for the trace, not for the DTO.
    assert!(aperture.contains(2.25, -3.5 + 6.0));
    assert!(!aperture.contains(2.25 + 20.0, -3.5), "outside the outer radius");
    common::round_trip(&system);
}

#[test]
fn inactive_wavelengths_are_not_read_and_that_is_reported() {
    // FTYP 1 0 1 1: one active wavelength, five WAVM records.
    let system = common::parse(INACTIVE_WAVELENGTHS);
    assert_eq!(system.wavelengths.len(), 1);
    common::assert_near(system.wavelengths[0].nanometres, 780.0, 1e-9);
    assert_eq!(system.wavelengths[0].weight, 1.0);
    assert_eq!(system.primary_wavelength, Some(0));
    // FTYP 1 is the object-height field type.
    assert_eq!(
        system.field_type.as_ref().map(|f| f.kind.clone()),
        Some(taffeta_io::model::FieldType::ObjectHeight)
    );
    assert_eq!(system.fields.len(), 1);
    assert!(
        system
            .warnings
            .iter()
            .any(|warning| warning.kind == taffeta_io::WarningKind::InactiveDataDropped),
        "{:?}",
        system.warnings
    );
    common::round_trip(&system);
}

#[test]
fn a_mirror_keeps_its_glass_line_and_its_hints() {
    let system = common::parse(SIMPLE_FOLD_MIRROR_UP);
    assert_eq!(system.surfaces.len(), 12);
    let mirror = &system.surfaces[4];
    assert!(mirror.is_mirror());
    assert_eq!(mirror.comment.as_deref(), Some("M1"));
    let glass = mirror.glass.as_ref().expect("glass");
    assert_eq!(glass.name, "MIRROR");
    // GLAS MIRROR 0 0 1.5 40: the index and Abbe hints of the mirror coating
    // substrate are kept as the file gives them.
    common::assert_near(glass.index_hint().expect("nd"), 1.5, 0.0);
    common::assert_near(glass.abbe_hint().expect("vd"), 40.0, 0.0);
    let text = taffeta_io::zmx::write(&system);
    assert!(text.contains("  GLAS MIRROR 0 0 1.5 40 0 0 0 0 0 0\n"), "{text}");
    common::round_trip(&system);
}

#[test]
fn a_coordinate_break_becomes_a_tilt_and_decenter() {
    for (name, bytes, breaks) in [
        ("simple_fold_mirror_up", SIMPLE_FOLD_MIRROR_UP, 3_usize),
        ("one_mirror_up_45deg", ONE_MIRROR_UP_45DEG, 3),
    ] {
        let system = common::parse(bytes);
        let surface = system
            .surfaces
            .iter()
            .find(|s| s.index == Some(breaks))
            .unwrap_or_else(|| panic!("{name}: no surface {breaks}"));
        assert_eq!(surface.surface_type, taffeta_io::model::SurfaceType::CoordinateBreak);
        let coordinate_break = surface.coordinate_break.expect("coordinate break");
        // PARM 3 45 is a 45 degree tilt about x, to fold the beam upwards.
        common::assert_near(coordinate_break.tilt_x_deg, 45.0, 0.0);
        common::assert_near(coordinate_break.tilt_y_deg, 0.0, 0.0);
        common::assert_near(coordinate_break.decenter_x_mm, 0.0, 0.0);
        assert_eq!(
            coordinate_break.order,
            taffeta_io::model::CoordinateBreakOrder::DecenterThenTilt
        );
        common::round_trip(&system);
    }
}

#[test]
fn a_floating_stop_is_preserved_and_flagged() {
    // `FLOA` moves the stop, which is geometry this crate does not model; the
    // record is kept and reported rather than dropped.
    let system = common::parse(LENS_FLOA);
    assert_eq!(system.extra_lines, ["FLOA"]);
    assert!(
        system.warnings.iter().any(
            |warning| warning.detail.contains("FLOA") && warning.kind == taffeta_io::WarningKind::UnmodelledOperand
        ),
        "{:?}",
        system.warnings
    );
    assert_eq!(system.stop().map(|s| s.index), Some(Some(3)));
    common::round_trip(&system);
}

#[test]
fn a_large_dump_round_trips() {
    let system = common::parse(CIRCULAR_APERTURE);
    assert_eq!(system.surfaces.len(), 24);
    assert_eq!(system.wavelengths.len(), 3);
    assert!(system.surfaces.iter().any(|s| s.aperture.is_some()));
    common::round_trip(&system);
}

#[test]
fn a_diffraction_grating_reads_its_density_and_order() {
    // The file gives `PARM 1 0.2` and `PARM 2 -1` on its `DGRATING` surface:
    // 0.2 lines per micrometre is one line every 5 µm, and the design
    // diffracts into order −1. The density is per micrometre whatever the
    // file's `UNIT`, so a `CM` file would read the same.
    let system = common::parse(FLAT_TRANSMISSION_GRATING);
    let grating = &system.surfaces[3];
    assert_eq!(grating.surface_type, taffeta_io::model::SurfaceType::DiffractionGrating);
    assert!(grating.is_stop);
    let data = grating.diffraction_grating.expect("the grating data");
    common::assert_near(data.lines_per_um, 0.2, 1e-15);
    assert_eq!(data.order, -1);
    common::assert_near(data.period_mm(), 0.005, 1e-18);
    // The two `PARM` records are the grating's own data, not shape
    // parameters.
    assert!(grating.parameters.is_empty());
    // The substrate is the plane the file gives: zero curvature, no glass, so
    // the light leaves the plate's back face.
    assert_eq!(grating.curvature_per_mm, 0.0);
    assert!(grating.glass.is_none());
    assert_eq!(
        system.surfaces[2].glass.as_ref().map(|g| g.name.as_str()),
        Some("N-BK7")
    );
    common::round_trip(&system);
}
