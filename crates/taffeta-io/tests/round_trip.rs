// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Reading a file, writing it and reading it back gives the same model.
//!
//! Every fixture in `tests/fixtures/` is checked, including the real
//! OpticStudio files (UTF-16, mirrors, coordinate breaks, solvers, apertures and
//! a hundred records this crate does not read) and the OpticsLab presets.

mod common;

use taffeta_io::model::FormatOpticalSystem;
use taffeta_io::zmx;

/// Every fixture, by name, with its bytes.
#[rustfmt::skip]
const FIXTURES: &[(&str, &[u8])] = &[
    ("cooke_triplet_f4_5", include_bytes!("fixtures/cooke_triplet_f4_5.zmx")),
    ("double_gauss_f2_0", include_bytes!("fixtures/double_gauss_f2_0.zmx")),
    ("plano_convex_100mm", include_bytes!("fixtures/plano_convex_100mm.zmx")),
    ("cooke_triplet_benchmark", include_bytes!("fixtures/cooke_triplet_benchmark.zmx")),
    ("lens1", include_bytes!("fixtures/lens1.zmx")),
    ("lens2", include_bytes!("fixtures/lens2.zmx")),
    ("lens_offset_aperture", include_bytes!("fixtures/lens_offset_aperture.zmx")),
    ("inactive_wavelengths", include_bytes!("fixtures/inactive_wavelengths.zmx")),
    ("simple_fold_mirror_up", include_bytes!("fixtures/simple_fold_mirror_up.zmx")),
    ("one_mirror_up_45deg", include_bytes!("fixtures/one_mirror_up_45deg.zmx")),
    ("lens_floa", include_bytes!("fixtures/lens_floa.zmx")),
    ("asphere_iso_8859_1", include_bytes!("fixtures/asphere_iso_8859_1.zmx")),
    (
        "circular_aperture_example_with_aperture",
        include_bytes!("fixtures/circular_aperture_example_with_aperture.zmx"),
    ),
];

#[test]
fn every_fixture_round_trips() {
    for (name, bytes) in FIXTURES {
        let system = common::parse(bytes);
        let reread = common::round_trip(&system);
        // Writing the re-read model must give the same bytes again: the
        // writer is not just tolerant, it is settled.
        assert_eq!(
            zmx::write(&reread),
            zmx::write(&system),
            "{name}: writing twice gives different text"
        );
    }
}

#[test]
fn written_text_declares_millimetres_and_wavelengths() {
    for (name, bytes) in FIXTURES {
        let system = common::parse(bytes);
        let text = zmx::write(&system);
        assert!(text.starts_with("MODE SEQ\nUNIT MM\n"), "{name}: {text:.80}");
        let wavelengths = system.wavelengths.len();
        let records = text.lines().filter(|line| line.starts_with("WAVM ")).count();
        assert_eq!(records, wavelengths, "{name}: one WAVM per wavelength");
        assert!(!text.contains("\n\n"), "{name}: no blank line is written");
    }
}

#[test]
fn extra_lines_come_back_in_order() {
    // The OpticsLab lossless round-trip issue: records the reader does not
    // know must come back at the level they were written, in order.
    let text = "\
VERS 240823
MODE SEQ
NAME Lossless Roundtrip Lens
CUSTOM_SYS_TAG 42
GCAT SCHOTT HOYA OHARA
FTYP 1 0 2 1 0 0 0
XFLD 0 2.5
YFLD 0 3.5
WAVM 1 0.5875618 1
PWAV 1
SURF 0
  COMM Object Plane
  TYPE STANDARD
  CURV 0
  DISZ INFINITY
SURF 1
  COMM Front Crown Singlet
  TYPE STANDARD
  CURV 0.0454264841
  DISZ 3.25896
  GLAS SK16
  DIAM 6
SURF 2
  STOP
  COMM Stop and Rear Surface
  TYPE STANDARD
  CURV 0
  DISZ 0
";
    let system = common::parse(text.as_bytes());
    assert_eq!(
        system.field_type.as_ref().map(|f| f.arguments.clone()),
        Some(vec![
            "0".to_string(),
            "2".to_string(),
            "1".to_string(),
            "0".to_string(),
            "0".to_string(),
            "0".to_string()
        ])
    );
    assert_eq!(system.glass_catalogs, ["SCHOTT", "HOYA", "OHARA"]);
    assert_eq!(system.extra_lines, ["VERS 240823", "CUSTOM_SYS_TAG 42"]);
    assert_eq!(system.surfaces[0].comment.as_deref(), Some("Object Plane"));
    assert_eq!(system.surfaces[1].comment.as_deref(), Some("Front Crown Singlet"));
    assert!(system.surfaces[2].is_stop);
    assert_eq!(system.surfaces[2].comment.as_deref(), Some("Stop and Rear Surface"));
    // Two object-height fields with an x coordinate.
    assert_eq!(system.fields.len(), 2);
    assert_eq!(system.fields[1].x, 2.5);
    assert_eq!(system.fields[1].y, 3.5);
    let reread = common::round_trip(&system);
    assert_eq!(reread.extra_lines, system.extra_lines);
}

#[test]
fn a_model_built_by_hand_writes_text_that_reads_back() {
    use taffeta_io::model::{
        FormatCoordinateBreak, FormatField, FormatFieldType, FormatGlass, FormatSurface, FormatWavelength, SurfaceType,
    };

    let mut system = FormatOpticalSystem {
        name: "hand built".to_string(),
        entrance_pupil_diameter_mm: Some(12.0),
        f_number: None,
        field_type: Some(FormatFieldType {
            kind: taffeta_io::model::FieldType::Angle,
            arguments: Vec::new(),
        }),
        fields: vec![FormatField { x: 0.0, y: 0.0 }, FormatField { x: 0.0, y: 5.0 }],
        wavelengths: vec![FormatWavelength {
            nanometres: 587.5618,
            weight: 1.0,
        }],
        primary_wavelength: Some(0),
        glass_catalogs: vec!["SCHOTT".to_string()],
        ..FormatOpticalSystem::default()
    };
    let mut first = FormatSurface::new(0);
    first.thickness_mm = f64::INFINITY;
    let mut lens = FormatSurface::new(1);
    lens.surface_type = SurfaceType::EvenAsphere;
    lens.set_radius_mm(50.0);
    lens.thickness_mm = 4.0;
    lens.semi_diameter_mm = 6.0;
    lens.glass = Some(FormatGlass::new("N-BK7"));
    lens.parameters.insert(1, 1.5e-5);
    lens.parameters.insert(2, -2.25e-8);
    lens.aperture = Some(taffeta_core::Aperture::circular(5.5));
    let mut bend = FormatSurface::new(2);
    bend.surface_type = SurfaceType::CoordinateBreak;
    bend.coordinate_break = Some(FormatCoordinateBreak {
        decenter_x_mm: 1.5,
        tilt_x_deg: 30.0,
        ..FormatCoordinateBreak::default()
    });
    let mut image = FormatSurface::new(3);
    image.is_stop = true;
    system.surfaces = vec![first, lens, bend, image];

    let reread = common::round_trip(&system);
    assert_eq!(reread.surfaces[1].parameters, system.surfaces[1].parameters);
    assert_eq!(reread.surfaces[2].coordinate_break, system.surfaces[2].coordinate_break);
    assert!(reread.surfaces[0].thickness_mm.is_infinite());
}

#[test]
fn an_extended_asphere_built_by_hand_round_trips_its_terms() {
    use taffeta_io::model::{FormatExtendedAsphere, FormatSurface, SurfaceType};

    let mut system = FormatOpticalSystem::default();
    let mut surface = FormatSurface::new(0);
    surface.surface_type = SurfaceType::ExtendedAsphere;
    surface.curvature_per_mm = 0.02;
    surface.extended_asphere = Some(FormatExtendedAsphere {
        even_coefficients: vec![1.5e-5, -2.25e-8],
        odd_coefficients: vec![0.0, 3.0e-7],
    });
    system.surfaces.push(surface);
    let text = zmx::write(&system);
    assert!(text.contains("  TYPE XOSPHERE\n"), "{text}");
    assert!(text.contains("  XDAT 4 "), "{text}");
    let reread = common::round_trip(&system);
    assert_eq!(reread.surfaces[0].extended_asphere, system.surfaces[0].extended_asphere);
}

#[test]
fn a_polygonal_aperture_is_written_as_its_covering_circle() {
    // The one documented loss of the writer: a .zmx file has no polygon
    // aperture record.
    let mut system = FormatOpticalSystem::default();
    let mut surface = taffeta_io::model::FormatSurface::new(0);
    surface.aperture = Some(taffeta_core::Aperture::polygon(vec![
        (-3.0, -2.0),
        (3.0, -2.0),
        (3.0, 2.0),
        (-3.0, 2.0),
    ]));
    system.surfaces.push(surface);
    let text = zmx::write(&system);
    assert!(text.contains("  CLAP 0 3.605551275463989\n"), "{text}");
    let reread = zmx::read(&text).expect("written text reads");
    match &reread.surfaces[0].aperture.as_ref().expect("aperture").shape {
        taffeta_core::aperture::ApertureShape::Circular { radius_mm } => {
            common::assert_near(*radius_mm, 3.605_551_275_463_989, 1e-12);
        }
        other => panic!("expected a circle, got {other:?}"),
    }
}
