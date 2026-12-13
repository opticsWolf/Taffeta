// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! A single-byte (ISO-8859-1 / Windows-1252) `.zmx` file, as older OpticStudio
//! versions and catalogue downloads write it.
//!
//! The fixture `asphere_iso_8859_1.zmx` was written for this test suite: an
//! invented even asphere laid out like an OpticStudio catalogue dump (`COAT`,
//! `FLAP`, `PARM`, 24 `WAVM` slots, bookkeeping records), with `Ø`, `µ`, `°`,
//! `±`, `ö` and `ß` in its name so that a wrong decoder shows up as a wrong
//! string rather than passing silently.

mod common;

use taffeta_core::aperture::ApertureShape;

const ASPHERE_LATIN1: &[u8] = include_bytes!("fixtures/asphere_iso_8859_1.zmx");

#[test]
fn the_fixture_really_is_single_byte() {
    // Ø is 0xD8 in ISO-8859-1; in UTF-8 it would be the two bytes C3 98.
    assert!(ASPHERE_LATIN1.contains(&0xD8));
    assert!(!ASPHERE_LATIN1.windows(2).any(|pair| pair == [0xC3, 0x98]));
}

#[test]
fn a_latin1_catalogue_dump_decodes_and_reads() {
    let system = common::parse(ASPHERE_LATIN1);
    assert_eq!(
        system.name,
        "Test asphere Ø20 mm, f=20 mm, 0.78 µm, tilt 0°, ±1 %, Größe"
    );
    assert_eq!(system.surfaces.len(), 4);
    let front = &system.surfaces[1];
    assert_eq!(front.comment.as_deref(), Some("Test asphere, Ø20 mm"));
    assert_eq!(front.coating.as_deref(), Some("AR-NIR"));
    assert_eq!(front.surface_type, taffeta_io::model::SurfaceType::EvenAsphere);
    common::assert_near(front.parameters[&2], 2.5e-5, 1e-19);
    common::assert_near(front.parameters[&4], -2.0e-10, 1e-24);
    // FLAP 0 10.0 0: a clear aperture whose radius follows the ray footprint.
    assert!(front.aperture_is_floating);
    assert_eq!(
        common::aperture_shape(front),
        Some(ApertureShape::Circular { radius_mm: 10.0 })
    );
    common::round_trip(&system);
}
