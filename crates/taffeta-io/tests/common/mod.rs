// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
#![allow(dead_code)]
//! Shared helpers for the `taffeta-io` integration tests.
//!
//! Fixtures are read through the byte path (`text::decode` then `zmx::read`),
//! which is what a caller with a file on disk does, because several of the real
//! files are UTF-16.

use taffeta_core::aperture::ApertureShape;
use taffeta_io::model::{FormatOpticalSystem, FormatSurface};
use taffeta_io::{zmx, FormatParseError};

/// Decode and read a fixture, panicking with the error if it does not parse.
pub fn parse(bytes: &[u8]) -> FormatOpticalSystem {
    let text = taffeta_io::text::decode(bytes).expect("fixture decodes as text");
    zmx::read(&text).unwrap_or_else(|error| panic!("fixture reads: {error}"))
}

/// Decode and read a fixture, panicking if it parses.
pub fn parse_error(bytes: &[u8]) -> FormatParseError {
    let text = taffeta_io::text::decode(bytes).expect("fixture decodes as text");
    match zmx::read(&text) {
        Ok(system) => panic!(
            "fixture was expected to fail but read {} surfaces",
            system.surfaces.len()
        ),
        Err(error) => error,
    }
}

/// Read the text a system is written as, and assert it reads back equal.
pub fn round_trip(system: &FormatOpticalSystem) -> FormatOpticalSystem {
    let text = zmx::write(system);
    let reread = zmx::read(&text).unwrap_or_else(|error| panic!("written text reads: {error}\n{text}"));
    assert_eq!(reread, *system, "round trip changed the model\n{text}");
    reread
}

/// Assert a value agrees with the one a file wrote, to the precision the file
/// gives.
#[track_caller]
pub fn assert_near(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "expected {expected} +/- {tolerance}, got {actual}"
    );
}

/// Assert two lengths agree to a relative 1e-12, which is far below what any
/// file writes but far above the rounding of a unit conversion.
#[track_caller]
pub fn assert_close(actual: f64, expected: f64) {
    let scale = expected.abs().max(actual.abs()).max(1.0);
    assert!(
        (actual - expected).abs() <= 1e-12 * scale,
        "expected {expected}, got {actual}"
    );
}

/// The shape of a surface's clear aperture, if it has one.
pub fn aperture_shape(surface: &FormatSurface) -> Option<ApertureShape> {
    surface.aperture.as_ref().map(|aperture| aperture.shape.clone())
}
