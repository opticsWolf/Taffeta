// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! What a reader must refuse, and the line it refuses on.
//!
//! The policy is tpt-optics': a record that would change the traced geometry and
//! that this crate does not model is an error, never a silent drop. The line
//! numbers here are 1-based and are the whole point: a user has to find the
//! record in a file with hundreds of surfaces.

mod common;

use taffeta_io::text::{self, DecodeError};
use taffeta_io::{FormatParseError, zmx};

#[test]
fn an_invalid_number_names_the_line_and_the_operand() {
    let error = common::parse_error(b"MODE SEQ\nSURF 0\nCURV abc\n");
    assert_eq!(
        error,
        FormatParseError::InvalidFloat {
            line: 3,
            operand: "CURV",
            token: "abc".to_string()
        },
        "{error}"
    );
    assert_eq!(
        error.to_string(),
        "Line 3: invalid floating-point number 'abc' for operand 'CURV'"
    );
}

#[test]
fn an_invalid_integer_names_the_line_and_the_operand() {
    let error = common::parse_error(b"MODE SEQ\nSURF one\n");
    assert_eq!(
        error,
        FormatParseError::InvalidInteger {
            line: 2,
            operand: "SURF",
            token: "one".to_string()
        },
        "{error}"
    );
}

#[test]
fn a_missing_value_names_the_operand() {
    let error = common::parse_error(b"SURF 0\nCURV\n");
    assert_eq!(
        error,
        FormatParseError::MissingOperandValue {
            line: 2,
            operand: "CURV"
        },
        "{error}"
    );
}

#[test]
fn a_non_finite_number_is_refused() {
    for bad in ["nan", "inf", "-inf", "1e999"] {
        let text = format!("MODE SEQ\nSURF\nCURV {bad}\n");
        let error = common::parse_error(text.as_bytes());
        assert!(
            matches!(
                error,
                FormatParseError::NonFiniteNumber {
                    line: 3,
                    operand: "CURV",
                    ..
                }
            ),
            "accepted CURV {bad}: {error}"
        );
    }
}

#[test]
fn an_unknown_surface_type_is_an_error() {
    let error = common::parse_error(b"MODE SEQ\nSURF 0\nTYPE TOROIDALX\nCURV 0.01\n");
    assert_eq!(
        error,
        FormatParseError::UnsupportedSurfaceType {
            line: 3,
            surface_type: "TOROIDALX".to_string()
        },
        "{error}"
    );
}

#[test]
fn a_grating_parameter_the_reader_cannot_place_is_an_error() {
    // `PARM 1` and `PARM 2` of a `DGRATING` surface are its line density and
    // its order. A third parameter would change the traced geometry, so it is
    // refused rather than dropped.
    let error =
        common::parse_error(b"MODE SEQ\nUNIT MM\nSURF 1\nTYPE DGRATING\nPARM 1 0.2\nPARM 2 -1\nPARM 3 5\nCURV 0\n");
    assert!(
        matches!(error, FormatParseError::UnsupportedParameter { line: 7, .. }),
        "{error}"
    );
    assert!(error.to_string().contains("DGRATING"), "{error}");
}

#[test]
fn a_grating_without_a_density_or_an_order_is_an_error() {
    // Half a grating is not a plane: without `PARM 2` there is no order to
    // trace, and without `PARM 1` no lines to diffract off.
    let no_order = common::parse_error(b"MODE SEQ\nUNIT MM\nSURF 1\nTYPE DGRATING\nPARM 1 0.2\n");
    assert!(
        matches!(no_order, FormatParseError::UnsupportedParameter { line: 5, .. }),
        "{no_order}"
    );
    assert!(no_order.to_string().contains("PARM 2"), "{no_order}");
    let no_density = common::parse_error(b"MODE SEQ\nUNIT MM\nSURF 1\nTYPE DGRATING\nPARM 2 -1\n");
    assert!(no_density.to_string().contains("PARM 1"), "{no_density}");
    // A density of zero is no grating, and a fractional order is not an order.
    let zero_density = common::parse_error(b"MODE SEQ\nUNIT MM\nSURF 1\nTYPE DGRATING\nPARM 1 0\nPARM 2 -1\n");
    assert!(zero_density.to_string().contains("positive"), "{zero_density}");
    let fractional_order = common::parse_error(b"MODE SEQ\nUNIT MM\nSURF 1\nTYPE DGRATING\nPARM 1 0.2\nPARM 2 -0.5\n");
    assert!(
        fractional_order.to_string().contains("whole number"),
        "{fractional_order}"
    );
}

#[test]
fn a_non_zero_parameter_on_a_standard_surface_is_an_error() {
    let error = common::parse_error(b"MODE SEQ\nSURF\nPARM 2 0.25\n");
    assert!(
        matches!(error, FormatParseError::UnsupportedParameter { line: 3, .. }),
        "{error}"
    );
    assert!(error.to_string().contains("EVENASPH"), "{error}");
}

#[test]
fn a_zero_parameter_on_a_standard_surface_is_ignored() {
    let system = common::parse(b"MODE SEQ\nSURF 0\nPARM 1 0\nCURV 0.01\n");
    assert!(system.surfaces[0].parameters.is_empty());
}

#[test]
fn an_asphere_parameter_index_out_of_range_is_an_error() {
    let error = common::parse_error(b"MODE SEQ\nSURF 0\nTYPE EVENASPH\nPARM 9 0.5\n");
    assert!(
        matches!(error, FormatParseError::UnsupportedParameter { line: 4, .. }),
        "{error}"
    );
    assert!(error.to_string().contains("1 to 8"), "{error}");
}

#[test]
fn a_coordinate_break_parameter_out_of_range_is_an_error() {
    let error = common::parse_error(b"MODE SEQ\nSURF 0\nTYPE COORDBRK\nPARM 7 1\n");
    assert!(
        matches!(error, FormatParseError::UnsupportedParameter { line: 4, .. }),
        "{error}"
    );
    assert!(error.to_string().contains("COORDBRK"), "{error}");
}

#[test]
fn the_terms_of_a_zernike_surface_are_rescaled() {
    // PARM 1 is the r^2 coefficient, in 1/cm; XDAT 2 the normalisation radius
    // and XDAT 6 a sag, both in cm.
    let system =
        common::parse(b"MODE SEQ\nUNIT CM\nSURF 0\nTYPE SZERNSAG\nPARM 1 0.5\nXDAT 1 4\nXDAT 2 2\nXDAT 6 0.1\n");
    common::assert_near(system.surfaces[0].parameters[&1], 0.05, 1e-12);
    common::assert_near(system.surfaces[0].extra_data[&2], 20.0, 1e-12);
    common::assert_near(system.surfaces[0].extra_data[&6], 1.0, 1e-12);
}

#[test]
fn a_parameter_without_a_meaning_is_an_error() {
    let error = common::parse_error(b"MODE SEQ\nUNIT MM\nSURF 0\nTYPE PARAXIAL\nPARM 1 50\nPARM 7 0.5\n");
    assert!(
        matches!(error, FormatParseError::UnsupportedParameter { line: 6, .. }),
        "{error}"
    );
    assert!(error.to_string().contains("PARM 7"), "{error}");
}

#[test]
fn a_spider_aperture_is_unsupported() {
    let error = common::parse_error(b"MODE SEQ\nSURF 0\nSPID 0.1 4 0\n");
    assert_eq!(
        error,
        FormatParseError::UnsupportedAperture {
            line: 3,
            operand: "SPID"
        },
        "{error}"
    );
}

#[test]
fn an_ignored_surface_is_an_error() {
    // The seventh field of HIDE is "Ignore This Surface", which removes the
    // surface from the trace.
    let error = common::parse_error(b"MODE SEQ\nSURF 0\nHIDE 0 0 0 0 0 0 1 0 0 0\n");
    assert_eq!(error, FormatParseError::IgnoredSurface { line: 3 }, "{error}");
    // The same record with the flag clear only adds to the preserved lines.
    let system = common::parse(b"MODE SEQ\nSURF 0\nHIDE 0 0 0 0 0 0 0 0 0 0\n");
    assert_eq!(system.surfaces[0].extra_lines, ["HIDE 0 0 0 0 0 0 0 0 0 0"]);
}

#[test]
fn a_surface_index_that_does_not_increase_is_an_error() {
    let error = common::parse_error(b"MODE SEQ\nSURF 1\nCURV 0\nSURF 1\nCURV 0\n");
    assert_eq!(
        error,
        FormatParseError::InvalidSurfaceIndex { line: 4, index: 1 },
        "{error}"
    );
}

#[test]
fn a_non_sequential_file_is_an_error() {
    let error = common::parse_error(b"MODE NSC\n");
    assert!(
        matches!(error, FormatParseError::UnsupportedMode { line: 1, .. }),
        "{error}"
    );
    assert!(error.to_string().contains("SEQ"), "{error}");
}

#[test]
fn a_record_outside_a_surface_block_is_a_syntax_error() {
    let error = common::parse_error(b"MODE SEQ\nCURV 0.01\n");
    assert!(
        matches!(&error, FormatParseError::SyntaxError { line: 2, operand, .. } if operand == "CURV"),
        "{error}"
    );
}

#[test]
fn a_file_without_surfaces_is_an_error() {
    assert_eq!(zmx::read(""), Err(FormatParseError::NoSurfaces));
    assert_eq!(
        taffeta_io::zmx::read("MODE SEQ\nUNIT MM\nNAME nothing here\n"),
        Err(FormatParseError::NoSurfaces)
    );
}

#[test]
fn a_text_error_is_carried_by_the_format_error() {
    // An odd number of bytes after a UTF-16 byte-order mark.
    let bytes = [0xFF, 0xFE, 0x41, 0x00, 0x42];
    let error = text::decode(&bytes).expect_err("odd UTF-16 length");
    assert_eq!(error, DecodeError::OddUtf16Length);
    let format_error = FormatParseError::from(error);
    assert_eq!(
        format_error.to_string(),
        "Failed to decode text: UTF-16 text has an odd number of bytes"
    );
}

#[test]
fn junk_never_panics() {
    // Ported from OpticsLab's fuzz robustness test: malformed input must come
    // back as an error, never as a panic.
    let inputs: [&[u8]; 8] = [
        b"",
        b"\x00\x01\x02\x03",
        b"SURF",
        b"SURF 0\nCURV",
        b"MODE\n",
        b"UNIT\n",
        b"ENPD abc\nSURF 0\n",
        b"! only a comment\n",
    ];
    for bytes in inputs {
        let text = text::decode(bytes).expect("decodes");
        // Either answer is fine; the test is that it returns.
        let _ = zmx::read(&text);
    }
    // A truncated real file must not panic either.
    let truncated: &[u8] = &include_bytes!("fixtures/lens1.zmx")[..64];
    let text = text::decode(truncated).expect("decodes");
    let _ = zmx::read(&text);
}
