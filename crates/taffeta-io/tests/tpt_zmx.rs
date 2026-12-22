// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The `.zmx` tests of tpt-optics, ported to the format-neutral model.
//!
//! Source: `tpt-optics @ 2169dbe7`, `crates/tpt-optics-io/src/zmx.rs`
//! (MIT OR Apache-2.0), 29 tests. Twenty-six are ported here. Three are not:
//! `converts_to_sequential_and_traces`, `from_sequential_round_trip` and
//! `unknown_glass_error_suggests_a_near_miss` need a tracer, a sequential
//! system or a glass catalog, and conversion into a traceable system is a later
//! step; the other six that used `to_sequential` are adapted to the model, where
//! the same recorded facts are visible.

mod common;

use taffeta_io::model::{FormatGlass, FormatSurface, SurfaceType};
use taffeta_io::{FormatParseError, zmx};

/// The sample document of tpt's `parses_sample` test, unchanged.
const SAMPLE: &str = "\
MODE SEQ
NAME singlet test
! a comment
SURF
CURV 0 0 0 0 0 0 0 0 0
DISZ INFINITY
SURF
STOP
DIAM 12.5
CURV 0.01 0 0 0 0 0 0 0 0
GLAS N-BK7 0 0 0 0
CONI 0.0
DISZ 5.0
SURF
DIAM 12.0
CURV -0.01 0 0 0 0 0 0 0 0
GLAS AIR
DISZ 95.0
SURF
CURV 0 0 0 0 0 0 0 0 0
DISZ 0
";

#[test]
fn parses_sample() {
    let system = common::parse(SAMPLE.as_bytes());
    assert_eq!(system.name, "singlet test");
    assert_eq!(system.surfaces.len(), 4);
    common::assert_near(system.surfaces[1].curvature_per_mm, 0.01, 0.0);
    common::assert_near(system.surfaces[1].thickness_mm, 5.0, 0.0);
    assert_eq!(
        system.surfaces[1].glass.as_ref().map(|g| g.name.as_str()),
        Some("N-BK7")
    );
    assert!(system.surfaces[1].is_stop);
    assert!(system.surfaces[0].thickness_mm.is_infinite());
    // `GLAS AIR` is air, so the surface has no glass at all.
    assert!(system.surfaces[2].glass.is_none());
    // Zero solve fields are not a solve: nothing to preserve, nothing to warn
    // about.
    assert!(system.surfaces.iter().all(|s| s.solves.is_empty()));
    assert!(system.warnings.is_empty(), "{:?}", system.warnings);
    // The comment is a record this reader does not read, kept for the writer.
    assert_eq!(system.extra_lines, ["! a comment"]);
}

#[test]
fn round_trip_preserves() {
    let system = common::parse(SAMPLE.as_bytes());
    let reread = common::round_trip(&system);
    assert_eq!(reread.name, system.name);
}

#[test]
fn rejects_garbage_numbers() {
    let error = common::parse_error(b"MODE SEQ\nSURF\nCURV abc\n");
    assert_eq!(
        error,
        FormatParseError::InvalidFloat {
            line: 3,
            operand: "CURV",
            token: "abc".to_string()
        }
    );
}

#[test]
fn rejects_non_sequential_mode() {
    let error = common::parse_error(b"MODE NSC\n");
    assert!(error.to_string().contains("SEQ"), "{error}");
}

#[test]
fn glass_names_are_kept_verbatim_and_not_resolved() {
    // tpt resolves the name against a catalog and fails on an unknown one. This
    // crate keeps the name, because resolving materials is a later step; what
    // matters here is that the name is not silently dropped or mangled.
    let system = common::parse(b"MODE SEQ\nSURF\nCURV 0\nDISZ 5\nSURF\nGLAS UNOBTAINIUM 0 0 0 0\nDISZ 5\nSURF\n");
    assert_eq!(
        system.surfaces[1].glass.as_ref().map(|g| g.name.as_str()),
        Some("UNOBTAINIUM")
    );
    let reread = common::round_trip(&system);
    assert_eq!(reread.surfaces[1].glass, system.surfaces[1].glass);
}

#[test]
fn curv_is_read_as_curvature_in_inverse_millimetres() {
    // CURV 0.02 mm⁻¹ is R = 50 mm.
    let system = common::parse(b"MODE SEQ\nSURF\nCURV 0.02\n");
    common::assert_close(system.surfaces[0].curvature_per_mm, 0.02);
    common::assert_close(system.surfaces[0].radius_mm(), 50.0);
}

#[test]
fn asphere_terms_follow_the_unit_exponent_rule() {
    // z = a·r² with z and r in inches: in millimetres a_mm = a·25.4⁻¹.
    let inches = common::parse(b"MODE SEQ\nUNIT IN\nSURF 0\nTYPE EVENASPH\nPARM 1 1\n");
    common::assert_close(inches.surfaces[0].parameters[&1], 25.4_f64.powi(-1));
    // The same coefficient in a metre file: a_mm = a·1000⁻¹.
    let metres = common::parse(b"MODE SEQ\nUNIT M\nSURF 0\nTYPE EVENASPH\nPARM 1 1\n");
    common::assert_close(metres.surfaces[0].parameters[&1], 1000_f64.powi(-1));
    // And z = a·r² keeps its value: a·r² in inches equals a_mm·(r·25.4)².
    let radius_mm = 6.0_f64;
    let sag_in = 1.0 * (radius_mm / 25.4).powi(2);
    let sag_mm = inches.surfaces[0].parameters[&1] * radius_mm.powi(2);
    common::assert_close(sag_mm, sag_in * 25.4);
}

#[test]
fn surface_name_inside_surf_block() {
    let system = common::parse(b"MODE SEQ\nNAME lens\nSURF\nNAME front\nCURV 0\nSURF\n");
    assert_eq!(system.name, "lens");
    assert_eq!(system.surfaces[0].name.as_deref(), Some("front"));
}

#[test]
fn mirror_marks_the_surface() {
    // tpt checked that a mirror keeps the ray in its medium; without a tracer,
    // what is left to check is that the surface is recorded as a mirror.
    let text =
        "MODE SEQ\nSURF\nDISZ INFINITY\nSURF\nGLAS N-BK7 0 0 0 0\nDISZ 5\nSURF\nGLAS MIRROR\nDISZ 5\nSURF\nDISZ 0\n";
    let system = common::parse(text.as_bytes());
    assert!(!system.surfaces[1].is_mirror());
    assert!(system.surfaces[2].is_mirror());
    assert_eq!(
        system.surfaces[2].glass.as_ref().map(|g| g.name.as_str()),
        Some("MIRROR")
    );
    // A mirror keeps the glass it reflects inside: the next surface still says
    // what the file says, and nothing is rewritten.
    common::round_trip(&system);
}

#[test]
fn even_asphere_coefficients_are_read_from_parm() {
    // PARM k is the coefficient of r^(2k), so PARM 1 is the r² term and PARM
    // 2 the r⁴ term.
    let system = common::parse(b"MODE SEQ\nSURF\nTYPE EVENASPH\nCURV 0.01\nPARM 1 0.5\nPARM 2 -2e-4\n");
    let coefficients = system.surfaces[0].even_asphere_coefficients();
    assert_eq!(coefficients[0], 0.5);
    assert_eq!(coefficients[1], -2e-4);
    assert_eq!(coefficients[2..], [0.0; 6]);
}

#[test]
fn unknown_surface_type_is_an_error() {
    let error = common::parse_error(b"MODE SEQ\nSURF\nTYPE TOROIDALX\nCURV 0.01\n");
    assert!(
        matches!(error, FormatParseError::UnsupportedSurfaceType { line: 3, .. }),
        "{error}"
    );
}

#[test]
fn curv_solve_fields_are_not_asphere_terms() {
    // CURV 0.01 0 0 1 0 0: the extra fields are solve and pickup settings and
    // must not become surface parameters. They are preserved verbatim, and
    // flagged, because they change how the design is evaluated.
    let system = common::parse(b"MODE SEQ\nSURF\nCURV 0.01 0 0 1 0 0\n");
    assert!(system.surfaces[0].parameters.is_empty());
    assert_eq!(system.surfaces[0].even_asphere_coefficients(), [0.0; 8]);
    assert_eq!(system.surfaces[0].solves.curvature, ["0", "0", "1", "0", "0"]);
    assert_eq!(system.warnings.len(), 1, "{:?}", system.warnings);
    assert_eq!(system.warnings[0].kind, taffeta_io::WarningKind::SolveNotInterpreted);
}

#[test]
fn unit_inches_scales_lengths_and_curvature() {
    // One inch lens: R = 2 in (curvature 0.5 in⁻¹), 0.25 in thick, 1 in
    // semi-diameter.
    let system = common::parse(b"MODE SEQ\nUNIT IN\nSURF\nCURV 0.5\nDISZ 0.25\nDIAM 1\n");
    let surface = &system.surfaces[0];
    common::assert_close(surface.curvature_per_mm, 0.5 / 25.4);
    common::assert_close(surface.thickness_mm, 0.25 * 25.4);
    common::assert_close(surface.semi_diameter_mm, 25.4);
}

#[test]
fn unit_inches_scales_asphere_coefficients_to_mm() {
    let system = common::parse(b"MODE SEQ\nUNIT IN\nSURF\nTYPE EVENASPH\nPARM 1 2.0\n");
    common::assert_close(system.surfaces[0].parameters[&1], 2.0 / 25.4_f64);
}

#[test]
fn unit_after_a_surface_is_an_error() {
    let error = common::parse_error(b"MODE SEQ\nSURF\nUNIT IN\n");
    assert_eq!(error, FormatParseError::UnitAfterSurface { line: 3 }, "{error}");
}

#[test]
fn unknown_unit_is_an_error() {
    let error = common::parse_error(b"MODE SEQ\nUNIT FURLONGS\nSURF\n");
    assert!(
        matches!(error, FormatParseError::UnsupportedUnit { line: 2, .. }),
        "{error}"
    );
}

#[test]
fn quoted_names_and_glasses_are_unquoted() {
    let system = common::parse(b"MODE SEQ\nNAME \"my lens\"\nSURF\nGLAS \"N-BK7\" 0 0 0 0\nCURV 0\n");
    assert_eq!(system.name, "my lens");
    assert_eq!(
        system.surfaces[0].glass.as_ref().map(|g| g.name.as_str()),
        Some("N-BK7")
    );
}

#[test]
fn standard_surface_type_is_accepted() {
    let system = common::parse(b"MODE SEQ\nSURF\nTYPE STANDARD\nCURV 0.01\n");
    assert_eq!(system.surfaces.len(), 1);
    assert_eq!(system.surfaces[0].surface_type, SurfaceType::Standard);
}

#[test]
fn nonzero_parameter_is_an_error() {
    let error = common::parse_error(b"MODE SEQ\nSURF\nPARM 2 0.25\n");
    assert!(
        matches!(error, FormatParseError::UnsupportedParameter { line: 3, .. }),
        "{error}"
    );
}

#[test]
fn asphere_coefficients_survive_write_and_parse_exactly() {
    // The coefficients of tpt's test: writing with a fixed number of decimals
    // used to change them.
    let mut surface = FormatSurface::new(0);
    surface.surface_type = SurfaceType::EvenAsphere;
    surface.curvature_per_mm = 10.0;
    let coefficients = [
        1.234_567_890_123_45e-9,
        -3.141_592_653_589_79e-6,
        0.0,
        0.0,
        0.0,
        0.0,
        2.5e-14,
        1.0 / 3.0,
    ];
    for (index, coefficient) in coefficients.iter().enumerate() {
        surface.parameters.insert(index + 1, *coefficient);
    }
    let mut system = taffeta_io::model::FormatOpticalSystem::default();
    system.surfaces.push(surface);
    let reread = common::round_trip(&system);
    assert_eq!(reread.surfaces[0].even_asphere_coefficients(), coefficients);
}

#[test]
fn written_text_has_no_blank_lines() {
    let system = common::parse(b"MODE SEQ\nNAME t\nSURF\nSTOP\nCURV 0.01\nDISZ 5\n");
    let text = zmx::write(&system);
    assert!(!text.contains("\n\n"), "{text:?}");
    assert_eq!(zmx::read(&text), Ok(system));
}

#[test]
fn mirror_is_written_as_glas_mirror() {
    let mut surface = FormatSurface::new(1);
    surface.glass = Some(FormatGlass::new("MIRROR"));
    let mut system = taffeta_io::model::FormatOpticalSystem::default();
    system.surfaces.push(surface);
    let text = zmx::write(&system);
    assert!(text.contains("  GLAS MIRROR\n"), "{text}");
    let reread = zmx::read(&text).expect("written text reads");
    assert!(reread.surfaces[0].is_mirror());
}

#[test]
fn glass_hints_accept_a_decimal_comma() {
    let glass = FormatGlass {
        name: "___BLANK".to_string(),
        arguments: vec![
            "1".to_string(),
            "0".to_string(),
            "1,5168".to_string(),
            "64.2".to_string(),
        ],
    };
    assert_eq!(glass.index_hint(), Some(1.5168));
    assert_eq!(glass.abbe_hint(), Some(64.2));
}

#[test]
fn glass_index_hint_survives_export_exactly() {
    // Writing the index with six decimals used to change its value.
    let mut surface = FormatSurface::new(1);
    surface.glass = Some(FormatGlass {
        name: "N-BK7".to_string(),
        arguments: vec![
            "0".to_string(),
            "0".to_string(),
            "1.5168123456789".to_string(),
            "64.17".to_string(),
        ],
    });
    let mut system = taffeta_io::model::FormatOpticalSystem::default();
    system.surfaces.push(surface);
    let reread = common::round_trip(&system);
    let glass = reread.surfaces[0].glass.as_ref().expect("glass");
    assert_eq!(glass.index_hint(), Some(1.516_812_345_678_9));
    assert_eq!(glass.abbe_hint(), Some(64.17));
}

#[test]
fn utf8_bom_is_ignored() {
    let system = common::parse(b"\xEF\xBB\xBFMODE SEQ\nSURF\nCURV 0.01\n");
    assert_eq!(system.surfaces.len(), 1);
    assert!(system.name.is_empty());
}

#[test]
fn non_finite_curvature_is_rejected() {
    for bad in ["nan", "inf", "-inf", "1e999"] {
        let text = format!("MODE SEQ\nSURF\nCURV {bad}\n");
        let error = zmx::read(&text).expect_err("a non-finite curvature is an error");
        assert!(
            matches!(error, FormatParseError::NonFiniteNumber { line: 3, .. }),
            "accepted CURV {bad}: {error}"
        );
    }
}

#[test]
fn infinite_object_thickness_is_kept() {
    // tpt rejected an infinite gap before the last surface in `to_sequential`,
    // because a ray cannot cross it. The model keeps the number and the writer
    // writes the word back.
    let system = common::parse(b"MODE SEQ\nSURF\nDISZ INFINITY\nSURF\nDISZ 5\n");
    assert!(system.surfaces[0].thickness_mm.is_infinite());
    let text = zmx::write(&system);
    assert!(text.contains("  DISZ INFINITY\n"), "{text}");
    assert_eq!(zmx::read(&text), Ok(system));
}

#[test]
fn xosphere_xdat_normalises_to_even_and_odd_terms_and_round_trips() {
    // XDAT 2 is the normalisation radius 2 mm; terms 3.. are powers r¹, r²,
    // r³ and r⁴ of (r / Rn). A coefficient of 0.064 in `(r/2)⁴` is 0.064/16 =
    // 0.004 in `r⁴`, and 0.008 in `(r/2)³` is 0.001 in `r³`.
    let system = common::parse(
        b"MODE SEQ\nUNIT MM\nSURF 0\nTYPE XOSPHERE\nCURV 0.02\n\
          XDAT 1 4\nXDAT 2 2\nXDAT 3 0\nXDAT 4 0.016\nXDAT 5 0.008\nXDAT 6 0.064\n",
    );
    let surface = &system.surfaces[0];
    assert_eq!(surface.surface_type, SurfaceType::ExtendedAsphere);
    let extended = surface.extended_asphere.as_ref().expect("extended terms");
    assert_eq!(extended.even_coefficients.len(), 2);
    common::assert_close(extended.even_coefficients[0], 0.004);
    common::assert_close(extended.even_coefficients[1], 0.004);
    assert_eq!(extended.odd_coefficients.len(), 2);
    common::assert_close(extended.odd_coefficients[0], 0.0);
    common::assert_close(extended.odd_coefficients[1], 0.001);
    let reread = common::round_trip(&system);
    assert_eq!(reread.surfaces[0].extended_asphere, surface.extended_asphere);
}

#[test]
fn xasphere_xdat_terms_are_even_powers() {
    // XASPHERE XDAT terms 3.. are r², r⁴, … rather than consecutive powers.
    let system = common::parse(
        b"MODE SEQ\nUNIT MM\nSURF 0\nTYPE XASPHERE\nCURV 0.02\n\
          XDAT 1 2\nXDAT 2 1\nXDAT 3 0.004\nXDAT 4 0.0005\n",
    );
    let extended = system.surfaces[0].extended_asphere.as_ref().expect("extended terms");
    assert_eq!(extended.even_coefficients, [0.004, 0.0005]);
    assert!(extended.odd_coefficients.is_empty());
    common::round_trip(&system);
}

#[test]
fn xasphere_parm_alias_uses_the_zemax_ordering() {
    let system = common::parse(b"MODE SEQ\nSURF 0\nTYPE XASPHERE\nPARM 1 0.001\nPARM 2 2e-6\n");
    let extended = system.surfaces[0].extended_asphere.as_ref().expect("extended terms");
    assert_eq!(extended.even_coefficients, [0.001, 2e-6]);
    assert!(extended.odd_coefficients.is_empty());
    common::round_trip(&system);
}

#[test]
fn xdat_needs_an_extended_asphere_surface() {
    let error = common::parse_error(b"MODE SEQ\nSURF 0\nTYPE STANDARD\nXDAT 3 0.1\n");
    assert!(
        matches!(error, FormatParseError::UnsupportedParameter { line: 4, .. }),
        "{error}"
    );
    assert!(error.to_string().contains("XDAT"), "{error}");
}
