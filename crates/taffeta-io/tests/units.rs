// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! `UNIT` is applied, not merely accepted.
//!
//! OpticsLab parsed `UNIT` and then ignored it, so a centimetre, metre or inch
//! file read as a millimetre one and gave silently wrong geometry. These tests
//! are the regression: the four fixtures describe the same lens in MM, CM, M and
//! IN, and must give the same model (mm and nm).

mod common;

use taffeta_io::model::FormatOpticalSystem;
use taffeta_io::zmx;

const UNIT_MM: &str = include_str!("fixtures/unit_mm.zmx");
const UNIT_CM: &str = include_str!("fixtures/unit_cm.zmx");
const UNIT_M: &str = include_str!("fixtures/unit_m.zmx");
const UNIT_IN: &str = include_str!("fixtures/unit_in.zmx");

/// The curvature, thickness and asphere terms the millimetre file gives.
const CURVATURE: f64 = 0.02;
const THICKNESS: f64 = 5.0;
/// `PARM 1`: the coefficient of r², in mm.
const R2: f64 = 1.5e-5;
/// `PARM 2`: the coefficient of r⁴, in mm.
const R4: f64 = -2.25e-8;

/// Compare two systems that differ only in the unit they were written in.
#[track_caller]
fn assert_same_lens(inch_or_metric: &FormatOpticalSystem, millimetres: &FormatOpticalSystem) {
    assert_eq!(inch_or_metric.name, millimetres.name);
    assert_eq!(inch_or_metric.field_type, millimetres.field_type);
    assert_eq!(inch_or_metric.glass_catalogs, millimetres.glass_catalogs);
    // The records this reader does not read are the one thing that differs: the
    // fixtures name their unit in a `!` comment, which is preserved verbatim.
    assert_eq!(inch_or_metric.extra_lines.len(), millimetres.extra_lines.len());
    assert_eq!(inch_or_metric.primary_wavelength, millimetres.primary_wavelength);
    assert_eq!(inch_or_metric.f_number, millimetres.f_number);
    assert_eq!(inch_or_metric.fields.len(), millimetres.fields.len());
    for (a, b) in inch_or_metric.fields.iter().zip(&millimetres.fields) {
        common::assert_close(a.x, b.x);
        common::assert_close(a.y, b.y);
    }
    assert_eq!(inch_or_metric.wavelengths.len(), millimetres.wavelengths.len());
    for (a, b) in inch_or_metric.wavelengths.iter().zip(&millimetres.wavelengths) {
        common::assert_close(a.nanometres, b.nanometres);
        common::assert_close(a.weight, b.weight);
    }
    assert_eq!(inch_or_metric.surfaces.len(), millimetres.surfaces.len());
    for (a, b) in inch_or_metric.surfaces.iter().zip(&millimetres.surfaces) {
        assert_eq!(a.index, b.index);
        assert_eq!(a.comment, b.comment);
        assert_eq!(a.name, b.name);
        assert_eq!(a.surface_type, b.surface_type);
        assert_eq!(a.glass, b.glass);
        assert_eq!(a.coating, b.coating);
        assert_eq!(a.is_stop, b.is_stop);
        assert_eq!(a.aperture, b.aperture);
        assert_eq!(a.coordinate_break, b.coordinate_break);
        assert_eq!(a.solves, b.solves);
        assert_eq!(a.extra_lines, b.extra_lines);
        common::assert_close(a.curvature_per_mm, b.curvature_per_mm);
        assert_eq!(a.thickness_mm.is_infinite(), b.thickness_mm.is_infinite());
        if a.thickness_mm.is_finite() {
            common::assert_close(a.thickness_mm, b.thickness_mm);
        }
        common::assert_close(a.conic_constant, b.conic_constant);
        common::assert_close(a.semi_diameter_mm, b.semi_diameter_mm);
        assert_eq!(a.parameters.len(), b.parameters.len());
        for (index, value) in &a.parameters {
            common::assert_close(*value, b.parameters[index]);
        }
    }
}

#[test]
fn centimetre_file_reads_as_the_millimetre_file() {
    let millimetres = common::parse(UNIT_MM.as_bytes());
    let centimetres = common::parse(UNIT_CM.as_bytes());
    assert_same_lens(&centimetres, &millimetres);
}

#[test]
fn metre_file_reads_as_the_millimetre_file() {
    let millimetres = common::parse(UNIT_MM.as_bytes());
    let metres = common::parse(UNIT_M.as_bytes());
    assert_same_lens(&metres, &millimetres);
}

#[test]
fn inch_file_reads_as_the_millimetre_file() {
    let millimetres = common::parse(UNIT_MM.as_bytes());
    let inches = common::parse(UNIT_IN.as_bytes());
    assert_same_lens(&inches, &millimetres);
}

#[test]
fn the_unit_applies_to_curvature_thickness_and_asphere_terms() {
    for (name, text) in [("MM", UNIT_MM), ("CM", UNIT_CM), ("M", UNIT_M), ("IN", UNIT_IN)] {
        let system = common::parse(text.as_bytes());
        let lens = &system.surfaces[1];
        common::assert_close(lens.curvature_per_mm, CURVATURE);
        common::assert_close(lens.thickness_mm, THICKNESS);
        common::assert_close(lens.semi_diameter_mm, 12.5);
        common::assert_close(system.entrance_pupil_diameter_mm.expect("ENPD"), 20.0);
        let [r2, r4, ..] = lens.even_asphere_coefficients();
        assert!((r2 - R2).abs() <= 1e-12 * R2.abs(), "{name}: r2 term {r2}");
        assert!((r4 - R4).abs() <= 1e-12 * R4.abs(), "{name}: r4 term {r4}");
        // A conic constant is dimensionless and is never rescaled.
        common::assert_close(lens.conic_constant, -0.5);
    }
}

#[test]
fn the_asphere_exponent_rule_is_applied_per_term() {
    // PARM 3 is the coefficient of r⁶, so in inches a value of 1 is
    // 25.4^-(2*3-1) = 25.4⁻⁵ in millimetres.
    let system = common::parse(b"MODE SEQ\nUNIT IN\nSURF 0\nTYPE EVENASPH\nPARM 3 1\n");
    let stored = system.surfaces[0].parameters[&3];
    common::assert_close(stored, 25.4_f64.powi(-5));
    // The writer works in millimetres, so it writes that scaled value; reading
    // it back must give the same stored term again.
    let text = zmx::write(&system);
    let reread = zmx::read(&text).expect("written text reads");
    common::assert_close(reread.surfaces[0].parameters[&3], stored);
}

#[test]
fn written_text_is_always_in_millimetres() {
    let system = common::parse(UNIT_IN.as_bytes());
    let text = zmx::write(&system);
    assert!(text.contains("UNIT MM\n"), "{text}");
    assert!(!text.contains("UNIT IN"), "{text}");
    // The curvatures in the output are millimetres' worth.
    let curvatures: Vec<f64> = text
        .lines()
        .filter(|line| line.trim_start().starts_with("CURV "))
        .filter_map(|line| line.split_whitespace().nth(1).and_then(|token| token.parse().ok()))
        .collect();
    assert_eq!(curvatures.len(), 3, "{text}");
    common::assert_close(curvatures[1], 0.02);
    common::assert_close(curvatures[2], -0.01);
    // Reading the metric text back gives the same lens, so the unit fix is a
    // one-way normalisation and not a lossy conversion at the boundary.
    let reread = zmx::read(&text).expect("written text reads");
    assert_same_lens(&reread, &system);
}

#[test]
fn a_file_without_a_unit_record_is_millimetres() {
    let system = common::parse(b"NAME no unit\nSURF 0\nCURV 0.02\nDISZ 5\n");
    common::assert_close(system.surfaces[0].curvature_per_mm, 0.02);
    common::assert_close(system.surfaces[0].thickness_mm, 5.0);
}

#[test]
fn the_unit_record_uses_its_first_argument() {
    // OpticStudio writes the units of the other editors after the lens unit.
    let system = common::parse(b"MODE SEQ\nUNIT MM X W X CM MR CPMM\nSURF 0\nCURV 0.02\n");
    common::assert_close(system.surfaces[0].curvature_per_mm, 0.02);
    assert!(
        system
            .warnings
            .iter()
            .any(|warning| warning.detail.contains("display units")),
        "{:?}",
        system.warnings
    );
}

#[test]
fn unit_after_the_first_surface_is_an_error() {
    let error = common::parse_error(b"MODE SEQ\nSURF\nUNIT IN\n");
    assert_eq!(
        error,
        taffeta_io::FormatParseError::UnitAfterSurface { line: 3 },
        "{error}"
    );
}

#[test]
fn an_unknown_unit_is_an_error() {
    let error = common::parse_error(b"MODE SEQ\nUNIT FURLONGS\nSURF\n");
    assert_eq!(
        error,
        taffeta_io::FormatParseError::UnsupportedUnit {
            line: 2,
            unit: "FURLONGS".to_string()
        },
        "{error}"
    );
}
