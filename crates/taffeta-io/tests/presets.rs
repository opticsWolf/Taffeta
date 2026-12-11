// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The OpticsLab preset designs, ported from
//! `optics-formats/src/lib.rs` (MIT OR Apache-2.0) to the format-neutral model.
//!
//! The `.zmx` text is the preset constant from
//! `optics-formats/src/presets.rs` @ c17e08a5, copied unchanged into
//! `tests/fixtures/`.

mod common;

use taffeta_io::model::SurfaceType;

const COOKE_TRIPLET_F4_5_ZMX: &str = include_str!("fixtures/cooke_triplet_f4_5.zmx");
const DOUBLE_GAUSS_F2_0_ZMX: &str = include_str!("fixtures/double_gauss_f2_0.zmx");
const PLANO_CONVEX_100MM_ZMX: &str = include_str!("fixtures/plano_convex_100mm.zmx");
const COOKE_TRIPLET_BENCHMARK_ZMX: &str = include_str!("fixtures/cooke_triplet_benchmark.zmx");

#[test]
fn cooke_triplet_reads() {
    let system = common::parse(COOKE_TRIPLET_F4_5_ZMX.as_bytes());
    assert_eq!(system.name, "Cooke Triplet F/4.5");
    assert_eq!(system.entrance_pupil_diameter_mm, Some(10.0));
    assert_eq!(system.f_number, Some(4.5));
    // PWAV 2 is the second wavelength, so the 0-based index is 1.
    assert_eq!(system.primary_wavelength, Some(1));
    assert_eq!(system.wavelengths.len(), 3);
    // The accessor returns the marked wavelength itself.
    let primary = system.primary_wavelength().expect("a primary wavelength");
    common::assert_near(primary.nanometres, 587.5618, 1e-9);
    assert_eq!(system.surfaces.len(), 8, "SURF 0 to SURF 7");
    assert_eq!(system.surfaces[0].index, Some(0));
    assert!(system.surfaces[0].thickness_mm.is_infinite());
    assert_eq!(
        system.surfaces[1].glass.as_ref().map(|g| g.name.as_str()),
        Some("SK16")
    );
    common::assert_near(system.surfaces[1].radius_mm(), 22.01359, 1e-4);
    common::assert_near(system.surfaces[1].thickness_mm, 3.25896, 1e-9);
    assert_eq!(
        system.surfaces[3].glass.as_ref().map(|g| g.name.as_str()),
        Some("F2")
    );
    common::assert_near(system.surfaces[3].radius_mm(), -22.21328, 1e-4);
    assert!(system.surfaces[4].is_stop);
    assert!(system.surfaces[4].glass.is_none());
    assert_eq!(system.stop().map(|s| s.index), Some(Some(4)));
    assert_eq!(
        system.surfaces[5].glass.as_ref().map(|g| g.name.as_str()),
        Some("SK16")
    );
    common::assert_near(system.surfaces[5].radius_mm(), 79.68360, 1e-4);
    common::assert_near(system.surfaces[6].thickness_mm, 42.20778, 1e-9);
    assert_eq!(system.surfaces[7].index, Some(7));
    // YFLD 0 14 20: three angular fields with no x offset.
    assert_eq!(system.fields.len(), 3);
    assert_eq!(system.fields[0].y, 0.0);
    assert_eq!(system.fields[1].y, 14.0);
    assert_eq!(system.fields[2].y, 20.0);
    assert!(system.fields.iter().all(|field| field.x == 0.0));
    assert!(system.warnings.is_empty(), "{:?}", system.warnings);
}

#[test]
fn cooke_triplet_round_trips() {
    let system = common::parse(COOKE_TRIPLET_F4_5_ZMX.as_bytes());
    let reread = common::round_trip(&system);
    // The default field type has no FTYP record, and none is invented.
    assert!(reread.field_type.is_none());
}

#[test]
fn double_gauss_reads() {
    let system = common::parse(DOUBLE_GAUSS_F2_0_ZMX.as_bytes());
    assert_eq!(system.name, "Double Gauss F/2.0");
    assert_eq!(system.entrance_pupil_diameter_mm, Some(25.0));
    assert_eq!(system.f_number, Some(2.0));
    assert_eq!(system.primary_wavelength, Some(1));
    assert_eq!(system.surfaces.len(), 13, "the object, eleven surfaces, the image");
    assert!(system.surfaces[6].is_stop);
    assert_eq!(
        system.surfaces[6].index,
        Some(6),
        "the stop is the sixth surface of the file, SURF 6"
    );
    let glasses: Vec<&str> = system
        .surfaces
        .iter()
        .filter_map(|s| s.glass.as_ref().map(|g| g.name.as_str()))
        .collect();
    assert_eq!(glasses, ["N-SSK2", "N-SK2", "F5", "F5", "N-SK16", "N-SK16"]);
    common::round_trip(&system);
}

#[test]
fn plano_convex_reads() {
    let system = common::parse(PLANO_CONVEX_100MM_ZMX.as_bytes());
    assert_eq!(system.name, "Plano-Convex N-BK7 f=100mm");
    assert_eq!(system.entrance_pupil_diameter_mm, Some(20.0));
    assert_eq!(system.f_number, Some(5.0));
    // PWAV 1: the only wavelength is the primary one.
    assert_eq!(system.primary_wavelength, Some(0));
    assert_eq!(system.surfaces.len(), 4);
    common::assert_near(system.surfaces[1].radius_mm(), 51.68, 1e-3);
    common::assert_near(system.surfaces[1].thickness_mm, 5.0, 1e-12);
    assert!(system.surfaces[2].radius_mm().is_infinite(), "the second face is flat");
    common::assert_near(system.surfaces[2].thickness_mm, 96.703586, 1e-9);
    assert_eq!(
        system.surfaces[1].glass.as_ref().map(|g| g.name.as_str()),
        Some("N-BK7")
    );
    common::round_trip(&system);
}

#[test]
fn cooke_triplet_benchmark_reads_and_round_trips() {
    let system = common::parse(COOKE_TRIPLET_BENCHMARK_ZMX.as_bytes());
    assert_eq!(system.name, "Cooke Triplet Optimization Benchmark");
    assert_eq!(system.surfaces.len(), 8);
    assert_eq!(system.fields.len(), 3);
    assert_eq!(system.wavelengths.len(), 3);
    common::round_trip(&system);
}

#[test]
fn every_preset_surface_is_a_standard_surface() {
    for text in [
        COOKE_TRIPLET_F4_5_ZMX,
        DOUBLE_GAUSS_F2_0_ZMX,
        PLANO_CONVEX_100MM_ZMX,
        COOKE_TRIPLET_BENCHMARK_ZMX,
    ] {
        let system = common::parse(text.as_bytes());
        assert!(
            system.surfaces.iter().all(|s| s.surface_type == SurfaceType::Standard),
            "{}",
            system.name
        );
    }
}
