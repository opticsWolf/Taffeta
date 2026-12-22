//! Phase 6: roof‑prism erectors, prism optics, illumination and auxiliary
//! generators — each verified by traced rays, not by construction alone.

use std::sync::Arc;

use taffeta::catalogue::{Built, Erector, build};
use taffeta::roof_systems::{abbe_koenig, schmidt_pechan};
use taffeta_core::interaction::Absorbing;
use taffeta_core::material::Vacuum;
use taffeta_core::{Aperture, Conic, Frame, Ray, Surface, Vec3};
use taffeta_materials::presets::presets;
use taffeta_waveguide::{Scene, SceneSurface, TraceConfig, Tracer};

fn catalogue() -> taffeta_core::material::MaterialLibrary {
    presets()
}

/// Traces one ray through a scene into a detector placed downstream and returns
/// the highest‑energy (primary) hit's point and direction. `facing` is the
/// direction the beam leaves in, for orienting the detector.
fn traced_hit(scene: &mut Scene, origin: Vec3, direction: Vec3, detector_point: Vec3, facing: Vec3) -> (Vec3, Vec3) {
    scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::looking_along(detector_point, -facing).unwrap_or_else(|e| panic!("{e}")))
                .with_aperture(Aperture::circular(40.0)),
            Arc::new(Vacuum),
            Arc::new(Vacuum),
        )
        .detector()
        .named("detector"),
    );
    let mut config = TraceConfig::deterministic();
    config.max_paths = 64;
    config.energy_cutoff = 1e-12;
    config.max_depth = 16;
    let ray = Ray::new(origin, direction, 587.5618, 1.0).unwrap_or_else(|e| panic!("{e}"));
    let traced = Tracer::new(scene, &config)
        .trace_one(&ray, 1)
        .unwrap_or_else(|e| panic!("{e}"));
    let hit = traced
        .detector_hits
        .iter()
        .max_by(|a, b| a.energy.partial_cmp(&b.energy).unwrap_or(core::cmp::Ordering::Equal))
        .unwrap_or_else(|| panic!("no detector hit in {} paths", traced.paths.len()));
    (hit.point, hit.direction)
}

/// Four rays through a straight‑through erector (beam in along +y): the exit
/// direction must be +y again, and both transverse offsets must invert — the
/// signature of an erecting system (a plain Keplerian train would keep the
/// objective's inversion; a mirror would flip only one axis).
fn assert_erects(scene: &mut Scene, detector_point: Vec3, x_pair: (f64, f64), z_pair: (f64, f64), what: &str) {
    let up = Vec3::new(0.0, 1.0, 0.0);
    let mut hit = |x: f64, z: f64| {
        let (point, dir) = traced_hit(scene, Vec3::new(x, -10.0, z), up, detector_point, up);
        assert!(
            dir.y > 0.999,
            "{what}: exit direction {dir:?} for input ({x}, {z}), expected +y (straight through)"
        );
        point
    };
    let dx_in = x_pair.1 - x_pair.0;
    let dx_out = hit(x_pair.1, z_pair.0).x - hit(x_pair.0, z_pair.0).x;
    assert!(
        (dx_out + dx_in).abs() < 0.35,
        "{what}: in-plane offset {dx_out} for input offset {dx_in}, expected inverted"
    );
    let dz_in = z_pair.1 - z_pair.0;
    let dz_out = hit(0.5 * (x_pair.0 + x_pair.1), z_pair.1).z - hit(0.5 * (x_pair.0 + x_pair.1), z_pair.0).z;
    assert!(
        (dz_out + dz_in).abs() < 0.35,
        "{what}: out-of-plane offset {dz_out} for input offset {dz_in}, expected inverted (the roof)"
    );
}

#[test]
fn schmidt_pechan_erects_both_axes_and_stays_straight() {
    let cat = catalogue();
    let (mut assembly, glass_path) = schmidt_pechan(&cat, 30.0).unwrap_or_else(|e| panic!("{e}"));
    assert!(glass_path > 60.0 && glass_path < 110.0, "glass path {glass_path} mm");
    // Pechan entrance (width 30) usable x ≈ 13.8..16.2 around the 15 mm centre.
    assert_erects(
        &mut assembly.scene,
        Vec3::new(-21.0, 100.0, 0.0),
        (14.0, 16.0),
        (-2.0, 2.0),
        "Schmidt-Pechan",
    );
}

#[test]
fn abbe_koenig_erects_both_axes_and_stays_straight() {
    let cat = catalogue();
    let (mut assembly, _path) = abbe_koenig(&cat, 30.0).unwrap_or_else(|e| panic!("{e}"));
    assert_erects(
        &mut assembly.scene,
        Vec3::new(-17.0, 90.0, 0.0),
        (12.0, 18.0),
        (-2.0, 2.0),
        "Abbe-König",
    );
}

#[test]
fn instruments_report_the_erector_focus_shift_and_apply_it() {
    let cat = catalogue();
    let Built::Instrument(roof) = build("binocular.roof-8x42", &cat).unwrap_or_else(|e| panic!("{e}")) else {
        panic!("the roof binocular must build an instrument");
    };
    assert!(matches!(roof.erector, Erector::SchmidtPechan { .. }));
    let n = cat.get("N-BK7").unwrap_or_else(|| panic!("N-BK7 missing")).n(587.5618);
    let expected = roof.erector.glass_path_mm() * (1.0 - 1.0 / n);
    assert!(
        (roof.focus_shift_mm - expected).abs() < 1e-9,
        "focus shift {} mm, expected t(1-1/n) = {expected} mm from glass path {} mm",
        roof.focus_shift_mm,
        roof.erector.glass_path_mm()
    );
    assert!(
        roof.focus_shift_mm > 10.0,
        "a Schmidt-Pechan path must pull the focus measurably: {} mm",
        roof.focus_shift_mm
    );
    // The Porro barrel's shift is the two-leg glass path, also applied.
    let Built::Instrument(porro) = build("binocular.porro-8x42", &cat).unwrap_or_else(|e| panic!("{e}")) else {
        panic!("the Porro binocular must build an instrument");
    };
    let expected_porro = 2.0 * 0.6 * 42.0 * (1.0 - 1.0 / n);
    assert!(
        (porro.focus_shift_mm - expected_porro).abs() < 1e-9,
        "Porro focus shift {} mm, expected {expected_porro} mm",
        porro.focus_shift_mm
    );
}
