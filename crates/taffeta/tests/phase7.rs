//! Phase 7 Part A: non-rotational surfaces in the sequential path — biconic
//! and toroidal rows, per-meridian paraxial analysis, and the document /
//! Format 1 / ZMX round trips. (Part B generators append below.)

#![allow(clippy::expect_used, clippy::unwrap_used)]

use std::sync::Arc;

use taffeta::anamorphic::powell_lens;
use taffeta::catalogue::{Built, build};
use taffeta::document::component_rows;
use taffeta::format1::export_system;
use taffeta::import;
use taffeta_core::interaction::Absorbing;
use taffeta_core::material::Vacuum;
use taffeta_core::{Aperture, Conic, Frame, Ray, Surface, Vec3};
use taffeta_io::document::{ComponentDocument, GeometrySpec};
use taffeta_materials::presets::presets;
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::trace;
use taffeta_waveguide::{SceneSurface, TraceConfig, Tracer};

fn catalogue() -> taffeta_core::material::MaterialLibrary {
    presets()
}

/// A plano-convex cylinder singlet: cylindrical front (power in `x` only,
/// R_x = 50 mm), flat back, 5 mm of N-BK7, semi-diameter 12 mm.
fn cylinder_singlet(with_stop: bool) -> taffeta_seq::SequentialSystem {
    let mut builder = SystemBuilder::new()
        .row(
            Row::new(50.0, 5.0)
                .biconic(50.0, 0.0, f64::INFINITY, 0.0)
                .glass("N-BK7")
                .semi_diameter(12.0),
        )
        .row(Row::new(0.0, 0.0).semi_diameter(12.0));
    if with_stop {
        builder = builder.with_stop(0);
    }
    builder.build(&catalogue()).expect("the cylinder singlet builds")
}

#[test]
fn biconic_sag_matches_the_hand_formula() {
    // Zemax's biconic sag, written out by hand here:
    //   z = (cx x² + cy y²) / (1 + √(1 − (1+kx)cx²x² − (1+ky)cy²y²))
    let (rx, kx, ry, ky) = (40.0_f64, -0.5_f64, -80.0_f64, 0.25_f64);
    let system = SystemBuilder::new()
        .row(
            Row::new(rx, 3.0)
                .biconic(rx, kx, ry, ky)
                .glass("N-BK7")
                .semi_diameter(15.0),
        )
        .row(Row::new(0.0, 0.0))
        .build(&catalogue())
        .expect("the biconic singlet builds");
    let resolved = system.resolve().expect("resolves");
    let geometry = &resolved.surfaces()[0].surface.geometry;
    let (cx, cy) = (1.0 / rx, 1.0 / ry);
    for (x, y) in [(0.0, 0.0), (3.0, 0.0), (0.0, -4.0), (2.5, 3.5), (-6.0, 5.0)] {
        let hand = (cx * x * x + cy * y * y)
            / (1.0 + (1.0 - (1.0 + kx) * cx * cx * x * x - (1.0 + ky) * cy * cy * y * y).sqrt());
        let sag = geometry.sag(x, y).expect("sag inside the sheet");
        assert!((sag - hand).abs() < 1e-12, "sag({x}, {y}) = {sag}, hand {hand}");
    }
    // The flat meridian: a cylinder's sag does not depend on y at all.
    let cylinder = cylinder_singlet(false);
    let resolved = cylinder.resolve().expect("resolves");
    let geometry = &resolved.surfaces()[0].surface.geometry;
    let at_y0 = geometry.sag(4.0, 0.0).expect("sag");
    let at_y9 = geometry.sag(4.0, 9.0).expect("sag");
    assert!(
        (at_y0 - at_y9).abs() < 1e-15,
        "cylinder sag is y-invariant: {at_y0} vs {at_y9}"
    );
}

#[test]
fn cylinder_lens_focuses_a_collimated_beam_to_a_line() {
    let system = cylinder_singlet(false);
    let resolved = system.resolve().expect("resolves");
    let paraxial = ParaxialSystem::new(&resolved, 587.5618).expect("paraxial model");
    let bfl_x = paraxial.bfl_x().expect("an x focus");
    // Global z of the second vertex (identity frames: thickness along +z).
    let z_back = resolved.surfaces()[0].thickness_mm;
    let z_focus = z_back + bfl_x;

    // Rays at several x heights must cross the axis at the x focal plane;
    // rays offset in y must keep their y (no y power: a line, not a point).
    for height in [-4.0_f64, -2.0, 1.5, 4.0] {
        let ray = Ray::new(Vec3::new(height, 0.0, -10.0), Vec3::z(), 587.5618, 1.0).expect("ray");
        let result = trace::trace(&resolved, &ray).expect("traces");
        assert!(result.blocked.is_none(), "the ray reaches the image");
        let last = result.record(1).expect("the back face is reached");
        let t = (z_focus - last.point.z) / last.direction.z;
        let at_focus = last.point + last.direction * t;
        assert!(
            at_focus.x.abs() < 0.03,
            "x-height {height}: |x| at the x focus is {} mm (line focus; singlet spherical aberration)",
            at_focus.x
        );
    }
    for height in [-8.0_f64, 5.0] {
        let ray = Ray::new(Vec3::new(1.0, height, -10.0), Vec3::z(), 587.5618, 1.0).expect("ray");
        let result = trace::trace(&resolved, &ray).expect("traces");
        let last = result.record(1).expect("the back face is reached");
        assert!(
            last.direction.y.abs() < 1e-12,
            "y-height {height}: exit direction y {} must stay zero (no y power)",
            last.direction.y
        );
        let t = (z_focus - last.point.z) / last.direction.z;
        let at_focus = last.point + last.direction * t;
        assert!(
            (at_focus.y - height).abs() < 1e-9,
            "y-height {height}: ray keeps y = {} at the line focus",
            at_focus.y
        );
    }
}

#[test]
fn astigmatic_systems_report_per_meridian_efl_and_refuse_scalar_answers() {
    let n = catalogue().get("N-BK7").expect("N-BK7").n(587.5618);
    let system = cylinder_singlet(true);
    let resolved = system.resolve().expect("resolves");
    let paraxial = ParaxialSystem::new(&resolved, 587.5618).expect("paraxial model");
    assert!(paraxial.is_astigmatic());
    // Plano-convex, convex first: EFL_x = R/(n−1) exactly (the flat back
    // contributes no power, thickness contributes none either at φ₂ = 0).
    let efl_x = paraxial.efl_x().expect("an x EFL");
    let hand = 50.0 / (n - 1.0);
    assert!((efl_x - hand).abs() < 1e-9 * hand, "EFL_x {efl_x}, hand {hand}");
    assert_eq!(paraxial.efl_y(), None, "no y EFL: the y meridian is afocal");
    assert_eq!(paraxial.efl(), None, "no single EFL");
    assert_eq!(paraxial.bfl(), None, "no single BFL");
    assert!(paraxial.bfl_x().is_some() && paraxial.bfl_y().is_none());
    assert!(paraxial.abcd().is_err(), "a single ABCD matrix is refused");
    assert!(paraxial.abcd_x().is_ok() && paraxial.abcd_y().is_ok());
    assert!(
        paraxial.entrance_pupil().is_err(),
        "a single entrance pupil is refused for an astigmatic system"
    );
    assert!(paraxial.f_number().is_err(), "a single F/# is refused");
    // The ABCD C elements split the same way: C_x = −1/EFL_x, C_y = 0.
    let mx = paraxial.abcd_x().expect("x matrix");
    let my = paraxial.abcd_y().expect("y matrix");
    assert!((mx[(1, 0)] + 1.0 / hand).abs() < 1e-12, "C_x {}", mx[(1, 0)]);
    assert!(my[(1, 0)].abs() < 1e-15, "C_y {}", my[(1, 0)]);
    let properties = paraxial.properties();
    assert_eq!(properties.efl_mm, None);
    assert!(properties.efl_x_mm.is_some() && properties.efl_y_mm.is_none());
}

#[test]
fn biconic_round_trips_document_rows_format1_and_zmx() {
    let cat = catalogue();
    // Document -> rows -> system: a cylinder-front singlet (flat y meridian
    // written as radius 0.0, the bridge/exporter convention).
    let document: ComponentDocument = serde_json::from_str(
        r#"{
          "format": "taffeta.component/1",
          "kind": "stack",
          "name": "cyl-front",
          "medium": { "ref": "N-BK7" },
          "surfaces": [
            {
              "id": "front",
              "geometry": { "type": "biconic", "radius_x_mm": 42.117, "conic_x": 0.0,
                            "radius_y_mm": 0.0, "conic_y": 0.0 },
              "interaction": { "type": "refractive" },
              "aperture": { "outer": { "type": "circle", "radius_mm": 12.0 } },
              "to_next_mm": 5.0,
              "medium_after": { "ref": "N-BK7" }
            },
            {
              "id": "rear",
              "geometry": { "type": "conic", "radius_mm": -60.0, "conic": 0.0 },
              "interaction": { "type": "refractive" },
              "aperture": { "outer": { "type": "circle", "radius_mm": 12.0 } }
            }
          ]
        }"#,
    )
    .expect("the biconic component parses");
    let built = component_rows(&document, &cat).expect("component rows");
    let system = built
        .rows
        .iter()
        .cloned()
        .fold(SystemBuilder::new(), SystemBuilder::row)
        .build(&built.catalogue(&cat))
        .expect("the biconic singlet builds");
    let resolved = system.resolve().expect("resolves");
    let biconic = resolved.surfaces()[0]
        .surface
        .geometry
        .biconic()
        .expect("a cylinder-front biconic");
    assert_eq!(biconic.radius_x(), 42.117);
    assert!(biconic.radius_y().is_infinite(), "flat y meridian from radius 0.0");

    // System -> Format 1: the biconic geometry survives the exporter.
    let exported =
        export_system(&system, &cat, &taffeta::format1::ExportOptions::default()).expect("the system exports");
    let geometries: Vec<&GeometrySpec> = exported
        .component
        .iter()
        .chain(exported.components.iter().map(|component| &component.document))
        .flat_map(|document| document.surfaces.iter().map(|s| &s.geometry))
        .collect();
    let spec = geometries
        .iter()
        .find_map(|geometry| match geometry {
            GeometrySpec::Biconic {
                radius_x_mm,
                conic_x,
                radius_y_mm,
                conic_y,
            } => Some((*radius_x_mm, *conic_x, *radius_y_mm, *conic_y)),
            _ => None,
        })
        .expect("a biconic geometry in the export");
    assert_eq!(spec.0, 42.117);
    assert_eq!(spec.2, 0.0, "the flat meridian exports as radius 0.0");

    // ZMX -> import -> system, and the io writer round trip.
    let zmx = "MODE SEQ\nUNIT MM\nWAVM 1 0.5875618 1\nSURF 0\n  CURV 0\n  DISZ INFINITY\n\
               SURF 1\n  TYPE BICONICX\n  CURV 0\n  PARM 1 42.117\n  PARM 2 0\n  DISZ 5\n  GLAS N-BK7\n  DIAM 24\n\
               SURF 2\n  TYPE STANDARD\n  CURV -0.016666666666666666\n  DISZ 0\n  DIAM 24\n";
    let imported = import::from_zmx(zmx, &cat).expect("the BICONICX file imports");
    let resolved = imported.system.resolve().expect("resolves");
    let biconic = resolved
        .surfaces()
        .iter()
        .find_map(|s| s.surface.geometry.biconic())
        .expect("an imported biconic");
    assert_eq!(biconic.radius_x(), 42.117);
    assert!(biconic.radius_y().is_infinite());

    let parsed = taffeta_io::zmx::read(zmx).expect("the file parses");
    let written = taffeta_io::zmx::write(&parsed);
    let reparsed = taffeta_io::zmx::read(&written).expect("the written file re-parses");
    let original = parsed.surfaces[1].biconic.expect("resolved biconic");
    let round_tripped = reparsed.surfaces[1].biconic.expect("round-tripped biconic");
    assert_eq!(original, round_tripped);
    assert!(written.contains("BICONICX"), "written as BICONICX:\n{written}");
}

// ---- Part B: anamorphic / cylindrical generators ---------------------------

fn paraxial_of(system: &taffeta_seq::SequentialSystem) -> ParaxialSystem {
    let resolved = system.resolve().expect("resolves");
    ParaxialSystem::new(&resolved, 587.5618).expect("paraxial model")
}

fn built_sequential(id: &str) -> taffeta_seq::SequentialSystem {
    match build(id, &catalogue()).expect("entry builds") {
        Built::Sequential(system) => system,
        other => panic!("{id} must build a sequential system, got {other:?}"),
    }
}

#[test]
fn cylinder_lenses_have_power_in_one_meridian_only() {
    let n = catalogue().get("N-BK7").expect("N-BK7").n(587.5618);
    let convex = paraxial_of(&built_sequential("lens.cylinder.plano-convex.x-f50.n-bk7"));
    assert!(
        (convex.efl_x().expect("x EFL") - 50.0).abs() < 0.05,
        "EFL_x {}",
        convex.efl_x().unwrap()
    );
    assert_eq!(convex.efl_y(), None);
    let concave = paraxial_of(&built_sequential("lens.cylinder.plano-concave.x-f50.n-bk7"));
    assert!(
        (concave.efl_x().expect("x EFL") + 50.0).abs() < 0.05,
        "EFL_x {}",
        concave.efl_x().unwrap()
    );
    assert_eq!(concave.efl_y(), None);
    let acyl = paraxial_of(&built_sequential("lens.acylinder.aspheric.x.n-bk7"));
    let hand = 30.0 / (n - 1.0);
    assert!(
        (acyl.efl_x().expect("x EFL") - hand).abs() < 1e-9 * hand,
        "paraboloid meridian is paraxially spherical"
    );
    assert_eq!(acyl.efl_y(), None);
}

#[test]
fn crossed_cylinders_split_the_sagittal_and_tangential_foci() {
    let system = built_sequential("optics.crossed-cylinders.n-bk7");
    let paraxial = paraxial_of(&system);
    assert!((paraxial.efl_x().expect("x EFL") - 50.0).abs() < 0.05);
    assert!((paraxial.efl_y().expect("y EFL") - 80.0).abs() < 0.05);
    let (bfl_x, bfl_y) = (paraxial.bfl_x().expect("x BFL"), paraxial.bfl_y().expect("y BFL"));
    assert!(bfl_y - bfl_x > 20.0, "line foci separated by {} mm", bfl_y - bfl_x);
    // Traced: an x-offset ray crosses the axis at the x focal plane; a
    // y-offset ray is still converging there and crosses only at its own.
    let resolved = system.resolve().expect("resolves");
    let z_back = resolved.surfaces()[3].vertex().z;
    let at_plane = |x0: f64, y0: f64, z_plane: f64| -> Vec3 {
        let ray = Ray::new(Vec3::new(x0, y0, -10.0), Vec3::z(), 587.5618, 1.0).expect("ray");
        let result = trace::trace(&resolved, &ray).expect("traces");
        let last = result.record(3).expect("the back face is reached");
        last.point + last.direction * ((z_plane - last.point.z) / last.direction.z)
    };
    let x_at_xfocus = at_plane(3.0, 0.0, z_back + bfl_x);
    assert!(x_at_xfocus.x.abs() < 0.05, "x ray at x focus: {}", x_at_xfocus.x);
    let y_at_xfocus = at_plane(0.0, 3.0, z_back + bfl_x);
    assert!(
        y_at_xfocus.y.abs() > 0.5,
        "y ray has not focused at the x plane: {}",
        y_at_xfocus.y
    );
    let y_at_yfocus = at_plane(0.0, 3.0, z_back + bfl_y);
    assert!(y_at_yfocus.y.abs() < 0.05, "y ray at y focus: {}", y_at_yfocus.y);
}

#[test]
fn toric_lens_meridians_follow_rotation_and_base_radii() {
    let n = catalogue().get("N-BK7").expect("N-BK7").n(587.5618);
    let paraxial = paraxial_of(&built_sequential("lens.toric.n-bk7"));
    let (hand_x, hand_y) = (50.0 / (n - 1.0), 100.0 / (n - 1.0));
    assert!((paraxial.efl_x().expect("x EFL") - hand_x).abs() < 1e-9 * hand_x);
    assert!((paraxial.efl_y().expect("y EFL") - hand_y).abs() < 1e-9 * hand_y);
}

#[test]
fn anamorphic_attachments_squeeze_one_meridian_and_leave_the_other() {
    for (id, magnification) in [
        ("anamorphic.attachment-1.33x", 1.33_f64),
        ("anamorphic.attachment-1.5x", 1.5),
        ("anamorphic.attachment-2x", 2.0),
    ] {
        let paraxial = paraxial_of(&built_sequential(id));
        let mx = paraxial.abcd_x().expect("x matrix");
        let my = paraxial.abcd_y().expect("y matrix");
        assert!(
            mx[(1, 0)].abs() < 1e-3,
            "{id}: x power element {} must vanish (afocal)",
            mx[(1, 0)]
        );
        assert!(
            (mx[(0, 0)] - magnification).abs() < 0.02 * magnification,
            "{id}: x magnification {} vs {magnification}",
            mx[(0, 0)]
        );
        assert!(
            (my[(0, 0)] - 1.0).abs() < 1e-9,
            "{id}: y magnification must be unit, {}",
            my[(0, 0)]
        );
        assert!(my[(1, 0)].abs() < 1e-12, "{id}: y power must vanish, {}", my[(1, 0)]);
    }
}

#[test]
fn beam_circularizer_expands_the_narrow_meridian_threefold() {
    let system = built_sequential("optics.beam-circularizer-3x");
    let paraxial = paraxial_of(&system);
    let mx = paraxial.abcd_x().expect("x matrix");
    assert!(mx[(1, 0)].abs() < 1e-3, "x must be afocal, C = {}", mx[(1, 0)]);
    assert!((mx[(0, 0)] - 3.0).abs() < 0.06, "x magnification {}", mx[(0, 0)]);
    // Traced: a collimated beam 1 mm tall in x leaves 3 mm tall; in y, 1 mm.
    let resolved = system.resolve().expect("resolves");
    let z_plane = resolved.surfaces()[3].vertex().z + 20.0;
    let height_at_plane = |ray: &Ray| -> Vec3 {
        let result = trace::trace(&resolved, ray).expect("traces");
        let last = result.record(3).expect("the back face is reached");
        last.point + last.direction * ((z_plane - last.point.z) / last.direction.z)
    };
    let in_x = Ray::new(Vec3::new(1.0, 0.0, -5.0), Vec3::z(), 587.5618, 1.0).expect("ray");
    let out_x = height_at_plane(&in_x);
    assert!((out_x.x - 3.0).abs() < 0.2, "x height 1 mm in, {} out", out_x.x);
    let in_y = Ray::new(Vec3::new(0.0, 1.0, -5.0), Vec3::z(), 587.5618, 1.0).expect("ray");
    let out_y = height_at_plane(&in_y);
    assert!((out_y.y - 1.0).abs() < 0.02, "y height unchanged: {}", out_y.y);
}

/// Far-field line profile of a system under a Gaussian-angle point source:
/// centre RMS/mean over 10 mm bins on a screen 300 mm past the element.
fn line_uniformity(system: &taffeta_seq::SequentialSystem) -> f64 {
    let resolved = system.resolve().expect("resolves");
    let source = Vec3::new(0.0, 0.0, -12.0);
    let screen_z = 300.0_f64;
    let mut bins = vec![0.0_f64; 31];
    for xi in [-3.0_f64, -1.5, 0.0, 1.5, 3.0] {
        let mut yi = -9.0_f64;
        while yi <= 9.0 {
            let target = Vec3::new(xi, yi, 0.0);
            let dir = (target - source).normalize();
            let weight = (-2.0 * (dir.y.atan2(dir.z) / 0.35).powi(2) - 2.0 * (dir.x.atan2(dir.z) / 0.20).powi(2)).exp();
            let ray = Ray::new(source, dir, 587.5618, 1.0).expect("ray");
            if let Ok(result) = trace::trace(&resolved, &ray)
                && result.blocked.is_none()
                && let Some(last) = result.record(result.reached().saturating_sub(1))
                && last.direction.z > 0.3
            {
                let t = (screen_z - last.point.z) / last.direction.z;
                let y = last.point.y + last.direction.y * t;
                if y.abs() < 155.0 {
                    bins[((y + 155.0) / 10.0) as usize] += weight;
                }
            }
            yi += 0.15;
        }
    }
    let centre: Vec<f64> = bins[8..23].to_vec();
    let mean = centre.iter().sum::<f64>() / centre.len() as f64;
    let rms = (centre.iter().map(|b| (b - mean).powi(2)).sum::<f64>() / centre.len() as f64).sqrt();
    rms / mean.max(1e-9)
}

#[test]
fn powell_lens_splits_the_fan_and_flattens_the_line() {
    let cat = catalogue();
    let system = built_sequential("optics.powell.n-bk7");
    let resolved = system.resolve().expect("resolves");
    // Collimated rays: the roof deflects each half by a constant angle.
    // Hand value: incidence on the roof face is the 25° face-normal angle;
    // Snell in glass (n at d) gives the exit angle from the axis.
    let n = cat.get("N-BK7").expect("N-BK7").n(587.5618);
    let expected = ((n * 25.0_f64.to_radians().sin()).asin() - 25.0_f64.to_radians()).sin();
    let deflection = |y0: f64| -> f64 {
        let ray = Ray::new(Vec3::new(0.0, y0, -10.0), Vec3::z(), 587.5618, 1.0).expect("ray");
        let result = trace::trace(&resolved, &ray).expect("traces");
        result.record(1).expect("the roof is reached").direction.y
    };
    let (above, below) = (deflection(4.0), deflection(-4.0));
    assert!(above * below < 0.0, "roof halves deflect oppositely: {above}, {below}");
    assert!(
        (above.abs() - expected).abs() < 0.02,
        "|deflection| {above} vs hand {expected}"
    );
    assert!(
        (below.abs() - expected).abs() < 0.02,
        "|deflection| {below} vs hand {expected}"
    );
    // The x meridian still focuses to a line.
    let paraxial = ParaxialSystem::new(&resolved, 587.5618).expect("paraxial");
    let bfl_x = paraxial.bfl_x().expect("x focus");
    let z_focus = resolved.surfaces()[1].vertex().z + bfl_x;
    // On the ridge (y=0) the roof face normal has no y component, so the x
    // meridian focuses cleanly; off-ridge the roof slope couples into the
    // x power through the normal's normalization, which is real surface
    // physics, not an error.
    for x0 in [-2.0_f64, 2.0] {
        let ray = Ray::new(Vec3::new(x0, 0.0, -10.0), Vec3::z(), 587.5618, 1.0).expect("ray");
        let result = trace::trace(&resolved, &ray).expect("traces");
        let last = result.record(1).expect("the roof is reached");
        let at = last.point + last.direction * ((z_focus - last.point.z) / last.direction.z);
        assert!(at.x.abs() < 0.05, "x-height {x0}: |x| at line focus {}", at.x);
    }
    // Uniformity: from a Gaussian diode fan the Powell flattens the line
    // against a plain cylinder of the same x power.
    let plain =
        taffeta::anamorphic::cylinder_singlet(&cat, 25.0, 0.0, 6.0, "N-BK7", 10.0, true).expect("plain cylinder");
    let (powell_rms, plain_rms) = (line_uniformity(&system), line_uniformity(&plain));
    assert!(
        powell_rms < 0.6 * plain_rms,
        "line uniformity RMS/mean: Powell {powell_rms:.3} vs plain cylinder {plain_rms:.3}"
    );
    let _ = powell_lens(&cat, -25.0, 0.0, 25.0, 6.0, "N-BK7", 10.0).expect("the generator agrees");
}

#[test]
fn crossed_cylinder_fly_eye_focuses_to_lenslet_spots() {
    let cat = catalogue();
    let mut fly = taffeta::illumination::fly_eye_crossed_cylinders(&cat, 3, 6.0).expect("builds");
    // Detector at the combined lenslet focal plane: back of the second
    // strip array (2×0.35 + 0.1 pitches) plus the 3-pitch focal length.
    let z_detector = fly.lenslet_thickness_mm + fly.lenslet_focal_mm;
    fly.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(
                    Frame::looking_along(Vec3::new(0.0, 0.0, z_detector), Vec3::new(0.0, 0.0, -1.0)).expect("frame"),
                )
                .with_aperture(Aperture::circular(30.0)),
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
    let tracer = Tracer::new(&fly.scene, &config);
    let mut worst = 0.0_f64;
    let mut delivered = 0.0;
    for (cx, cy) in [(0.0_f64, 0.0_f64), (6.0, -6.0), (-6.0, 6.0)] {
        for (ox, oy) in [(0.4_f64, 0.3_f64), (2.0, 0.0), (-1.5, 1.5)] {
            let ray = Ray::new(
                Vec3::new(cx + ox, cy + oy, -5.0),
                Vec3::new(0.0, 0.0, 1.0),
                587.5618,
                1.0,
            )
            .expect("ray");
            let traced = tracer.trace_one(&ray, 1).expect("traces");
            let hit = traced
                .detector_hits
                .iter()
                .max_by(|a, b| a.energy.partial_cmp(&b.energy).unwrap_or(core::cmp::Ordering::Equal))
                .unwrap_or_else(|| panic!("crossed lenslet ray never reached the focal plane"));
            delivered += hit.energy;
            worst = worst.max((hit.point.x - cx).hypot(hit.point.y - cy));
        }
    }
    assert!(
        worst < 2.0,
        "worst focal-spot offset {worst:.2} mm from lenslet axis (pitch 6 mm)"
    );
    assert!(
        delivered > 7.0,
        "crossed fly's-eye delivered energy {delivered:.2} of 9 rays"
    );
}

// ---- Part C: catadioptric telescopes --------------------------------------

/// Traced axis crossing of an axial ray at `height_mm`, with its exit
/// direction (the frame-agnostic focus definition the builders solve on).
fn traced_crossing(system: &taffeta_seq::SequentialSystem, height_mm: f64) -> (Vec3, Vec3) {
    let resolved = system.resolve().expect("resolves");
    let origin = Vec3::new(height_mm, 0.0, resolved.surfaces()[0].vertex().z - 20.0);
    let ray = Ray::new(origin, Vec3::z(), 587.5618, 1.0).expect("ray");
    let result = trace::trace(&resolved, &ray).expect("traces");
    let last = result.record(result.reached() - 1).expect("last record");
    let t = -last.point.x / last.direction.x;
    (last.point + last.direction * t, last.direction)
}

/// Longitudinal spherical aberration at `height_mm`: marginal crossing
/// minus paraxial crossing, along the final axis.
fn sa_residual(system: &taffeta_seq::SequentialSystem, height_mm: f64) -> f64 {
    let (paraxial_crossing, paraxial_dir) = traced_crossing(system, 0.01);
    let (crossing, _) = traced_crossing(system, height_mm);
    (crossing - paraxial_crossing).dot(&paraxial_dir.normalize())
}

fn image_vertex(system: &taffeta_seq::SequentialSystem) -> Vec3 {
    let resolved = system.resolve().expect("resolves");
    resolved.surfaces()[resolved.surfaces().len() - 1].vertex()
}

#[test]
fn schmidt_camera_corrects_the_spherical_primary() {
    let system = built_sequential("catadioptric.schmidt-camera.f400");
    let paraxial = paraxial_of(&system);
    assert!(
        (paraxial.efl().expect("EFL") - 400.0).abs() < 0.5,
        "EFL {}",
        paraxial.efl().unwrap()
    );
    let sa = sa_residual(&system, 85.0);
    assert!(
        sa.abs() < 0.5,
        "marginal SA at 85 mm height: {sa} mm (solved at this height)"
    );
    // Focal plane halfway between corrector (z=0) and primary (z=800).
    let image = image_vertex(&system);
    assert!((image.z - 400.0).abs() < 1.0, "image plane z = {}", image.z);
}

#[test]
fn schmidt_cassegrain_and_maksutov_hit_focal_length_with_corrected_sa() {
    let sc = built_sequential("catadioptric.schmidt-cassegrain.f2000");
    assert!((paraxial_of(&sc).efl().expect("EFL") - 2000.0).abs() < 2.0);
    let sa_sc = sa_residual(&sc, 85.0);
    assert!(sa_sc.abs() < 2.0, "SC marginal SA {sa_sc} mm");
    let mak = built_sequential("catadioptric.maksutov-cassegrain.f1500");
    assert!((paraxial_of(&mak).efl().expect("EFL") - 1500.0).abs() < 2.0);
    let sa_mak = sa_residual(&mak, 0.85 * 75.0);
    assert!(sa_mak.abs() < 2.0, "Maksutov marginal SA {sa_mak} mm");
}

#[test]
fn ritchey_chretien_is_aplanatic_to_third_order() {
    let system = built_sequential("catadioptric.ritchey-chretien.f1600");
    assert!((paraxial_of(&system).efl().expect("EFL") - 1600.0).abs() < 2.0);
    assert!(sa_residual(&system, 85.0).abs() < 0.5, "RC axial SA");
    // Coma: tangential minus sagittal chief intercepts at the paraxial
    // focal plane, chief rays through the primary vertex at 0.3°.
    let resolved = system.resolve().expect("resolves");
    let (focus, axis_unit) = traced_crossing(&system, 0.01);
    let axis = axis_unit.normalize();
    let x_basis = (Vec3::x() - axis * Vec3::x().dot(&axis)).normalize();
    let y_basis = (Vec3::y() - axis * Vec3::y().dot(&axis)).normalize();
    let primary_vertex = resolved.surfaces()[0].vertex();
    let field = 0.3_f64.to_radians();
    let intercept = |direction: Vec3, x_axis: bool| -> f64 {
        let origin = primary_vertex - direction * 50.0;
        let ray = Ray::new(origin, direction, 587.5618, 1.0).expect("ray");
        let result = trace::trace(&resolved, &ray).expect("traces");
        let record = result.record(result.reached() - 1).expect("last record");
        let t = (focus - record.point).dot(&axis) / record.direction.dot(&axis);
        let hit = record.point + record.direction * t;
        (hit - focus).dot(&if x_axis { x_basis } else { y_basis })
    };
    let coma = intercept(Vec3::new(field.sin(), 0.0, field.cos()), true)
        - intercept(Vec3::new(0.0, field.sin(), field.cos()), false);
    assert!(
        coma.abs() < 0.01,
        "RC third-order coma {coma} mm at 0.3° (aplanatic ≈ 0)"
    );
}

#[test]
fn mangin_mirror_focuses_and_the_exporter_refuses_its_return_leg() {
    let cat = catalogue();
    let system = built_sequential("catadioptric.mangin-mirror.n-bk7");
    assert!(!system.folds_at_mirrors(), "written as a negative-gap double pass");
    let n = cat.get("N-BK7").expect("N-BK7").n(587.5618);
    // Thin-formula Mangin power: 2(n−1)/R1 − 2n/R2 (thick correction is a
    // few percent at t=12 mm — asserted at 10 %).
    let phi_thin = 2.0 * (n - 1.0) / 180.0 - 2.0 * n / 700.0;
    let efl = paraxial_of(&system).efl().expect("EFL");
    assert!(
        (efl - 1.0 / phi_thin).abs() < 0.10 * (1.0 / phi_thin),
        "Mangin EFL {efl} vs thin formula {:.1}",
        1.0 / phi_thin
    );
    // Traced collimated ray crosses at the focal plane.
    let (crossing, _) = traced_crossing(&system, 5.0);
    let image = image_vertex(&system);
    assert!(
        (crossing - image).norm() < 3.0,
        "marginal crossing {crossing:?} vs image plane {image:?}"
    );
    // Format 1 has no negative-thickness spelling: explicit refusal.
    let err = export_system(&system, &cat, &taffeta::format1::ExportOptions::default())
        .expect_err("the Mangin return leg must be refused at export");
    assert!(err.to_string().contains("negative thickness"), "{err}");
}

// ---- Part D: spectrometers ------------------------------------------------

/// Traced chief‑ray position (detector‑local x, mm) for a ray launched
/// from the slit point along +z at `wavelength_nm`.
fn chief_detector_x(system: &taffeta_seq::SequentialSystem, slit_origin: Vec3, wavelength_nm: f64) -> f64 {
    let resolved = system.resolve().expect("resolves");
    let ray = Ray::new(slit_origin, Vec3::z(), wavelength_nm, 1.0).expect("ray");
    let result = trace::trace(&resolved, &ray).expect("traces");
    let last_index = resolved.surfaces().len() - 1;
    let last = result.record(last_index).expect("chief reaches the detector");
    let surface = &resolved.surfaces()[last_index];
    (surface.frame().rotation_matrix().transpose() * (last.point - surface.vertex())).x
}

#[test]
fn czerny_turner_dispersion_matches_the_grating_equation() {
    let system = built_sequential("spectrometer.czerny-turner.f200-600lmm");
    // Entry: f = 200 mm mirrors, 600 lines/mm, order +1, λ₀ = 550 nm,
    // beam semi-diameter 22 mm; the slit sits 200 mm before the collimator.
    let slit = Vec3::new(0.0, 0.0, -200.0);
    let x500 = chief_detector_x(&system, slit, 500.0);
    let x550 = chief_detector_x(&system, slit, 550.0);
    let x600 = chief_detector_x(&system, slit, 600.0);
    assert!(x550.abs() < 0.5, "design chief lands {x550} mm from detector centre");
    // Symmetric angle: sin β₀ = mλ₀/(2Λ) = 0.165; dx/dλ = f·m/(Λ cos β₀).
    let period = 1.0 / 600.0;
    let theory = taffeta::spectro::grating_dispersion_mm_per_nm(200.0, period, 1, 0.165);
    let traced = (x600 - x500) / 100.0;
    assert!(
        (traced - theory).abs() < 0.05 * theory,
        "traced dx/dλ {traced} vs grating-equation {theory} mm/nm"
    );
    assert!(x600 > x550 && x550 > x500, "spectrum increases with wavelength");
    // Resolving power: groove limit vs slit limit for a 50 µm slit imaged
    // 1:1 (equal focals) onto the detector.
    let alpha = (0.165_f64).asin();
    let illuminated = 2.0 * 22.0 / alpha.cos();
    let r_groove = taffeta::spectro::groove_resolving_power(600.0, illuminated, 1);
    assert!(r_groove > 20_000.0, "groove-limit R = {r_groove}");
    let r_slit = 550.0 / (0.05 / traced);
    assert!(
        r_slit > 1_000.0 && r_slit < r_groove,
        "slit-limit R = {r_slit} (groove {r_groove})"
    );
    // Folded break spelling: the Format 1 exporter refuses by name.
    let cat = catalogue();
    let err = export_system(&system, &cat, &taffeta::format1::ExportOptions::default())
        .expect_err("a break‑spelled spectrometer must be refused at export");
    assert!(err.to_string().contains("coordinate break"), "{err}");
}

#[test]
fn littrow_autocollimates_and_dispersion_matches_the_grating_equation() {
    let system = built_sequential("spectrometer.littrow.f200-900lmm");
    // Entry: f = 200 mm, 900 lines/mm, order +1, λ₀ = 550 nm, beam 22 mm.
    let slit = Vec3::new(0.0, 0.0, -200.0);
    let x500 = chief_detector_x(&system, slit, 500.0);
    let x550 = chief_detector_x(&system, slit, 550.0);
    let x600 = chief_detector_x(&system, slit, 600.0);
    assert!(x550.abs() < 0.5, "Littrow λ₀ returns to detector centre, got {x550} mm");
    // sin β₀ = mλ₀/(2Λ) = 0.2475 at the symmetric Littrow angle.
    let theory = taffeta::spectro::grating_dispersion_mm_per_nm(200.0, 1.0 / 900.0, 1, 0.2475);
    let traced = (x600 - x500) / 100.0;
    assert!(
        (traced - theory).abs() < 0.05 * theory,
        "traced dx/dλ {traced} vs grating-equation {theory} mm/nm"
    );
    let alpha = (0.2475_f64).asin();
    let r_groove = taffeta::spectro::groove_resolving_power(900.0, 44.0 / alpha.cos(), 1);
    assert!(r_groove > 30_000.0, "Littrow groove-limit R = {r_groove}");
}

#[test]
fn prism_spectrometer_dispersion_matches_minimum_deviation_theory() {
    let cat = catalogue();
    let system = built_sequential("spectrometer.prism.f95-n-bk7");
    // Entry singlet: R = 100 mm, t = 10 mm, N-BK7 — front/back focals from
    // the symmetric-singlet ABCD at 550 nm (the builder's recipe).
    let n550 = cat.get("N-BK7").expect("N-BK7").n(550.0);
    let phi = (n550 - 1.0) / 100.0;
    let a_elem = 1.0 - (10.0 / n550) * phi;
    let power = 2.0 * phi - (10.0 / n550) * phi * phi;
    let back_focal = a_elem / power;
    let slit = Vec3::new(0.0, 0.0, -back_focal);
    let x520 = chief_detector_x(&system, slit, 520.0);
    let x550 = chief_detector_x(&system, slit, 550.0);
    let x580 = chief_detector_x(&system, slit, 580.0);
    assert!(x550.abs() < 1.0, "design chief lands {x550} mm from detector centre");
    // At minimum deviation dδ/dn = 2 sin(A/2)/√(1 − n²sin²(A/2)); dn/dλ by
    // central difference on the catalogue glass; dx/dλ = BFL · dδ/dλ.
    let apex = core::f64::consts::FRAC_PI_3;
    let ddelta_dn = 2.0 * (apex / 2.0).sin() / (1.0 - (n550 * (apex / 2.0).sin()).powi(2)).sqrt();
    let dn_dlambda = (cat.get("N-BK7").expect("N-BK7").n(560.0) - cat.get("N-BK7").expect("N-BK7").n(540.0)) / 20.0;
    let theory = back_focal * ddelta_dn * dn_dlambda;
    let traced = (x580 - x520) / 60.0;
    assert!(
        (traced - theory).abs() < 0.08 * theory.abs(),
        "traced dx/dλ {traced} vs prism theory {theory} mm/nm"
    );
    assert!(
        traced < 0.0,
        "N-BK7 deviation falls with wavelength (normal dispersion)"
    );
    // Resolving-power estimates: material limit R = b·|dn/dλ| with the
    // illuminated base b ≈ beam width projected on the base,
    // 2·15 mm/cos(A/2); slit limit for a 50 µm slit imaged 1:1.
    let base_mm = 30.0 / (apex / 2.0).cos();
    let r_material = base_mm * dn_dlambda.abs() * 1e6;
    let r_slit = 550.0 / (0.05 / traced.abs());
    assert!(r_material > 1_000.0, "prism material-limit R = {r_material}");
    assert!(r_slit > 40.0 && r_slit < r_material, "slit-limit R = {r_slit}");
}

// ---- Part E: patent photographic templates --------------------------------

#[test]
fn patent_templates_recover_their_published_focal_lengths() {
    // (entry, nominal EFL mm, stop surface index) from the patent examples
    // as recorded in the lensed corpus (focalMm 49.608 / 50.062 / 100.102).
    let cases = [
        ("system.tessar-50mm", 50.0, 4usize),
        ("system.sonnar-50mm", 50.0, 6),
        ("system.heliar-100mm", 100.0, 5),
    ];
    for (id, nominal, stop) in cases {
        let system = built_sequential(id);
        let efl = paraxial_of(&system).efl().expect("EFL");
        assert!(
            (efl - nominal).abs() < 0.02 * nominal,
            "{id}: measured EFL {efl} mm vs published {nominal} mm"
        );
        assert_eq!(system.stop_index(), Some(stop), "{id} stop position");
    }
}

#[test]
fn patent_templates_scale_exactly() {
    let cat = catalogue();
    let ratio = |a: &taffeta_seq::SequentialSystem, b: &taffeta_seq::SequentialSystem| {
        paraxial_of(a).efl().expect("EFL a") / paraxial_of(b).efl().expect("EFL b")
    };
    let tessar_50 = taffeta::catalogue::tessar_scaled(&cat, 50.0).expect("tessar 50");
    let tessar_75 = taffeta::catalogue::tessar_scaled(&cat, 75.0).expect("tessar 75");
    assert!((ratio(&tessar_75, &tessar_50) - 1.5).abs() < 0.005, "Tessar scaling");
    let sonnar_50 = taffeta::catalogue::sonnar_scaled(&cat, 50.0).expect("sonnar 50");
    let sonnar_85 = taffeta::catalogue::sonnar_scaled(&cat, 85.0).expect("sonnar 85");
    assert!((ratio(&sonnar_85, &sonnar_50) - 1.7).abs() < 0.005, "Sonnar scaling");
    let heliar_100 = taffeta::catalogue::heliar_scaled(&cat, 100.0).expect("heliar 100");
    let heliar_150 = taffeta::catalogue::heliar_scaled(&cat, 150.0).expect("heliar 150");
    assert!((ratio(&heliar_150, &heliar_100) - 1.5).abs() < 0.005, "Heliar scaling");
    // The modelled patent glasses carry their published nD at the d line.
    let tessar_glass = tessar_50
        .surfaces
        .iter()
        .find(|row| row.medium_after.name().starts_with("tessar-1902-crown"))
        .expect("tessar crown surface");
    assert!(
        (tessar_glass.medium_after.n(587.5618) - 1.61132).abs() < 1e-4,
        "patent crown nD = {}",
        tessar_glass.medium_after.n(587.5618)
    );
    // Sonnar: every glass is the patent's own Example I data — no modern
    // N- glass names anywhere in the built system (the lensed record had
    // substituted N-SK16/N-BAF10; those are not carried over).
    let sonnar = built_sequential("system.sonnar-50mm");
    for row in &sonnar.surfaces {
        let name = row.medium_after.name();
        assert!(
            !name.eq_ignore_ascii_case("N-SK16") && !name.eq_ignore_ascii_case("N-BAF10"),
            "modern substitute glass {name} in the Sonnar"
        );
    }
    let front = &sonnar.surfaces[0];
    assert!(
        (front.medium_after.n(587.5618) - 1.6185).abs() < 1e-4,
        "Sonnar patent front glass nD = {}",
        front.medium_after.n(587.5618)
    );
}
