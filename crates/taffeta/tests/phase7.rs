//! Phase 7 Part A: non-rotational surfaces in the sequential path — biconic
//! and toroidal rows, per-meridian paraxial analysis, and the document /
//! Format 1 / ZMX round trips. (Part B generators append below.)

#![allow(clippy::expect_used, clippy::unwrap_used)]

use taffeta::document::component_rows;
use taffeta::format1::export_system;
use taffeta::import;
use taffeta_core::{Ray, Vec3};
use taffeta_io::document::{ComponentDocument, GeometrySpec};
use taffeta_materials::presets::presets;
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::trace;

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
