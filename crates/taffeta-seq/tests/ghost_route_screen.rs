// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The screen of ghost routes, which uses real rays and no paraxial formula.

use taffeta_core::Vec3;
use taffeta_seq::analysis::{GhostAnalysis, GhostOptions, RouteAnalysis, RouteSite};
use taffeta_seq::builder::Row;
use taffeta_seq::field::Field;

#[path = "support/routes.rs"]
mod support;
use support::{NM, all, build, close, relative};

#[test]
fn the_screen_of_a_tilted_system_ranks_as_the_full_trace_does() {
    // Two lenses, a plate at 4 degrees and a fold: no axis of symmetry is left.
    let system = build([
        Row::new(60.0, 5.0).index(1.6).semi_diameter(9.0).stop(),
        Row::new(-90.0, 12.0).semi_diameter(9.0),
        Row::new(0.0, 3.0)
            .index(1.5)
            .semi_diameter(12.0)
            .tilt_deg(Vec3::new(4.0, 0.0, 0.0)),
        Row::new(0.0, 12.0).semi_diameter(12.0),
        Row::new(0.0, 12.0)
            .mirror()
            .semi_diameter(14.0)
            .tilt_deg(Vec3::new(5.0, 40.0, 0.0)),
        Row::new(45.0, 4.0).index(1.7).semi_diameter(9.0),
        Row::new(300.0, 30.0).semi_diameter(9.0),
        Row::new(0.0, 0.0).image().semi_diameter(30.0),
    ]);
    let options = GhostOptions {
        rings: 24,
        pupil_radius_mm: Some(6.0),
        field: Some(Field::angle(1.0, 0.5)),
        ..all()
    };
    let analysis = RouteAnalysis::compute(&system, NM, &options).expect("analysis");
    let mut lit = 0;
    for (coarse, fine) in analysis.screened.iter().zip(&analysis.traced) {
        assert_eq!(coarse.route, fine.route);
        let (Some(power), Some(light)) = (coarse.power.filter(|p| *p > 0.0), fine.image) else {
            continue;
        };
        lit += 1;
        // The two patterns differ in how they cut the beam at the rims.
        relative(power, light.power, 0.25, "power");
        let spot = (coarse.spot.unwrap(), fine.spot.unwrap());
        relative(spot.0.rms_radius_mm, spot.1.rms_radius_mm, 0.25, "spot");
    }
    assert_eq!(lit, 9, "the others miss the image");
    let dark = analysis.screened.iter().filter(|g| g.spot.is_none());
    assert!(dark.into_iter().all(|g| g.power.unwrap().to_bits() == 0), "plain zero");
    // Sorted by the figure itself.
    let scores: Vec<f64> = analysis.screened.iter().map(|g| g.score.unwrap()).collect();
    assert!(scores.windows(2).all(|w| w[0] >= w[1]));
}

#[test]
fn a_cylindrical_lens_has_two_focal_lines() {
    // The internal ghost of a plano-cylindrical lens: light reflected at the curved
    // rear face focuses in one plane only, at R/2 in front of it.
    let radius = -24.0;
    let system = build([
        Row::new(0.0, 20.0).index(1.5).semi_diameter(3.0).stop(),
        Row::new(0.0, 40.0).biconic(f64::INFINITY, 0.0, radius, 0.0),
    ])
    .with_image_plane(40.0, None)
    .unwrap();
    assert!(GhostAnalysis::compute(&system, NM, &all()).is_err());
    assert!(RouteAnalysis::compute(&system, NM, &all()).is_err(), "no single pupil");
    let options = GhostOptions {
        pupil_radius_mm: Some(0.05),
        ..all()
    };
    let analysis = RouteAnalysis::compute(&system, NM, &options).expect("analysis");
    let [ghost] = &analysis.screened[..] else {
        panic!("one ghost")
    };
    let inside: Vec<_> = ghost.foci.iter().filter(|f| f.in_element).collect();
    assert_eq!(inside.len(), 1, "{:?}", ghost.foci);
    close(inside[0].distance_mm, radius.abs() / 2.0, 1e-5, "focal line");
    close(inside[0].point.z, 20.0 - radius.abs() / 2.0, 1e-5, "its place");
    // The light is a line there: wide in x, and dark for a formula that thinks of a
    // round focus. The beam keeps its full width along the cylinder.
    let station = analysis
        .findings
        .iter()
        .find(|f| matches!(f.station.site, RouteSite::InElement(_)))
        .expect("a finding");
    assert!(station.station.light.rms_radius_mm > 0.02);
}
