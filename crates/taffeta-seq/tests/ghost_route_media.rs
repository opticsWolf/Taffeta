// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Ghosts through gradient media and thin lenses, and with a stop inside the lens.

use taffeta_core::fresnel;
use taffeta_core::irradiance::TubeMesh;
use taffeta_core::material::gradient::{GradientForm, GradientProfile};
use taffeta_seq::analysis::{GhostOptions, PupilPattern, RouteAnalysis, TracedRoute};
use taffeta_seq::builder::Row;
use taffeta_seq::system::SequentialSystem;

#[path = "support/routes.rs"]
mod support;
use support::{NM, all, build, relative};

/// `n² = n0²·(1 − (g·r)²)` between two plane faces.
fn gradient_rod(n0: f64, g: f64, length: f64, image: f64) -> SequentialSystem {
    let profile = GradientProfile::radial(GradientForm::IndexSquared, vec![-(n0 * g).powi(2)]);
    build([
        Row::new(0.0, length)
            .index(n0)
            .gradient(profile)
            .semi_diameter(4.0)
            .stop(),
        Row::new(0.0, image),
    ])
    .with_image_plane(image, None)
    .unwrap()
}

#[test]
fn a_ghost_runs_back_through_a_gradient_rod_exactly() {
    // A meridional ray in this medium is y = a·sin(Γz + φ) exactly, with
    // Γ = n0·g/β and β = n·cos θ. A plane face keeps β, so the light that crosses
    // the rod three times leaves where it would after a rod three times as long.
    let (n0, g, length, image) = (1.6_f64, 0.05, 20.0, 15.0);
    let system = gradient_rod(n0, g, length, image);
    // Parallel to the axis at height h: β = n(h), and y = h·cos Γz. The light meets
    // the rod's faces at z = 0, L, 2L and 3L of the unfolded rod.
    let index = |y: f64| n0 * (1.0 - (g * y).powi(2)).sqrt();
    let trace = |h: f64| {
        let beta = index(h);
        let gamma = n0 * g / beta;
        let height = |passes: f64| h * (gamma * passes * length).cos();
        let sine = -h * gamma * (gamma * 3.0 * length).sin() * beta;
        let face = |passes: f64| {
            let n = index(height(passes));
            fresnel::power(n, 1.0.into(), beta / n)
        };
        let enters = fresnel::power(1.0, beta.into(), 1.0).t();
        let power = enters * face(1.0).r() * face(2.0).r() * face(3.0).t();
        // n·sin θ carries over into the air.
        (height(3.0) + image * sine / (1.0 - sine * sine).sqrt(), power)
    };
    for radius in [0.4, 1.5, 3.0] {
        // One ring: a centre and a hexagon. A ray stands for its part of the pupil.
        let points = PupilPattern::hexapolar(1).points();
        let areas =
            TubeMesh::hexapolar(1).source_areas(&points.iter().map(|p| p.to_vec2() * radius).collect::<Vec<_>>());
        let share = areas[1..].iter().sum::<f64>() / areas.iter().sum::<f64>();
        let options = GhostOptions {
            pupil_radius_mm: Some(radius),
            rings: 1,
            ..all()
        };
        let analysis = RouteAnalysis::compute(&system, NM, &options).expect("analysis");
        assert_eq!(analysis.gradient_gaps, [0]);
        assert_eq!(analysis.traced.len(), 1);
        let light = analysis.traced[0].image.expect("light");
        let ((_, centre), (y, rim)) = (trace(0.0), trace(radius));
        let total = (1.0 - share) * centre + share * rim;
        relative(light.power, total, 1e-11, "power");
        let rms = (share * rim * y * y / total).sqrt();
        relative(light.rms_radius_mm, rms, 1e-9, "spot");
    }
}

#[test]
fn a_stop_written_inside_the_lens_is_only_a_pupil() {
    // The stop row comes first and lies 3 mm behind the first vertex. It limits the
    // beam and has no place on the way back.
    let lens = [
        Row::new(60.0, 6.0).index(1.5).semi_diameter(20.0),
        Row::new(-60.0, 55.0).semi_diameter(20.0),
    ];
    let plain = build(lens.clone()).with_image_plane(55.0, None).unwrap();
    let mut rows = vec![Row::new(0.0, -3.0).semi_diameter(2.0).stop()];
    rows.extend(lens);
    let inside = build(rows).with_image_plane(55.0, None).unwrap();
    let options = |radius| GhostOptions {
        pupil_radius_mm: radius,
        ..all()
    };
    // Rays on the very rim of the stop are in or out by a rounding.
    let want = RouteAnalysis::compute(&plain, NM, &options(Some(1.999))).expect("plain");
    let got = RouteAnalysis::compute(&inside, NM, &options(Some(1.999))).expect("stop inside");
    assert_eq!((got.traced.len(), want.traced.len()), (1, 1));
    let own = RouteAnalysis::compute(&inside, NM, &options(None)).expect("stop inside");
    assert_eq!(own.pupil_radius_mm, 2.0);
    relative(
        got.traced[0].image.unwrap().power,
        want.traced[0].image.unwrap().power,
        1e-12,
        "power",
    );
    // A wider beam meets the stop on its straight continuation.
    let wide = GhostOptions {
        beam_radius_mm: Some(4.0),
        rings: 20,
        ..options(None)
    };
    let wide = RouteAnalysis::compute(&inside, NM, &wide).expect("wide");
    relative(
        wide.traced[0].image.unwrap().power,
        got.traced[0].image.unwrap().power,
        0.06,
        "the stop holds the rest back",
    );
}

#[test]
fn a_thin_lens_passes_a_ghost_both_ways() {
    // Two plane plates around an ideal lens. The ghost between them crosses it three
    // times, by the matrices of a thin lens and free space.
    let (f, gap, image) = (80.0, 15.0, 25.0);
    let system = build([
        Row::new(0.0, 0.0).index(1.5).semi_diameter(2.0).stop(),
        Row::new(0.0, gap),
        Row::new(0.0, gap).thin_lens(f),
        Row::new(0.0, 0.0).index(1.5),
        Row::new(0.0, image),
    ])
    .with_image_plane(image, None)
    .unwrap();
    let options = GhostOptions {
        pupil_radius_mm: Some(1.0),
        ..all()
    };
    let analysis = RouteAnalysis::compute(&system, NM, &options).expect("analysis");
    let crossings = |g: &&TracedRoute| g.route.steps().iter().filter(|s| s.surface == 2).count();
    let through: Vec<_> = analysis.traced.iter().filter(|g| crossings(g) == 3).collect();
    assert_eq!(through.len(), 4, "either face of either plate");
    let straight = |h: f64, u: f64, d: f64| (h + u * d, u);
    let bend = |(h, u): (f64, f64)| (h, u - h / f);
    let state = bend(straight(1.0, 0.0, gap));
    let state = bend(straight(state.0, state.1, 2.0 * gap));
    let state = bend(straight(state.0, state.1, 2.0 * gap));
    let (height, _) = straight(state.0, state.1, gap + image);
    for ghost in through {
        // An ideal thin lens is exact in tan θ, and so are plates without thickness.
        let options = GhostOptions { rings: 1, ..options };
        let ring = RouteAnalysis::compute(&system, NM, &options).expect("analysis");
        let one = ring.traced.iter().find(|g| g.route == ghost.route).unwrap();
        let straight_through = ring
            .traced
            .iter()
            .find(|g| g.route.reflections() == [1, 0])
            .expect("the ghost of the first plate");
        // Both spots have the same shape, so their sizes compare as heights do.
        let state = bend(straight(1.0, 0.0, gap));
        let (plain, _) = straight(state.0, state.1, gap + image);
        relative(
            one.spot.unwrap().rms_radius_mm / straight_through.spot.unwrap().rms_radius_mm,
            (height / plain).abs(),
            2e-3,
            "size of the ghost",
        );
    }
}
