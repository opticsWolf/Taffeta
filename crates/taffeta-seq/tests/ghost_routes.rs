// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Ghosts of systems with mirrors and tilted parts.
//!
//! The references are closed forms, the straight lens a fold comes from, and the
//! analysis of straight lenses. The comparison with a non-sequential trace is in
//! `crates/taffeta/tests/ghost_route_oracle.rs`.

use std::sync::Arc;

use taffeta_core::coating::{Coating, IdealCoating};
use taffeta_core::fresnel::{self, Amplitudes, Index, Power};
use taffeta_core::interaction::{InteractionKind, PassThrough};
use taffeta_core::material::Vacuum;
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Conic, Ray, Surface, Vec3};
use taffeta_seq::aiming::Launcher;
use taffeta_seq::analysis::{
    GhostAnalysis, GhostOptions, RouteAnalysis, RouteEvent, RouteKind, RouteSite, TracedRoute, route_system,
};
use taffeta_seq::builder::Row;
use taffeta_seq::field::{Field, Pupil};
use taffeta_seq::system::{SeqSurface, SequentialSystem, SurfaceRole};
use taffeta_seq::trace;

#[path = "support/routes.rs"]
mod support;
use support::{NM, all, build, close, relative};

/// Rows of a Cooke triplet's shape, up to its image distance.
const TRIPLET: [(f64, f64, f64); 6] = [
    (30.0189, 4.0, 1.62041),
    (-63.0945, 4.21698, 1.0),
    (-18.2466, 4.0, 1.62004),
    (31.338, 2.17393, 1.0),
    (623.507, 4.0, 1.62041),
    (-16.4225, 43.5928, 1.0),
];

fn triplet() -> SequentialSystem {
    let rows = TRIPLET.iter().enumerate().map(|(k, &(radius, gap, n))| {
        let row = Row::new(radius, gap).index(n);
        if k == 3 { row.semi_diameter(4.0).stop() } else { row }
    });
    build(rows).with_image_plane(43.5928, None).unwrap()
}

#[test]
fn a_straight_lens_has_the_same_ghosts_either_way() {
    let options = GhostOptions {
        fourth_order_top_k: usize::MAX,
        field: Some(Field::angle_y(3.0)),
        ..all()
    };
    let lens = GhostAnalysis::compute(&triplet(), NM, &options).expect("lens");
    let routes = RouteAnalysis::compute(&triplet(), NM, &options).expect("routes");
    assert_eq!(routes.traced.len(), lens.traced.len());
    assert!(routes.traced.len() > 100);
    let mut lit = 0;
    for ghost in &lens.traced {
        let mut reflections = vec![ghost.path.first, ghost.path.second];
        reflections.extend(ghost.again.iter().flat_map(|again| [again.first, again.second]));
        let same: Vec<_> = routes
            .traced
            .iter()
            .filter(|r| r.route.reflections() == reflections)
            .collect();
        assert_eq!(same.len(), 1, "{reflections:?}");
        assert_eq!(same[0].image.is_some(), ghost.image.is_some());
        if let (Some(got), Some(want)) = (same[0].image, ghost.image) {
            lit += 1;
            relative(got.power, want.power, 1e-13, "power");
            close(got.rms_radius_mm, want.rms_radius_mm, 1e-12, "spot");
            relative(got.geometric_peak, want.geometric_peak, 1e-10, "peak");
        }
        // As many surfaces are looked at, with the same light.
        let on_surfaces = |light: f64, sum: f64| sum + light;
        let got = same[0]
            .stations
            .iter()
            .filter(|s| matches!(s.site, RouteSite::Surface { .. }))
            .map(|s| s.light.power)
            .fold(0.0, on_surfaces);
        let want = ghost
            .stations
            .iter()
            .filter(|s| matches!(s.site, taffeta_seq::analysis::GhostSite::Surface { .. }))
            .map(|s| s.light.power)
            .fold(0.0, on_surfaces);
        relative(got, want, 1e-12, "light on the surfaces");
    }
    assert!(lit > 100, "{lit}");
}

/// A mirror that returns `rho` of either polarization and turns the field over as a
/// metal does, so that what leaves it is the mirror image of what arrives.
#[derive(Debug)]
struct Metal {
    rho_s: f64,
    rho_p: f64,
}

impl Coating for Metal {
    fn response(&self, _: f64, _: f64, _: Index, _: Index, _: bool) -> Power {
        Power {
            rs: self.rho_s,
            rp: self.rho_p,
            ts: 0.0,
            tp: 0.0,
        }
    }

    fn amplitudes(&self, _: f64, _: f64, _: Index, _: Index, _: bool) -> Option<Amplitudes> {
        let zero = Index::new(0.0, 0.0);
        // The signs of Fresnel's r for a very large index.
        let metal = fresnel::amplitudes_and_power(Index::new(1.0, 0.0), Index::new(1e9, 0.0), 0.7).0;
        let sign = |r: Index| Index::new(r.re.signum(), 0.0);
        Some(Amplitudes {
            rs: sign(metal.rs) * self.rho_s.sqrt(),
            rp: sign(metal.rp) * self.rho_p.sqrt(),
            ts: zero,
            tp: zero,
            cos_t: Index::new(1.0, 0.0),
        })
    }
}

/// The triplet with a flat mirror at 45° behind surface 3, or straight.
fn folded_triplet(mirror: Option<Metal>, turn_deg: f64) -> SequentialSystem {
    // Room for the mirror: the same gap in both systems.
    let (before, after) = (9.0, 11.0);
    let mut rows = Vec::new();
    for (k, &(radius, gap, n)) in TRIPLET.iter().enumerate() {
        let gap = match k {
            3 if mirror.is_some() => before,
            3 => before + after,
            _ => gap,
        };
        let row = Row::new(radius, gap).index(n);
        // With rims, as light the fold sends sideways would otherwise meet the
        // surfaces' unbounded continuation.
        rows.push(if k == 3 {
            row.semi_diameter(4.0).stop()
        } else {
            row.semi_diameter(9.0)
        });
        if k == 3 && mirror.is_some() {
            rows.push(Row::new(0.0, after).mirror().tilt_deg(Vec3::new(45.0, 0.0, turn_deg)));
        }
    }
    let mut system = build(rows).with_image_plane(30.0, None).unwrap();
    if let Some(mirror) = mirror {
        system.surfaces[4].surface.coating = Some(Arc::new(mirror));
    }
    system
}

fn reflections_in_lens(ghost: &TracedRoute, mirror: Option<usize>) -> Vec<usize> {
    let lens_row = |k: usize| k - usize::from(mirror.is_some_and(|m| k > m));
    ghost.route.reflections().into_iter().map(lens_row).collect()
}

/// The lens surfaces it meets.
fn way_in_lens(ghost: &TracedRoute, mirror: Option<usize>) -> Vec<usize> {
    let rows = ghost.route.steps().iter().map(|s| s.surface);
    let lens = rows.filter(|&k| Some(k) != mirror);
    lens.map(|k| k - usize::from(mirror.is_some_and(|m| k > m))).collect()
}

fn mirror_passes(ghost: &TracedRoute) -> i32 {
    let passes = ghost.route.steps().iter().filter(|s| s.event == RouteEvent::Mirror);
    i32::try_from(passes.count()).unwrap()
}

#[test]
fn a_flat_fold_changes_nothing_but_the_mirrors_share() {
    let rho = 0.83;
    let states = [
        None,
        Some(JonesVector::linear_horizontal()),
        Some(JonesVector::linear_vertical()),
        Some(JonesVector::new(Index::new(0.6, 0.0), Index::new(0.3, -0.7))),
    ];
    // The second fold also turns about the beam, so that s and p are neither along
    // x nor along y.
    for turn in [0.0, 30.0] {
        for polarization in states {
            let options = GhostOptions {
                field: Some(Field::angle(2.0, 3.0)),
                polarization,
                ..all()
            };
            let straight = RouteAnalysis::compute(&folded_triplet(None, 0.0), NM, &options).expect("straight");
            let metal = Metal { rho_s: rho, rho_p: rho };
            let folded = RouteAnalysis::compute(&folded_triplet(Some(metal), turn), NM, &options).expect("folded");
            // A route may also come back from the fold the way it went in. The main
            // beam, at 45°, does not do that, but the wide cone behind the ghost
            // focus of the last surface holds a few rays that do.
            assert_eq!(straight.traced.len(), 15);
            let lit = |a: &RouteAnalysis| a.traced.iter().filter(|g| g.image.is_some()).count();
            assert_eq!(lit(&straight), 13);
            assert!(lit(&folded) > 13);
            for want in &straight.traced {
                let got = folded
                    .traced
                    .iter()
                    .find(|g| way_in_lens(g, Some(4)) == way_in_lens(want, None))
                    .expect("the same ghost");
                assert_eq!(reflections_in_lens(got, Some(4)), reflections_in_lens(want, None));
                assert_eq!(got.image.is_some(), want.image.is_some());
                if want.image.is_none() {
                    continue;
                }
                // One pass, or three when it reflects on either side of the mirror.
                let [first, second] = reflections_in_lens(want, None)[..] else {
                    panic!("two reflections")
                };
                let passes = if first >= 4 && second < 4 { 3 } else { 1 };
                assert_eq!(mirror_passes(got), passes);
                let (a, b) = (got.image.expect("light"), want.image.expect("light"));
                relative(a.power, b.power * rho.powi(passes), 1e-11, "power");
                relative(a.rms_radius_mm, b.rms_radius_mm, 1e-10, "spot size");
                let (a, b) = (got.spot.unwrap(), want.spot.unwrap());
                assert_eq!(a.rays, b.rays);
                close(a.centroid_mm.norm(), b.centroid_mm.norm(), 1e-9, "spot place");
                // Every focus is where it was, measured along the light.
                let foci = |ghost: &TracedRoute| -> Vec<f64> {
                    let inside = ghost.stations.iter().filter_map(|s| match s.site {
                        RouteSite::InElement(focus) => Some(focus.distance_mm),
                        RouteSite::Surface { .. } => None,
                    });
                    inside.collect()
                };
                let (a, b) = (foci(got), foci(want));
                assert_eq!(a.len(), b.len());
                a.iter()
                    .zip(&b)
                    .for_each(|(a, b)| close(*a, *b, 1e-8, "focus inside glass"));
            }
        }
    }
}

#[test]
fn a_fold_treats_s_and_p_apart() {
    // A thin beam on the axis, where the glass does not tell s from p: what is left
    // is the mirror's own ratio, once for each time the ghost comes back to it.
    let (rho_s, rho_p) = (0.95, 0.7);
    let power = |state: JonesVector| {
        let options = GhostOptions {
            pupil_radius_mm: Some(1e-3),
            polarization: Some(state),
            ..all()
        };
        RouteAnalysis::compute(&folded_triplet(Some(Metal { rho_s, rho_p }), 0.0), NM, &options).expect("analysis")
    };
    // The mirror is tilted about x: x is s, y is p.
    let (s, p) = (
        power(JonesVector::linear_horizontal()),
        power(JonesVector::linear_vertical()),
    );
    let mut three = 0;
    for one in s.traced.iter().filter(|g| g.image.is_some()) {
        let two = p.traced.iter().find(|g| g.route == one.route).expect("the same route");
        let passes = mirror_passes(one);
        three += i32::from(passes == 3);
        let ratio = one.image.unwrap().power / two.image.unwrap().power;
        relative(ratio, (rho_s / rho_p).powi(passes), 1e-6, "ratio of s to p");
    }
    assert_eq!(three, 8, "two surfaces behind the mirror, four in front");
}

/// A plate, a plane mirror behind it, and the image in front of both.
fn plate_and_mirror(n: f64, thickness: f64, gap: f64, image: f64, mirror_r: f64) -> SequentialSystem {
    let mut system = build([
        Row::new(0.0, thickness).index(n).semi_diameter(50.0).stop(),
        Row::new(0.0, gap),
        Row::new(0.0, -gap).mirror(),
        Row::new(0.0, -thickness).index(n),
        Row::new(0.0, -image),
        Row::new(0.0, 0.0).image(),
    ]);
    system.surfaces[2].surface.coating = Some(Arc::new(IdealCoating {
        reflectance: mirror_r,
        transmittance: 0.0,
    }));
    system
}

#[test]
fn a_plate_in_front_of_a_mirror_has_the_closed_form_ghosts() {
    let (n, thickness, gap, image, m) = (1.5_f64, 5.0, 12.0, 30.0, 0.8_f64);
    let angle = 10.0_f64.to_radians();
    let options = GhostOptions {
        field: Some(Field::angle_y(10.0)),
        pupil_radius_mm: Some(0.5),
        ..all()
    };
    let system = plate_and_mirror(n, thickness, gap, image, m);
    let analysis = RouteAnalysis::compute(&system, NM, &options).expect("analysis");
    let power = fresnel::power(1.0, n.into(), angle.cos());
    let (r, t) = (power.r(), power.t());
    let tan_glass = (angle.sin() / n).asin().tan();
    // Unintended reflections, power, and passes through the glass and the gap. One
    // reflection is enough here, since the image is on the object's side. The two
    // faces are bare, so r and t are the same from either side.
    let mut want = vec![
        (vec![0], r, 0, 0),
        (vec![1], r * t.powi(2), 2, 0),
        // Back to the mirror from the outside of the plate, or from its far face.
        (vec![3], r * t.powi(4) * m.powi(2), 2, 4),
        (vec![4], r * t.powi(6) * m.powi(2), 4, 4),
        // Twice in the plate on the way in, or on the way out.
        (vec![1, 0], r.powi(2) * t.powi(4) * m, 4, 2),
        (vec![4, 3], r.powi(2) * t.powi(4) * m, 4, 2),
        // Twice back to the mirror, by any two of the ways above.
        (vec![3, 1], r.powi(2) * t.powi(4) * m.powi(3), 2, 6),
        (vec![3, 0], r.powi(2) * t.powi(6) * m.powi(3), 4, 6),
        (vec![4, 1], r.powi(2) * t.powi(6) * m.powi(3), 4, 6),
        (vec![4, 0], r.powi(2) * t.powi(8) * m.powi(3), 6, 6),
    ];
    assert_eq!(analysis.traced.len(), want.len());
    let mut total = 0.0;
    for ghost in &analysis.traced {
        let light = ghost.image.expect("light");
        let spot = ghost.spot.expect("spot");
        total += light.power;
        let at = want
            .iter()
            .position(|(reflections, ..)| *reflections == ghost.route.reflections())
            .unwrap_or_else(|| panic!("not expected: {:?}", ghost.route.reflections()));
        let (path, power, glass, air) = want.remove(at);
        relative(light.power, power, 1e-12, &format!("power of {path:?}"));
        let y = f64::from(glass) * thickness * tan_glass + (f64::from(air) * gap + image) * angle.tan();
        close(spot.centroid_mm.y, y, 1e-10, &format!("place of {path:?}"));
    }
    // The same sum from the plate as a whole, to second order in r: it reflects
    // r + r·t² and lets t² (1 + r²) through.
    let back = r + r * t * t;
    let sum = back + t.powi(4) * (2.0 * r * r * m + m * m * back + m.powi(3) * back * back);
    relative(total, sum, 1e-12, "sum");
}

#[test]
fn a_route_unfolds_into_a_sequential_system() {
    let options = GhostOptions {
        fourth_order_top_k: 40,
        field: Some(Field::angle_y(2.0)),
        ..all()
    };
    let metal = Metal { rho_s: 0.9, rho_p: 0.8 };
    let mirrored = plate_and_mirror(1.6, 4.0, 7.0, 20.0, 0.9);
    for system in [folded_triplet(Some(metal), 20.0), mirrored, triplet()] {
        let options = GhostOptions {
            pupil_radius_mm: Some(1.0),
            ..options
        };
        let analysis = RouteAnalysis::compute(&system, NM, &options).expect("analysis");
        let nominal = system.resolve().unwrap();
        let launcher = Launcher::new(&nominal, NM).unwrap().with_pupil_radius(1.0);
        let chief = launcher
            .launch(Field::angle_y(2.0), Pupil { px: 0.0, py: 0.0 })
            .unwrap();
        for ghost in analysis.traced.iter().filter(|g| g.spot.is_some_and(|s| s.rays == 127)) {
            let unfolded = route_system(&system, NM, &ghost.route).expect("unfolds");
            assert_eq!(unfolded.len(), ghost.route.steps().len());
            let unfolded = unfolded.resolve().expect("resolves");
            // Its vertices are the nominal ones, however many frames lie between.
            for (row, step) in unfolded.surfaces().iter().zip(ghost.route.steps()) {
                let off = (row.vertex() - nominal.surfaces()[step.surface].vertex()).norm();
                assert!(off < 1e-10, "{off}");
            }
            let end = trace::trace_through(&unfolded, &chief).expect("reaches the image");
            let hit = end.record_at_image(&unfolded).expect("image");
            let spot = ghost.spot.unwrap();
            assert!((hit.local.xy() - spot.centroid_mm).norm() < 3.0 * spot.rms_radius_mm + 1e-6);
            let power = ghost.image.expect("light").power;
            relative(end.throughput, power, 0.05, "throughput of the chief ray");
        }
    }
}

#[test]
fn what_cannot_be_followed_is_refused_with_a_reason() {
    let refusal = |system: &SequentialSystem| {
        RouteAnalysis::compute(system, NM, &all())
            .expect_err("refused")
            .to_string()
    };
    // One surface with two coatings.
    let mut two_coatings = plate_and_mirror(1.5, 5.0, 12.0, 30.0, 0.8);
    two_coatings.surfaces[3].surface.coating = Some(Arc::new(IdealCoating {
        reflectance: 0.5,
        transmittance: 0.5,
    }));
    assert!(refusal(&two_coatings).contains("one coating"));
    // One surface that lets light through first and reflects it later.
    let mut splitter = build([
        Row::new(0.0, 10.0).index(1.0).semi_diameter(5.0).stop(),
        Row::new(0.0, -10.0).mirror(),
        Row::new(0.0, 10.0).mirror(),
        Row::new(0.0, 0.0).image(),
    ]);
    let half: Arc<dyn Coating> = Arc::new(IdealCoating {
        reflectance: 0.5,
        transmittance: 0.5,
    });
    splitter.surfaces[0].surface.coating = Some(Arc::clone(&half));
    splitter.surfaces[2].surface.coating = Some(half);
    assert!(refusal(&splitter).contains("which of the two is intended"));
    // Two lens surfaces in the wrong order.
    let mut behind = build([
        Row::new(50.0, 4.0).index(1.5).semi_diameter(5.0).stop(),
        Row::new(-50.0, -1.0),
        Row::new(40.0, 4.0).index(1.6),
        Row::new(-40.0, 50.0),
    ])
    .with_image_plane(50.0, None)
    .unwrap();
    assert!(refusal(&behind).contains("negative gap"));
    // No image.
    behind.surfaces.truncate(1);
    assert!(refusal(&behind).contains("image surface"));
    // A route of one system in another.
    let analysis = RouteAnalysis::compute(&triplet(), NM, &all()).expect("analysis");
    let foreign = &analysis.traced[0].route;
    let error = route_system(&plate_and_mirror(1.5, 5.0, 12.0, 30.0, 0.8), NM, foreign);
    assert!(error.expect_err("refused").to_string().contains("does not belong"));
}

#[test]
fn a_tilted_part_and_its_reference_planes_keep_their_places() {
    // The same decentred and tilted plate once with a break on its rows and once
    // between two reference planes that carry it.
    let tilt = Vec3::new(8.0, 5.0, 0.0);
    let direct = build([
        Row::new(70.0, 5.0).index(1.6).semi_diameter(8.0).stop(),
        Row::new(-90.0, 10.0),
        Row::new(0.0, 4.0).index(1.5).tilt_deg(tilt),
        Row::new(0.0, 50.0),
    ])
    .with_image_plane(50.0, None)
    .unwrap();
    let planes = build([
        Row::new(70.0, 5.0).index(1.6).semi_diameter(8.0).stop(),
        Row::new(-90.0, 10.0),
        Row::new(0.0, 0.0).dummy().tilt_deg(tilt),
        Row::new(0.0, 4.0).index(1.5),
        Row::new(0.0, 50.0),
    ])
    .with_image_plane(50.0, None)
    .unwrap();
    assert_eq!(planes.surfaces[2].role, SurfaceRole::Dummy);
    assert_eq!(
        planes.surfaces[2].surface.interaction.kind(),
        InteractionKind::PassThrough
    );
    let options = GhostOptions {
        pupil_radius_mm: Some(3.0),
        ..all()
    };
    let one = RouteAnalysis::compute(&direct, NM, &options).expect("direct");
    let two = RouteAnalysis::compute(&planes, NM, &options).expect("planes");
    assert_eq!((one.traced.len(), two.traced.len()), (6, 6));
    for ghost in &one.traced {
        let rows: Vec<usize> = ghost
            .route
            .reflections()
            .into_iter()
            .map(|k| if k >= 2 { k + 1 } else { k })
            .collect();
        let twin = two
            .traced
            .iter()
            .find(|g| g.route.reflections() == rows)
            .expect("the same ghost");
        let (a, b) = (ghost.image.unwrap(), twin.image.unwrap());
        relative(a.power, b.power, 1e-12, "power");
        let off = ghost.spot.unwrap().centroid_mm - twin.spot.unwrap().centroid_mm;
        assert!(off.norm() < 1e-10, "{off:?}");
    }
    // Reflected at both faces of the tilted plate: by the mirror law, a plate whose
    // faces are parallel sends its own ghost out along the main beam.
    let own = one
        .traced
        .iter()
        .find(|g| g.route.reflections() == [3, 2])
        .expect("the plate's ghost");
    let system = route_system(&direct, NM, &own.route).unwrap().resolve().unwrap();
    let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), NM, 1.0).unwrap();
    let out = trace::trace_through(&system, &ray).unwrap().exit.direction;
    assert!((out - Vec3::z()).norm() < 1e-14);
}

/// Two mirrors that face each other, with an obstruction and a hole, so that the
/// light can also take the mirrors in another order.
#[test]
fn light_does_not_go_round_forever_between_two_mirrors() {
    let plane = |z: f64| {
        SeqSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(PassThrough)),
            Arc::new(Vacuum),
            z,
        )
    };
    let mut system = build([
        Row::new(0.0, 5.0).index(1.5).semi_diameter(30.0).stop(),
        Row::new(0.0, 100.0),
        Row::new(-300.0, -90.0).mirror(),
        Row::new(-150.0, 110.0).mirror(),
    ]);
    system.push(plane(0.0).with_role(SurfaceRole::Image));
    let options = GhostOptions {
        pupil_radius_mm: Some(20.0),
        ..all()
    };
    let analysis = RouteAnalysis::compute(&system, NM, &options).expect("analysis");
    // Every way from the primary: to the secondary, or back to the plate and home
    // again. No round trip between the mirrors is taken twice without a reflection.
    for ghost in &analysis.screened {
        let steps = ghost.route.steps();
        for part in steps.split(|s| s.event == RouteEvent::Reflect) {
            let primary = part.iter().filter(|s| s.surface == 2).count();
            assert!(primary <= 2, "{:?}", ghost.route);
        }
    }
    let kinds = |kind| analysis.screened.iter().filter(|s| s.route.kind() == kind).count();
    assert!(kinds(RouteKind::Reflections) > 5);
    // One reflection at the corrector is enough: the primary sends light past the
    // secondary back to the corrector.
    assert!(analysis.screened.iter().any(|s| s.route.reflections() == [1]));
}

/// Times the analysis of a folded triplet. Run it alone, in release.
#[test]
#[ignore = "timing; run in release"]
fn time_the_routes_of_a_folded_triplet() {
    let metal = Metal { rho_s: 0.9, rho_p: 0.9 };
    let system = folded_triplet(Some(metal), 0.0);
    for (name, options) in [
        ("top 5", GhostOptions::default()),
        ("all", all()),
        (
            "top 5 and fourth order",
            GhostOptions {
                fourth_order_top_k: 5,
                ..GhostOptions::default()
            },
        ),
    ] {
        let mut times: Vec<f64> = (0..21)
            .map(|_| {
                let start = std::time::Instant::now();
                let analysis = RouteAnalysis::compute(&system, NM, &options).expect("analysis");
                let time = start.elapsed().as_secs_f64() * 1e3;
                assert!(!analysis.traced.is_empty());
                time
            })
            .collect();
        times.sort_by(f64::total_cmp);
        println!("{name}: median {:.3} ms, fastest {:.3} ms", times[10], times[0]);
    }
}
