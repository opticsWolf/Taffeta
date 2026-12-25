// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Light in the wrong order of a grating, and ghosts of systems with one.

use std::sync::Arc;

use taffeta_core::fresnel::{self, Index};
use taffeta_core::interaction::{Diffractive, OrderEfficiency, TableEfficiency};
use taffeta_core::phase::LinearGrating;
use taffeta_core::snell::Side;
use taffeta_seq::analysis::{GhostOptions, RouteAnalysis, RouteKind, TracedRoute};
use taffeta_seq::builder::Row;
use taffeta_seq::system::SequentialSystem;

#[path = "support/routes.rs"]
mod support;
use support::{NM, all, build, close, relative};

/// A plane transmission grating with a plate behind it and an image.
fn grating_plate(efficiency: Option<Arc<dyn OrderEfficiency>>, orders: Vec<i32>) -> SequentialSystem {
    let mut system = build([
        Row::new(0.0, 10.0).semi_diameter(20.0),
        Row::new(0.0, 5.0).index(1.5),
        Row::new(0.0, 100.0),
    ])
    .with_image_plane(100.0, None)
    .unwrap();
    system.surfaces[0].surface.interaction = Arc::new(Diffractive {
        phase: Arc::new(LinearGrating::along_x(PERIOD_MM)),
        side: Side::Transmit,
        design_order: 1,
        orders,
        efficiency,
        guided_order0: false,
    });
    system
}

const PERIOD_MM: f64 = 2.0e-3;

/// Efficiencies of a lossless binary phase grating of depth `phase`, half of whose
/// period is raised: `cos²(φ/2)` in order 0 and `(2/πm)²·sin²(φ/2)` in odd orders.
fn binary(phase: f64, highest: i32) -> TableEfficiency {
    let order = |m: i32| match m {
        0 => (phase / 2.0).cos().powi(2),
        m if m % 2 == 0 => 0.0,
        m => (2.0 / (std::f64::consts::PI * f64::from(m)) * (phase / 2.0).sin()).powi(2),
    };
    TableEfficiency {
        orders: (-highest..=highest).map(|m| (m, order(m))).collect(),
    }
}

#[test]
fn wrong_orders_follow_the_grating_equation_and_share_all_the_light() {
    let table = binary(2.0, 3);
    let missing: f64 = 1.0 - table.orders.iter().map(|o| o.1).sum::<f64>();
    let listed: Vec<i32> = (-3..=3).collect();
    let system = grating_plate(Some(Arc::new(table.clone())), listed);
    let options = GhostOptions {
        pupil_radius_mm: Some(0.5),
        trace_internal_foci: false,
        ..all()
    };
    let analysis = RouteAnalysis::compute(&system, NM, &options).expect("analysis");
    let order_of = |ghost: &TracedRoute| ghost.route.orders()[0].1;
    let wrong: Vec<_> = analysis.of_kind(RouteKind::WrongOrder).collect();
    let mut found: Vec<i32> = wrong.iter().map(|g| order_of(g)).collect();
    found.sort_unstable();
    assert_eq!(found, [-3, -2, -1, 0, 2, 3]);
    // Behind the plate each order has lost its two Fresnel reflections.
    let sine = |m: i32| f64::from(m) * NM * 1e-6 / PERIOD_MM;
    let through = |m: i32| {
        let cos = (1.0 - sine(m).powi(2)).sqrt();
        fresnel::power(1.0, Index::new(1.5, 0.0), cos).t().powi(2)
    };
    let mut before_the_plate = table.orders.iter().find(|o| o.0 == 1).unwrap().1;
    for ghost in &wrong {
        let m = order_of(ghost);
        let want = table.orders.iter().find(|o| o.0 == m).unwrap().1;
        if want == 0.0 {
            // An even order of a binary grating: it exists and is dark.
            assert!(ghost.image.is_none());
            continue;
        }
        let light = ghost.image.expect("light");
        relative(light.power, want * through(m), 1e-12, "order power");
        before_the_plate += light.power / through(m);
        let air = sine(m).asin().tan();
        let glass = (sine(m) / 1.5).asin().tan();
        close(
            ghost.spot.unwrap().centroid_mm.x,
            110.0 * air + 5.0 * glass,
            1e-10,
            "order place",
        );
    }
    relative(before_the_plate, 1.0 - missing, 1e-12, "all orders together");
    // The orders up to 3 of this grating leave out only the 5th and higher ones, and
    // the whole series sums to one.
    let tail: f64 = (2..2_000_000)
        .map(|k| 2.0 * (2.0 / (std::f64::consts::PI * f64::from(2 * k + 1)) * 1.0_f64.sin()).powi(2))
        .sum();
    close(missing, tail, 1e-6, "a lossless grating");

    // The other kind, kept apart: the plate's own ghost, in the design order.
    let double: Vec<_> = analysis.of_kind(RouteKind::Reflections).collect();
    assert_eq!(double.len(), 1);
    assert_eq!(double[0].route.reflections(), [2, 1]);
    assert_eq!(double[0].route.orders(), [(0, 1)]);
    let r = fresnel::power(1.0, Index::new(1.5, 0.0), (1.0 - sine(1).powi(2)).sqrt()).r();
    let design = table.orders.iter().find(|o| o.0 == 1).unwrap().1;
    relative(
        double[0].image.unwrap().power,
        design * (r * (1.0 - r)).powi(2),
        1e-12,
        "double reflection behind a grating",
    );
    assert_eq!(analysis.of_kind(RouteKind::WrongOrderAndReflections).count(), 0);
    let both = GhostOptions {
        wrong_order_reflections: true,
        ..options
    };
    let both = RouteAnalysis::compute(&system, NM, &both).expect("analysis");
    assert_eq!(both.of_kind(RouteKind::WrongOrderAndReflections).count(), 6);
}

#[test]
fn an_order_without_an_efficiency_has_no_power_and_an_evanescent_one_is_no_route() {
    // The builder's gratings are ideal: they know the design order only.
    let system = grating_plate(None, Vec::new());
    let quiet = RouteAnalysis::compute(&system, NM, &all()).expect("analysis");
    assert_eq!(quiet.of_kind(RouteKind::WrongOrder).count(), 0);
    let options = GhostOptions {
        unlisted_orders: 5,
        pupil_radius_mm: Some(0.5),
        ..all()
    };
    let analysis = RouteAnalysis::compute(&system, NM, &options).expect("analysis");
    let mut found = Vec::new();
    for ghost in analysis.of_kind(RouteKind::WrongOrder) {
        found.push(ghost.route.orders()[0].1);
        assert!(!ghost.route.has_known_power());
        assert!(ghost.image.is_none() && ghost.stations.is_empty());
        assert!(ghost.spot.is_some(), "but it is known where it lands");
    }
    found.sort_unstable();
    // Period 2 µm: sin θ = 0.294·m, so orders ±4 and ±5 do not exist.
    assert_eq!(found, [-3, -2, -1, 0, 2, 3]);
    let screened = analysis
        .screened
        .iter()
        .filter(|s| s.route.kind() == RouteKind::WrongOrder);
    assert!(screened.clone().count() == 6);
    assert!(screened.into_iter().all(|s| s.power.is_none() && s.score.is_none()));
    assert!(analysis.findings.iter().all(|f| f.route.has_known_power()));
}

#[test]
fn a_guided_order_is_refused() {
    // A guided order, whose share depends on the other orders.
    let mut guided = grating_plate(None, Vec::new());
    let Some(grating) = guided.surfaces[0].surface.interaction.diffractive().cloned() else {
        panic!("a grating")
    };
    guided.surfaces[0].surface.interaction = Arc::new(Diffractive {
        guided_order0: true,
        ..grating
    });
    let error = RouteAnalysis::compute(&guided, NM, &all()).expect_err("refused");
    assert!(error.to_string().contains("guided order"));
}
