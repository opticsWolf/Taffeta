//! Ghosts of systems with pumped elements.
//!
//! A constant factor per pass makes the answer a matter of counting: a ghost has
//! the power of the passive one times the factor to the number of crossings.
//! `crates/taffeta/tests/ghost_route_oracle.rs` checks shaped pumps against the
//! non-sequential tracer.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use std::sync::Arc;

use taffeta_core::Vec3;
use taffeta_core::material::MaterialLibrary;
use taffeta_core::material::gradient::{GradientForm, GradientProfile};
use taffeta_core::polarization::JonesVector;
use taffeta_gain::{Across, Along, GainMedium, HostLoss, PlacedGain, Pump, Saturation};
use taffeta_seq::analysis::{
    GhostAnalysis, GhostOptions, GhostPath, GhostScreen, GhostSite, RouteAnalysis, RouteEvent, RouteStep,
};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::system::SequentialSystem;
use taffeta_seq::{GapBody, SeqError, SystemGain};

const NM: f64 = 587.5618;
const FACTOR: f64 = 3.0;

/// The image of the triplet comes after row 6.
const ROWS: usize = 7;

/// A Cooke triplet with a reference plane inside its first lens: rows 0 to 2 are
/// that lens.
fn triplet() -> SequentialSystem {
    SystemBuilder::new()
        .row(Row::new(30.0189, 1.5).index(1.62041))
        .row(Row::new(0.0, 2.5).index(1.62041).dummy())
        .row(Row::new(-63.0945, 4.21698))
        .row(Row::new(-18.2466, 4.0).index(1.62004))
        .row(Row::new(31.338, 2.17393).semi_diameter(4.0).stop())
        .row(Row::new(623.507, 4.0).index(1.62041))
        .row(Row::new(-16.4225, 43.5928))
        .build(&MaterialLibrary::new())
        .unwrap()
        .with_image_plane(43.5928, None)
        .unwrap()
}

/// Pumps the first lens of the triplet.
fn pumped(system: &SequentialSystem, medium: GainMedium) -> SystemGain {
    fill(system, medium, &[0, 1]).unwrap()
}

fn fill(system: &SequentialSystem, medium: GainMedium, gaps: &[usize]) -> Result<SystemGain, SeqError> {
    let resolved = system.resolve().unwrap();
    let body = GapBody::at_entrance(&resolved, gaps)?;
    SystemGain::new(&resolved).fill(PlacedGain::new("lens", Arc::new(medium), body.frame), gaps)
}

fn constant(factor: f64) -> GainMedium {
    GainMedium::per_pass(factor)
        .unwrap()
        .with_host_loss(HostLoss::None)
        .unwrap()
}

/// How often a ghost crosses the first lens: once, and twice more for each
/// reflection at its front.
fn crossings(path: GhostPath, again: Option<GhostPath>) -> i32 {
    let turns = [Some(path), again];
    1 + 2 * turns.iter().flatten().filter(|path| path.second == 0).count() as i32
}

fn everything() -> GhostOptions {
    GhostOptions {
        top_k: usize::MAX,
        fourth_order_top_k: usize::MAX,
        rings: 4,
        grid: 16,
        ..GhostOptions::default()
    }
}

fn near(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() <= 1e-12 * want.abs(), "{what}: {got} against {want}");
}

#[test]
fn a_pump_that_changes_nothing_gives_the_passive_analysis_bit_for_bit() {
    let system = triplet();
    let gain = pumped(&system, constant(1.0));
    for polarization in [None, Some(JonesVector::linear_at(0.4))] {
        let options = GhostOptions {
            polarization,
            ..everything()
        };
        let passive = GhostAnalysis::compute(&system, NM, &options).unwrap();
        let same = GhostAnalysis::compute_with_gain(&system, NM, &options, &gain).unwrap();
        // The mean of ones over the pattern is one only to rounding.
        assert_eq!(passive.traced.len(), same.traced.len());
        for ghost in &passive.traced {
            let of = |g: &&taffeta_seq::analysis::TracedGhost| g.path == ghost.path && g.again == ghost.again;
            assert_eq!(same.traced.iter().find(of), Some(ghost));
        }
        assert!(
            passive
                .screen
                .ghosts
                .iter()
                .all(|g| g.gain.to_bits() == 1.0f64.to_bits())
        );

        let options = GhostOptions {
            fourth_order_top_k: 0,
            ..options
        };
        let passive = RouteAnalysis::compute(&system, NM, &options).unwrap();
        let same = RouteAnalysis::compute_with_gain(&system, NM, &options, &gain).unwrap();
        assert_eq!(passive, same);
    }
}

#[test]
fn a_ghost_gains_on_every_crossing() {
    let system = triplet();
    let gain = pumped(&system, constant(FACTOR));
    for polarization in [None, Some(JonesVector::linear_at(0.4))] {
        let options = GhostOptions {
            polarization,
            ..everything()
        };
        let passive = GhostAnalysis::compute(&system, NM, &options).unwrap();
        let hot = GhostAnalysis::compute_with_gain(&system, NM, &options, &gain).unwrap();
        let orders = |a: &GhostAnalysis| [a.screen.ghosts.clone(), a.screen.fourth_order.clone()].concat();
        let cold = orders(&passive);
        assert_eq!(cold.len(), 15 + 190);
        for ghost in orders(&hot) {
            let before = cold
                .iter()
                .find(|g| g.path == ghost.path && g.again == ghost.again)
                .unwrap();
            let expected = FACTOR.powi(crossings(ghost.path, ghost.again));
            near(ghost.gain, expected, "gain");
            near(ghost.score, before.score * expected, "score");
            assert_eq!(ghost.reflectance, before.reflectance);
            assert_eq!(ghost.foci, before.foci);
        }
        assert_eq!(hot.traced.len(), passive.traced.len());
        for ghost in &hot.traced {
            let before = passive
                .traced
                .iter()
                .find(|g| g.path == ghost.path && g.again == ghost.again)
                .unwrap();
            let expected = FACTOR.powi(crossings(ghost.path, ghost.again));
            match (&ghost.image, &before.image) {
                (Some(light), Some(cold)) => {
                    near(light.power, cold.power * expected, "power");
                    near(light.rms_radius_mm, cold.rms_radius_mm, "size");
                }
                (light, cold) => assert_eq!(light, cold),
            }
        }
    }
}

/// What falls on a surface has the gain up to there and no more.
#[test]
fn a_station_has_the_gain_up_to_it() {
    let system = triplet();
    let gain = pumped(&system, constant(FACTOR));
    let options = everything();
    let passive = GhostAnalysis::compute(&system, NM, &options).unwrap();
    let hot = GhostAnalysis::compute_with_gain(&system, NM, &options, &gain).unwrap();
    // Reflected at the second lens and at the front of the first.
    let path = GhostPath { first: 3, second: 0 };
    let find = |a: &GhostAnalysis| {
        let found = a.traced.iter().find(|g| g.path == path && g.again.is_none());
        found.unwrap().stations.clone()
    };
    let mut seen = Vec::new();
    for (light, cold) in find(&hot).iter().zip(find(&passive)) {
        if let GhostSite::Surface { surface, .. } = light.site {
            let ratio = light.light.power / cold.light.power;
            seen.push((surface, ratio.log(FACTOR).round() as i32));
            near(ratio, FACTOR.powi(seen.last().unwrap().1), "station");
        }
    }
    // The back of the lens is met before the second crossing and after the third.
    assert_eq!(seen, [(2, 1), (0, 2), (2, 3), (3, 3), (4, 3), (5, 3), (6, 3)]);
}

#[test]
fn both_analyses_agree_on_a_shaped_pump_with_loss() {
    let across = Across::SuperGaussian {
        radius_mm: 2.0,
        order: 4.0,
        centre_mm: [0.5, -0.2],
    };
    let along = Along::BeerLambert {
        absorption_per_mm: 0.3,
        direction: Vec3::z(),
        entrance_mm: Vec3::zeros(),
    };
    let medium = GainMedium::small_signal(0.6, Pump::shape(across, along).unwrap())
        .unwrap()
        .with_host_loss(HostLoss::PerMm(0.02))
        .unwrap();
    let system = triplet();
    let gain = pumped(&system, medium);
    // A beam that no aperture cuts, as the screen takes it.
    let options = GhostOptions {
        fourth_order_top_k: 0,
        rings: 12,
        pupil_radius_mm: Some(1.5),
        ..everything()
    };
    let lens = GhostAnalysis::compute_with_gain(&system, NM, &options, &gain).unwrap();
    let passive = GhostAnalysis::compute(&system, NM, &options).unwrap();
    let routes = RouteAnalysis::compute_with_gain(&system, NM, &options, &gain).unwrap();
    assert_eq!((lens.traced.len(), routes.traced.len()), (15, 15));
    let mut largest = 0.0_f64;
    for route in &routes.traced {
        let reflections = route.route.reflections();
        let path = GhostPath {
            first: reflections[0],
            second: reflections[1],
        };
        let of = |a: &GhostAnalysis| a.traced.iter().find(|g| g.path == path).unwrap().image;
        let (Some(a), Some(b), Some(cold)) = (of(&lens), route.image, of(&passive)) else {
            panic!("{path:?} has no light");
        };
        assert!((a.power - b.power).abs() < 1e-11 * b.power, "{path:?}: {a:?} {b:?}");
        // The paraxial screen sees nearly the gain of the real rays.
        let real = a.power / cold.power;
        let screened = lens.screen.get(path).unwrap().gain;
        largest = largest.max((screened / real - 1.0).abs());
    }
    assert!(largest < 0.15, "{largest}");
}

#[test]
fn a_strongly_amplified_ghost_is_traced_although_its_coatings_rank_it_last() {
    let system = triplet();
    let one = GhostOptions {
        top_k: 1,
        trace_internal_foci: false,
        rings: 4,
        ..GhostOptions::default()
    };
    let passive = GhostAnalysis::compute(&system, NM, &one).unwrap();
    // The weakest of the ghosts that cross the pumped lens three times.
    let weak = passive
        .screen
        .ghosts
        .iter()
        .rev()
        .find(|g| g.path.second == 0)
        .unwrap()
        .path;
    let rank = passive.screen.ghosts.iter().position(|g| g.path == weak).unwrap();
    assert!(rank > 0);
    let gain = pumped(&system, constant(1e4));
    let hot = GhostAnalysis::compute_with_gain(&system, NM, &one, &gain).unwrap();
    assert_eq!(hot.traced.len(), 1);
    assert_eq!(hot.traced[0].path.second, 0);
    // All that cross three times are ranked before all that cross once.
    let threefold = hot.screen.ghosts.iter().take_while(|g| g.path.second == 0).count();
    assert_eq!(threefold, 5);

    let alone = GhostScreen::with_gain(&system, NM, None, false, &gain).unwrap();
    assert_eq!(alone, hot.screen);
}

#[test]
fn what_cannot_be_followed_is_refused() {
    let system = triplet();
    let refused = |system: &SequentialSystem, gain: &SystemGain, what: &str| {
        let options = GhostOptions::default();
        let errors = [
            GhostAnalysis::compute_with_gain(system, NM, &options, gain).unwrap_err(),
            RouteAnalysis::compute_with_gain(system, NM, &options, gain).unwrap_err(),
            GhostScreen::with_gain(system, NM, None, true, gain).unwrap_err(),
        ];
        for error in errors {
            assert!(error.to_string().contains(what), "{error}");
        }
    };
    let saturating = GainMedium::small_signal(0.1, Pump::flat())
        .unwrap()
        .with_saturation(Saturation {
            fluence_j_per_mm2: Some(0.01),
            corner_mm: Vec3::new(-5.0, -5.0, 0.0),
            cell_mm: Vec3::new(5.0, 5.0, 4.0),
            counts: [2, 2, 1],
        })
        .unwrap();
    refused(&system, &pumped(&system, saturating), "saturates");

    let mut longer = triplet();
    let last = longer.surfaces[ROWS - 1].clone();
    longer.surfaces.insert(ROWS - 1, last);
    refused(&longer, &pumped(&system, constant(2.0)), "8 surfaces");

    // The reference plane is part of the lens or is not; a ray that misses it
    // would not know where the pumped part ends.
    let half = fill(&system, constant(2.0), &[1]).unwrap();
    assert!(GhostAnalysis::compute_with_gain(&system, NM, &GhostOptions::default(), &half).is_ok());

    let profile = GradientProfile::radial(GradientForm::IndexSquared, vec![-0.0064]);
    let rod = Row::new(0.0, 20.0).index(1.6).gradient(profile);
    let graded = SystemBuilder::new()
        .row(rod.semi_diameter(4.0).stop())
        .row(Row::new(0.0, 15.0))
        .build(&MaterialLibrary::new())
        .unwrap()
        .with_image_plane(15.0, None)
        .unwrap();
    let options = GhostOptions::default();
    let gain = fill(&graded, constant(2.0), &[0]).unwrap();
    let error = RouteAnalysis::compute_with_gain(&graded, NM, &options, &gain).unwrap_err();
    assert!(error.to_string().contains("gradient"), "{error}");
}

/// The crossings of a route, counted from its steps.
#[test]
fn a_route_is_counted_by_its_steps() {
    let system = triplet();
    let gain = pumped(&system, constant(FACTOR));
    let options = GhostOptions {
        fourth_order_top_k: 0,
        ..everything()
    };
    let passive = RouteAnalysis::compute(&system, NM, &options).unwrap();
    let hot = RouteAnalysis::compute_with_gain(&system, NM, &options, &gain).unwrap();
    for ghost in &hot.screened {
        let before = passive.screened.iter().find(|g| g.route == ghost.route).unwrap();
        // Light that arrives at a face of the lens from inside ends a crossing.
        let ends = |step: &&RouteStep| {
            step.event != RouteEvent::Pass
                && match step.surface {
                    0 => step.backward,
                    2 => !step.backward,
                    _ => false,
                }
        };
        let expected = FACTOR.powi(ghost.route.steps().iter().filter(ends).count() as i32);
        near(ghost.power.unwrap(), before.power.unwrap() * expected, "power");
    }
}
