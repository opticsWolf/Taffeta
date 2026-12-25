// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! A pupil point that is vignetted in front of the stop is blocked. Real aiming
//! must not put another point's ray in its place.

mod common;

use taffeta_core::material::MaterialLibrary;
use taffeta_seq::aiming::{AimPath, AimingMode, Launcher};
use taffeta_seq::analysis::{PupilPattern, SpotDiagram, Wavefront};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::Field;
use taffeta_seq::system::{Conjugate, ResolvedSystem};
use taffeta_seq::trace::{BlockReason, trace};

const PATTERN: PupilPattern = PupilPattern::Sobol { points: 128, seed: 0 };
const STOP: usize = 3;

/// A Cooke triplet with a 6 mm stop on its fourth surface. Filling the stop
/// takes a 7.3 mm beam on the front, so elements of 6 mm vignette and elements
/// of 12 mm do not.
fn triplet(element_mm: f64, conjugate: Conjugate) -> ResolvedSystem {
    let (crown, flint) = (1.62041, 1.62004);
    [
        Row::new(30.0189, 4.0).index(crown).semi_diameter(element_mm),
        Row::new(-63.0945, 4.21698).semi_diameter(element_mm),
        Row::new(-18.2466, 4.0).index(flint).semi_diameter(element_mm),
        Row::new(31.338, 2.17393).semi_diameter(6.0),
        Row::new(623.507, 4.0).index(crown).semi_diameter(element_mm),
        Row::new(-16.4225, 43.5928).semi_diameter(element_mm),
    ]
    .into_iter()
    .fold(SystemBuilder::new(), SystemBuilder::row)
    .with_stop(STOP)
    .with_conjugate(conjugate)
    .build(&MaterialLibrary::new())
    .expect("builds")
    .with_image_plane(42.0, None)
    .expect("image")
    .resolve()
    .expect("resolves")
}

fn aimed(system: &ResolvedSystem) -> Launcher<'_> {
    Launcher::new(system, common::D_LINE)
        .expect("launcher")
        .with_mode(AimingMode::RealIterative)
}

fn cases() -> Vec<(Conjugate, Field)> {
    let near = Conjugate::Finite { distance_mm: 200.0 };
    vec![
        (Conjugate::Infinite, Field::on_axis()),
        (Conjugate::Infinite, Field::angle_y(10.0)),
        (Conjugate::Infinite, Field::angle_y(20.0)),
        (near, Field::height(0.0, 0.0)),
        (near, Field::height(0.0, 40.0)),
    ]
}

/// The apertures do not bend a ray, so the open lens gives every pupil point's
/// ray, and the clipped lens must launch the same ones.
#[test]
fn a_vignetted_pupil_point_gets_its_own_ray() {
    for (conjugate, field) in cases() {
        let (clipped, open) = (triplet(6.0, conjugate), triplet(12.0, conjugate));
        let (clipped_launcher, open_launcher) = (aimed(&clipped), aimed(&open));
        let mut before_stop = 0;
        for pupil in PATTERN.points() {
            let outcome = clipped_launcher.aim(field, pupil).expect("aims");
            let reference = open_launcher.aim(field, pupil).expect("aims");
            assert!(outcome.converged, "{field:?} {pupil:?}: {outcome:?}");
            assert_eq!(outcome.path, AimPath::Newton, "no fallback is needed");
            assert_eq!(outcome, reference, "{field:?} {pupil:?}");
            let blocked = trace(&clipped, &outcome.ray).expect("traces").blocked;
            before_stop += usize::from(matches!(blocked, Some(BlockReason::Aperture { surface }) if surface < STOP));
        }
        assert!(before_stop > 0, "{field:?} must vignette in front of the stop");
    }
}

/// The spot and the wavefront use the rays that pass and no others.
#[test]
fn a_vignetted_bundle_counts_the_rays_that_pass() {
    for (conjugate, field) in cases() {
        let (clipped, open) = (triplet(6.0, conjugate), triplet(12.0, conjugate));
        let open_launcher = aimed(&open);
        let passing: Vec<_> = PATTERN
            .points()
            .into_iter()
            .filter_map(|pupil| {
                let ray = open_launcher.aim(field, pupil).expect("aims").ray;
                let result = trace(&clipped, &ray).expect("traces");
                result.record_at_image(&clipped).map(|r| (r.local.x, r.local.y))
            })
            .collect();
        let spot = SpotDiagram::compute_with(&aimed(&clipped), field, PATTERN).expect("spot");
        let wavefront = Wavefront::compute_with(&aimed(&clipped), field, PATTERN).expect("wavefront");
        println!(
            "{field:?}: {} of 128 pass, rms {:.5} mm",
            passing.len(),
            spot.rms_radius_mm
        );
        assert!(!passing.is_empty() && passing.len() < 128);
        assert_eq!(spot.used(), passing.len(), "{field:?} spot");
        assert_eq!(wavefront.used(), passing.len(), "{field:?} wavefront");
        for (got, want) in spot.coordinates().iter().zip(&passing) {
            assert!((got.x - want.0).hypot(got.y - want.1) < 1e-12, "{field:?}");
        }
    }
}
