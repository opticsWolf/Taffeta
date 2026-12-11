// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Phase I (I3): a guided branch's path length.
//!
//! A [`PathRecord`] is the list of surfaces one branch of a waveguide trace went
//! through, and each step now carries the segment that ended at it and the index
//! the segment crossed, so the record is also a length: `path_mm()` geometric,
//! `opl_mm()` optical. Both are summed with `CompensatedSum`, in step order.
//!
//! The fixture is a 1 m plate with a ray zig-zagging at 45°: 666 bounces, 1.4 m
//! of path, 2.5 m of optical path. A plain `+=` over 333 terms of ~4 mm each,
//! with the total at 2.5 m, drops about 1e-11 mm of the last digits; the record's
//! own sums are compared against an exactly-summed reference.

mod support;

use std::sync::Arc;

use support::{air, n_glass, LAMBDA_NM};

use taffeta_core::compensated::CompensatedSum;
use taffeta_core::interaction::Absorbing;
use taffeta_core::{Aperture, Conic, Frame, Ray, Surface, Vec3};
use taffeta_waveguide::{PathRecord, Scene, SceneSurface, TraceConfig, Tracer};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// `hi + lo` with `hi` the correctly-rounded sum of `terms`: Shewchuk's
/// `two_sum` accumulation, an independent reference for a sum of `f64`s.
fn exact_sum(terms: impl IntoIterator<Item = f64>) -> f64 {
    let mut high = 0.0_f64;
    let mut low = 0.0_f64;
    for term in terms {
        let sum = high + term;
        let back = sum - high;
        low += (high - (sum - back)) + (term - back);
        high = sum;
    }
    high + low
}

/// A 1 m plate of n = 1.75 glass, its two faces 1.5 mm apart, and a detector at
/// the far end: a ray launched at 45° inside zig-zags 666 times and is delivered.
fn long_plate() -> TestResult2 {
    let half_x = 500.0;
    let thickness = 1.5;
    let aperture = Aperture::rectangular(half_x, 5.0);
    let face = |z_mm: f64, front: Arc<dyn taffeta_core::Material>, back: Arc<dyn taffeta_core::Material>| {
        Ok::<_, taffeta_core::Error>(SceneSurface::new(
            Surface::new(
                Arc::new(Conic::plane()),
                Arc::new(taffeta_core::interaction::Refractive { branching: true }),
            )
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z_mm))?)
            .with_aperture(aperture.clone()),
            front,
            back,
        ))
    };
    let mut scene = Scene::new();
    scene.push(face(0.0, air(), n_glass(1.75))?);
    scene.push(face(thickness, n_glass(1.75), air())?);
    let detector = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::looking_along(
            Vec3::new(half_x + 10.0, 0.0, thickness / 2.0),
            Vec3::x(),
        )?)
        .with_aperture(Aperture::rectangular(50.0, 50.0));
    scene.push(SceneSurface::new(detector, air(), air()).detector().named("end"));
    Ok(scene)
}

/// A scene ready to trace.
type TestResult2 = core::result::Result<Scene, Box<dyn std::error::Error>>;

#[test]
fn a_six_hundred_bounce_path_is_the_correctly_rounded_sum_of_its_segments() -> TestResult {
    let scene = long_plate()?;
    let ray = Ray::new(
        Vec3::new(-499.0, 0.0, 0.75),
        Vec3::new(1.0, 0.0, 1.0),
        LAMBDA_NM,
        1.0,
    )?;
    // 666 hops across the plate, so the trace needs a depth limit that reaches
    // the far end.
    let config = TraceConfig::deterministic().recording(1).with_max_depth(2000);
    let result = Tracer::new(&scene, &config).trace_one(&ray, 0)?;
    assert!(result.closes(1e-12), "ledger: {result:?}");
    assert_eq!(result.paths.len(), 1, "one recorded path to the detector");
    let record: &PathRecord = &result.paths[0];
    assert!(
        record.len() >= 50,
        "the fixture must be a long path, it has {} steps",
        record.len()
    );
    let path = record.path_mm();
    let opl = record.opl_mm();
    println!(
        "guided path: {} bounces, {path:.6} mm of path, {opl:.6} mm of optical path",
        record.len()
    );
    assert!(
        (1e3..1e4).contains(&opl),
        "the optical path is {opl} mm, the test wants 1e3 to 1e4"
    );

    // The exact sum of the same terms, and the plain one the walk would have
    // made of them.
    let segments: Vec<f64> = record.steps.iter().map(|step| step.segment_mm).collect();
    let terms: Vec<f64> = record.steps.iter().map(|step| step.n_before * step.segment_mm).collect();
    let exact_path = exact_sum(segments.iter().copied());
    let exact_opl = exact_sum(terms.iter().copied());
    let mut plain_path = 0.0_f64;
    let mut plain_opl = 0.0_f64;
    for step in &record.steps {
        plain_path += step.segment_mm;
        plain_opl += step.n_before * step.segment_mm;
    }
    let ulp = exact_opl.abs() * f64::EPSILON;
    println!(
        "  plain off by {:.3e} mm of optical path, compensated off by {:.3e} (an ulp is {ulp:.3e})",
        (plain_opl - exact_opl).abs(),
        (opl - exact_opl).abs()
    );
    // The plain sum, which is what a walk over the steps did before Phase I.
    assert!(
        (plain_opl - exact_opl).abs() > 1e-12,
        "the plain sum lost only {:e} mm, no better than the compensated one",
        (plain_opl - exact_opl).abs()
    );
    // The record's own sums are the compensated ones.
    assert!(
        (opl - exact_opl).abs() <= 2.0 * ulp,
        "the optical length is off by {:e} mm against an ulp of {ulp:e}",
        (opl - exact_opl).abs()
    );
    assert_eq!(CompensatedSum::of(terms.iter().copied()).plain(), plain_opl);
    assert!(
        (path - exact_path).abs() <= 2.0 * exact_path.abs() * f64::EPSILON,
        "the geometric length is off by {:e} mm",
        (path - exact_path).abs()
    );
    assert!((path - exact_path).abs() < (plain_path - exact_path).abs().max(1e-18));
    // Every segment is the distance between two consecutive recorded points, which
    // is what a reader reconstructs: the record and its length cannot disagree.
    let mut walked = 0.0_f64;
    let mut previous = ray.origin;
    for step in &record.steps {
        walked += (step.point - previous).norm();
        previous = step.point;
    }
    assert!(
        (walked - path).abs() <= 1e-9 * path,
        "the segments do not add up from the points: {walked} against {path}"
    );
    Ok(())
}

#[test]
fn the_optical_length_counts_each_segment_in_its_own_medium() -> TestResult {
    // The zig-zag is entirely in glass, so the optical length is the index times
    // the geometric one to within the segments' own rounding.
    let scene = long_plate()?;
    let ray = Ray::new(
        Vec3::new(-499.0, 0.0, 0.75),
        Vec3::new(1.0, 0.0, 1.0),
        LAMBDA_NM,
        1.0,
    )?;
    let config = TraceConfig::deterministic().recording(1).with_max_depth(2000);
    let result = Tracer::new(&scene, &config).trace_one(&ray, 0)?;
    let record = result.paths.first().ok_or("a recorded path")?;
    let ratio = record.opl_mm() / record.path_mm();
    assert!((ratio - 1.75).abs() < 1e-9, "the plate's index, measured {ratio}");
    // And a path that leaves the plate counts the last leg in air.
    assert!(record.steps.iter().all(|step| (step.n_before - 1.75).abs() < 1e-12));
    Ok(())
}
