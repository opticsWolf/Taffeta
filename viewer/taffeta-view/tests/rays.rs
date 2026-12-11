//! Verify ray polylines against the sequential and waveguide trace records.

use taffeta_core::{Ray, Vec3};
use taffeta_seq::trace;
use taffeta_view::{RayColor, RayPath, RaySet, presets};
use taffeta_waveguide::{TraceConfig, Tracer};

type TestResult = Result<(), Box<dyn std::error::Error>>;

#[test]
fn sequential_polyline_copies_every_traced_hit_in_order() -> TestResult {
    let presets::Prescription::Sequential(system) = presets::cooke()? else {
        return Err("Cooke is a sequential system".into());
    };
    let trace = trace::trace(
        &system.resolve()?,
        &Ray::new(Vec3::new(0.0, 2.0, -5.0), Vec3::z(), 587.56, 1.0)?,
    )?;
    let polyline = RayPath::from_sequential(&trace);
    assert_eq!(trace.records.len(), 7);
    assert_eq!(polyline.points[0], trace.start.origin);
    assert!(
        polyline.points[1..]
            .iter()
            .copied()
            .eq(trace.records.iter().map(|r| r.point))
    );
    let fans = RaySet::for_sequential(&system)?;
    assert_eq!(fans.groups.len(), 9);
    assert_eq!(fans.groups[4].paths.len(), 9);
    assert!(
        fans.segments(&[false; 3], &[true; 3], RayColor::Wavelength, 0.0, 1)
            .is_empty()
    );
    Ok(())
}

#[test]
fn waveguide_polyline_preserves_hits_energy_and_detector_end_point() -> TestResult {
    let presets::Prescription::Waveguide { scene, rays } = presets::cascade()? else {
        return Err("cascade is a waveguide scene".into());
    };
    let config = TraceConfig::deterministic()
        .recording(8)
        .with_energy_cutoff(1e-8);
    let launch = rays.get(2).ok_or("missing central launch ray")?;
    let traced = Tracer::new(&scene, &config).trace_one(launch, 42)?;
    let path = traced
        .paths
        .first()
        .ok_or("missing recorded cascade path")?;
    let detector = traced
        .detector_hits
        .first()
        .ok_or("missing cascade delivery")?;
    let polyline = RayPath::from_waveguide(launch, path, Some(detector.point));
    assert!(!path.steps.is_empty());
    assert_eq!(polyline.points[0], launch.origin);
    assert_eq!(polyline.points.last(), Some(&detector.point));
    assert!(
        polyline.points[1..=path.steps.len()]
            .iter()
            .copied()
            .eq(path.steps.iter().map(|step| step.point))
    );
    assert_eq!(polyline.segment_energy[0], launch.energy);
    assert!(
        polyline.segment_energy[1..]
            .iter()
            .copied()
            .eq(path.steps.iter().map(|step| step.energy))
    );
    let waveguide = RaySet::for_waveguide(&scene, &[*launch], &config)?;
    assert_eq!(
        waveguide
            .segments(&[true], &[true], RayColor::Field, 0.0, 3)
            .len(),
        3
    );
    assert!(
        waveguide
            .segments(&[true], &[true], RayColor::Field, 0.5, 3)
            .is_empty()
    );
    Ok(())
}
