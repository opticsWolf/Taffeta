//! Pupil expansion: the out-coupled energies must be the geometric series
//! `η(1−η)^k`, a graded out-coupler must flatten that series to a constant, and
//! the roulette mode must reproduce the deterministic answer in expectation.

mod support;

use std::sync::Arc;

use support::{DETECTOR_Z, LAMBDA_NM, N_PLATE, THICKNESS, geometric_total, out_couple_positions, table};

use taffeta_core::{Ray, Vec3};
use taffeta_waveguide::{Eyebox, GradedEfficiency, LinearRamp, PupilGrid, SourceGrid, Table1D, TraceConfig, Tracer};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// How many out-coupling hits the fixture produces, from the geometry.
fn n_hits() -> usize {
    out_couple_positions().len()
}

#[test]
fn out_coupled_energies_follow_the_geometric_series() -> TestResult {
    let eta = 0.3;
    let (plate, _) = support::expansion_plate(table(vec![(-1, eta)]))?;
    let source = support::expansion_source()?;
    let rays = source.rays()?;
    let config = TraceConfig::deterministic();
    let results = Tracer::new(&plate.scene, &config).trace(&rays.iter().map(|r| r.ray).collect::<Vec<_>>())?;
    let traced = &results[0];

    let positions = out_couple_positions();
    assert_eq!(n_hits(), 4, "the fixture geometry gives four out-coupling hits");
    assert_eq!(traced.detector_hits.len(), n_hits());

    // Sort the hits by x and compare with η(1−η)^k.
    let mut hits = traced.detector_hits.clone();
    hits.sort_by(|a, b| a.point.x.total_cmp(&b.point.x));
    for (k, (hit, x)) in hits.iter().zip(&positions).enumerate() {
        let expected = eta * (1.0 - eta).powi(k as i32);
        assert!(
            (hit.energy - expected).abs() < 1e-12,
            "hit {k}: {} vs {expected}",
            hit.energy
        );
        assert!((hit.point.x - x).abs() < 1e-9, "hit {k} at {} vs {x}", hit.point.x);
        assert!((hit.point.z - DETECTOR_Z).abs() < 1e-12);
    }
    assert!((traced.delivered - geometric_total(eta, n_hits())).abs() < 1e-12);
    // Everything is accounted for: the guided remainder leaves the far end.
    assert!(traced.closes(1e-12), "ledger: {traced:?}");
    assert!(traced.absorbed.abs() < 1e-15);
    let leftover = (1.0 - eta).powi(n_hits() as i32);
    assert!((traced.escaped - leftover).abs() < 1e-12, "escaped {}", traced.escaped);
    Ok(())
}

#[test]
fn a_graded_out_coupler_flattens_the_series() -> TestResult {
    // First run with a constant efficiency to find where the out-couplings
    // land, then tabulate η_k = 1/(N−k) at exactly those positions.
    let eta = 0.3;
    let (plate, _) = support::expansion_plate(table(vec![(-1, eta)]))?;
    let source = support::expansion_source()?;
    let rays = source.rays()?;
    let config = TraceConfig::deterministic();
    let results = Tracer::new(&plate.scene, &config).trace(&rays.iter().map(|r| r.ray).collect::<Vec<_>>())?;
    let mut xs: Vec<f64> = results[0].detector_hits.iter().map(|h| h.point.x).collect();
    xs.sort_by(f64::total_cmp);
    let n = xs.len();

    // η_k = 1/(N−k) at the k-th hit: a geometric-series inverse.
    let etas: Vec<f64> = (0..n).map(|k| 1.0 / (n - k) as f64).collect();
    let profile = Arc::new(Table1D::new(xs.clone(), etas)?);
    let graded = Arc::new(GradedEfficiency::replacing(profile, -1));
    let (plate, _) = support::expansion_plate(graded)?;
    let results = Tracer::new(&plate.scene, &config).trace(&rays.iter().map(|r| r.ray).collect::<Vec<_>>())?;
    let traced = &results[0];

    let mut hits = traced.detector_hits.clone();
    hits.sort_by(|a, b| a.point.x.total_cmp(&b.point.x));
    assert_eq!(hits.len(), n);
    for (k, hit) in hits.iter().enumerate() {
        assert!((hit.energy - 1.0 / n as f64).abs() < 1e-12, "hit {k}: {}", hit.energy);
    }
    // Perfectly flat, and nothing left over: the last η is 1.
    assert!((traced.delivered - 1.0).abs() < 1e-12, "delivered {}", traced.delivered);
    assert!(traced.escaped.abs() < 1e-12, "escaped {}", traced.escaped);
    assert!(traced.closes(1e-12));
    Ok(())
}

#[test]
fn a_linear_ramp_beats_a_constant_out_coupler() -> TestResult {
    // A ramp cannot be the exact inverse series, but it must flatten the map
    // well beyond the constant coupler's (1 − η)^(n−1).
    let eta: f64 = 0.3;
    let n = n_hits();
    let constant_ratio = (1.0 - eta).powi((n - 1) as i32);
    let positions = out_couple_positions();
    let ramp = Arc::new(LinearRamp::new((positions[0], 0.2), (positions[n - 1], 0.8))?);
    let graded = Arc::new(GradedEfficiency::replacing(ramp, -1));
    let (plate, detector) = support::expansion_plate(graded)?;
    let source = support::expansion_source()?;
    let rays = source.rays()?;
    let config = TraceConfig::deterministic();
    let results = Tracer::new(&plate.scene, &config).trace(&rays.iter().map(|r| r.ray).collect::<Vec<_>>())?;
    let mut eyebox = Eyebox::new(detector, 20, 5, (0.0, 14.0), (-3.0, 3.0), 1, 1)?;
    eyebox.accumulate_batch(&plate.scene, &rays, &results)?;
    let uniformity = eyebox.uniformity(0, 0)?;
    assert_eq!(uniformity.occupied, n, "one bin per out-coupled beam");
    assert!(
        uniformity.min_over_max > constant_ratio + 0.05,
        "ramp {:.3} against constant {constant_ratio:.3}",
        uniformity.min_over_max
    );
    Ok(())
}

#[test]
fn russian_roulette_agrees_with_the_deterministic_series() -> TestResult {
    let eta = 0.3;
    let (plate, _) = support::expansion_plate(table(vec![(-1, eta)]))?;
    let source = support::expansion_source()?;
    let rays = source.rays()?;
    let ray = rays[0].ray;

    let deterministic = Tracer::new(&plate.scene, &TraceConfig::deterministic()).trace(&[ray])?;
    let expected = deterministic[0].delivered;
    assert!((expected - geometric_total(eta, n_hits())).abs() < 1e-12);

    let trials = 20_000;
    let config = TraceConfig::roulette(2016);
    let batch = vec![ray; trials];
    let results = Tracer::new(&plate.scene, &config).trace(&batch)?;
    for result in &results {
        assert!(result.closes(1e-12), "every roulette trace closes its own ledger");
    }
    let n = results.len() as f64;
    let mean = results.iter().map(|r| r.delivered).sum::<f64>() / n;
    let variance = results.iter().map(|r| (r.delivered - mean).powi(2)).sum::<f64>() / (n - 1.0);
    let standard_error = (variance / n).sqrt();
    assert!(
        (mean - expected).abs() <= 3.0 * standard_error,
        "mean {mean} vs deterministic {expected}, 3 SE = {}",
        3.0 * standard_error
    );
    Ok(())
}

#[test]
fn the_same_seed_gives_bitwise_identical_rayon_results() -> TestResult {
    let (plate, _) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    let source = support::expansion_source()?;
    let mut all: Vec<Ray> = Vec::new();
    for _ in 0..200 {
        all.extend(source.rays()?.iter().map(|r| r.ray));
    }
    let config = TraceConfig::roulette(99);
    let tracer = Tracer::new(&plate.scene, &config);
    let first = tracer.trace(&all)?;
    let second = tracer.trace(&all)?;
    assert_eq!(first.len(), all.len());
    for (a, b) in first.iter().zip(&second) {
        assert_eq!(a.delivered.to_bits(), b.delivered.to_bits());
        assert_eq!(a.escaped.to_bits(), b.escaped.to_bits());
        assert_eq!(a.cutoff.to_bits(), b.cutoff.to_bits());
        assert_eq!(a.detector_hits.len(), b.detector_hits.len());
        for (ha, hb) in a.detector_hits.iter().zip(&b.detector_hits) {
            assert_eq!(ha.energy.to_bits(), hb.energy.to_bits());
            assert_eq!(ha.point.x.to_bits(), hb.point.x.to_bits());
        }
    }
    // A different seed must actually change the draws.
    let other = Tracer::new(&plate.scene, &TraceConfig::roulette(100)).trace(&all)?;
    let differing = first
        .iter()
        .zip(&other)
        .filter(|(a, b)| a.delivered.to_bits() != b.delivered.to_bits())
        .count();
    assert!(differing > 0, "a new seed drew the same branches for every ray");
    Ok(())
}

#[test]
fn throughput_of_the_expansion_fixture() -> TestResult {
    // Printed, not asserted: run with --release and --nocapture to get the
    // rays·hits per second quoted in the module documentation.
    use std::time::Instant;

    let (plate, _) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    let source = support::expansion_source()?.with_pupil(PupilGrid::square(0.2, 0.2, 5, 5)?)?;
    let photo = source.rays()?;
    let batch: Vec<Ray> = (0..2000).flat_map(|_| photo.iter().map(|r| r.ray)).collect();
    let config = TraceConfig::deterministic();
    let tracer = Tracer::new(&plate.scene, &config);
    let start = Instant::now();
    let results = tracer.trace(&batch)?;
    let seconds = start.elapsed().as_secs_f64();
    let interactions: u64 = results.iter().map(|r| u64::from(r.interactions)).sum();
    let rays = batch.len() as f64;
    println!(
        "throughput: {rays} rays, {interactions} interactions in {:.3} ms = {:.0} rays/s, {:.2e} rays·hits/s",
        seconds * 1e3,
        rays / seconds,
        interactions as f64 / seconds
    );
    assert!(interactions > 0);
    Ok(())
}

#[test]
fn the_expansion_fixture_is_what_it_says() -> TestResult {
    // Guard the fixture itself: the guided step, the plate index and the
    // number of hits all come from the geometry, not from the builder.
    let tan = support::guided_tan();
    assert!((tan - 1.2376).abs() < 1e-3, "tan θ = {tan}");
    assert!((N_PLATE - 1.8).abs() < 1e-15);
    assert_eq!(out_couple_positions().len(), 4);
    let positions = out_couple_positions();
    assert!((positions[0] - (support::IN_X + THICKNESS * tan)).abs() < 1e-12);
    // And a source ray lands on the in-coupler.
    let source: SourceGrid = support::expansion_source()?;
    let rays = source.rays()?;
    assert!((rays[0].ray.origin.x - support::IN_X).abs() < 1e-15);
    assert!((rays[0].ray.wavelength_nm - LAMBDA_NM).abs() < 1e-15);
    assert!((rays[0].ray.direction - Vec3::z()).norm() < 1e-15);
    Ok(())
}
