//! Roulette importance sampling: the eyebox variance it buys, and the bias it
//! does not.
//!
//! [`TraceMode::RussianRoulette`](taffeta_waveguide::TraceMode::RussianRoulette)
//! follows one branch per hit, so its estimate of an eyebox map is a sample: a
//! ray's energy lands in one bin or none. Declaring the eyebox
//! ([`TraceConfig::with_eyebox`](taffeta_waveguide::TraceConfig::with_eyebox))
//! makes the tracer look one surface ahead and settle, without a draw, what the
//! deterministic trace would have done anyway: follow a branch that ends on the
//! eyebox, book a branch that can deliver nothing. This file measures both halves
//! of that trade — how much less the map wobbles, and that its mean is still the
//! deterministic map.
//!
//! The reference is the deterministic trace, which is exact for this fixture: one
//! ray per field and pupil point, every branch followed, so its map is the answer
//! rather than an estimate of it.

mod support;

use support::table;

use taffeta_core::Ray;
use taffeta_waveguide::{Eyebox, PupilGrid, Scene, TraceConfig, TraceMode, Tracer, Uniformity};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// Bins of the eyebox map: five along the out-coupler footprint, where the
/// out-coupled beams land one to a bin, and one across the plate's height, which
/// they all share. Five bins also puts three of the nine-point samples on lit
/// bins, so the ratio is a measurement rather than a zero.
const BINS: (usize, usize) = (5, 1);
/// Seeds one scheme is measured over. Each seed is an independent estimate of the
/// map from the same input rays, which is what the variance is taken across.
const SEEDS: usize = 64;

/// The fixture, its eyebox and the rays every scheme is given.
struct Fixture {
    /// The plate's scene, with the detector on it.
    scene: Scene,
    /// Detector surface id the eyebox sits on.
    eye: usize,
    /// Input rays, one per field and pupil point.
    rays: Vec<Ray>,
}

fn fixture() -> core::result::Result<Fixture, Box<dyn std::error::Error>> {
    let (plate, eye) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    let source = support::expansion_source()?.with_pupil(PupilGrid::square(0.2, 0.2, 5, 5)?)?;
    let rays = source.rays()?.into_iter().map(|ray| ray.ray).collect();
    Ok(Fixture {
        scene: plate.scene,
        eye,
        rays,
    })
}

/// The eyebox map one run of `config` makes, flat, row-major.
fn map_of(fixture: &Fixture, config: &TraceConfig) -> core::result::Result<Vec<f64>, Box<dyn std::error::Error>> {
    let results = Tracer::new(&fixture.scene, config).trace(&fixture.rays)?;
    let mut eyebox = Eyebox::new(fixture.eye, BINS.0, BINS.1, (0.0, 12.0), (-3.0, 3.0), 1, 1)?;
    for result in &results {
        eyebox.accumulate(&fixture.scene, result, 0, 0)?;
    }
    Ok(eyebox.map(0, 0)?.to_vec())
}

/// Mean and sample variance of `samples` per bin.
fn mean_and_variance(samples: &[Vec<f64>]) -> (Vec<f64>, Vec<f64>) {
    let bins = samples.first().map_or(0, Vec::len);
    #[allow(clippy::cast_precision_loss)]
    let count = samples.len() as f64;
    let mut mean = vec![0.0; bins];
    for sample in samples {
        for (slot, value) in mean.iter_mut().zip(sample) {
            *slot += value;
        }
    }
    for slot in &mut mean {
        *slot /= count;
    }
    let mut variance = vec![0.0; bins];
    for (bin, slot) in variance.iter_mut().enumerate() {
        let mut total = 0.0;
        for sample in samples {
            let deviation = sample[bin] - mean[bin];
            total += deviation * deviation;
        }
        *slot = total / (count - 1.0);
    }
    (mean, variance)
}

/// Whether every bin's mean is the deterministic map, within the standard error
/// of that mean, and how far off it is in total.
fn assert_unbiased(label: &str, mean: &[f64], variance: &[f64], exact: &[f64]) -> f64 {
    #[allow(clippy::cast_precision_loss)]
    let seeds = SEEDS as f64;
    let mut worst = 0.0_f64;
    for (bin, ((measured, exact), variance)) in mean.iter().zip(exact).zip(variance).enumerate() {
        let standard_error = (variance / seeds).sqrt();
        let deviation = (measured - exact).abs();
        assert!(
            deviation <= 4.0 * standard_error + 1e-15,
            "{label} bin {bin}: {measured} against {exact}, {deviation} from a standard error of {standard_error}"
        );
        if *exact > 0.0 {
            worst = worst.max(deviation / exact);
        }
    }
    worst
}

#[test]
fn the_importance_draw_is_unbiased_and_quarter_the_variance_of_the_plain_one() -> TestResult {
    let fixture = fixture()?;
    let exact = map_of(&fixture, &TraceConfig::deterministic())?;

    // The plain draw: one branch per hit, chosen by weight, no look-ahead.
    let plain = (0..SEEDS)
        .map(|seed| map_of(&fixture, &TraceConfig::roulette(seed as u64)))
        .collect::<core::result::Result<Vec<_>, _>>()?;
    // The same rays and seeds, with the eyebox declared.
    let importance = (0..SEEDS)
        .map(|seed| map_of(&fixture, &TraceConfig::roulette(seed as u64).with_eyebox(fixture.eye)))
        .collect::<core::result::Result<Vec<_>, _>>()?;

    let (plain_mean, plain_var) = mean_and_variance(&plain);
    let (importance_mean, importance_var) = mean_and_variance(&importance);

    // Unbiased: every bin's mean is the deterministic map, within the standard
    // error of the mean it was measured to.
    let plain_worst = assert_unbiased("plain", &plain_mean, &plain_var, &exact);
    let importance_worst = assert_unbiased("importance", &importance_mean, &importance_var, &exact);

    // Variance for the same rays. Variance of the estimated map falls as
    // 1/rays, so four times less variance is a quarter of the rays for the same
    // accuracy.
    let total = |variance: &[f64]| variance.iter().sum::<f64>();
    let ratio = total(&importance_var) / total(&plain_var);
    println!(
        "roulette eyebox: {} seeds x {} rays, variance plain {:.3e} importance {:.3e}, rays for equal variance {ratio:.4} of the plain draw, worst bin error {plain_worst:.3} to {importance_worst:.3}",
        SEEDS,
        fixture.rays.len(),
        total(&plain_var),
        total(&importance_var)
    );
    println!(
        "roulette nine-point ratio: deterministic {:.6}, plain {:.6}, importance {:.6}",
        Uniformity::of(&exact, BINS.0, BINS.1).nine_point,
        Uniformity::of(&plain_mean, BINS.0, BINS.1).nine_point,
        Uniformity::of(&importance_mean, BINS.0, BINS.1).nine_point
    );
    assert!(
        ratio <= 0.25,
        "rays for equal variance is 1/{:.2}: {ratio}",
        1.0 / ratio
    );
    Ok(())
}

#[test]
fn the_plain_draw_is_unchanged_without_an_eyebox_and_still_unbiased() -> TestResult {
    // Declaring no eyebox leaves the draw exactly weight-proportional: one
    // branch per hit, chosen by weight, no look-ahead. That is the behaviour
    // every existing roulette trace was measured with.
    let fixture = fixture()?;
    let plain = TraceConfig::roulette(1);
    assert_eq!(plain.eyebox, None);
    assert_eq!(plain.mode, TraceMode::RussianRoulette);
    assert_eq!(
        map_of(&fixture, &plain)?,
        map_of(&fixture, &plain)?,
        "the same seed is the same trace"
    );

    // Its mean over seeds is still the deterministic map.
    let exact = map_of(&fixture, &TraceConfig::deterministic())?;
    let maps = (0..SEEDS)
        .map(|seed| map_of(&fixture, &TraceConfig::roulette(seed as u64)))
        .collect::<core::result::Result<Vec<_>, _>>()?;
    let (mean, variance) = mean_and_variance(&maps);
    let _ = assert_unbiased("plain", &mean, &variance, &exact);
    Ok(())
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn cost_of_the_roulette_look_ahead() -> TestResult {
    // What the look-ahead buys and what it costs: the same rays, the same
    // fixture, the plain draw against the eyebox-aware one.
    let fixture = fixture()?;
    let rays = fixture.rays.clone();
    let mut timings = Vec::new();
    for config in [
        TraceConfig::deterministic(),
        TraceConfig::roulette(7),
        TraceConfig::roulette(7).with_eyebox(fixture.eye),
    ] {
        let tracer = Tracer::new(&fixture.scene, &config);
        let warm = tracer.trace(&rays)?;
        let hits: u64 = warm.iter().map(|r| u64::from(r.interactions)).sum();
        let mut best = f64::INFINITY;
        // Best of many: one pass is well under a millisecond, so a short
        // best-of is mostly scheduler noise.
        for _ in 0..200 {
            let at = std::time::Instant::now();
            let _ = tracer.trace(&rays)?;
            best = best.min(at.elapsed().as_secs_f64());
        }
        timings.push((best, hits));
    }
    let count = fixture.rays.len() as f64;
    println!(
        "roulette cost: deterministic {:.0} rays/s ({} hits), plain draw {:.0} rays/s ({} hits), eyebox-aware {:.0} rays/s ({} hits)",
        count / timings[0].0,
        timings[0].1,
        count / timings[1].0,
        timings[1].1,
        count / timings[2].0,
        timings[2].1,
    );
    // The look-ahead is one query per branch, so it cannot be free; it is one
    // extra interaction per delivered branch and one per dead one, and it buys
    // an exact map where the plain draw needs unbounded rays.
    assert!(
        timings[2].0 < 2.0 * timings[1].0,
        "the eyebox draw is not meant to cost triple"
    );
    Ok(())
}
