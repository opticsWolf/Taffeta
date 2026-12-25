//! The returning fold: a plate whose deterministic tree the 1e-8 cutoff cannot
//! saturate.
//!
//! The F3 expander (`tests/roulette_expander.rs`, report §13) shows the draw
//! winning against the *plain* draw by 78× and losing against the *deterministic*
//! trace by 4.6×, because the 1e-4 cutoff caps that tree near 1e4 branches per ray
//! and the geometry — rim, escape, delivery — ends the rest. This file is the
//! fixture that cap does not bind: three attributes of it are the three the
//! workstream named.
//!
//! - **A thin plate**: 0.4 mm of n = 1.8 glass at λ = 532 nm, so the guided beam
//!   meets a face every 0.99 mm and the out-coupler is crossed hundreds of times
//!   per traverse.
//! - **Fold regions that trade momentum back**: the top face's fold grating has
//!   a vector along y and emits *both* in-plane orders, ±1 at [`FOLD_ETA`] each.
//!   Their momentum, `√(1.4² + 0.8²) = 1.61`, fits the plate's 1.8 and not the
//!   air's 1.0, so each is a guided branch: it walks away in y, comes back on the
//!   next fold hit, and every fold hit splits the beam three ways. The
//!   out-coupler's guided ghost, order −2 at [`GHOST`], is the order that
//!   *returns*: its momentum, `1.4 − 2.8 = −1.4`, is the beam's own reversed, so
//!   a ghost goes back along the ladder and re-enters the fold region.
//! - **Low per-hit efficiencies**, so energy survives many splits: 0.4 % per fold
//!   order, 0.3 % → 2.5 % graded for the delivery, 0.3 % for the ghost.
//!
//! Measured on one ray, the deterministic tree is 1 795 → 7 295 → 117 455 →
//! 1 992 417 → 3 219 974 interactions as the cutoff goes 1e-4 → 1e-6 → 1e-8 →
//! 1e-9 → 1e-10: it multiplies 17× per decade for two decades past the point where
//! the F3 plate had already saturated (8 114 at 1e-8), and what finally closes it
//! is the rim, not the cutoff — the deepest branch of any path is 314 interactions
//! from 1e-6 down (315 at 1e-10), so the tree can only widen.
//!
//! On this plate the eyebox-aware draw reaches 1 % RMS in 52.3 ms against the
//! deterministic trace's 73.7 ms, i.e. 1.4× cheaper and not 10×. §16 of the
//! milestone-2 report has the tables, the sweep across five plate sizes and the
//! criterion that says what a tenfold fixture would have to look like.
//!
//! The input is a 5 × 5 bundle of **guided** rays launched inside the plate at the
//! design angle (`n sin θ = 1.4`, θ = 51.06°), which is what an ideal in-coupler
//! delivers. Launching inside rather than through an in-coupler grating is
//! deliberate: a 100 % in-coupler also couples a *returning* beam out, and this
//! fixture is about the guided loop, so the in-coupler's own out-coupling would
//! be a second loss the loop's depth should not have to carry.
//!
//! `cargo test --release -p taffeta-waveguide --test roulette_loop --
//! --ignored --nocapture` prints the tables.

#[path = "support/guided.rs"]
mod guided;
mod support;

use std::sync::Arc;
use std::time::Instant;

use support::{LAMBDA_NM, air, n_glass};

use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, OrderEfficiency, TableEfficiency};
use taffeta_core::polarization::{JonesVector, Stokes};
use taffeta_core::{Aperture, Frame, Ray, Surface, Vec3};
use taffeta_waveguide::{
    EdgeWalls, Eyebox, Face, GradedEfficiency, GratingSpec, LinearRamp, Scene, SceneSurface, SlabBuilder, TraceConfig,
    TraceMode, Tracer, Uniformity,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

#[test]
#[ignore = "timing measurement; run with --release --ignored --nocapture"]
fn guided_target_table() -> TestResult {
    let plate = fixture(HALF_WIDTH, BENCH_PUPIL)?;
    let reference = map_of(&plate, &limits(REFERENCE), &plate.rays)?.0;
    let config = TraceConfig {
        mode: TraceMode::RussianRoulette,
        ..limits(CUTOFF)
    }
    .with_eyebox(plate.eye);
    guided::target_rows(
        "returning fold",
        &plate.scene,
        &plate.rays,
        &eyebox(&plate)?,
        &config,
        &reference,
    )?;
    Ok(())
}

#[test]
#[ignore = "calibration measurement; run with --release --ignored --nocapture"]
fn guided_calibration_table() -> TestResult {
    let plate = fixture(HALF_WIDTH, BENCH_PUPIL)?;
    let reference = map_of(&plate, &limits(REFERENCE), &plate.rays)?.0;
    let config = TraceConfig {
        mode: TraceMode::RussianRoulette,
        ..limits(CUTOFF)
    }
    .with_eyebox(plate.eye);
    guided::calibration_rows(
        "returning fold",
        &plate.scene,
        &plate.rays,
        &eyebox(&plate)?,
        &config,
        &reference,
    )?;
    Ok(())
}

/// A boxed error, which is what a test reports.
type Boxed = Box<dyn std::error::Error>;

/// Plate index of the fixture: a high-index glass substrate at 532 nm.
const N_PLATE: f64 = 1.8;
/// Plate thickness, mm. Thin on purpose: a face hit every 0.99 mm.
const THICKNESS: f64 = 0.4;
/// In-coupler and out-coupler period, mm: `λ/Λ = 1.4`, so `n sin θ = 1.4`.
const PERIOD_MM: f64 = 380e-6;
/// Fold-grating period along y, mm: `λ/Λ = 0.8`, so the folded momentum is 1.61.
const PERIOD_FOLD_MM: f64 = 665e-6;
/// Efficiency of each fold order: 0.4 % of the guided power per hit, each way.
const FOLD_ETA: f64 = 0.004;
/// Out-coupling efficiency of order −1 at the near end of the footprint.
const ETA_NEAR: f64 = 0.003;
/// Out-coupling efficiency of order −1 at the far end: the grading.
const ETA_FAR: f64 = 0.025;
/// Share of each out-coupler hit the guided ghost, order −2, carries.
const GHOST: f64 = 0.003;
/// Eye-relief plane of the fixture above the top face, mm.
const EYE_RELIEF: f64 = 5.0;
/// Eyebox bins across the out-coupler footprint and the plate's height.
const BINS: (usize, usize) = (8, 1);
/// Half-width of the bench plate, mm (24 mm tall).
const HALF_WIDTH: f64 = 40.0;
/// Height-to-width ratio of every plate in the family.
const ASPECT: f64 = 0.3;
/// Half-width of the reduced plate the statistical tests run on, mm.
const REDUCED_HALF_WIDTH: f64 = 12.0;
/// Depth limit: the guided path is tens of interactions per traverse and the
/// tree reaches thousands, so the limit must not be what stops a branch.
const MAX_DEPTH: u32 = 1 << 20;
/// Safety cap on the interactions of one ray, high enough not to bind.
const MAX_INTERACTIONS: usize = 30_000_000;
/// Energy below which a branch is dropped: the crate's design-study value.
const CUTOFF: f64 = 1e-4;
/// Reference cutoff of the bench plate. At 1e-8 the map moves by 0.13 % of
/// itself from 1e-9, i.e. this is the converged map (see the bench's first line).
const REFERENCE: f64 = 1e-9;
/// Reference cutoff of the reduced plate, where the tree is small enough that a
/// hundred times finer is still cheap.
const REDUCED_REFERENCE: f64 = 1e-9;
/// Seed batches of the two statistical tests, and the rays each one traces.
const SEEDS: usize = 256;
/// Pupil grid of the reduced plate: three rays, enough to fill the bins.
const REDUCED_PUPIL: (usize, usize) = (3, 1);
/// Pupil grid of the bench plate.
const BENCH_PUPIL: (usize, usize) = (5, 5);

/// The fixture: scene, eyebox detector, input rays and the map's own extent.
struct Fixture {
    /// Extent of the eyebox map across the detector's local x, mm.
    extent_x: (f64, f64),
    /// Extent of the eyebox map across the detector's local y, mm.
    extent_y: (f64, f64),
    /// The plate's scene, with the eye on it.
    scene: Scene,
    /// Detector surface id the eyebox sits on.
    eye: usize,
    /// Guided input rays, one per pupil point.
    rays: Vec<Ray>,
}

/// Sine and tangent of the guided angle inside the plate.
fn guided_angle() -> (f64, f64) {
    let sin = LAMBDA_NM * 1e-6 / PERIOD_MM / N_PLATE;
    (sin, sin / (1.0 - sin * sin).sqrt())
}

/// In-plane momentum of a fold order, in plate-index units: the guided beam's
/// own `λ/Λ = 1.4` along x plus the order's kick `m·λ/Λ = 0.8` along y.
fn fold_momentum(order: f64) -> f64 {
    (LAMBDA_NM * 1e-6 / PERIOD_MM).hypot(order * LAMBDA_NM * 1e-6 / PERIOD_FOLD_MM)
}

/// The stipple of the plate's grating regions, as fractions of its half-width:
/// the fold starts at the launch end, the out-coupler takes the rest.
fn fold_span(half_width: f64) -> (f64, f64) {
    (-0.925 * half_width, -0.3 * half_width)
}

/// The out-coupler's span, mm: straight after the fold to just inside the rim.
fn out_span(half_width: f64) -> (f64, f64) {
    let (_, fold_to) = fold_span(half_width);
    (fold_to + 1.0, 0.975 * half_width)
}

/// A plate of the family: `half_width` mm wide, [`ASPECT`] times as tall, with a
/// fold grating and an out-coupler on the top face, an absorbing rim, and an eye
/// 5 mm above the out-coupler.
///
/// # Errors
/// Propagates builder errors.
fn fixture(half_width: f64, pupil: (usize, usize)) -> core::result::Result<Fixture, Boxed> {
    fixture_with(half_width, pupil, EdgeWalls::absorbing())
}

/// [`fixture`] with another rim.
///
/// # Errors
/// Propagates builder errors.
fn fixture_with(half_width: f64, pupil: (usize, usize), walls: EdgeWalls) -> core::result::Result<Fixture, Boxed> {
    let half_height = ASPECT * half_width;
    let (fold_from, fold_to) = fold_span(half_width);
    let (out_from, out_to) = out_span(half_width);
    let fold = GratingSpec::with_table(
        Aperture::rectangular((fold_to - fold_from) / 2.0, half_height).decentered((fold_to + fold_from) / 2.0, 0.0),
        PERIOD_FOLD_MM,
        core::f64::consts::FRAC_PI_2,
        vec![(1, FOLD_ETA), (-1, FOLD_ETA)],
    )?;
    let base: Arc<dyn OrderEfficiency> = Arc::new(TableEfficiency {
        orders: vec![(-1, 1.0), (-2, GHOST)],
    });
    let grade = Arc::new(LinearRamp::new((out_from, ETA_NEAR), (out_to, ETA_FAR))?);
    let out_coupler = GratingSpec::new(
        Aperture::rectangular((out_to - out_from) / 2.0, half_height).decentered((out_to + out_from) / 2.0, 0.0),
        PERIOD_MM,
        0.0,
        vec![-1, -2],
        Arc::new(GradedEfficiency::scaling(grade, -1, base)),
    )?;
    let mut plate = SlabBuilder::new(n_glass(N_PLATE), air(), THICKNESS)?
        .size(half_width, half_height)?
        .region(Face::Top, fold)
        .region(Face::Top, out_coupler)
        .walls(walls)
        .build()?;
    let eye = plate.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, THICKNESS + EYE_RELIEF))?)
                .with_aperture(
                    Aperture::rectangular((out_to - out_from) / 2.0, half_height)
                        .decentered((out_to + out_from) / 2.0, 0.0),
                ),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    // The guided bundle: `pupil` rays spread over 0.4 mm of x and 0.2 mm of y at
    // the launch end, each launched inside the plate at the design angle.
    let (sin, _) = guided_angle();
    let cos = (1.0 - sin * sin).sqrt();
    let (count_x, count_y) = pupil;
    let mut rays: Vec<Ray> = Vec::new();
    #[allow(clippy::cast_precision_loss)]
    let energy = 1.0 / (count_x * count_y) as f64;
    for i in 0..count_x {
        for j in 0..count_y {
            #[allow(clippy::cast_precision_loss)]
            let (fx, fy) = (i as f64, j as f64);
            #[allow(clippy::cast_precision_loss)]
            let (nx, ny) = (count_x as f64, count_y as f64);
            let x = -0.95 * half_width + 0.4 * fx / nx;
            let y = -0.1 + 0.2 * fy / ny;
            rays.push(Ray::new(
                Vec3::new(x, y, THICKNESS * 0.5),
                Vec3::new(sin, 0.0, cos),
                LAMBDA_NM,
                energy,
            )?);
        }
    }
    Ok(Fixture {
        extent_x: (out_from, out_to),
        extent_y: (-half_height, half_height),
        scene: plate.scene,
        eye,
        rays,
    })
}

/// The limits every scheme of the fixture runs under.
fn limits(cutoff: f64) -> TraceConfig {
    TraceConfig {
        max_interactions: MAX_INTERACTIONS,
        ..TraceConfig::deterministic()
            .with_max_depth(MAX_DEPTH)
            .with_energy_cutoff(cutoff)
    }
}

/// The same limits with another energy cutoff.
fn with_cutoff(config: &TraceConfig, cutoff: f64) -> TraceConfig {
    TraceConfig {
        energy_cutoff: cutoff,
        ..config.clone()
    }
}

/// The three schemes, on the same limits.
#[rustfmt::skip]
fn configs(fixture: &Fixture) -> [(&'static str, TraceConfig); 3] {
    let deep = limits(CUTOFF);
    let draw = TraceConfig { mode: TraceMode::RussianRoulette, ..deep };
    [
        ("deterministic", TraceConfig { mode: TraceMode::Deterministic, ..draw.clone() }),
        ("plain draw", draw.clone()),
        ("eyebox-aware", draw.with_eyebox(fixture.eye)),
    ]
}

/// A fresh eyebox accumulator on the fixture's detector.
fn eyebox(fixture: &Fixture) -> core::result::Result<Eyebox, Boxed> {
    Ok(Eyebox::new(
        fixture.eye,
        BINS.0,
        BINS.1,
        fixture.extent_x,
        fixture.extent_y,
        1,
        1,
    )?)
}

/// The eyebox map one scalar run of `config` makes, and its ledger, flat.
fn map_of(
    fixture: &Fixture,
    config: &TraceConfig,
    rays: &[Ray],
) -> core::result::Result<(Vec<f64>, [f64; 6], f64), Boxed> {
    let results = Tracer::new(&fixture.scene, config).trace(rays)?;
    let mut eyebox = eyebox(fixture)?;
    let mut sums = [0.0; 6];
    let mut deposits = 0.0;
    for result in &results {
        eyebox.accumulate(&fixture.scene, result, 0, 0)?;
        sums[0] += result.input;
        sums[1] += result.delivered;
        sums[2] += result.absorbed;
        sums[3] += result.edge;
        sums[4] += result.escaped;
        sums[5] += result.cutoff;
        deposits += f64::from(u32::try_from(result.detector_hits.len()).unwrap_or(0));
    }
    #[allow(clippy::cast_precision_loss)]
    let per_ray = deposits / rays.len() as f64;
    Ok((eyebox.map(0, 0)?.to_vec(), sums, per_ray))
}

/// The energy map and the per-bin Stokes map one polarized run makes.
fn polarized_map_of(
    fixture: &Fixture,
    config: &TraceConfig,
    state: &JonesVector,
) -> core::result::Result<(Vec<f64>, Vec<Stokes>), Boxed> {
    let results = Tracer::new(&fixture.scene, config).trace_polarized(&fixture.rays, state)?;
    let mut eyebox = eyebox(fixture)?.with_stokes();
    for result in &results {
        eyebox.accumulate(&fixture.scene, &result.trace, 0, 0)?;
    }
    let stokes = eyebox
        .stokes_map(0, 0)?
        .ok_or_else(|| "the accumulator was built with a Stokes map".to_string())?
        .to_vec();
    Ok((eyebox.map(0, 0)?.to_vec(), stokes))
}

/// Interactions per ray of one run.
fn hits_per_ray(fixture: &Fixture, config: &TraceConfig, rays: &[Ray]) -> core::result::Result<f64, Boxed> {
    let results = Tracer::new(&fixture.scene, config).trace(rays)?;
    let total: f64 = results
        .iter()
        .map(|r| f64::from(r.max_depth.max(1)) * 0.0 + f64::from(r.interactions))
        .sum();
    #[allow(clippy::cast_precision_loss)]
    let count = rays.len() as f64;
    Ok(total / count)
}

/// Mean of `samples` per component.
fn mean_map(samples: &[Vec<f64>]) -> Vec<f64> {
    let bins = samples.first().map_or(0, Vec::len);
    let mut mean = vec![0.0; bins];
    for sample in samples {
        for (slot, value) in mean.iter_mut().zip(sample) {
            *slot += value;
        }
    }
    #[allow(clippy::cast_precision_loss)]
    let count = samples.len() as f64;
    for slot in &mut mean {
        *slot /= count;
    }
    mean
}

/// Sample variance of `samples` per component, about their own mean.
fn variance_map(samples: &[Vec<f64>], mean: &[f64]) -> Vec<f64> {
    #[allow(clippy::cast_precision_loss)]
    let count = samples.len() as f64;
    let mut variance = vec![0.0; mean.len()];
    for (bin, slot) in variance.iter_mut().enumerate() {
        for sample in samples {
            let deviation = sample[bin] - mean[bin];
            *slot += deviation * deviation;
        }
        *slot /= count - 1.0;
    }
    variance
}

/// The error of one map against the reference: the worst and the
/// energy-weighted RMS relative error over the bins that carry at least 1 % of
/// the delivered energy.
#[derive(Debug, Clone, Copy, Default)]
struct Error {
    /// Worst relative error over the reported bins.
    worst: f64,
    /// Energy-weighted RMS relative error over the same bins.
    rms: f64,
    /// Bins that were reported.
    bins: usize,
}

impl Error {
    /// The error of `map` against `reference`.
    fn of(map: &[f64], reference: &[f64]) -> Self {
        let total: f64 = reference.iter().sum();
        let threshold = 0.01 * total;
        let mut error = Self::default();
        let mut weighted = 0.0;
        for (&value, &exact) in map.iter().zip(reference) {
            if exact < threshold || exact <= 0.0 {
                continue;
            }
            let relative = (value - exact).abs() / exact;
            error.worst = error.worst.max(relative);
            weighted += exact * relative * relative;
            error.bins += 1;
        }
        error.rms = if total > 0.0 { (weighted / total).sqrt() } else { 0.0 };
        error
    }
}

/// One measured row: an estimate from `batches` independent runs.
struct Row {
    /// Independent batches averaged.
    batches: usize,
    /// Wall-clock seconds of one batch, best of the batches.
    seconds: f64,
    /// Interactions per ray of one batch.
    hits: f64,
    /// Error of the averaged map.
    error: Error,
    /// Nine-point ratio of the averaged map.
    nine_point: f64,
    /// Worst per-bin deviation of the averaged map from the reference, in
    /// standard errors of that mean.
    bias: f64,
    /// Deliveries per ray of one batch.
    deposits: f64,
}

impl Row {
    /// Rays the estimate stands on.
    fn rays(&self, fixture: &Fixture) -> usize {
        self.batches * fixture.rays.len()
    }

    /// Wall-clock seconds the whole estimate cost.
    fn total(&self) -> f64 {
        #[allow(clippy::cast_precision_loss)]
        let batches = self.batches as f64;
        self.seconds * batches
    }

    /// The batches a 1 % RMS estimate needs, from this row's own error: the
    /// error of a mean over `batches` falls as `1/√batches`, so the error of one
    /// batch is this row's error times `√batches`.
    fn batches_for_one_percent(&self) -> f64 {
        #[allow(clippy::cast_precision_loss)]
        let batches = self.batches as f64;
        (self.error.rms * batches.sqrt() / 0.01).powi(2)
    }

    /// Wall-clock seconds a 1 % RMS estimate needs.
    fn seconds_for_one_percent(&self) -> f64 {
        self.batches_for_one_percent() * self.seconds
    }
}

/// Traces `config` `batches` times over the fixture's rays, timing every run, and
/// reports the averaged map's error against `reference`.
///
/// `repeats` traces each batch more than once, so a row whose batch is below a
/// millisecond still gets a stable reading; the row's time is the best of every
/// pass of every batch, so it is the cost of one batch and not the mean of a
/// noise distribution.
fn run(
    fixture: &Fixture,
    config: &TraceConfig,
    reference: &[f64],
    batches: usize,
    repeats: usize,
) -> core::result::Result<Row, Boxed> {
    let mut maps = Vec::with_capacity(batches);
    let mut seconds = f64::INFINITY;
    let mut hits = 0.0;
    let mut deposits = 0.0;
    for batch in 0..batches {
        // Each batch is an independent estimate: the same rays, a fresh stream.
        #[allow(clippy::cast_possible_truncation)]
        let seed = config.seed.wrapping_add(batch as u64);
        let seeded = TraceConfig { seed, ..config.clone() };
        let tracer = Tracer::new(&fixture.scene, &seeded);
        let mut results = Vec::new();
        for _ in 0..repeats {
            let at = Instant::now();
            results = tracer.trace(&fixture.rays)?;
            seconds = seconds.min(at.elapsed().as_secs_f64());
        }
        let mut eyebox = eyebox(fixture)?;
        let mut deliveries = 0.0;
        for result in &results {
            eyebox.accumulate(&fixture.scene, result, 0, 0)?;
            deliveries += f64::from(u32::try_from(result.detector_hits.len()).unwrap_or(0));
        }
        #[allow(clippy::cast_precision_loss)]
        let rays = fixture.rays.len() as f64;
        #[allow(clippy::cast_precision_loss)]
        let per_ray = deliveries / rays;
        maps.push(eyebox.map(0, 0)?.to_vec());
        #[allow(clippy::cast_precision_loss)]
        let ray_count = fixture.rays.len() as f64;
        hits = results.iter().map(|r| f64::from(r.interactions)).sum::<f64>() / ray_count;
        deposits = per_ray;
    }
    let mean = mean_map(&maps);
    let variance = variance_map(&maps, &mean);
    // The bias of the mean against the reference, in standard errors of that
    // mean: an estimate with the right expectation sits within a few.
    #[allow(clippy::cast_precision_loss)]
    let count = batches as f64;
    let mut bias = 0.0_f64;
    if batches > 1 {
        // A map that agrees with the reference to a part in 1e12 is exact, and
        // dividing its rounding by its own standard error measures nothing.
        let floor = 1e-12 * reference.iter().sum::<f64>();
        for ((measured, exact), variance) in mean.iter().zip(reference).zip(&variance) {
            let standard_error = (variance / count).sqrt();
            if *exact > 0.0 && standard_error > 0.0 && (measured - exact).abs() > floor {
                bias = bias.max((measured - exact).abs() / standard_error);
            }
        }
    }
    Ok(Row {
        batches,
        seconds,
        hits,
        error: Error::of(&mean, reference),
        nine_point: Uniformity::of(&mean, BINS.0, BINS.1).nine_point,
        bias,
        deposits,
    })
}

/// The error of one batch of a row, `rms · √batches`: the error an estimate makes
/// from the rays a single batch carries.
fn one_batch_rms(row: &Row) -> f64 {
    #[allow(clippy::cast_precision_loss)]
    let batches = row.batches as f64;
    row.error.rms * batches.sqrt() * 100.0
}

/// One line of the error-against-time table.
fn print_row(label: &str, fixture: &Fixture, row: &Row) {
    println!(
        "| {label} | {:>5} | {:>7} | {:>9.2} | {:>8.0} | {:>6.2} % | {:>6.3} % | {:.6} | {:>5.1} |",
        row.batches,
        row.rays(fixture),
        row.total() * 1e3,
        row.hits,
        row.error.worst * 100.0,
        row.error.rms * 100.0,
        row.nine_point,
        row.bias,
    );
}

/// The four Stokes parameters of a map, summed over its bins.
fn stokes_totals(map: &[Stokes]) -> [f64; 4] {
    let mut totals = [0.0; 4];
    for cell in map {
        totals[0] += cell.s0;
        totals[1] += cell.s1;
        totals[2] += cell.s2;
        totals[3] += cell.s3;
    }
    totals
}

/// The reference map of the reduced plate.
fn reduced_reference(fixture: &Fixture) -> core::result::Result<Vec<f64>, Boxed> {
    let config = with_cutoff(&limits(REDUCED_REFERENCE), REDUCED_REFERENCE);
    Ok(map_of(fixture, &config, &fixture.rays)?.0)
}

#[test]
fn a_polished_rim_loses_no_light() -> TestResult {
    // Side beams that a polished rim reflects are turned out by the out-coupler at
    // 53 degrees and pass beside the eyebox. Planes around the plate catch them, so
    // whatever the rim itself lost would still be booked as `escaped`.
    let mut plate = fixture_with(REDUCED_HALF_WIDTH, REDUCED_PUPIL, EdgeWalls::polished())?;
    let mut planes = Vec::new();
    for z in [THICKNESS + EYE_RELIEF + 0.5, -1.0] {
        planes.push(
            plate.scene.push(
                SceneSurface::new(
                    Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z))?)
                        .with_aperture(Aperture::rectangular(1.0e4, 1.0e4)),
                    air(),
                    air(),
                )
                .detector(),
            ),
        );
    }
    let results = Tracer::new(&plate.scene, &limits(1e-6)).trace(&plate.rays)?;
    let on = |id: usize| -> f64 {
        results
            .iter()
            .flat_map(|r| &r.detector_hits)
            .filter(|h| h.surface == id)
            .map(|h| h.energy)
            .sum()
    };
    assert!(on(plate.eye) > 0.0);
    assert!(on(planes[0]) > 0.0, "the side beams must show up beside the eyebox");
    assert_eq!(on(planes[1]), 0.0, "nothing leaves downwards");
    assert_eq!(results.iter().map(|r| r.escaped).sum::<f64>(), 0.0);
    assert_eq!(results.iter().map(|r| r.edge).sum::<f64>(), 0.0);
    for hit in results
        .iter()
        .flat_map(|r| &r.detector_hits)
        .filter(|h| h.surface == planes[0])
    {
        let d = hit.direction;
        assert!(d.x.abs() < 1e-9 && (d.y.abs() - 0.8).abs() < 1e-9, "{d:?}");
    }
    Ok(())
}

#[test]
fn the_plate_is_a_returning_fold() -> TestResult {
    // The geometry the fixture rests on, from the grating arithmetic alone.
    let (sin, tan) = guided_angle();
    assert!((sin - 1.4 / N_PLATE).abs() < 1e-15);
    // One bounce cycle advances the guided beam by 2·t·tanθ = 0.99 mm.
    assert!((2.0 * THICKNESS * tan - 0.9899).abs() < 1e-3, "{tan}");
    // A fold order keeps more momentum than the air allows and less than the
    // plate does, which is what makes it a guided turn order rather than lost
    // light or an evanescent order.
    let folded = fold_momentum(1.0);
    assert!(folded > 1.0, "a fold order must not fit the air: {folded}");
    assert!(folded < N_PLATE, "a fold order must fit the plate: {folded}");
    assert!((folded - 1.6125).abs() < 1e-3, "{folded}");
    // The ghost order returns: 1.4 − 2·1.4 = −1.4, still guided.
    let ghost: f64 = 1.4 - 2.0 * 1.4;
    assert!((ghost + 1.4).abs() < 1e-12 && ghost.abs() > 1.0);

    // The first pass really crosses the fold, so the tree starts branching
    // straight away: 25 mm of fold at 0.495 mm of x per face hit.
    let plate = fixture(HALF_WIDTH, BENCH_PUPIL)?;
    let (fold_from, fold_to) = fold_span(HALF_WIDTH);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let fold_hits = ((fold_to - fold_from) / (THICKNESS * tan)).floor() as usize;
    assert!(fold_hits >= 20, "the first pass crosses the fold {fold_hits} times");

    // And the trace agrees that the cutoff does not saturate it: the tree keeps
    // multiplying below 1e-4, while the path a drawn scheme follows stays a path.
    // The growth is stepwise — a decade of cutoff only adds branches when their
    // own weights fall inside it — so what is asserted is the direction and the
    // total, not a rate per decade.
    let mut previous = 0.0;
    let mut finest = 0.0;
    for cutoff in [CUTOFF, 1e-5, 1e-6, 1e-8] {
        let config = limits(cutoff);
        let hits = hits_per_ray(&plate, &config, &plate.rays[..1])?;
        println!("  cutoff {cutoff:.0e}: {hits:.0} interactions per ray");
        assert!(hits >= previous, "the tree must not shrink at {cutoff:.0e}: {hits:.0}");
        previous = hits;
        finest = hits;
    }
    assert!(finest > 1e5, "1e-8 still carries a tree, not a path: {finest:.0}");
    let drawn = hits_per_ray(&plate, &configs(&plate)[2].1, &plate.rays[..1])?;
    println!("  eyebox-aware draw: {drawn:.0} interactions per ray");
    assert!(
        finest > 100.0 * drawn,
        "1e-8 tree {finest:.0} against the draw's {drawn:.0}"
    );
    let coarse = hits_per_ray(&plate, &limits(CUTOFF), &plate.rays[..1])?;
    assert!(
        finest > 30.0 * coarse,
        "the tree must multiply below the cutoff: {finest:.0} against {coarse:.0}"
    );
    Ok(())
}

#[test]
fn the_scalar_roulette_mean_is_the_converged_map() -> TestResult {
    // Both draws are unbiased estimates of the same map. The reference is the
    // deterministic trace at a hundred times the bench's cutoff.
    let plate = fixture(REDUCED_HALF_WIDTH, REDUCED_PUPIL)?;
    let reference = reduced_reference(&plate)?;
    let schemes = configs(&plate);
    let default = map_of(&plate, &schemes[0].1, &plate.rays)?.0;
    let gap = Error::of(&default, &reference);
    println!(
        "returning fold, {} rays: the default cutoff's own map is {:.2} % RMS ({:.2} % worst \
         bin) from the converged map",
        plate.rays.len(),
        gap.rms * 100.0,
        gap.worst * 100.0,
    );

    #[allow(clippy::cast_precision_loss)]
    let seeds = SEEDS as f64;
    let mut measured: Vec<f64> = Vec::new();
    for (label, config) in &schemes[1..] {
        let mut maps = Vec::with_capacity(SEEDS);
        for seed in 0..SEEDS {
            #[allow(clippy::cast_possible_truncation)]
            let seed = seed as u64;
            let config = TraceConfig { seed, ..config.clone() };
            maps.push(map_of(&plate, &config, &plate.rays)?.0);
        }
        let mean = mean_map(&maps);
        let variance = variance_map(&maps, &mean);
        let error = Error::of(&mean, &reference);
        let mut worst_bias = 0.0_f64;
        for ((measured, exact), variance) in mean.iter().zip(&reference).zip(&variance) {
            let standard_error = (variance / seeds).sqrt();
            if *exact > 1e-9 && standard_error > 0.0 {
                worst_bias = worst_bias.max((measured - exact).abs() / standard_error);
            }
        }
        println!(
            "returning fold, {SEEDS} seeds x {} rays, {label}: {:.2} % RMS from the converged \
             map, worst bin {:.2} %, worst bias {worst_bias:.1} standard errors",
            plate.rays.len(),
            error.rms * 100.0,
            error.worst * 100.0,
        );
        // Four standard errors is the band the other roulette fixtures are held
        // to; a sampler with the right expectation sits inside it.
        assert!(worst_bias <= 4.0, "{label} is biased: {worst_bias:.1} standard errors");
        measured.push(error.rms);
    }
    // The same rays, both unbiased: the look-ahead is the estimate worth making.
    assert!(
        measured[1] < measured[0],
        "the look-ahead must converge faster on the same rays: {:.2} % against {:.2} % RMS",
        measured[1] * 100.0,
        measured[0] * 100.0
    );
    Ok(())
}

#[test]
fn the_polarized_roulette_mean_is_the_converged_map_in_the_stokes_parameters() -> TestResult {
    // The same plate, one coherent state. The polarized draw carries the
    // look-ahead's exact terminal deliveries, so the delivered energy and each of
    // `S₀..S₃` are the converged ones in expectation.
    let plate = fixture(REDUCED_HALF_WIDTH, REDUCED_PUPIL)?;
    let schemes = configs(&plate);
    let state = JonesVector::orthogonal_pair()[0];
    let reference_config = with_cutoff(&schemes[0].1, REDUCED_REFERENCE);
    let (exact, exact_stokes) = polarized_map_of(&plate, &reference_config, &state)?;
    let exact_totals = stokes_totals(&exact_stokes);
    // The plate's gratings have no s/p power model and its faces are bare, so
    // the two states book the scalar ledger: `S₀` is the energy map to round-off.
    let mapped = exact.iter().sum::<f64>();
    assert!(
        (mapped - exact_totals[0]).abs() < 1e-12 * mapped,
        "S₀ is the energy map: {mapped} against {}",
        exact_totals[0]
    );
    let reference = [
        mapped,
        exact_totals[0],
        exact_totals[1],
        exact_totals[2],
        exact_totals[3],
    ];

    let names = ["energy", "S₀", "S₁", "S₂", "S₃"];
    #[allow(clippy::cast_precision_loss)]
    let seeds = SEEDS as f64;
    for (label, config) in &schemes[1..] {
        let mut totals = Vec::with_capacity(SEEDS);
        for seed in 0..SEEDS {
            #[allow(clippy::cast_possible_truncation)]
            let seed = seed as u64;
            let config = TraceConfig { seed, ..config.clone() };
            let (map, stokes) = polarized_map_of(&plate, &config, &state)?;
            let mut total = [0.0; 5];
            total[0] = map.iter().sum();
            total[1..].copy_from_slice(&stokes_totals(&stokes));
            totals.push(total);
        }
        let mut worst = 0.0_f64;
        for (index, name) in names.iter().enumerate() {
            let samples: Vec<Vec<f64>> = totals.iter().map(|total| vec![total[index]]).collect();
            let mean = mean_map(&samples)[0];
            let variance = variance_map(&samples, &[mean])[0];
            let standard_error = (variance / seeds).sqrt();
            let deviation = (mean - reference[index]).abs();
            println!(
                "polarized returning fold, {SEEDS} seeds x {} rays, {label} {name}: {mean:.6} \
                 against {:.6} ({:.2} standard errors)",
                plate.rays.len(),
                reference[index],
                if standard_error > 0.0 {
                    deviation / standard_error
                } else {
                    0.0
                },
            );
            assert!(
                deviation <= 4.0 * standard_error + 1e-15,
                "{label} {name}: {mean} against {}, {deviation} from a standard error of \
                 {standard_error}",
                reference[index]
            );
            if reference[index].abs() > 1e-9 {
                worst = worst.max(deviation / reference[index].abs());
            }
        }
        println!("  worst deviation {:.2} % of the exact", worst * 100.0);
    }
    Ok(())
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn error_against_time_on_the_returning_fold() -> TestResult {
    // The measurement: one row per (scheme, batch count), the reference being the
    // deterministic map at a cutoff a hundred times finer than the bench's. The
    // deterministic rows at finer cutoffs are the other half of the story — what
    // the tree costs where the cutoff stops bounding it.
    let plate = fixture(HALF_WIDTH, BENCH_PUPIL)?;
    let schemes = configs(&plate);
    let (sin, tan) = guided_angle();
    let (fold_from, fold_to) = fold_span(HALF_WIDTH);
    println!(
        "# returning fold: {} rays, n = {N_PLATE}, {THICKNESS} mm plate × {} × {} mm, λ = {LAMBDA_NM} nm\n\
         # face hit every {:.2} mm (n sin θ = {:.3}, θ = {:.2}°); fold over {:.0}..{:.0} mm at {:.2} % \
         per in-plane order,\n# its momentum {:.3} inside the plate's {N_PLATE} and outside the air's 1.0\n\
         # out-coupler {:.0}..{:.0} mm, order −1 graded {:.2} → {:.1} %, order −2 at {:.1} % (the returning ghost)\n\
         # cutoff {CUTOFF:.0e}, depth {MAX_DEPTH}, reference = the deterministic map at {REFERENCE:.0e}",
        plate.rays.len(),
        2.0 * HALF_WIDTH,
        2.0 * ASPECT * HALF_WIDTH,
        2.0 * THICKNESS * tan,
        1.4,
        sin.asin().to_degrees(),
        fold_from,
        fold_to,
        FOLD_ETA * 100.0,
        fold_momentum(1.0),
        out_span(HALF_WIDTH).0,
        out_span(HALF_WIDTH).1,
        ETA_NEAR * 100.0,
        ETA_FAR * 100.0,
        GHOST * 100.0,
    );
    let at = Instant::now();
    let (reference, ref_sums, _deposits) = map_of(&plate, &with_cutoff(&schemes[0].1, REFERENCE), &plate.rays)?;
    println!(
        "# reference: {:.0} ms, delivered {:.4}, edge {:.4}, escaped {:.4}, cutoff {:.2e}\n\
         # it is converged: at 1e-8 the same map is {:.3} % RMS away, and below that the tree only grows",
        at.elapsed().as_secs_f64() * 1e3,
        ref_sums[1],
        ref_sums[3],
        ref_sums[4],
        ref_sums[5],
        {
            let coarse = map_of(&plate, &with_cutoff(&schemes[0].1, 1e-8), &plate.rays)?.0;
            Error::of(&coarse, &reference).rms * 100.0
        },
    );
    // Ten times finer than the reference, to say what the reference is worth. The
    // tree keeps 1.6× as many branches there, so this is the last convergence check
    // the bench can afford, and the 0.1 % the workstream asked a converging cutoff
    // for is what it has to come out under. What it shows is that the map is
    // already closed at the reference: the extra branches land on the rim, so the
    // edge line moves and no bin does.
    let (finer, finer_sums, _) = map_of(&plate, &with_cutoff(&schemes[0].1, 1e-10), &plate.rays)?;
    println!(
        "# and at 1e-10 the map is {:.1e} RMS away, delivered {:.6} (was {:.6}), edge {:.6} (was {:.6})",
        Error::of(&finer, &reference).rms,
        finer_sums[1],
        ref_sums[1],
        finer_sums[3],
        ref_sums[3],
    );
    // The table form inherited from F3 puts its deterministic row at the cutoff
    // that converges the map to 0.1 %, which on a plate the cutoff cannot saturate
    // is an expensive row and not the one the target measures against. Name it
    // rather than assume it: the answer to "does the draw win" is 0.71 or 0.04,
    // depending on which deterministic row the reader has in mind.
    println!("| cutoff | hits/ray | time (ms) | rms vs the converged map |");
    println!("|---|---|---|---|");
    for cutoff in [1e-8, 7e-9, 5e-9, 3e-9, 2e-9, 1.5e-9, 1e-9] {
        let config = with_cutoff(&schemes[0].1, cutoff);
        let row = run(&plate, &config, &reference, 1, 25)?;
        println!(
            "| {cutoff:.1e} | {:.0} | {:.2} | {:.4} % |",
            row.hits,
            row.seconds * 1e3,
            row.error.rms * 100.0
        );
    }
    println!("| scheme | batch | rays | time (ms) | hits/ray | worst bin | rms | nine-point | bias (se) |");
    println!("|---|---|---|---|---|---|---|---|---|");
    for cutoff in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8] {
        let config = with_cutoff(&schemes[0].1, cutoff);
        let row = run(&plate, &config, &reference, 1, 25)?;
        print_row(&format!("deterministic {cutoff:.0e}"), &plate, &row);
    }
    // The plain draw never converges on this plate — one batch of it deposits
    // into a single bin — so it is traced at three counts and left there; the
    // eyebox-aware draw is the one carried to the 1 % row.
    for (label, config) in &schemes[1..] {
        let counts: &[usize] = if *label == "plain draw" {
            &[1, 16, 64]
        } else {
            &[1, 16, 64, 256]
        };
        for &batches in counts {
            let row = run(&plate, config, &reference, batches, 4)?;
            print_row(label, &plate, &row);
        }
    }
    // Branches per ray against the cutoff, on one ray: the tree the
    // deterministic trace follows, and how fast it multiplies below the bench's
    // own cutoff. The cap is raised for these rows only, so a row that reports
    // it is a row the cap did not bound.
    const CAP: usize = 300_000_000;
    println!(
        "
| cutoff | interactions (1 ray) | time (ms) | deepest branch | bound by the cap |"
    );
    println!("|---|---|---|---|---|");
    for cutoff in [1e-4, 1e-6, 1e-8, 1e-9, 1e-10] {
        let config = TraceConfig {
            max_interactions: CAP,
            ..limits(cutoff)
        };
        let at = Instant::now();
        let results = Tracer::new(&plate.scene, &config).trace(&plate.rays[..1])?;
        let elapsed = at.elapsed().as_secs_f64();
        let result = results.first().ok_or_else(|| "one ray".to_string())?;
        let capped = result.interactions as usize >= CAP;
        println!(
            "| {cutoff:.0e} | {} | {:.1} | {} | {} |",
            result.interactions,
            elapsed * 1e3,
            result.max_depth,
            capped
        );
    }

    for (label, config) in &schemes {
        let (_, sums, deposits) = map_of(&plate, config, &plate.rays)?;
        println!(
            "ledger {label:<14}: delivered {:.6} | edge {:.6} | escaped {:.6} | cutoff {:.3e} | \
             {} interactions per ray | {deposits:.1} deliveries per ray",
            sums[1],
            sums[3],
            sums[4],
            sums[5],
            hits_per_ray(&plate, config, &plate.rays)?,
        );
    }
    Ok(())
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn the_target_table() -> TestResult {
    // The target: the eyebox-aware draw reaches 1 % RMS in at most a tenth of the
    // time the deterministic trace needs to reach the same 1 %. The deterministic
    // cutoff is the coarsest one whose own map is within 1 % of the converged map,
    // which is the fairest reading of "just reaches 1 %": any finer cutoff buys
    // accuracy the target did not ask for.
    let plate = fixture(HALF_WIDTH, BENCH_PUPIL)?;
    let schemes = configs(&plate);
    let reference = map_of(&plate, &with_cutoff(&schemes[0].1, REFERENCE), &plate.rays)?.0;
    println!("| cutoff | hits/ray | one batch (ms) | rms vs converged | reaches 1 % |");
    println!("|---|---|---|---|---|");
    let mut crossing: Option<(f64, f64, f64)> = None;
    // The list runs on below `1e-8` so that the F3 table form's own row — the
    // coarsest cutoff that converges the map to 0.1 % — is on the page too: the
    // target's factor moves from 7x to 2.6x depending on which row is read, and a
    // reader of "det at a cutoff that converges to 0.1 %" means that one.
    let mut converged: Option<(f64, f64, f64)> = None;
    for cutoff in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 5e-9, 3e-9, 2e-9] {
        let config = with_cutoff(&schemes[0].1, cutoff);
        let row = run(&plate, &config, &reference, 1, 25)?;
        let reaches = row.error.rms <= 0.01;
        println!(
            "| {cutoff:.0e} | {:.0} | {:.2} | {:.3} % | {} |",
            row.hits,
            row.seconds * 1e3,
            row.error.rms * 100.0,
            if reaches { "yes" } else { "no" }
        );
        // The coarsest cutoff that reaches 1 % is the one to compare against:
        // the sweep walks coarse to fine, so the first hit is kept and the finer
        // ones — which buy accuracy the target did not ask for — are not.
        if reaches && crossing.is_none() {
            crossing = Some((cutoff, row.hits, row.seconds));
        }
        if row.error.rms <= 1e-3 && converged.is_none() {
            converged = Some((cutoff, row.hits, row.seconds));
        }
    }
    let Some((cutoff, hits, seconds)) = crossing else {
        println!("target: no cutoff in the sweep reaches 1 % on this plate");
        return Ok(());
    };
    let aware = run(&plate, &schemes[2].1, &reference, 256, 1)?;
    let plain = run(&plate, &schemes[1].1, &reference, 256, 1)?;
    println!(
        "\n| row | one batch (ms) | hits/ray | deliveries/ray | one-batch rms | batches for 1 % rms | time for 1 % rms (ms) |"
    );
    println!("|---|---|---|---|---|---|---|");
    println!(
        "| deterministic {cutoff:.0e} | {:.2} | {hits:.0} | — | exact at its cutoff ({:.3} % from converged) | — | {:.1} |",
        seconds * 1e3,
        Error::of(
            &map_of(&plate, &with_cutoff(&schemes[0].1, cutoff), &plate.rays)?.0,
            &reference
        )
        .rms * 100.0,
        seconds * 1e3,
    );
    for (label, row) in [("plain draw", &plain), ("eyebox-aware", &aware)] {
        println!(
            "| {label} | {:.2} | {:.0} | {:.1} | {:.2} % RMS | {:.0} | {:.1} |",
            row.seconds * 1e3,
            row.hits,
            row.deposits,
            one_batch_rms(row),
            row.batches_for_one_percent(),
            row.seconds_for_one_percent() * 1e3,
        );
    }
    let ratio = aware.seconds_for_one_percent() / seconds;
    let verdict = if ratio <= 0.1 { "MET" } else { "MISSED" };
    println!(
        "target: eyebox-aware reaches 1 % rms in <= 1/10 of the deterministic trace's time | \
         {:.2} ms against {:.1} ms: the draw takes {:.2}x the deterministic time | {verdict}",
        aware.seconds_for_one_percent() * 1e3,
        seconds * 1e3,
        ratio,
    );
    if let Some((fine, fine_hits, fine_seconds)) = converged {
        let fine_ratio = aware.seconds_for_one_percent() / fine_seconds;
        println!(
            "target, F3 form: eyebox-aware against the {fine:.1e} row ({fine_hits:.0} hits/ray, \
             {:.1} ms) | {:.2} ms: the draw takes {:.2}x the deterministic time | {}",
            fine_seconds * 1e3,
            aware.seconds_for_one_percent() * 1e3,
            fine_ratio,
            if fine_ratio <= 0.1 { "MET" } else { "MISSED" },
        );
    }
    assert!(
        aware.seconds_for_one_percent() <= seconds,
        "the look-ahead must be no more expensive than the exact trace at equal error: {:.2}x",
        ratio
    );
    Ok(())
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn the_crossover_sweep() -> TestResult {
    // The fixture is one point of a family: the same stipple on five plate
    // sizes, 40 to 120 mm. The tree's depth is set by the rim — a bigger plate
    // keeps the guided beam away from it longer — and the map's convergence
    // follows the tree, so the ratio of the two schemes at 1 % is a function of
    // the plate. This is the sweep the criterion is read off.
    println!(
        "| plate | cutoff for 1 % | det hits/ray | det ms | aware one-batch rms | aware batches for 1 % | aware 1 % ms | draw/det |"
    );
    println!("|---|---|---|---|---|---|---|---|");
    for half_width in [20.0, 30.0, HALF_WIDTH, 50.0, 60.0] {
        let plate = fixture(half_width, BENCH_PUPIL)?;
        let schemes = configs(&plate);
        let (reference, sums, _d) = map_of(&plate, &with_cutoff(&schemes[0].1, 1e-9), &plate.rays)?;
        let mut crossing: Option<(f64, f64, f64)> = None;
        let mut finest: Option<(f64, f64)> = None;
        for cutoff in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8] {
            let config = with_cutoff(&schemes[0].1, cutoff);
            let row = run(&plate, &config, &reference, 1, 25)?;
            println!(
                "  {:.0} mm, {cutoff:.0e}: {:.0} hits/ray, {:.1} ms, {:.2} % rms",
                2.0 * half_width,
                row.hits,
                row.seconds * 1e3,
                row.error.rms * 100.0
            );
            if row.error.rms <= 0.01 && crossing.is_none() {
                crossing = Some((cutoff, row.hits, row.seconds));
            }
            finest = Some((row.hits, row.seconds));
        }
        let aware = run(&plate, &schemes[2].1, &reference, 256, 1)?;
        let Some((cutoff, hits, seconds)) = crossing else {
            // The trace has not reached 1 % at the finest cutoff the bench
            // affords, and the tree only grows below it, so the finest row is a
            // *lower bound* on what the deterministic trace will cost there.
            let Some((hits, seconds)) = finest else { continue };
            println!(
                "| {:.0} mm | < 1e-8 | {hits:.0} | {:.1} | {:.2} % | {:.0} | {:.1} | {:.2}x (bound) |",
                2.0 * half_width,
                seconds * 1e3,
                one_batch_rms(&aware),
                aware.batches_for_one_percent(),
                aware.seconds_for_one_percent() * 1e3,
                aware.seconds_for_one_percent() / seconds,
            );
            continue;
        };
        println!(
            "| {:.0} mm | {cutoff:.0e} | {hits:.0} | {:.1} | {:.2} % | {:.0} | {:.1} | {:.2}x |",
            2.0 * half_width,
            seconds * 1e3,
            one_batch_rms(&aware),
            aware.batches_for_one_percent(),
            aware.seconds_for_one_percent() * 1e3,
            aware.seconds_for_one_percent() / seconds,
        );
        println!(
            "  ({:.0} mm: delivered {:.3}, edge {:.3}, escaped {:.3})",
            2.0 * half_width,
            sums[1],
            sums[3],
            sums[4]
        );
    }
    Ok(())
}
