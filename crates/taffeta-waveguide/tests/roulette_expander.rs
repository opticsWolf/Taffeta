//! The 2-D exit-pupil expander: roulette where the tree can multiply.
//!
//! `tests/roulette_deep.rs` measures the eyebox-aware draw on a plate whose deep
//! branch is one ghost order, so each hit makes about one surviving branch and
//! the deterministic trace stays affordable. Here a fold grating sits on the
//! same plate, turning the guided beam two ways at every hit, and the
//! out-coupler both delivers and keeps a ghost order: every grating hit
//! multiplies the deterministic tree, while the eyebox-aware draw follows one
//! chain and takes every terminal delivery exactly.
//!
//! The fixture is a 1.0 mm, n = 1.8 plate 90 mm long and 30 mm tall:
//!
//! - **in-coupler**: 1 mm footprint on the bottom face at x = −42 mm, period
//!   380 nm along x, order +1 at unit efficiency, so the guided in-plane momentum
//!   is `n sin θ = λ/Λ = 1.4` (θ = 51.06° inside the plate) and the beam meets a
//!   face every 2.47 mm;
//! - **fold grating**: the top face from x = −41 to −22 mm (8 face hits on the
//!   first pass), grating vector along y, period 665 nm so `λ/Λ = 0.8`, orders
//!   ±1 at [`FOLD_ETA`] each. Both orders stay in the plate — the folded in-plane
//!   momentum is `√(1.4² + 0.8²) = 1.61 < 1.8`, so the core's diffraction rule
//!   makes each a total-internal-reflection branch — and order 0 continues
//!   guided. One hit, three guided branches;
//! - **out-coupler**: the top face from x = −21 to 42 mm, the usual 380 nm
//!   period along x, order −1 graded from [`ETA_NEAR`] to [`ETA_FAR`] for the
//!   delivery and order −2 at [`GHOST`] for the guided ghost (its in-plane
//!   momentum, −1.4, fits the plate and not the air, so it goes back along the
//!   ladder and re-enters the fold region);
//! - **rim**: absorbing, so the guided leftover is booked as `edge`;
//! - **eye**: a detector 5 mm above the top face over the out-coupler footprint,
//!   binned [`BINS`] across it.
//!
//! `cargo test --release -p taffeta-waveguide --test roulette_expander --
//! --ignored --nocapture` prints the tables.

mod support;

use std::sync::Arc;
use std::time::Instant;

use support::{LAMBDA_NM, air, n_glass};

use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, OrderEfficiency, TableEfficiency};
use taffeta_core::polarization::{JonesVector, Stokes};
use taffeta_core::{Aperture, Frame, Ray, Surface, Vec3};
use taffeta_waveguide::{
    EdgeWalls, Eyebox, Face, GradedEfficiency, GratingSpec, LinearRamp, PupilGrid, Scene, SceneSurface, SlabBuilder,
    SourceGrid, TraceConfig, TraceMode, Tracer, Uniformity,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// A boxed error, which is what a test reports.
type Boxed = Box<dyn std::error::Error>;

/// Plate index of the fixture: a high-index waveguide substrate.
const N_PLATE: f64 = 1.8;
/// Plate thickness, mm.
const THICKNESS: f64 = 1.0;
/// Plate half-width, mm.
const HALF_WIDTH: f64 = 45.0;
/// Plate half-height, mm.
const HALF_HEIGHT: f64 = 15.0;
/// Launch x of the in-coupler, mm.
const IN_X: f64 = -42.0;
/// In-coupler period, mm: `λ/Λ = 1.4`, so the guided angle is 51°.
const PERIOD_IN_MM: f64 = 380e-6;
/// Fold-grating period along y, mm: `λ/Λ = 0.8`, so `√(1.4² + 0.8²) = 1.61`
/// stays inside the plate's 1.8 and both turn orders ride the interface.
const PERIOD_FOLD_MM: f64 = 665e-6;
/// Efficiency of each fold order: a weak turn, 1 % of the guided power per hit
/// into each of the two in-plane directions and 99 % left in order 0.
const FOLD_ETA: f64 = 0.005;
/// Start of the fold footprint, mm.
const FOLD_FROM: f64 = -41.0;
/// End of the fold footprint, mm.
const FOLD_TO: f64 = -22.0;
/// Start of the out-coupler footprint, mm.
const OUT_FROM: f64 = -21.0;
/// End of the out-coupler footprint, mm.
const OUT_TO: f64 = 42.0;
/// Out-coupling efficiency of order −1 at the near end of the footprint.
const ETA_NEAR: f64 = 0.02;
/// Out-coupling efficiency of order −1 at the far end: the grading.
const ETA_FAR: f64 = 0.06;
/// Share of each out-coupler hit the guided order −2 carries.
const GHOST: f64 = 0.01;
/// Eye-relief plane of the fixture, mm.
const DETECTOR_Z: f64 = 5.0;
/// Eyebox bins across the out-coupler footprint and the plate's height.
const BINS: (usize, usize) = (8, 1);
/// Depth limit: the guided path alone is tens of interactions.
const MAX_DEPTH: u32 = 256;
/// Energy below which a branch is dropped: the crate's design-study value.
const CUTOFF: f64 = 1e-4;
/// Cutoff of the reference map: converged on this fixture (it delivers the same
/// map at 1e-7), which is what a roulette estimate converges to.
const CONVERGED: f64 = 1e-6;
/// Seed batches of the two statistical tests, and the rays each one uses.
const SEEDS: usize = 64;
/// Pupil grid of the reduced fixture the statistical tests run on.
const REDUCED_PUPIL: (usize, usize) = (3, 1);
/// Pupil grid of the bench fixture.
const BENCH_PUPIL: (usize, usize) = (5, 5);

/// The fixture: scene, eyebox detector and input rays.
struct Fixture {
    /// Extent of the eyebox map across the detector's local x, mm.
    extent_x: (f64, f64),
    /// Extent of the eyebox map across the detector's local y, mm.
    extent_y: (f64, f64),
    /// The plate's scene, with the eye on it.
    scene: Scene,
    /// Detector surface id the eyebox sits on.
    eye: usize,
    /// Input rays, one per pupil point.
    rays: Vec<Ray>,
}

/// Sine and tangent of the guided angle inside the plate.
fn guided_angle() -> (f64, f64) {
    let sin = LAMBDA_NM * 1e-6 / PERIOD_IN_MM / N_PLATE;
    (sin, sin / (1.0 - sin * sin).sqrt())
}

/// In-plane momentum of a fold order, in plate-index units.
fn fold_momentum(eta_order: f64) -> f64 {
    (LAMBDA_NM * 1e-6 / PERIOD_FOLD_MM / N_PLATE).hypot(eta_order)
}

/// The fixture as the workstream specifies it.
///
/// # Errors
/// Propagates builder errors.
fn fixture(pupil: (usize, usize)) -> core::result::Result<Fixture, Boxed> {
    fixture_with(FOLD_ETA, GHOST, pupil)
}

/// The same plate with another fold efficiency and ghost order, which is what
/// [`fold_efficiency_sweep`] measures: the fixture is not the only one this
/// plate supports, and the finding must not be a property of one choice.
///
/// # Errors
/// Propagates builder errors.
fn fixture_with(fold_eta: f64, ghost: f64, pupil: (usize, usize)) -> core::result::Result<Fixture, Boxed> {
    let in_coupler = GratingSpec::with_table(
        Aperture::rectangular(1.0, 3.0).decentered(IN_X, 0.0),
        PERIOD_IN_MM,
        0.0,
        vec![(1, 1.0)],
    )?;
    let fold = GratingSpec::with_table(
        Aperture::rectangular((FOLD_TO - FOLD_FROM) / 2.0, HALF_HEIGHT).decentered((FOLD_TO + FOLD_FROM) / 2.0, 0.0),
        PERIOD_FOLD_MM,
        core::f64::consts::FRAC_PI_2,
        vec![(1, fold_eta), (-1, fold_eta)],
    )?;
    let base: Arc<dyn OrderEfficiency> = Arc::new(TableEfficiency {
        orders: vec![(-1, 1.0), (-2, ghost)],
    });
    let grade = Arc::new(LinearRamp::new((OUT_FROM, ETA_NEAR), (OUT_TO, ETA_FAR))?);
    let out_coupler = GratingSpec::new(
        Aperture::rectangular((OUT_TO - OUT_FROM) / 2.0, HALF_HEIGHT).decentered((OUT_TO + OUT_FROM) / 2.0, 0.0),
        PERIOD_IN_MM,
        0.0,
        vec![-1, -2],
        Arc::new(GradedEfficiency::scaling(grade, -1, base)),
    )?;
    let mut plate = SlabBuilder::new(n_glass(N_PLATE), air(), THICKNESS)?
        .size(HALF_WIDTH, HALF_HEIGHT)?
        .region(Face::Bottom, in_coupler)
        .region(Face::Top, fold)
        .region(Face::Top, out_coupler)
        .walls(EdgeWalls::absorbing())
        .build()?;
    let eye = plate.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, DETECTOR_Z))?)
                .with_aperture(
                    Aperture::rectangular((OUT_TO - OUT_FROM) / 2.0, HALF_HEIGHT)
                        .decentered((OUT_TO + OUT_FROM) / 2.0, 0.0),
                ),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    let source = SourceGrid::new(Vec3::new(IN_X, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(0.2, 0.2, pupil.0, pupil.1)?)?;
    let rays = source.rays()?.into_iter().map(|ray| ray.ray).collect();
    Ok(Fixture {
        extent_x: (OUT_FROM, OUT_TO),
        extent_y: (-HALF_HEIGHT, HALF_HEIGHT),
        scene: plate.scene,
        eye,
        rays,
    })
}

/// The limits every scheme of the fixture runs under.
fn limits() -> TraceConfig {
    TraceConfig::deterministic()
        .with_max_depth(MAX_DEPTH)
        .with_energy_cutoff(CUTOFF)
}

/// The three schemes, on the same fixture and the same limits.
#[rustfmt::skip]
fn configs(fixture: &Fixture) -> [(&'static str, TraceConfig); 3] {
    let deep = limits();
    let draw = TraceConfig { mode: TraceMode::RussianRoulette, ..deep };
    [
        ("deterministic", TraceConfig { mode: TraceMode::Deterministic, ..draw }),
        ("plain draw", draw.clone()),
        ("eyebox-aware", draw.with_eyebox(fixture.eye)),
    ]
}

/// The same limits with another energy cutoff.
fn with_cutoff(config: &TraceConfig, cutoff: f64) -> TraceConfig {
    TraceConfig {
        energy_cutoff: cutoff,
        ..config.clone()
    }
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

/// The eyebox map one scalar run of `config` makes, flat, row-major.
fn map_of(fixture: &Fixture, config: &TraceConfig) -> core::result::Result<Vec<f64>, Boxed> {
    let results = Tracer::new(&fixture.scene, config).trace(&fixture.rays)?;
    let mut eyebox = eyebox(fixture)?;
    for result in &results {
        eyebox.accumulate(&fixture.scene, result, 0, 0)?;
    }
    Ok(eyebox.map(0, 0)?.to_vec())
}

/// The energy map and the per-bin Stokes map one polarized run makes.
fn polarized_map_of(
    fixture: &Fixture,
    config: &TraceConfig,
    state: &JonesVector,
) -> core::result::Result<(Vec<f64>, Vec<Stokes>, f64), Boxed> {
    let results = Tracer::new(&fixture.scene, config).trace_polarized(&fixture.rays, state)?;
    let mut eyebox = eyebox(fixture)?.with_stokes();
    let mut hits = 0.0;
    for result in &results {
        eyebox.accumulate(&fixture.scene, &result.trace, 0, 0)?;
        hits += f64::from(result.trace.interactions);
    }
    let map = eyebox.map(0, 0)?.to_vec();
    let stokes = eyebox
        .stokes_map(0, 0)?
        .ok_or("the accumulator was built with a Stokes map")?
        .to_vec();
    Ok((map, stokes, hits / fixture.rays.len() as f64))
}

/// Interactions per ray of one run.
fn hits_per_ray(fixture: &Fixture, config: &TraceConfig) -> core::result::Result<f64, Boxed> {
    let results = Tracer::new(&fixture.scene, config).trace(&fixture.rays)?;
    Ok(results.iter().map(|r| f64::from(r.interactions)).sum::<f64>() / fixture.rays.len() as f64)
}

/// The energy ledger of a trace of `config` over the fixture's rays, summed:
/// input, delivered, absorbed, edge, escaped, cutoff.
fn ledger(fixture: &Fixture, config: &TraceConfig) -> core::result::Result<[f64; 6], Boxed> {
    let results = Tracer::new(&fixture.scene, config).trace(&fixture.rays)?;
    let mut sums = [0.0; 6];
    for result in &results {
        sums[0] += result.input;
        sums[1] += result.delivered;
        sums[2] += result.absorbed;
        sums[3] += result.edge;
        sums[4] += result.escaped;
        sums[5] += result.cutoff;
    }
    Ok(sums)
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
/// `repeats` traces each batch more than once, which is how a sub-millisecond row
/// gets a stable reading; the row's time is the best of every pass of every batch,
/// so it is the cost of one batch and not the mean of a noise distribution.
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
        for result in &results {
            eyebox.accumulate(&fixture.scene, result, 0, 0)?;
        }
        maps.push(eyebox.map(0, 0)?.to_vec());
        hits = results.iter().map(|r| f64::from(r.interactions)).sum::<f64>() / fixture.rays.len() as f64;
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
    })
}

/// One line of the error-against-time table.
fn print_row(label: &str, fixture: &Fixture, row: &Row) {
    println!(
        "| {label} | {:>5} | {:>7} | {:>9.2} | {:>8.1} | {:>6.2} % | {:>6.2} % | {:.6} | {:>5.1} |",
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

/// The converged reference map: the deterministic trace at [`CONVERGED`], which
/// is a hundred times finer than the crate's design-study cutoff and offers the
/// same map a hundred times finer again.
fn reference_map(fixture: &Fixture) -> core::result::Result<Vec<f64>, Boxed> {
    let deterministic = configs(fixture)[0].1.clone();
    map_of(fixture, &with_cutoff(&deterministic, CONVERGED))
}

#[test]
fn the_plate_is_a_two_dimensional_expander() -> TestResult {
    // The geometry the fixture rests on, from the grating arithmetic alone: the
    // fold orders keep more in-plane momentum than air allows and less than the
    // plate does, which is what makes them guided turn orders rather than lost
    // light or evanescent orders.
    let (sin, tan) = guided_angle();
    assert!((sin - 1.4 / N_PLATE).abs() < 1e-15);
    // One bounce cycle advances the guided beam by 2·t·tanθ.
    assert!((2.0 * THICKNESS * tan - 2.4749).abs() < 1e-4, "{tan}");
    let folded = fold_momentum(1.0);
    assert!(folded > 1.0, "a fold order must not fit the air: {folded}");
    assert!(folded < N_PLATE, "a fold order must fit the plate: {folded}");
    // Eight face hits inside the first fold footprint, and the ladder's first
    // out-coupler hit falls outside it.
    let step = 2.0 * THICKNESS * tan;
    let hits = (0..)
        .map(|k| IN_X + THICKNESS * tan + step * f64::from(k))
        .take_while(|&x| x <= OUT_TO);
    let mut fold_hits = 0;
    let mut out_hits = 0;
    for x in hits {
        if x <= FOLD_TO {
            fold_hits += 1;
        } else if x >= OUT_FROM {
            out_hits += 1;
        }
    }
    assert_eq!(fold_hits, 8, "the first pass crosses the fold footprint this often");
    assert!(out_hits >= 20, "the ladder out-couples this often: {out_hits}");

    // And the trace agrees that this is a 2-D expander: the fold really does
    // split the guided beam, so the deterministic tree is far bigger than the
    // path a drawn scheme follows.
    let fixture = fixture(REDUCED_PUPIL)?;
    let schemes = configs(&fixture);
    let tree = hits_per_ray(&fixture, &schemes[0].1)?;
    let aware = hits_per_ray(&fixture, &schemes[2].1)?;
    let plain = hits_per_ray(&fixture, &schemes[1].1)?;
    println!(
        "2-D expander, {} rays: {tree:.0} interactions per ray deterministic, {plain:.0} plain \
         draw, {aware:.0} eyebox-aware ({:.0}x the tree)",
        fixture.rays.len(),
        tree / aware,
    );
    assert!(
        tree > 8.0 * aware,
        "the tree is {tree:.0} hits against the draw's {aware:.0}"
    );
    assert!(
        aware > plain,
        "the look-ahead costs a query per branch: {aware} against {plain}"
    );

    // Every branch of the deterministic trace is one of the three the grating
    // made, so the tree is the branching the document claims and not a path.
    let results = Tracer::new(&fixture.scene, &schemes[0].1).trace(&fixture.rays)?;
    let deepest = results.iter().map(|r| r.max_depth).max().unwrap_or(0);
    println!("                  deepest branch: {deepest} interactions");
    assert!(
        deepest > 20,
        "a 2-D expander's paths are longer than a plate's thickness"
    );
    Ok(())
}

#[test]
fn the_scalar_roulette_mean_is_the_converged_map() -> TestResult {
    // Both draws are unbiased estimates of the same map. The reference is the
    // deterministic trace at a hundredth of the fixture's cutoff, whose map is
    // the converged one: the drawn branch carries the whole undelivered energy,
    // so a roulette trace never prunes a branch the reference delivered from.
    let fixture = fixture(REDUCED_PUPIL)?;
    let schemes = configs(&fixture);
    let reference = reference_map(&fixture)?;
    // The default cutoff's own trace is *not* the converged map, and the gap is
    // the reason the reference is taken finer: the same run's error is printed
    // so the two cannot be confused.
    let default = map_of(&fixture, &schemes[0].1)?;
    let gap = Error::of(&default, &reference);
    println!(
        "2-D expander, {} rays: the default cutoff's own map is {:.2} % RMS \
         ({:.2} % worst bin) from the converged map",
        fixture.rays.len(),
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
            maps.push(map_of(&fixture, &config)?);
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
            "2-D expander, {SEEDS} seeds x {} rays, {label}: {:.2} % RMS from the converged map, \
             worst bin {:.2} %, worst bias {worst_bias:.1} standard errors",
            fixture.rays.len(),
            error.rms * 100.0,
            error.worst * 100.0,
        );
        // Four standard errors is the band the deep fixture's draws are held to.
        assert!(worst_bias <= 4.0, "{label} is biased: {worst_bias:.1} standard errors");
        measured.push(error.rms);
    }
    // The same rays, both unbiased: the draw that follows the deliveries is the
    // estimate worth making, and this is the fixture where the other one is not
    // merely noisier but two orders off.
    assert!(
        measured[1] < measured[0] / 4.0,
        "the look-ahead must converge faster on the same rays: {:.2} % against {:.2} % RMS",
        measured[1] * 100.0,
        measured[0] * 100.0
    );
    Ok(())
}

#[test]
fn the_polarized_roulette_mean_is_the_converged_map_in_the_stokes_parameters() -> TestResult {
    // The same fixture, one coherent state. The polarized draw carries the
    // look-ahead's exact terminal deliveries, so the delivered energy and each
    // of `S₀..S₃` over the map are the converged ones in expectation.
    let fixture = fixture(REDUCED_PUPIL)?;
    let schemes = configs(&fixture);
    let state = JonesVector::orthogonal_pair()[0];
    let reference_config = with_cutoff(&schemes[0].1, CONVERGED);
    let (exact, exact_stokes, _hits) = polarized_map_of(&fixture, &reference_config, &state)?;
    let exact_totals = stokes_totals(&exact_stokes);
    // The Stokes map deposits the same weights as the energy map, through the
    // field's own power instead of the branch weight, so they agree to
    // round-off. They once differed by 1.4e-4 of the map: the fold turns its
    // orders out of the plane of incidence, and the operator was built on a ŝ
    // that was not transverse to them (fixed in the Phase F review with
    // `taffeta_core::polarization::turning_pair`).
    let mapped = exact.iter().sum::<f64>();
    assert!(
        (mapped - exact_totals[0]).abs() < 1e-12 * mapped,
        "S₀ is the energy map: {mapped} against {}",
        exact_totals[0]
    );
    let reference = [
        exact.iter().sum::<f64>(),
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
            let (map, stokes, _hits) = polarized_map_of(&fixture, &config, &state)?;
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
                "polarized 2-D expander, {SEEDS} seeds x {} rays, {label} {name}: {mean:.6} \
                 against {:.6} ({:.2} standard errors)",
                fixture.rays.len(),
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
fn error_against_time_on_the_two_dimensional_expander() -> TestResult {
    // The measurement: one row per (scheme, batch count), the reference being the
    // converged map, so a row's error is the error of an estimate and its time is
    // what that estimate cost. The deterministic rows at finer cutoffs are the
    // other half of the story: what the tree costs once the cutoff stops bounding
    // it.
    let fixture = fixture(BENCH_PUPIL)?;
    let schemes = configs(&fixture);
    let reference = reference_map(&fixture)?;
    let (sin, tan) = guided_angle();
    println!(
        "# 2-D expander: {} rays, n = {N_PLATE}, {THICKNESS} mm plate × {} × {} mm, λ = {LAMBDA_NM} nm\n\
         # in-coupler period {:.0} nm (n sin θ = {:.3}, θ = {:.2}°, one face hit every {:.2} mm)\n\
         # fold period {:.0} nm along y, orders ±1 at {:.1} % each; out-coupler {} → {:.0} % graded \
         plus order −2 at {:.1} %\n\
         # cutoff {CUTOFF:.0e}, depth {MAX_DEPTH}, reference = the deterministic map at {CONVERGED:.0e}\
         \n# (that reference delivers {:.6} of the input; at 1e-7 the same map to 0.0001 %)",
        fixture.rays.len(),
        2.0 * HALF_WIDTH,
        2.0 * HALF_HEIGHT,
        PERIOD_IN_MM * 1e6,
        1.4,
        sin.asin().to_degrees(),
        2.0 * THICKNESS * tan,
        PERIOD_FOLD_MM * 1e6,
        FOLD_ETA * 100.0,
        ETA_NEAR * 100.0,
        ETA_FAR * 100.0,
        GHOST * 100.0,
        reference.iter().sum::<f64>(),
    );
    let finer = map_of(&fixture, &with_cutoff(&schemes[0].1, 1e-7))?;
    println!(
        "# the reference is converged: at 1e-7 its map is {:.2e} % RMS away, i.e. the same map",
        Error::of(&finer, &reference).rms * 100.0
    );
    println!("| scheme | batch | rays | time (ms) | hits/ray | worst bin | rms | nine-point | bias (se) |");
    println!("|---|---|---|---|---|---|---|---|---|");
    for cutoff in [CUTOFF, CONVERGED, 1e-7, 1e-8] {
        let config = with_cutoff(&schemes[0].1, cutoff);
        let row = run(&fixture, &config, &reference, 1, 25)?;
        print_row(&format!("deterministic {cutoff:.0e}"), &fixture, &row);
    }
    for (label, config) in &schemes[1..] {
        for batches in [1_usize, 16, 64, 256] {
            let row = run(&fixture, config, &reference, batches, 4)?;
            print_row(label, &fixture, &row);
        }
    }

    // The ledger, so the map's budget is on the page beside its error, and the
    // deliveries per ray, which is what sets a drawn estimate's single-batch
    // error: a map built from few deposits is a noisy map per ray, however the
    // draw that made it was chosen.
    for (label, config) in &schemes {
        let sums = ledger(&fixture, config)?;
        let results = Tracer::new(&fixture.scene, config).trace(&fixture.rays)?;
        let deposits: usize = results.iter().map(|r| r.detector_hits.len()).sum();
        #[allow(clippy::cast_precision_loss)]
        let per_ray = deposits as f64 / fixture.rays.len() as f64;
        println!(
            "ledger {label:<14}: delivered {:.6} | edge {:.6} | escaped {:.6} | cutoff {:.3e} | {} interactions per ray | {per_ray:.1} deliveries per ray",
            sums[1],
            sums[3],
            sums[4],
            sums[5],
            hits_per_ray(&fixture, config)?,
        );
    }
    Ok(())
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn the_target_table() -> TestResult {
    // The two targets of the workstream, measured against the converged map:
    // the eyebox-aware draw against the plain draw (which it must beat by four
    // in time at equal error) and the deterministic trace at the default cutoff
    // (which the goal expects it to beat by ten).
    let fixture = fixture(BENCH_PUPIL)?;
    let schemes = configs(&fixture);
    let reference = reference_map(&fixture)?;
    let deterministic = run(&fixture, &schemes[0].1, &reference, 1, 25)?;
    let plain = run(&fixture, &schemes[1].1, &reference, 256, 1)?;
    let aware = run(&fixture, &schemes[2].1, &reference, 256, 1)?;
    // The deterministic trace is exact for the tree it traces, so its own row
    // is one batch and its error is the cutoff's, not a sampler's.
    println!("| row | one batch (ms) | hits/ray | one-batch rms | batches for 1 % rms | time for 1 % rms (ms) |");
    println!("|---|---|---|---|---|---|");
    println!(
        "| deterministic | {:.2} | {:.1} | exact at its cutoff ({:.2} % from the converged map) | — | {:.2} |",
        deterministic.seconds * 1e3,
        deterministic.hits,
        deterministic.error.rms * 100.0,
        deterministic.seconds * 1e3,
    );
    for (label, row) in [("plain draw", &plain), ("eyebox-aware", &aware)] {
        #[allow(clippy::cast_precision_loss)]
        let one_batch = row.error.rms * (row.batches as f64).sqrt();
        println!(
            "| {label} | {:.2} | {:.1} | {:.2} % RMS | {:.0} | {:.1} |",
            row.seconds * 1e3,
            row.hits,
            one_batch * 100.0,
            row.batches_for_one_percent(),
            row.seconds_for_one_percent() * 1e3,
        );
    }
    let tree_vs_aware = aware.seconds_for_one_percent() / deterministic.seconds;
    let aware_vs_plain = plain.seconds_for_one_percent() / aware.seconds_for_one_percent();
    let tree_verdict = if tree_vs_aware >= 10.0 { "MET" } else { "MISSED" };
    println!(
        "target: the deterministic trace >= 10x the eyebox-aware draw at 1 % rms | {tree_vs_aware:.2}x for the eyebox-aware draw | {tree_verdict}"
    );
    let plain_verdict = if aware_vs_plain >= 4.0 { "MET" } else { "MISSED" };
    println!(
        "target: eyebox-aware reaches the plain draw's error in <= 1/4 of its time | {aware_vs_plain:.0}x faster at equal error | {plain_verdict}"
    );
    assert!(
        aware_vs_plain >= 4.0,
        "the look-ahead must reach the plain draw's error in a quarter of its time: {aware_vs_plain:.2}x"
    );
    // And the structural fact behind the miss, asserted rather than only
    // printed: the cutoff is what keeps the deterministic tree affordable, so the
    // eyebox-aware draw is within an order of the exact trace and not ten behind
    // it.
    assert!(
        tree_vs_aware < 10.0,
        "the deterministic trace is {tree_vs_aware:.2}x the draw, which changes the finding"
    );
    Ok(())
}

/// The same plate at three fold efficiencies and two ghosts, so the fixture's
/// numbers can be read as one point of a family rather than as one contrived
/// choice. One row per configuration: the deterministic tree, what the default
/// cutoff costs it, the eyebox-aware draw's error and the ratio of their times
/// at 1 % RMS.
#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn fold_efficiency_sweep() -> TestResult {
    const BATCHES: usize = 256;
    println!(
        "| fold η | ghost | tree hits/ray | 1e-4 vs converged | cutoff | one-batch aware rms          | batches for 1 % | deterministic ms | eyebox-aware 1 % ms | ratio |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|");
    for (fold_eta, ghost) in [
        (0.005, 0.01),
        (0.005, 0.02),
        (0.01, 0.01),
        (0.01, 0.02),
        (0.02, 0.01),
        (0.02, 0.02),
    ] {
        let fixture = fixture_with(fold_eta, ghost, BENCH_PUPIL)?;
        let schemes = configs(&fixture);
        let reference = reference_map(&fixture)?;
        let deterministic = run(&fixture, &schemes[0].1, &reference, 1, 25)?;
        let aware = run(&fixture, &schemes[2].1, &reference, BATCHES, 1)?;
        #[allow(clippy::cast_precision_loss)]
        let one_batch = aware.error.rms * (BATCHES as f64).sqrt();
        let sums = ledger(&fixture, &schemes[0].1)?;
        println!(
            "| {:.1} % | {:.1} % | {:.0} | {:.2} % | {:.2e} | {:.2} % | {:.0} | {:.2} | {:.1} |              {:.2}x |",
            fold_eta * 100.0,
            ghost * 100.0,
            deterministic.hits,
            deterministic.error.rms * 100.0,
            sums[5],
            one_batch * 100.0,
            aware.batches_for_one_percent(),
            deterministic.seconds * 1e3,
            aware.seconds_for_one_percent() * 1e3,
            aware.seconds_for_one_percent() / deterministic.seconds,
        );
    }
    Ok(())
}
