//! The deep-branching fixture: does the eyebox-aware draw pay off where the
//! deterministic trace is expensive?
//!
//! `tests/roulette.rs` proves the importance draw on the expansion plate, whose
//! branches all end on the eyebox, at the rim, or in nothing — so the look-ahead
//! settles every one of them and the "importance-sampled" trace is the
//! deterministic one, hit for hit. That fixture cannot show what the look-ahead is
//! worth where roulette matters, because there it has nothing to draw for.
//!
//! This file is the fixture that can. A 30-bounce plate — guided beam, 34
//! out-coupler hits on the top face, an absorbing rim — whose graded out-coupler
//! also sends a weak second order back into the plate: order −2 carries
//! [`GHOST`] of each hit and stays guided. That order is the deep branch. The
//! deterministic trace follows it, and every ghost of it, so the tree compounds
//! while the guided order-0 path is one line of the same tree. The look-ahead
//! cannot settle it — the ghost's next surface is a face, not the eyebox — so the
//! roulette stays a sampler instead of collapsing into the deterministic trace.
//!
//! What is measured, per scheme, is eyebox error against wall-clock time:
//!
//! - the reference is the deterministic map, exact for this fixture;
//! - the plain draw is the weight-proportional roulette, no eyebox;
//! - the eyebox-aware draw follows every terminal delivery exactly
//!   ([`TraceConfig::with_eyebox`]) and draws for everything else.
//!
//! Every table row is a set of independent batches of the same input rays, so a
//! row's error is the error of an estimate over `batches × rays` and its time is
//! what that estimate cost. `cargo test --release -p taffeta-waveguide --test
//! roulette_deep -- --ignored --nocapture` prints the table.

mod support;

use std::sync::Arc;
use std::time::Instant;

use support::{LAMBDA_NM, air, n_glass};

use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, OrderEfficiency, TableEfficiency};
use taffeta_core::polarization::{JonesVector, Stokes};
use taffeta_core::{Aperture, Frame, Ray, Surface, Vec3};
use taffeta_waveguide::{
    CascadeBuilder, EdgeWalls, Eyebox, Face, GradedEfficiency, GratingSpec, LinearRamp, MirrorSpec, PupilGrid, Scene,
    SceneSurface, SlabBuilder, SourceGrid, TraceConfig, TraceMode, Tracer, Uniformity,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// A boxed error, which is what a test reports.
type Boxed = Box<dyn std::error::Error>;

/// Plate index of the fixture.
const N_PLATE: f64 = 1.8;
/// Plate thickness, mm.
const THICKNESS: f64 = 1.0;
/// Plate half-width, mm: long enough for 34 out-coupler hits.
const HALF_WIDTH: f64 = 48.0;
/// Launch x of the in-coupler, mm.
const IN_X: f64 = -42.0;
/// Start of the out-coupler footprint, mm.
const OUT_FROM: f64 = -41.0;
/// End of the out-coupler footprint, mm.
const OUT_TO: f64 = 42.0;
/// Eye-relief plane of the fixture, mm.
const DETECTOR_Z: f64 = 5.0;
/// In-/out-coupler period, mm: `λ/Λ = 1.4`, so the guided angle is 51°.
const PERIOD_MM: f64 = 380e-6;
/// Out-coupling efficiency of order −1 at the near end of the footprint.
const ETA_NEAR: f64 = 0.02;
/// Out-coupling efficiency of order −1 at the far end: the grading.
const ETA_FAR: f64 = 0.06;
/// Share of each out-coupler hit the guided order −2 carries: the deep branch.
const GHOST: f64 = 0.02;
/// Eyebox bins across the out-coupler footprint and the plate's height.
const BINS: (usize, usize) = (8, 1);
/// Depth limit of every configuration: the guided path alone is 70 interactions.
const MAX_DEPTH: u32 = 256;
/// Energy below which a branch is dropped: a fifth of a ghost.
const CUTOFF: f64 = 1e-4;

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
    let sin = LAMBDA_NM * 1e-6 / PERIOD_MM / N_PLATE;
    (sin, sin / (1.0 - sin * sin).sqrt())
}

/// Where the guided beam meets the top face, from the geometry alone.
fn top_hits() -> Vec<f64> {
    let (_, tan) = guided_angle();
    let step = 2.0 * THICKNESS * tan;
    let mut x = IN_X + THICKNESS * tan;
    let mut hits = Vec::new();
    while x <= OUT_TO {
        hits.push(x);
        x += step;
    }
    hits
}

/// The plate, its eyebox and `pupil × pupil` input rays.
///
/// `ghost` is the efficiency of the guided order −2; zero makes the plate a
/// plain graded out-coupler, whose only branches are the delivery and the guided
/// term.
fn fixture(ghost: f64, pupil: usize) -> core::result::Result<Fixture, Boxed> {
    let in_coupler = GratingSpec::with_table(
        Aperture::rectangular(1.0, 3.0).decentered(IN_X, 0.0),
        PERIOD_MM,
        0.0,
        vec![(1, 1.0)],
    )?;
    // A graded out-coupler: order −1 goes from ETA_NEAR to ETA_FAR along the
    // footprint, and order −2 — guided, so it stays in the plate — is a fixed
    // GHOST of every hit.
    let base: Arc<dyn OrderEfficiency> = Arc::new(TableEfficiency {
        orders: vec![(-1, 1.0), (-2, ghost)],
    });
    let grade = Arc::new(LinearRamp::new((OUT_FROM, ETA_NEAR), (OUT_TO, ETA_FAR))?);
    let out_coupler = GratingSpec::new(
        Aperture::rectangular((OUT_TO - OUT_FROM) / 2.0, 3.0).decentered((OUT_TO + OUT_FROM) / 2.0, 0.0),
        PERIOD_MM,
        0.0,
        vec![-1, -2],
        Arc::new(GradedEfficiency::scaling(grade, -1, base)),
    )?;
    let mut plate = SlabBuilder::new(n_glass(N_PLATE), air(), THICKNESS)?
        .size(HALF_WIDTH, 3.0)?
        .region(Face::Bottom, in_coupler)
        .region(Face::Top, out_coupler)
        .walls(EdgeWalls::absorbing())
        .build()?;
    let eye = plate.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, DETECTOR_Z))?)
                .with_aperture(
                    Aperture::rectangular((OUT_TO - OUT_FROM) / 2.0, 3.0).decentered((OUT_TO + OUT_FROM) / 2.0, 0.0),
                ),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    let source = SourceGrid::new(Vec3::new(IN_X, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(0.2, 0.2, pupil, pupil)?)?;
    let rays = source.rays()?.into_iter().map(|ray| ray.ray).collect();
    Ok(Fixture {
        extent_x: (OUT_FROM, OUT_TO),
        extent_y: (-3.0, 3.0),
        scene: plate.scene,
        eye,
        rays,
    })
}

/// The limits every scheme of the deep fixture runs under: deep enough for the
/// 70-interaction guided path, with a cutoff a design study would use.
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
) -> core::result::Result<(Vec<f64>, Vec<Stokes>), Boxed> {
    let results = Tracer::new(&fixture.scene, config).trace_polarized(&fixture.rays, state)?;
    let mut eyebox = eyebox(fixture)?.with_stokes();
    for result in &results {
        eyebox.accumulate(&fixture.scene, &result.trace, 0, 0)?;
    }
    let map = eyebox.map(0, 0)?.to_vec();
    let stokes = eyebox
        .stokes_map(0, 0)?
        .ok_or("the accumulator was built with a Stokes map")?
        .to_vec();
    Ok((map, stokes))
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
    /// Sample variance of the map, summed over bins.
    variance: f64,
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
}

/// Traces `config` `batches` times over the fixture's rays, timing each run, and
/// reports the averaged map's error against `reference`.
fn run(fixture: &Fixture, config: &TraceConfig, reference: &[f64], batches: usize) -> core::result::Result<Row, Boxed> {
    let mut maps = Vec::with_capacity(batches);
    let mut seconds = f64::INFINITY;
    let mut hits = 0.0;
    for batch in 0..batches {
        // Each batch is an independent estimate: the same rays, a fresh stream.
        #[allow(clippy::cast_possible_truncation)]
        let seed = config.seed.wrapping_add(batch as u64);
        let seeded = TraceConfig { seed, ..config.clone() };
        let tracer = Tracer::new(&fixture.scene, &seeded);
        let at = Instant::now();
        let results = tracer.trace(&fixture.rays)?;
        seconds = seconds.min(at.elapsed().as_secs_f64());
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
        variance: variance.iter().sum::<f64>(),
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

/// The cascade of `mirrors` 45° partial mirrors carrying an eye 50 mm off its
/// side: the fixture `tests/ledger.rs` traces, with a detector on it.
fn cascade_fixture(mirrors: usize, rays: usize) -> core::result::Result<(Fixture, Vec<Ray>), Boxed> {
    let splitter: Arc<dyn taffeta_core::Coating> = Arc::new(taffeta_core::coating::IdealCoating::splitter(0.25));
    let mut builder = CascadeBuilder::new(n_glass(1.5), air(), 4.0 * mirrors as f64 + 10.0)?
        .size(20.0, 20.0)?
        .coat_faces(Arc::new(taffeta_core::coating::IdealCoating::splitter(0.0)))
        .walls(EdgeWalls::open());
    for k in 0..mirrors {
        builder = builder.mirror(MirrorSpec::new(
            Vec3::new(0.0, 0.0, 2.0 + 4.0 * k as f64),
            2.0,
            8.0,
            (0.0, 45.0, 0.0),
            splitter.clone(),
        )?);
    }
    let mut cascade = builder.build()?;
    let eye = cascade.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::from_tilts_deg(Vec3::new(-50.0, 0.0, 0.0), 0.0, 90.0, 0.0)?)
                .with_aperture(Aperture::rectangular(200.0, 100.0)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    let mut rng = taffeta_waveguide::Rng::new(21);
    let mut batch = Vec::with_capacity(rays);
    for _ in 0..rays {
        let x = (rng.next_f64() * 2.0 - 1.0) * 1.8;
        let y = (rng.next_f64() * 2.0 - 1.0) * 7.0;
        batch.push(Ray::new(Vec3::new(x, y, 0.5), Vec3::z(), LAMBDA_NM, 1.0)?);
    }
    // The eye's local x runs along the ladder (world −z), so its map covers the
    // ladder's whole length and its height.
    Ok((
        Fixture {
            extent_x: (-(4.0 * mirrors as f64 + 10.0), 0.0),
            extent_y: (-10.0, 10.0),
            scene: cascade.scene,
            eye,
            rays: batch.clone(),
        },
        batch,
    ))
}

#[test]
fn the_look_ahead_keeps_a_draw_to_make_and_still_beats_the_plain_one_by_much_more_than_four() -> TestResult {
    // The fixture with its ghost order on: the deterministic trace compounds
    // through every ghost and its deliveries, while the roulette draws for the
    // ghost and follows only the terminal deliveries. The look-ahead settles a
    // fraction of the tree, not the tree.
    let fixture = fixture(GHOST, 3)?;
    let configs = configs(&fixture);
    let exact = map_of(&fixture, &configs[0].1)?;

    const SEEDS: usize = 64;
    let plain = run(&fixture, &configs[1].1, &exact, SEEDS)?;
    let aware = run(&fixture, &configs[2].1, &exact, SEEDS)?;

    // Neither scheme is exact, so both are estimates: their means are the
    // deterministic map within four standard errors of that mean.
    assert!(
        plain.bias <= 4.0,
        "the plain draw is biased: {:.1} standard errors",
        plain.bias
    );
    assert!(
        aware.bias <= 4.0,
        "the eyebox draw is biased: {:.1} standard errors",
        aware.bias
    );

    // The look-ahead does not degenerate into the deterministic trace: the
    // deterministic tree is far bigger than either draw.
    let tree = run(&fixture, &configs[0].1, &exact, 1)?;
    assert!(
        tree.hits > 8.0 * aware.hits,
        "the deep fixture's tree is {} hits per ray against the draw's {}",
        tree.hits,
        aware.hits
    );

    // Rays for equal variance, times what a ray costs: the time for equal error.
    // The variance of an estimate falls as 1/rays, so the rays the plain draw
    // needs to match the eyebox draw's variance is that ratio.
    let rays_for_equal_variance = aware.variance / plain.variance;
    let time_for_equal_error = rays_for_equal_variance * aware.hits / plain.hits;
    println!(
        "deep plate, {SEEDS} batches x {} rays: variance plain {:.3e} eyebox-aware {:.3e} \
         ({rays_for_equal_variance:.4} of the rays), cost per ray {:.2}x, time for equal error \
         {time_for_equal_error:.4} of the plain draw, worst bin error {:.1} % to {:.1} %, \
         worst bias {:.1} to {:.1} standard errors",
        fixture.rays.len(),
        plain.variance,
        aware.variance,
        aware.hits / plain.hits,
        plain.error.worst * 100.0,
        aware.error.worst * 100.0,
        plain.bias,
        aware.bias,
    );
    assert!(
        time_for_equal_error <= 0.25,
        "time for equal error is {time_for_equal_error:.3} of the plain draw, not a quarter"
    );
    Ok(())
}

#[test]
fn where_every_branch_is_terminal_the_importance_draw_is_the_deterministic_map() -> TestResult {
    // The same plate without the ghost: every branch of an out-coupler hit is a
    // terminal delivery or the guided term, so the look-ahead settles all of
    // them and the "importance-sampled" trace is the deterministic one — the
    // degeneracy C1 measured on the shallow plate, now on a deep one. Stated as
    // a test because it is the fixture's honest limit, not a defect.
    let fixture = fixture(0.0, 3)?;
    let configs = configs(&fixture);
    let exact = map_of(&fixture, &configs[0].1)?;
    let aware = map_of(&fixture, &configs[2].1)?;
    // The same map, up to the order the sums were accumulated in: the draw
    // follows two branches per hit where the look-ahead settles them both, and
    // the eyebox adds up the deposits in the order the trace resolved them.
    for (drawn, tree) in aware.iter().zip(&exact) {
        assert!((drawn - tree).abs() < 1e-12, "{drawn} against {tree}");
    }

    // The same trace, bar the one interaction the look-ahead saves: every ray
    // of the batch ends on the absorbing rim, which the look-ahead books from
    // its query instead of tracing the branch that would have died there.
    let tree = Tracer::new(&fixture.scene, &configs[0].1).trace(&fixture.rays)?;
    let drawn = Tracer::new(&fixture.scene, &configs[2].1).trace(&fixture.rays)?;
    let hits = |results: &[taffeta_waveguide::TraceResult]| -> u32 { results.iter().map(|r| r.interactions).sum() };
    #[allow(clippy::cast_possible_truncation)]
    let rays = fixture.rays.len() as u32;
    assert_eq!(
        hits(&drawn) + rays,
        hits(&tree),
        "the look-ahead settled every branch, and booked the rim"
    );
    let plain = map_of(&fixture, &configs[1].1)?;
    assert_ne!(plain, exact, "the plain draw is a sample, and one batch of it is off");
    Ok(())
}

#[test]
fn on_the_cascade_the_look_ahead_follows_every_branch_too() -> TestResult {
    // The 40-mirror cascade of `tests/ledger.rs`, with the eye C1 measured it
    // against: at each mirror the beam either leaves towards the eye or carries
    // on up the ladder, so both children are terminal from the look-ahead's point
    // of view and the eyebox-aware trace is the deterministic one, hit for hit.
    // Its draw is five times cheaper per ray, and needs thousands of rays to
    // reach the map the deterministic trace gets from one.
    let (fixture, _rays) = cascade_fixture(40, 200)?;
    let configs = configs(&fixture);
    let exact = map_of(&fixture, &configs[0].1)?;
    // Pin the old truncate-identical-to-deterministic behaviour explicitly.
    let aware_cfg = configs[2]
        .1
        .clone()
        .with_cutoff_policy(taffeta_waveguide::CutoffPolicy::Truncate);
    let aware = map_of(&fixture, &aware_cfg)?;
    for (drawn, tree) in aware.iter().zip(&exact) {
        assert!((drawn - tree).abs() < 1e-12, "{drawn} against {tree}");
    }
    let tree = Tracer::new(&fixture.scene, &configs[0].1)
        .trace(&fixture.rays)?
        .iter()
        .map(|r| r.interactions)
        .sum::<u32>();
    let drawn = Tracer::new(&fixture.scene, &aware_cfg)
        .trace(&fixture.rays)?
        .iter()
        .map(|r| r.interactions)
        .sum::<u32>();
    let plain = Tracer::new(&fixture.scene, &configs[1].1)
        .trace(&fixture.rays)?
        .iter()
        .map(|r| r.interactions)
        .sum::<u32>();
    println!(
        "cascade: {tree} hits deterministic, {drawn} eyebox-aware, {plain} plain draw, \
         over {} rays",
        fixture.rays.len()
    );
    assert_eq!(drawn, tree);
    assert!(
        plain * 4 < tree,
        "the plain draw is {plain} hits against the tree's {tree}"
    );
    Ok(())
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

#[test]
fn the_polarized_look_ahead_is_unbiased_in_the_stokes_parameters() -> TestResult {
    // The same deep fixture, one coherent state at a time. The look-ahead of the
    // polarized draw follows each terminal order −1 branch exactly — field,
    // power and all — and renormalizes only the child it drew, so the delivered
    // Stokes parameters are the deterministic ones in expectation.
    //
    // The estimates are compared on what the eyebox is judged on: the energy it
    // collected and the Stokes vector of it, each summed over the map. A bin at
    // a time is too noisy an estimator here — one drawn ray puts its whole
    // energy in one bin — while the total over a batch is what converges.
    let fixture = fixture(GHOST, 3)?;
    let configs = configs(&fixture);
    let state = JonesVector::orthogonal_pair()[0];
    let (exact, exact_stokes) = polarized_map_of(&fixture, &configs[0].1, &state)?;
    let exact_totals = stokes_totals(&exact_stokes);
    assert!(
        (exact.iter().sum::<f64>() - exact_totals[0]).abs() < 1e-12,
        "S₀ is the energy map"
    );
    let reference = [
        exact.iter().sum::<f64>(),
        exact_totals[0],
        exact_totals[1],
        exact_totals[2],
        exact_totals[3],
    ];

    const SEEDS: usize = 64;
    let mut plain_maps = Vec::with_capacity(SEEDS);
    let mut aware_maps = Vec::with_capacity(SEEDS);
    let mut plain_totals: Vec<[f64; 5]> = vec![[0.0; 5]; SEEDS];
    let mut aware_totals: Vec<[f64; 5]> = vec![[0.0; 5]; SEEDS];
    for batch in 0..SEEDS {
        #[allow(clippy::cast_possible_truncation)]
        let seed = batch as u64;
        for (config, maps, totals) in [
            (&configs[1].1, &mut plain_maps, &mut plain_totals),
            (&configs[2].1, &mut aware_maps, &mut aware_totals),
        ] {
            let config = TraceConfig { seed, ..config.clone() };
            let (map, stokes) = polarized_map_of(&fixture, &config, &state)?;
            let mut total = [0.0; 5];
            total[0] = map.iter().sum();
            total[1..].copy_from_slice(&stokes_totals(&stokes));
            totals[batch] = total;
            maps.push(map);
        }
    }

    #[allow(clippy::cast_precision_loss)]
    let seeds = SEEDS as f64;
    let names = ["energy", "S₀", "S₁", "S₂", "S₃"];
    let mut worst = 0.0_f64;
    for (label, totals) in [("plain", &plain_totals), ("eyebox-aware", &aware_totals)] {
        for (index, name) in names.iter().enumerate() {
            #[allow(clippy::cast_precision_loss)]
            let values: Vec<Vec<f64>> = totals.iter().map(|total| vec![total[index]]).collect();
            let mean = mean_map(&values)[0];
            let variance = variance_map(&values, &[mean])[0];
            let standard_error = (variance / seeds).sqrt();
            let deviation = (mean - reference[index]).abs();
            assert!(
                deviation <= 4.0 * standard_error + 1e-15,
                "{label} {name} total: {mean} against {}, {deviation} from a standard error of                  {standard_error}",
                reference[index]
            );
            if reference[index].abs() > 1e-9 {
                worst = worst.max(deviation / reference[index].abs());
            }
        }
    }

    // And the same variance win the scalar fixture has: the deliveries are
    // followed instead of sampled, which is what a Stokes map was short of.
    let plain_mean = mean_map(&plain_maps);
    let aware_mean = mean_map(&aware_maps);
    let total = |variance: &[f64]| variance.iter().sum::<f64>();
    let plain_variance = total(&variance_map(&plain_maps, &plain_mean));
    let aware_variance = total(&variance_map(&aware_maps, &aware_mean));
    let ratio = aware_variance / plain_variance;
    println!(
        "polarized deep plate, {SEEDS} seeds x {} rays: variance plain {plain_variance:.3e}          eyebox-aware {aware_variance:.3e}, rays for equal variance {ratio:.4}, worst total          deviation {:.3} of the exact",
        fixture.rays.len(),
        worst
    );
    assert!(ratio <= 0.25, "rays for equal variance is 1/{:.2}", 1.0 / ratio);
    Ok(())
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn error_against_time_on_the_deep_fixture() -> TestResult {
    // The measurement the C1 report could not make. One table per fixture, one
    // row per (scheme, batch count); the deterministic trace is exact from one
    // batch, so it gets one row and the samplers get a curve.
    let fixture = fixture(GHOST, 5)?;
    let schemes = configs(&fixture);
    let hits = top_hits();
    let in_coupler = hits.iter().filter(|x| **x >= OUT_FROM).count();
    println!(
        "# deep plate: {} rays, {in_coupler} out-coupler hits per ray, ghost {:.1} %, \
         cutoff {CUTOFF:.0e}, depth {MAX_DEPTH}",
        fixture.rays.len(),
        GHOST * 100.0
    );
    println!("| scheme | batch | rays | time (ms) | hits/ray | worst bin | rms | nine-point | bias (se) |");
    println!("|---|---|---|---|---|---|---|---|---|");
    let exact = map_of(&fixture, &schemes[0].1)?;
    print_row("deterministic", &fixture, &run(&fixture, &schemes[0].1, &exact, 1)?);
    for (label, config) in &schemes[1..] {
        for batches in [1_usize, 16, 64, 256] {
            print_row(label, &fixture, &run(&fixture, config, &exact, batches)?);
        }
    }
    println!(
        "reference: nine-point {:.6}, delivered {:.4}",
        Uniformity::of(&exact, BINS.0, BINS.1).nine_point,
        exact.iter().sum::<f64>()
    );

    // The cascade C1 measured the look-ahead on, for the comparison: there it
    // settles every branch, so the eyebox-aware row is the deterministic one.
    let (cascade, _rays) = cascade_fixture(40, 200)?;
    let schemes = configs(&cascade);
    let exact = map_of(&cascade, &schemes[0].1)?;
    println!();
    println!("# 40-mirror cascade with an eye, {} rays", cascade.rays.len());
    println!("| scheme | batch | rays | time (ms) | hits/ray | worst bin |");
    println!("|---|---|---|---|---|---|");
    for (label, config) in &schemes {
        let batches = if label == &"deterministic" { 1 } else { 32 };
        let row = run(&cascade, config, &exact, batches)?;
        println!(
            "| {label} | {} | {} | {:.2} | {:.1} | {:.2} % |",
            row.batches,
            row.rays(&cascade),
            row.total() * 1e3,
            row.hits,
            row.error.worst * 100.0,
        );
    }
    Ok(())
}
