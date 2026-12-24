//! Measures `obvhs`'s wide BVH against our own `Bvh` and the linear scan.
//!
//! This is the harness behind `docs/obvhs-broadphase-report.md`, not part of the
//! library: it builds the synthetic slabs of [`scene`], installs each search in
//! turn, and measures
//!
//! - the **build** of each tree, median of [`RUNS`] builds of the same scene;
//! - the **full trace** of the same ray bundle through the same scene under each
//!   search, median of [`RUNS`] traces, in rays per second;
//! - the **tree on its own**, which is one [`BroadPhase::candidates`] call per ray
//!   with no intersection behind it, so it says which half of a hop moved.
//!
//! Four searches are compared: the reference linear scan, our binary tree, the
//! wide tree on `obvhs`'s own recipe (every box in the tree), and the wide tree
//! with the crate's rule for the boxes that span the scene folded in
//! ([`ObvhsBroadPhase::with_span_split`]). The last one is the fair fight — a wide
//! tree asked to index a rim that encloses the whole scene is being set up to
//! lose, which is the very measurement that made `Bvh` keep such surfaces out of
//! its own tree.
//!
//! The searches are interleaved inside each repetition and their order rotates, so
//! a machine that drifts charges the drift to all of them rather than to whichever
//! one happened to be running. A trace is only counted when every search booked a
//! bit-identical ledger for every ray of the bundle — the numbers are worthless if
//! they measure different work.
//!
//! Run it in release, on an otherwise idle machine:
//!
//! ```text
//! cargo run --release -p taffeta-waveguide --features obvhs --example obvhs_bench
//! cargo run --release -p taffeta-waveguide --features obvhs --example obvhs_bench -- 50 1000
//! ```
//!
//! With arguments, only the facet counts named (or `cascade`) are run.

mod scene;

use std::time::Instant;

use taffeta_core::Ray;
use taffeta_waveguide::{
    BroadPhase, Bvh, LinearScan, ObvhsBroadPhase, Scene, TraceConfig, TraceResult, Tracer, WideBvh,
};

/// How many searches are compared.
const COUNT: usize = 6;

/// The searches compared, in the order the tables present them.
const SEARCHES: [&str; COUNT] = ["linear", "bvh", "obvhs", "obvhs-wide", "wide4", "wide8"];

/// Index of the reference scan in [`SEARCHES`].
const LINEAR: usize = 0;

/// Index of our own tree in [`SEARCHES`].
const BVH: usize = 1;

/// Index of the wide tree on `obvhs`'s own recipe in [`SEARCHES`].
const OBVHS: usize = 2;

/// Index of the wide tree with the crate's span split in [`SEARCHES`].
const OBVHS_WIDE: usize = 3;

/// Index of the four-wide tree walked by entry distance.
const WIDE4: usize = 4;

/// Index of the eight-wide tree walked by entry distance.
const WIDE8: usize = 5;

/// The facet counts the experiment scales over.
const FACETS: [usize; 8] = [50, 100, 250, 500, 1000, 2500, 5000, 10000];

/// Mirrors in the reference cascade.
const CASCADE_MIRRORS: usize = 40;

/// Repetitions per measurement; the median is reported.
const RUNS: usize = 7;

/// The one seed everything is generated from.
const SEED: u64 = 0x0B7F_5EED;

/// How long a linear-scan trace may be estimated to take before it is skipped
/// rather than run, in seconds.
const LINEAR_BUDGET_S: f64 = 30.0;

/// Fraction of the bundle used to estimate the linear scan's cost.
const PROBE_DIVISOR: usize = 16;

/// One row of the table: a scene, and what the searches did with it.
struct Row {
    /// Label for the table.
    label: String,
    /// Number of surfaces in the scene.
    surfaces: usize,
    /// Rays in the bundle.
    rays: usize,
    /// Median time of the box pass both trees share, in seconds.
    boxes: f64,
    /// Median build time of our tree, in seconds.
    bvh_build: f64,
    /// Median build time of the wide tree, in seconds.
    obvhs_build: f64,
    /// Median build time of the wide tree with the span split, in seconds.
    split_build: f64,
    /// Median build time of the four-wide tree walked by entry distance, in seconds.
    wide_build: f64,
    /// Median full-trace rate of each search, in rays per second.
    rates: [f64; COUNT],
    /// Mean interactions per ray, from the trace.
    interactions: f64,
    /// Mean candidates per query, for each search.
    candidates: [f64; COUNT],
    /// What one candidate query costs, in nanoseconds, for each search.
    query: [f64; COUNT],
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let wanted: Vec<String> = std::env::args().skip(1).collect();
    let all = wanted.is_empty();

    println!(
        "# obvhs against Bvh and the linear scan\n\n\
         threads: {}, arch: {} {}, runs per cell: {RUNS}, seed: {SEED:#x}\n",
        rayon::current_num_threads(),
        std::env::consts::ARCH,
        std::env::consts::OS,
    );

    if wanted.iter().any(|want| want == "memory") {
        memory_table()?;
        return Ok(());
    }

    let mut rows = Vec::new();
    for facets in FACETS {
        if all || wanted.iter().any(|want| want == &facets.to_string()) {
            rows.push(slab_row(facets)?);
        }
    }
    if all || wanted.iter().any(|want| want == "cascade") {
        rows.push(cascade_row()?);
    }
    report(&rows);
    wide_report(&rows);
    Ok(())
}

/// The bytes each search holds for a scene of `surfaces` surfaces, ours from its
/// public accessors and the wide tree from its own count.
///
/// Our tree has no `bytes` method, so the footprint is summed here from the
/// structures `bvh.rs` builds: a node is 72 bytes (a 48-byte [`Aabb`] and a
/// 24-byte kind), a surface's cached box is 56 (an `Option<Aabb>`), an entry of
/// the leaf order is 8, a surface kept out of the tree is 32, and one with no box
/// at all is 8. The wide tree answers with its own
/// [`ObvhsBroadPhase::bytes`], which counts an 80-byte node, a four-byte primitive
/// index and the same per-surface tables.
fn memory_table() -> Result<(), Box<dyn std::error::Error>> {
    println!(
        "
## Memory
"
    );
    println!(
        "| scene | surfaces | bvh nodes | bvh bytes | bvh B/surface | obvhs nodes | obvhs bytes | obvhs B/surface | obvhs / bvh | wide4 B/surface | wide8 B/surface |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|");
    for facets in FACETS {
        let slab = scene::Slab::new(facets, SEED)?;
        let surfaces = slab.scene.len();
        let ours = Bvh::new(slab.scene.surfaces());
        let plain = ObvhsBroadPhase::new(slab.scene.surfaces());
        let indexed = surfaces - ours.wide_tested().len() - ours.always_tested().len();
        let bvh_bytes = ours.node_count() * 72
            + indexed * 8
            + surfaces * 56
            + ours.wide_tested().len() * 32
            + ours.always_tested().len() * 8;
        println!(
            "| slab {facets} | {surfaces} | {} | {bvh_bytes} | {:.0} | {} | {} | {:.0} | {:.2}× | {:.0} | {:.0} |",
            ours.node_count(),
            ratio_f64(bvh_bytes, surfaces),
            plain.node_count(),
            plain.bytes(),
            ratio_f64(plain.bytes(), surfaces),
            ratio_f64(plain.bytes(), bvh_bytes),
            ratio_f64(WideBvh::<4>::new(slab.scene.surfaces()).bytes(), surfaces),
            ratio_f64(WideBvh::<8>::new(slab.scene.surfaces()).bytes(), surfaces),
        );
    }
    Ok(())
}

/// `total / count` as a floating-point figure.
#[allow(clippy::cast_precision_loss)]
fn ratio_f64(total: usize, count: usize) -> f64 {
    total as f64 / count.max(1) as f64
}

/// Measures one synthetic slab of `facets` facets.
fn slab_row(facets: usize) -> Result<Row, Box<dyn std::error::Error>> {
    let slab = scene::Slab::new(facets, SEED)?;
    let rays = slab.rays(ray_count(slab.scene.len()), SEED)?;
    measure(format!("slab {}", slab.facets), slab.scene, &rays)
}

/// Measures the 40-mirror cascade, the crate's own size.
fn cascade_row() -> Result<Row, Box<dyn std::error::Error>> {
    let built = scene::cascade(CASCADE_MIRRORS)?;
    let rays = scene::cascade_rays(1024, SEED)?;
    measure(format!("cascade {CASCADE_MIRRORS}"), built, &rays)
}

/// The ray count for a scene of `surfaces` surfaces: smaller bundles as the scene
/// grows, so every cell of the table takes a comparable time to measure.
fn ray_count(surfaces: usize) -> usize {
    if surfaces <= 120 {
        2048
    } else if surfaces <= 260 {
        1024
    } else if surfaces <= 520 {
        768
    } else if surfaces <= 1100 {
        512
    } else if surfaces <= 2600 {
        384
    } else if surfaces <= 5100 {
        256
    } else {
        192
    }
}

/// Measures every search on one scene and one bundle.
fn measure(label: String, mut indexed: Scene, rays: &[Ray]) -> Result<Row, Box<dyn std::error::Error>> {
    let surfaces = indexed.len();
    let config = TraceConfig::deterministic();

    // The box pass both trees start from, and then the builds — each the median of
    // `RUNS`, measured before anything else touches the scene (a build is a cold,
    // one-shot cost).
    let boxes = median((0..RUNS).map(|_| seconds(|| box_pass(&indexed))).collect());
    let builds: Vec<f64> = ["bvh", "obvhs", "obvhs-wide", "wide4"]
        .into_iter()
        .map(|search| median((0..RUNS).map(|_| seconds(|| search_of(&indexed, search))).collect()))
        .collect();

    // The traces, interleaved and rotated.
    let mut times: [Vec<f64>; COUNT] = Default::default();
    let mut ledger: Option<Vec<[u64; 6]>> = None;
    let mut interactions = f64::NAN;
    for run in 0..RUNS {
        for offset in 0..SEARCHES.len() {
            let slot = (run + offset) % SEARCHES.len();
            let search = SEARCHES[slot];
            if slot == LINEAR && !linear_is_affordable(&mut indexed, rays, &config)? {
                continue;
            }
            let traced = time_trace(&mut indexed, search, rays, &config)?;
            if slot != LINEAR {
                let booked = trace_ledger(&traced.1);
                match &ledger {
                    Some(expected) => assert_eq!(*expected, booked, "{label}: {search} booked a different ledger"),
                    None => ledger = Some(booked),
                }
                interactions = traced.2;
            }
            times[slot].push(traced.0);
        }
    }

    // The tree on its own, with no intersection behind it.
    let (query, candidates) = query_costs(&indexed, rays);
    let rate = |slot: usize| rate_of(&times[slot], rays.len());
    Ok(Row {
        label,
        surfaces,
        rays: rays.len(),
        boxes,
        bvh_build: builds[0],
        obvhs_build: builds[1],
        split_build: builds[2],
        wide_build: builds[3],
        rates: std::array::from_fn(rate),
        interactions,
        candidates,
        query,
    })
}

/// Rays per second from the median of a set of timings, or NaN when there were
/// none.
fn rate_of(times: &[f64], rays: usize) -> f64 {
    if times.is_empty() {
        return f64::NAN;
    }
    #[allow(clippy::cast_precision_loss)]
    let rays = rays as f64;
    rays / median(times.to_vec())
}

/// The search called `search`, over the scene's surfaces.
fn search_of(indexed: &Scene, search: &str) -> Box<dyn BroadPhase> {
    match search {
        "bvh" => Box::new(Bvh::with_min_surfaces(indexed.surfaces(), 0)),
        "obvhs" => Box::new(ObvhsBroadPhase::with_min_surfaces(indexed.surfaces(), 0)),
        "wide4" => Box::new(WideBvh::<4>::with_min_surfaces(indexed.surfaces(), 0)),
        "wide8" => Box::new(WideBvh::<8>::with_min_surfaces(indexed.surfaces(), 0)),
        _ => Box::new(ObvhsBroadPhase::with_span_split(indexed.surfaces(), 0)),
    }
}

/// Installs the search called `search` on `indexed` and traces the bundle.
///
/// Returns the elapsed seconds, the results and the mean interactions per ray.
fn time_trace(
    indexed: &mut Scene,
    search: &str,
    rays: &[Ray],
    config: &TraceConfig,
) -> Result<(f64, Vec<TraceResult>, f64), Box<dyn std::error::Error>> {
    if search == "linear" {
        indexed.use_linear_scan();
    } else {
        let installed = search_of(indexed, search);
        indexed.set_broad_phase(installed);
    }
    let tracer = Tracer::new(indexed, config);
    let start = Instant::now();
    let results = tracer.trace(rays)?;
    let elapsed = start.elapsed().as_secs_f64();
    #[allow(clippy::cast_precision_loss)]
    let mean =
        results.iter().map(|result| u64::from(result.interactions)).sum::<u64>() as f64 / results.len().max(1) as f64;
    Ok((elapsed, results, mean))
}

/// What one candidate query costs, and how many surfaces it hands over, for each
/// search: the tree and nothing else, with no intersection in the measurement.
fn query_costs(indexed: &Scene, rays: &[Ray]) -> ([f64; COUNT], [f64; COUNT]) {
    let mut nanoseconds = [f64::NAN; COUNT];
    let mut offered = [f64::NAN; COUNT];
    for (slot, search) in SEARCHES.into_iter().enumerate() {
        let broad: Box<dyn BroadPhase> = if search == "linear" {
            Box::new(LinearScan)
        } else {
            search_of(indexed, search)
        };
        let mut out = Vec::new();
        let mut ticks = Vec::with_capacity(RUNS);
        let mut seen = 0;
        for _ in 0..RUNS {
            let start = Instant::now();
            let mut total = 0;
            for ray in rays {
                broad.candidates(indexed.len(), ray, &mut out);
                total += out.len();
            }
            ticks.push(start.elapsed().as_secs_f64());
            seen = total;
        }
        #[allow(clippy::cast_precision_loss)]
        let count = rays.len().max(1) as f64;
        nanoseconds[slot] = median(ticks) * 1e9 / count;
        #[allow(clippy::cast_precision_loss)]
        {
            offered[slot] = seen as f64 / count;
        }
    }
    (nanoseconds, offered)
}

/// Whether a linear-scan trace of the whole bundle is worth running, from a
/// timed probe on a fraction of it.
fn linear_is_affordable(
    indexed: &mut Scene,
    rays: &[Ray],
    config: &TraceConfig,
) -> Result<bool, Box<dyn std::error::Error>> {
    let probe = (rays.len() / PROBE_DIVISOR).max(1);
    let (seconds, _, _) = time_trace(indexed, "linear", &rays[..probe], config)?;
    #[allow(clippy::cast_precision_loss)]
    let estimate = seconds * rays.len() as f64 / probe as f64;
    if estimate > LINEAR_BUDGET_S {
        println!(
            "  (linear scan skipped on {} surfaces: a probe of {probe} rays estimates {estimate:.0} s for {})",
            indexed.len(),
            rays.len()
        );
        return Ok(false);
    }
    Ok(true)
}

/// The energy buckets of every ray, as bit patterns, so two searches can be held
/// against each other exactly.
fn trace_ledger(results: &[TraceResult]) -> Vec<[u64; 6]> {
    results
        .iter()
        .map(|result| {
            [
                result.input.to_bits(),
                result.delivered.to_bits(),
                result.absorbed.to_bits(),
                result.edge.to_bits(),
                result.cutoff.to_bits(),
                result.escaped.to_bits(),
            ]
        })
        .collect()
}

/// The box pass: what [`surface_bounds`](taffeta_waveguide::surface_bounds) costs
/// for the whole scene, which both trees pay before their own work starts.
///
/// `Bvh` and `ObvhsBroadPhase` both build their boxes from `surface_bounds`, which
/// samples each curved surface on a 33 × 33 grid — far more work than either
/// tree's own build, and identical for the two. Timing it separately is what makes
/// the build columns comparable.
fn box_pass(indexed: &Scene) -> f64 {
    let mut weight = 0.0;
    for surface in indexed.surfaces() {
        if let Some(bounds) = taffeta_waveguide::surface_bounds(surface).aabb {
            weight += bounds.min.x + bounds.max.z;
        }
    }
    std::hint::black_box(weight)
}

/// The time `work` takes, in seconds.
fn seconds<T>(work: impl FnOnce() -> T) -> f64 {
    let start = Instant::now();
    let value = work();
    let elapsed = start.elapsed().as_secs_f64();
    drop(value);
    elapsed
}

/// The median of a set of measurements.
fn median(mut values: Vec<f64>) -> f64 {
    if values.is_empty() {
        return f64::NAN;
    }
    values.sort_by(f64::total_cmp);
    values[values.len() / 2]
}

/// Prints the three tables: what the trace costs, what the build costs, and what
/// the tree alone costs.
fn report(rows: &[Row]) {
    println!(
        "
## Throughput
"
    );
    println!(
        "| scene | surfaces | rays | hops/ray | linear rays/s | bvh rays/s | obvhs rays/s | obvhs-wide rays/s | obvhs-wide / bvh | obvhs / bvh | bvh / linear | bvh ns/hop | obvhs ns/hop | obvhs-wide ns/hop |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|");
    for row in rows {
        let rate = row.rates;
        println!(
            "| {} | {} | {} | {:.1} | {} | {:.0} | {:.0} | {:.0} | {} | {} | {} | {} | {} | {} |",
            row.label,
            row.surfaces,
            row.rays,
            row.interactions,
            format_rate(rate[LINEAR]),
            rate[BVH],
            rate[OBVHS],
            rate[OBVHS_WIDE],
            format_ratio(ratio(rate[OBVHS_WIDE], rate[BVH])),
            format_ratio(ratio(rate[OBVHS], rate[BVH])),
            format_ratio(ratio(rate[BVH], rate[LINEAR])),
            format_ns(nanoseconds_per_hop(row, rate[BVH])),
            format_ns(nanoseconds_per_hop(row, rate[OBVHS])),
            format_ns(nanoseconds_per_hop(row, rate[OBVHS_WIDE])),
        );
    }
    println!(
        "
## Build
"
    );
    println!(
        "| scene | surfaces | boxes | bvh total | bvh tree | obvhs total | obvhs tree | obvhs-wide total | obvhs-wide tree | obvhs-wide / bvh tree |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|");
    for row in rows {
        let bvh_tree = (row.bvh_build - row.boxes).max(0.0);
        let obvhs_tree = (row.obvhs_build - row.boxes).max(0.0);
        let split_tree = (row.split_build - row.boxes).max(0.0);
        println!(
            "| {} | {} | {:.0} µs | {:.0} µs | {:.0} µs | {:.0} µs | {:.0} µs | {:.0} µs | {:.0} µs | {} |",
            row.label,
            row.surfaces,
            row.boxes * 1e6,
            row.bvh_build * 1e6,
            bvh_tree * 1e6,
            row.obvhs_build * 1e6,
            obvhs_tree * 1e6,
            row.split_build * 1e6,
            split_tree * 1e6,
            format_ratio(ratio(split_tree, bvh_tree)),
        );
    }
    println!(
        "
## The tree on its own
"
    );
    println!(
        "| scene | surfaces | linear candidates | bvh candidates | obvhs candidates | obvhs-wide candidates | linear query | bvh query | obvhs query | obvhs-wide query | obvhs-wide / bvh |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|");
    for row in rows {
        let candidates = row.candidates;
        let query = row.query;
        println!(
            "| {} | {} | {:.0} | {:.1} | {:.1} | {:.1} | {:.0} ns | {:.0} ns | {:.0} ns | {:.0} ns | {} |",
            row.label,
            row.surfaces,
            candidates[LINEAR],
            candidates[BVH],
            candidates[OBVHS],
            candidates[OBVHS_WIDE],
            query[LINEAR],
            query[BVH],
            query[OBVHS],
            query[OBVHS_WIDE],
            format_ratio(ratio(query[OBVHS_WIDE], query[BVH])),
        );
    }
    println!(
        "
(`boxes` is the shared `surface_bounds` pass and `* tree` the build minus it; `query` is one
`candidates` call over the launch bundle, with no intersection behind it; a value of — was not
measured. `obvhs` indexes every box, `obvhs-wide` keeps the boxes that span the scene out of the
tree, as `Bvh` does.)"
    );
}

/// Prints the trees walked by entry distance against `Bvh` and the best `obvhs`.
fn wide_report(rows: &[Row]) {
    println!("\n## Wide nodes walked by entry distance\n");
    println!(
        "| scene | surfaces | bvh rays/s | wide4 rays/s | wide8 rays/s | wide4 / bvh | wide8 / bvh | obvhs / bvh | bvh query | wide4 query | wide8 query | bvh tree build | wide4 tree build |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|---|");
    for row in rows {
        let (rate, query) = (row.rates, row.query);
        println!(
            "| {} | {} | {:.0} | {:.0} | {:.0} | {} | {} | {} | {:.0} ns | {:.0} ns | {:.0} ns | {:.0} µs | {:.0} µs |",
            row.label,
            row.surfaces,
            rate[BVH],
            rate[WIDE4],
            rate[WIDE8],
            format_ratio(ratio(rate[WIDE4], rate[BVH])),
            format_ratio(ratio(rate[WIDE8], rate[BVH])),
            format_ratio(ratio(rate[OBVHS], rate[BVH])),
            query[BVH],
            query[WIDE4],
            query[WIDE8],
            (row.bvh_build - row.boxes).max(0.0) * 1e6,
            (row.wide_build - row.boxes).max(0.0) * 1e6,
        );
    }
}

/// `a / b`, or NaN when either was not measured.
fn ratio(a: f64, b: f64) -> f64 {
    if a.is_finite() && b.is_finite() && b > 0.0 {
        a / b
    } else {
        f64::NAN
    }
}

/// A rate as a rounded integer, or a dash when it was not measured.
fn format_rate(rate: f64) -> String {
    if rate.is_finite() {
        format!("{rate:.0}")
    } else {
        "—".to_string()
    }
}

/// A derived ratio, or a dash when it was not measured.
fn format_ratio(value: f64) -> String {
    if value.is_finite() {
        format!("{value:.2}×")
    } else {
        "—".to_string()
    }
}

/// A nanosecond figure, or a dash when it was not measured.
fn format_ns(value: f64) -> String {
    if value.is_finite() {
        format!("{value:.0}")
    } else {
        "—".to_string()
    }
}

/// How long one interaction cost at `rate`, in nanoseconds: the trace rate and the
/// mean number of hops are both in hand.
fn nanoseconds_per_hop(row: &Row, rate: f64) -> f64 {
    if !(rate.is_finite() && row.interactions > 0.0) {
        return f64::NAN;
    }
    1e9 / (rate * row.interactions)
}
