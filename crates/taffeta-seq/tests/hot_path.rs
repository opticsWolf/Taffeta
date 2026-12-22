// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! A stage-by-stage profile of the sequential trace of one Cooke wavefront
//! (Phase E, E1).
//!
//! The whole-analysis line in `seidel_zernike.rs` says *that* a 721-ray
//! wavefront costs what it costs; this file says *where*. There are three
//! `#[ignore]`d tests, because there are three questions:
//!
//! 1. `the_stages_of_the_cooke_trace` — each piece on its own, on the same 721
//!    rays of the same prescription through the same surfaces:
//!    ```text
//!    localize     frame.to_local_ray: the world → local rotation and translation
//!    geometry     Geometry::intersect on the local rays
//!    globalize    frame.to_global_hit
//!    fresnel      one bare-interface amplitudes_and_power
//!    physics      the surface's own Interaction::interact on a hand-built Context
//!    branch       one Vec<Branch>, as an interaction pushes into
//!    angle        the acos of the incident angle `SurfaceRecord` carries
//!    intersect    Surface::intersect: localize + geometry + globalize
//!    interact     Surface::interact: physics plus the rays it emits
//!    record       what trace_with builds from a hit
//!    rebuild      the outgoing Ray: the frame turn and the renormalisation
//!    tx           trace::trace_with, the row this file exists to shrink
//!    aim          launcher.aim, which the OPD pays per sample too
//!    ```
//! 2. `the_stages_of_the_cooke_trace_in_situ` — the same wavefront traced by
//!    copies of the loop with one piece removed at a time, so each row carries
//!    the serial dependency the isolated rows above flatter away.
//! 3. `the_cost_of_a_second_thread` — what spawning threads costs on this
//!    machine, which is the first number any parallel answer to the 1 ms target
//!    has to pay.
//!
//! Run in release:
//! `cargo test --release -p taffeta-seq --test hot_path -- --ignored --nocapture --test-threads=1`

mod common;

use std::hint::black_box;
use std::time::Instant;

use taffeta_core::BranchKind;
use taffeta_core::fresnel::{self, Index};
use taffeta_core::interaction::{Branch, Context};
use taffeta_core::material::MaterialLibrary;
use taffeta_core::types::Ray;
use taffeta_seq::aiming::Launcher;
use taffeta_seq::analysis::PupilPattern;
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::Field;
use taffeta_seq::system::{ResolvedSystem, SequentialSystem};
use taffeta_seq::trace::{self, Indices};

/// The tutorial's final prescription, `(radius_mm, thickness_mm, glass)`.
const TUTORIAL: [(f64, f64, &str); 6] = [
    (19.2459, 4.0, "n-sk16"),
    (-991.597, 2.48561, ""),
    (-35.6705, 4.0, "f2"),
    (23.7161, 1.0, ""),
    (995.722, 4.0, "n-sk16"),
    (-22.5734, 39.0944, ""),
];

const IMAGE_MM: f64 = 39.0944;
const PRIMARY_NM: f64 = 587.6;
const STOP: usize = 3;
const PUPIL_RADIUS_MM: f64 = 5.0;
const STOP_SEMI_MM: f64 = 3.968_7;
const FULL_FIELD_DEG: f64 = 20.0;

/// The same prescription `seidel_zernike.rs` benches, so the rows here are the
/// ones the analysis lines pay for.
fn tutorial(catalogue: &MaterialLibrary, stop_semi_mm: Option<f64>) -> SequentialSystem {
    let mut builder = SystemBuilder::new();
    for (index, (radius, thickness, glass)) in TUTORIAL.into_iter().enumerate() {
        let mut row = Row::new(radius, thickness);
        if !glass.is_empty() {
            row = row.glass(glass);
        }
        if index != STOP {
            row = row.solve_semi_diameter();
        }
        builder = builder.row(row);
    }
    let mut system = builder
        .with_stop(STOP)
        .build(catalogue)
        .expect("the tutorial's prescription builds")
        .with_image_plane(IMAGE_MM, Some(40.0))
        .expect("the image plane is added");
    for surface in &mut system.surfaces {
        surface.surface.aperture = None;
    }
    if let Some(semi) = stop_semi_mm {
        system.surfaces[STOP].surface.aperture = Some(taffeta_core::Aperture::circular(semi));
    }
    system
}

/// One surface hit of one corpus ray.
struct HitAt {
    local_ray: Ray,
    hit: taffeta_core::SurfaceHit,
    n1: Index,
    n2: Index,
}

/// One corpus ray.
struct Sample {
    ray: Ray,
    hits: Vec<HitAt>,
}

/// Everything the stages below need, built once.
struct Corpus {
    system: ResolvedSystem,
    rays: Vec<Ray>,
    samples: Vec<Sample>,
}

fn corpus() -> Corpus {
    let catalogue = common::dispersive_catalogue();
    let system = tutorial(&catalogue, Some(1.2 * STOP_SEMI_MM))
        .resolve()
        .expect("the bounded prescription resolves");
    let launcher = Launcher::new(&system, PRIMARY_NM)
        .expect("the launcher builds")
        .with_pupil_radius(PUPIL_RADIUS_MM);
    let field = Field::angle_y(FULL_FIELD_DEG);
    let pattern = PupilPattern::hexapolar(15);
    let rays: Vec<Ray> = pattern
        .points()
        .iter()
        .map(|p| launcher.aim(field, *p).expect("the ray aims").ray)
        .collect();
    let indices = Indices::new(&system, PRIMARY_NM);
    let mut samples = Vec::with_capacity(rays.len());
    for ray in &rays {
        let mut current = *ray;
        let mut n1 = indices.object();
        let mut hits = Vec::with_capacity(system.len());
        for (index, s) in system.surfaces().iter().enumerate() {
            let n2 = indices.after(index).expect("the indices cover the stack");
            if let Some(hit) = s.surface.intersect(&current, 0.0).expect("the ray intersects") {
                let mut out = Vec::with_capacity(2);
                s.surface.interact(&hit, n1, n2, &mut out).expect("the hit interacts");
                if let Some(primary) = out.first() {
                    current = primary.ray;
                }
                hits.push(HitAt {
                    local_ray: hit.local_ray,
                    hit,
                    n1,
                    n2,
                });
                n1 = n2;
            }
        }
        samples.push(Sample { ray: *ray, hits });
    }
    Corpus { system, rays, samples }
}

/// Microseconds per analysed ray, over `rounds` runs of the whole corpus.
fn per_ray(rays: usize, rounds: u32, mut run: impl FnMut()) -> f64 {
    let start = Instant::now();
    for _ in 0..rounds {
        run();
    }
    start.elapsed().as_secs_f64() * 1e6 / (f64::from(rounds) * rays as f64)
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn the_stages_of_the_cooke_trace() {
    let Corpus {
        system,
        rays: launched,
        samples,
    } = corpus();
    let indices = Indices::new(&system, PRIMARY_NM);
    let rays = launched.len();
    let rounds = 40_u32;
    // Warm up: the first pass pays the allocator and the branch predictors.
    let _ = trace::trace_with(&system, &launched[0], &indices);
    let surfaces: Vec<_> = system.surfaces().to_vec();
    println!(
        "cooke hot path: {rays} rays, {} surfaces, {rounds} rounds",
        system.len()
    );

    let tx = per_ray(rays, rounds, || {
        for ray in &launched {
            let result = trace::trace_with(black_box(&system), black_box(ray), &indices).expect("the trace runs");
            black_box(result.opl_mm);
        }
    });
    println!("  tx         {tx:7.3} us/ray");

    let intersect = per_ray(rays, rounds, || {
        for sample in &samples {
            for s in &surfaces {
                let hit = s.surface.intersect(black_box(&sample.ray), 0.0).expect("no error");
                black_box(hit.map(|h| h.global));
            }
        }
    });
    println!("  intersect  {intersect:7.3} us/ray");

    let localize = per_ray(rays, rounds, || {
        for sample in &samples {
            for s in &surfaces {
                let local = s.surface.frame.to_local_ray(black_box(&sample.ray)).expect("a ray");
                black_box(local.origin);
            }
        }
    });
    println!("  localize   {localize:7.3} us/ray");

    // Geometry::intersect on rays already in the local frame: the quadratic
    // solve and the normal, with no frame in the way.
    let geometry = per_ray(rays, rounds, || {
        for sample in &samples {
            for (s, at) in surfaces.iter().zip(&sample.hits) {
                let hit = s.surface.geometry.intersect(black_box(&at.local_ray), 0.0, None);
                black_box(hit);
            }
        }
    });
    println!("  geometry   {geometry:7.3} us/ray");

    let globalize = per_ray(rays, rounds, || {
        for sample in &samples {
            for (s, at) in surfaces.iter().zip(&sample.hits) {
                black_box(s.surface.frame.to_global_hit(&at.hit.local));
            }
        }
    });
    println!("  globalize  {globalize:7.3} us/ray");

    let interact = per_ray(rays, rounds, || {
        let mut out: Vec<taffeta_core::Outgoing> = Vec::with_capacity(2);
        for sample in &samples {
            for (s, at) in surfaces.iter().zip(&sample.hits) {
                out.clear();
                s.surface
                    .interact(black_box(&at.hit), at.n1, at.n2, &mut out)
                    .expect("no error");
                black_box(out.len());
            }
        }
    });
    println!("  interact   {interact:7.3} us/ray");

    // One bare-interface Fresnel answer per surface.
    let split = per_ray(rays, rounds, || {
        for sample in &samples {
            for at in &sample.hits {
                let cos_i = (-at.local_ray.direction.dot(&at.hit.local.normal)).clamp(0.0, 1.0);
                black_box(fresnel::amplitudes_and_power(at.n1, at.n2, cos_i));
            }
        }
    });
    println!("  fresnel    {split:7.3} us/ray");

    // The surface's own interaction, on a hand-built context.
    let physics = per_ray(rays, rounds, || {
        let mut pool: Vec<Branch> = Vec::with_capacity(2);
        for sample in &samples {
            for (s, at) in surfaces.iter().zip(&sample.hits) {
                let ctx = Context {
                    direction: at.local_ray.direction,
                    hit: &at.hit.local,
                    n1: at.n1,
                    n2: at.n2,
                    wavelength_nm: at.local_ray.wavelength_nm,
                    coating: None,
                    answer: taffeta_core::interaction::Answer::Powers,
                };
                pool.clear();
                s.surface.interaction.interact(&ctx, &mut pool);
                black_box(pool.len());
            }
        }
    });
    println!("  physics    {physics:7.3} us/ray");

    // A fresh Vec<Branch> per surface, as Surface::interact makes one.
    let branch = per_ray(rays, rounds, || {
        for sample in &samples {
            for at in &sample.hits {
                let mut pool: Vec<Branch> = Vec::with_capacity(2);
                pool.push(Branch::new(at.local_ray.direction, at.n1.re, BranchKind::Refracted));
                black_box(pool.len());
            }
        }
    });
    println!("  branch     {branch:7.3} us/ray");

    let angle = per_ray(rays, rounds, || {
        for sample in &samples {
            for at in &sample.hits {
                let cos_i = (-at.local_ray.direction.dot(&at.hit.global.normal)).clamp(-1.0, 1.0);
                black_box(cos_i.acos().to_degrees());
            }
        }
    });
    println!("  angle      {angle:7.3} us/ray");

    let record = per_ray(rays, rounds, || {
        let mut records: Vec<trace::SurfaceRecord> = Vec::with_capacity(system.len());
        for sample in &samples {
            records.clear();
            for at in &sample.hits {
                let cos_i = (-at.local_ray.direction.dot(&at.hit.global.normal)).clamp(-1.0, 1.0);
                records.push(trace::SurfaceRecord {
                    index: 0,
                    point: at.hit.global.point,
                    local: at.hit.local.point,
                    normal: at.hit.global.normal,
                    incoming: at.local_ray.direction,
                    direction: at.local_ray.direction,
                    kind: None,
                    segment_mm: at.hit.global.t,
                    opl_mm: at.n1.re * at.hit.global.t,
                    cumulative_opl_mm: 0.0,
                    n_before: at.n1.re,
                    n_after: at.n2.re,
                    vignetted: at.hit.vignetted,
                    incident_angle_deg: cos_i.acos().to_degrees(),
                });
            }
            black_box(records.len());
        }
    });
    println!("  record     {record:7.3} us/ray");

    // A ray built from a globalised direction, as every outgoing branch makes
    // one: the checks and the renormalisation.
    let rebuild = per_ray(rays, rounds, || {
        for sample in &samples {
            for (s, at) in surfaces.iter().zip(&sample.hits) {
                let dir = s.surface.frame.to_global_direction(at.local_ray.direction);
                let ray = Ray::new(at.hit.global.point, dir, PRIMARY_NM, 1.0).expect("a ray");
                black_box(ray.origin);
            }
        }
    });
    println!("  rebuild    {rebuild:7.3} us/ray");

    let launcher = Launcher::new(&system, PRIMARY_NM)
        .expect("the launcher builds")
        .with_pupil_radius(PUPIL_RADIUS_MM);
    let field = Field::angle_y(FULL_FIELD_DEG);
    let pattern = PupilPattern::hexapolar(15);
    let points = pattern.points();
    let aim = per_ray(rays, rounds, || {
        for pupil in &points {
            let outcome = launcher.aim(black_box(field), black_box(*pupil)).expect("the ray aims");
            black_box(outcome.ray);
        }
    });
    println!("  aim        {aim:7.3} us/ray");
}

/// The same wavefront, traced by copies of the sequential loop with one piece
/// removed at a time.
///
/// The stage rows above time each piece **in isolation**, which flatters it: a
/// stage called on precomputed inputs has no serial dependency on the surface
/// before it. Here every variant keeps the real dependency chain — intersect the
/// placed surface, relay the ray from the hit — and drops one stage, so the
/// difference between two rows is what that stage costs *in the trace*.
#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn the_stages_of_the_cooke_trace_in_situ() {
    let Corpus {
        system, rays: launched, ..
    } = corpus();
    let indices = Indices::new(&system, PRIMARY_NM);
    let rays = launched.len();
    let rounds = 40_u32;
    println!(
        "cooke hot path, in situ: {rays} rays, {} surfaces, {rounds} rounds",
        system.len()
    );

    // Sanity: the copy is the library's own trace.
    let copy = per_ray(rays, rounds, || {
        for ray in &launched {
            let mut current = *ray;
            let mut n1 = indices.object();
            let mut opl = 0.0;
            for (index, s) in system.surfaces().iter().enumerate() {
                let n2 = indices.after(index).expect("the indices cover the stack");
                let mut out: Vec<taffeta_core::Outgoing> = Vec::with_capacity(2);
                let Some(hit) = s.surface.trace(&current, 0.0, n1, n2, &mut out).expect("no error") else {
                    break;
                };
                opl += n1.re * hit.global.t;
                if let Some(primary) = out.first() {
                    current = primary.ray;
                    if primary.kind.crosses() {
                        n1 = n2;
                    }
                }
            }
            black_box(opl);
        }
    });
    println!("  copy       {copy:7.3} us/ray");

    // Intersect and relay only: the interaction is gone, so the direction does
    // not refract. Everything else — the serial chain, the frame work, the
    // geometry — is the same.
    let intersect_only = per_ray(rays, rounds, || {
        for ray in &launched {
            let mut current = *ray;
            let mut span = 0.0;
            for s in system.surfaces() {
                let Some(hit) = s.surface.intersect(&current, 0.0).expect("no error") else {
                    break;
                };
                span += hit.global.t;
                current = taffeta_core::Ray::new(hit.global.point, current.direction, PRIMARY_NM, 1.0).expect("a ray");
            }
            black_box(span);
        }
    });
    println!("  chain hit  {intersect_only:7.3} us/ray");

    // The same without rebuilding the relay ray: the frame work of intersect is
    // all that is left.
    let intersect_bare = per_ray(rays, rounds, || {
        for ray in &launched {
            let mut current = *ray;
            let mut span = 0.0;
            for s in system.surfaces() {
                let Some(hit) = s.surface.intersect(&current, 0.0).expect("no error") else {
                    break;
                };
                span += hit.global.t;
                current.origin = hit.global.point;
            }
            black_box(span);
        }
    });
    println!("  chain bare {intersect_bare:7.3} us/ray");

    // The same, with every field of the hit live: this is `Surface::intersect`
    // as the trace uses it, where the local hit and the local ray feed the
    // interaction. The difference from `chain bare` is the cost of building and
    // carrying a `SurfaceHit`.
    let intersect_full = per_ray(rays, rounds, || {
        for ray in &launched {
            let mut current = *ray;
            let mut span = 0.0;
            for s in system.surfaces() {
                let Some(hit) = s.surface.intersect(&current, 0.0).expect("no error") else {
                    break;
                };
                span += hit.global.t;
                black_box((hit.local, hit.local_ray, hit.vignetted));
                current.origin = hit.global.point;
            }
            black_box(span);
        }
    });
    println!("  chain full {intersect_full:7.3} us/ray");

    // The interaction alone, chained: each surface's interaction on the hit it
    // produced, with the frame work of `Surface::interact` still paid.
    let interact_only = per_ray(rays, rounds, || {
        let mut out: Vec<taffeta_core::Outgoing> = Vec::with_capacity(2);
        for ray in &launched {
            let mut current = *ray;
            let mut weight = 1.0;
            for (index, s) in system.surfaces().iter().enumerate() {
                let n2 = indices.after(index).expect("the indices cover the stack");
                let Some(hit) = s.surface.intersect(&current, 0.0).expect("no error") else {
                    break;
                };
                out.clear();
                s.surface.interact(&hit, n2, n2, &mut out).expect("no error");
                if let Some(primary) = out.first() {
                    current = primary.ray;
                    weight *= primary.ray.energy;
                }
            }
            black_box(weight);
        }
    });
    println!("  chain act  {interact_only:7.3} us/ray");

    // The same chain with `Surface::interact` opened up: a reused branch buffer
    // instead of a fresh one per surface, and the same outgoing ray built by
    // hand. The difference is what the buffer and the wrapper cost in the chain.
    let physics_only = per_ray(rays, rounds, || {
        let mut pool: Vec<Branch> = Vec::with_capacity(2);
        for ray in &launched {
            let mut current = *ray;
            let mut weight = 1.0;
            for (index, s) in system.surfaces().iter().enumerate() {
                let n2 = indices.after(index).expect("the indices cover the stack");
                let Some(hit) = s.surface.intersect(&current, 0.0).expect("no error") else {
                    break;
                };
                let ctx = Context {
                    direction: hit.local_ray.direction,
                    hit: &hit.local,
                    n1: n2,
                    n2,
                    wavelength_nm: PRIMARY_NM,
                    coating: None,
                    answer: taffeta_core::interaction::Answer::Powers,
                };
                pool.clear();
                s.surface.interaction.interact(&ctx, &mut pool);
                if let Some(primary) = pool.first() {
                    let dir = s.surface.frame.to_global_direction(primary.direction);
                    let energy = current.energy * primary.weight;
                    weight *= energy;
                    current = taffeta_core::Ray::new(hit.global.point, dir, PRIMARY_NM, energy).expect("a ray");
                }
            }
            black_box(weight);
        }
    });
    println!("  chain phys {physics_only:7.3} us/ray");
}

/// What a second thread would cost before it did any work.
///
/// The 721 samples of a wavefront are independent, so the tempting answer to the
/// 1 ms target is to trace them in parallel. A process-wide pool amortises thread
/// creation; a library that spawns its own threads pays for them every call. This
/// measures the second, so the report can say which one a 1 ms analysis needs
/// rather than guess.
#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn the_cost_of_a_second_thread() {
    let runs = 50_u32;
    for threads in [2_usize, 4, 8, 16] {
        let mut total = 0.0_f64;
        for _ in 0..runs {
            let start = Instant::now();
            std::thread::scope(|scope| {
                for _ in 0..threads {
                    scope.spawn(|| black_box(0_u64));
                }
            });
            total += start.elapsed().as_secs_f64() * 1e6;
        }
        let per_call = total / f64::from(runs);
        println!(
            "  threads    {threads:2} spawn+join {per_call:8.1} us total = {:.1} us/thread",
            per_call / threads as f64
        );
    }
}
