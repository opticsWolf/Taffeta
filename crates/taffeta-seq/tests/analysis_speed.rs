// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! A stage-by-stage profile of the sequential **analyses** (Phase F, F2).
//!
//! `seidel_zernike.rs` and `psf_mtf_optiland.rs` say *that* a Seidel + OPD +
//! Zernike analysis of the Cooke triplet costs what it costs, and a diffraction
//! MTF of it costs what it costs; this file says *where*, and it is where the
//! parallel threshold is set. Every row is the **best** of its passes, not the
//! mean: a mean taken while another worker compiles measures the load.
//!
//! Four `#[ignore]`d tests:
//!
//! 1. `the_stages_of_a_cooke_opd` — the pieces of one 721-ray wavefront, on its
//!    own rays, in microseconds per ray:
//!    ```text
//!    aim            launcher.aim: the geometry derived per sample
//!    trace_with     trace::trace_with, the public one-ray call
//!    trace_all      TraceBuffers::trace_all: the same records, no allocation
//!    trace_image    TraceBuffers::trace_to_image: the image record alone
//!    trace_before   the loop of commit 86e7533, copied in: the A/B for the two
//!    sample         aim (hoisted per field) + trace_image: one OPD sample
//!    sample_before  aim + the old loop + the old record lookup: the A/B
//!    opd serial     the whole 721-ray Wavefront on one thread
//!    opd 8          the same across eight threads
//!    ```
//! 2. `the_parallel_threshold_of_an_opd_bundle` — the crossover: the same
//!    wavefront at every pattern size the sampling offers, one thread against
//!    eight, so `PARALLEL_RAYS` is a measured number and not a guess.
//! 3. `the_stages_of_a_cooke_zernike_fit` — the 37-term fit on a grid the cache
//!    has never seen against the same fit repeated on one grid, which is what a
//!    wavefront per field does.
//! 4. `the_stages_of_a_cooke_diffraction_mtf` — the 64 × 64 pupil trace, the
//!    transform and the autocorrelation, one thread against eight, in the shape
//!    the `psf_mtf_optiland.rs` bench reports.
//!
//! Run in release:
//! `cargo test --release -p taffeta-seq --test analysis_speed -- --ignored --nocapture --test-threads=1`

mod common;

use std::hint::black_box;
use std::time::Instant;

use taffeta_core::material::MaterialLibrary;
use taffeta_seq::aiming::Launcher;
use taffeta_seq::analysis::{DiffractionPsf, Mtf, PupilFunction, PupilPattern, Wavefront, ZernikeFit, ZernikeOrdering};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::Field;
use taffeta_seq::system::{ResolvedSystem, SequentialSystem};
use taffeta_seq::trace::{self, Indices, TraceBuffers};

/// The tutorial's final prescription, `(radius_mm, thickness_mm, glass)` —
/// `hot_path.rs`'s corpus, so the rows here are the rows those analyses pay for.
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
const FULL_FIELD_DEG: f64 = 20.0;

/// The prescription the analyses are benched on: the tutorial's six rows, the
/// stop at row 3, no clear apertures (so every pupil sample transmits) and a
/// `40` mm image plane, exactly as `seidel_zernike.rs` builds it.
fn tutorial(catalogue: &MaterialLibrary) -> SequentialSystem {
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
    system
}

fn system(catalogue: &MaterialLibrary) -> ResolvedSystem {
    tutorial(catalogue).resolve().expect("the prescription resolves")
}

fn launcher(system: &ResolvedSystem) -> Launcher<'_> {
    Launcher::new(system, PRIMARY_NM)
        .expect("the launcher builds")
        .with_pupil_radius(PUPIL_RADIUS_MM)
}

/// Milliseconds per call: the **best** of `runs` timed passes, which is the one
/// no other process on the machine interrupted.
fn per_call(runs: u32, mut body: impl FnMut(u32)) -> f64 {
    let mut best = f64::INFINITY;
    for run in 0..runs {
        let start = Instant::now();
        body(run);
        best = best.min(start.elapsed().as_secs_f64() * 1e3);
    }
    best
}

/// Microseconds per ray, over `runs` whole passes of `rays` rays.
fn per_ray(runs: u32, rays: usize, mut body: impl FnMut()) -> f64 {
    per_call(runs, |_| body()) * 1e3 / rays as f64
}

/// A thread pool of `threads` workers, so the serial and parallel paths are
/// compared on one machine in one process.
fn pool(threads: usize) -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("the bench pool builds")
}

#[test]
fn a_parallel_wavefront_is_the_serial_one_bit_for_bit() {
    // The parallel path may not move a single sample. Every sample is one
    // independent ray traced by the same code, the collection is in pattern
    // order, and the RMS is a serial sum over that order — so the 127-ray
    // hexapolar pupil (over the 64-ray threshold) has to come back bit-identical
    // from one thread and from eight.
    let catalogue = common::dispersive_catalogue();
    let system = system(&catalogue);
    let launcher = launcher(&system);
    let field = Field::angle_y(FULL_FIELD_DEG);
    let pattern = PupilPattern::hexapolar(6);
    assert!(pattern.count() >= 64, "the pattern has to reach the parallel threshold");

    let serial = pool(1);
    let eight = pool(8);
    let one = serial
        .install(|| Wavefront::compute_with(&launcher, field, pattern))
        .expect("the serial wavefront computes");
    let many = eight
        .install(|| Wavefront::compute_with(&launcher, field, pattern))
        .expect("the parallel wavefront computes");
    assert_eq!(one.samples.len(), many.samples.len());
    assert_eq!(one.used(), pattern.count(), "every sample transmits");
    for (index, (a, b)) in one.samples.iter().zip(&many.samples).enumerate() {
        assert_eq!(a.pupil, b.pupil, "sample {index} is the same pupil point");
        assert_eq!(
            a.opd_waves.map(f64::to_bits),
            b.opd_waves.map(f64::to_bits),
            "sample {index} moved: {:?} against {:?}",
            a.opd_waves,
            b.opd_waves
        );
        assert_eq!(a.opl_mm.to_bits(), b.opl_mm.to_bits(), "sample {index}'s optical path");
        assert_eq!(
            a.image_point.map(|p| (p.x.to_bits(), p.y.to_bits())),
            b.image_point.map(|p| (p.x.to_bits(), p.y.to_bits())),
            "sample {index}'s image point"
        );
    }
    assert_eq!(one.rms_waves.map(f64::to_bits), many.rms_waves.map(f64::to_bits));
    assert_eq!(
        one.peak_to_valley_waves.map(f64::to_bits),
        many.peak_to_valley_waves.map(f64::to_bits)
    );
    assert_eq!(one.reference_radius_mm.to_bits(), many.reference_radius_mm.to_bits());
}

#[test]
fn the_lean_trace_keeps_the_same_image_record() {
    // `trace_to_image` builds one record where `trace_all` builds seven, so the
    // two have to agree about the one it keeps — and about the summary, which is
    // the whole path's optical length and the number of surfaces reached.
    let catalogue = common::dispersive_catalogue();
    let system = system(&catalogue);
    let launcher = launcher(&system);
    let field = Field::angle_y(FULL_FIELD_DEG);
    let pattern = PupilPattern::hexapolar(15);
    let indices = Indices::new(&system, PRIMARY_NM);
    let image = system.image_index().expect("an image surface");
    let mut full = TraceBuffers::with_capacity(system.len());
    let mut lean = TraceBuffers::with_capacity(system.len());
    for pupil in pattern.points() {
        let ray = launcher.launch(field, pupil).expect("the ray aims");
        let all = full.trace_all(&system, &ray, &indices).expect("the ray traces");
        let kept = lean.trace_to_image(&system, &ray, &indices).expect("the ray traces");
        assert_eq!(all.reached, kept.reached, "pupil {pupil:?}");
        assert_eq!(all.opl_mm.to_bits(), kept.opl_mm.to_bits(), "pupil {pupil:?}");
        assert_eq!(all.path_mm.to_bits(), kept.path_mm.to_bits(), "pupil {pupil:?}");
        assert_eq!(all.blocked, kept.blocked, "pupil {pupil:?}");
        assert_eq!(lean.records().len(), 1, "the lean trace keeps one record");
        let a = full
            .records()
            .iter()
            .find(|record| record.index == image)
            .expect("the full trace keeps the image record");
        let b = lean.records().first().expect("the lean trace keeps the image record");
        assert_eq!(b.index, image);
        assert_eq!((a.point - b.point).norm(), 0.0, "pupil {pupil:?}");
        assert_eq!((a.direction - b.direction).norm(), 0.0, "pupil {pupil:?}");
        assert_eq!(a.incident_angle_deg.to_bits(), b.incident_angle_deg.to_bits());
        assert_eq!(a.cumulative_opl_mm.to_bits(), b.cumulative_opl_mm.to_bits());
        assert_eq!(a.n_after.to_bits(), b.n_after.to_bits());
    }
}

#[test]
#[ignore = "cost measurement, run in release with --ignored --nocapture"]
fn the_stages_of_a_cooke_opd() {
    // Where a 721-ray wavefront's money goes: aiming, the trace's records, and
    // what the analysis reads out of them. Every row is one pass over the same
    // rays, so a row can be compared with the row above it without a second
    // session — and the two `_before` rows are the previous shape of the same
    // code, compiled into this binary.
    let catalogue = common::dispersive_catalogue();
    let system = system(&catalogue);
    let launcher = launcher(&system);
    let field = Field::angle_y(FULL_FIELD_DEG);
    let pattern = PupilPattern::hexapolar(15);
    let rays_count = pattern.count();
    let pupils = pattern.points();
    let indices = Indices::new(&system, PRIMARY_NM);
    let rays: Vec<taffeta_core::types::Ray> = pupils
        .iter()
        .map(|pupil| launcher.launch(field, *pupil).expect("the ray aims"))
        .collect();
    let runs = 200;

    let aim = per_ray(runs, rays_count, || {
        for pupil in &pupils {
            black_box(launcher.aim(field, *pupil).expect("the ray aims").ray.origin);
        }
    });
    let trace_with = per_ray(runs, rays_count, || {
        for ray in &rays {
            black_box(
                trace::trace_with(&system, ray, &indices)
                    .expect("the ray traces")
                    .opl_mm,
            );
        }
    });
    let mut buffers = TraceBuffers::with_capacity(system.len());
    let trace_all = per_ray(runs, rays_count, || {
        for ray in &rays {
            black_box(
                buffers
                    .trace_all(&system, ray, &indices)
                    .expect("the ray traces")
                    .opl_mm,
            );
        }
    });
    let mut lean = TraceBuffers::with_capacity(system.len());
    let trace_image = per_ray(runs, rays_count, || {
        for ray in &rays {
            black_box(
                lean.trace_to_image(&system, ray, &indices)
                    .expect("the ray traces")
                    .opl_mm,
            );
        }
    });
    let trace_old = per_ray(runs, rays_count, || {
        for ray in &rays {
            black_box(trace_before(&system, ray, &indices).0);
        }
    });
    let launches = launcher.for_field(field).expect("the field launches");
    let sample = per_ray(runs, rays_count, || {
        for pupil in &pupils {
            let ray = launches.launch(*pupil).expect("the ray aims");
            black_box(
                lean.trace_to_image(&system, &ray, &indices)
                    .expect("the ray traces")
                    .opl_mm,
            );
        }
    });
    let sample_before = per_ray(runs, rays_count, || {
        for pupil in &pupils {
            let aim = launcher.aim(field, *pupil).expect("the ray aims");
            let (opl, reached) = trace_before(&system, &aim.ray, &indices);
            black_box((opl, reached == system.len()));
        }
    });

    let serial = pool(1);
    let opd_serial = per_call(runs, |_| {
        black_box(
            serial
                .install(|| Wavefront::compute_with(&launcher, field, pattern))
                .expect("the wavefront computes"),
        );
    }) * 1e3
        / rays_count as f64;
    let eight = pool(8);
    let opd_eight = per_call(runs, |_| {
        black_box(
            eight
                .install(|| Wavefront::compute_with(&launcher, field, pattern))
                .expect("the wavefront computes"),
        );
    }) * 1e3
        / rays_count as f64;

    println!("cooke opd stages, {rays_count} rays, {runs} runs, us/ray:");
    println!("  aim           {aim:8.3}");
    println!("  trace_with    {trace_with:8.3}");
    println!("  trace_all     {trace_all:8.3}");
    println!("  trace_image   {trace_image:8.3}");
    println!("  trace_before  {trace_old:8.3}   (the loop of 86e7533, copied)");
    println!("  sample        {sample:8.3}   (aim + trace_image)");
    println!("  sample_before {sample_before:8.3}   (aim + the old loop + records)");
    println!("  opd serial    {opd_serial:8.3}   (one thread)");
    println!("  opd 8         {opd_eight:8.3}   (eight threads)");

    // What the two paths agree on, as digits a reader can check against an older
    // commit: the sum of the 721 OPD samples and their RMS, in waves.
    let wavefront = Wavefront::compute_with(&launcher, field, pattern).expect("the wavefront");
    let sum: f64 = wavefront.values_waves().iter().sum();
    println!(
        "  opd checksum  sum {sum:.9} waves over {} samples, rms {:.9}",
        wavefront.used(),
        wavefront.rms_waves.unwrap_or(f64::NAN)
    );
}

#[test]
#[ignore = "cost measurement, run in release with --ignored --nocapture"]
fn the_parallel_threshold_of_an_opd_bundle() {
    // The crossover `PARALLEL_RAYS` is set from: one thread against eight on
    // the same bundle, at every pattern size that matters.
    let catalogue = common::dispersive_catalogue();
    let system = system(&catalogue);
    let launcher = launcher(&system);
    let field = Field::angle_y(FULL_FIELD_DEG);
    let serial = pool(1);
    let eight = pool(8);
    let runs = 100;

    println!("opd bundle, one thread against eight, {runs} runs:");
    println!("  {:>6} {:>10} {:>10} {:>8}", "rays", "1 thread", "8 threads", "ratio");
    for pattern in [
        PupilPattern::cross(8),            // 33 rays
        PupilPattern::hexapolar(3),        // 37 rays
        PupilPattern::hexapolar(4),        // 61 rays
        PupilPattern::hexapolar(5),        // 91 rays
        PupilPattern::hexapolar(6),        // 127 rays
        PupilPattern::hexapolar(7),        // 169 rays
        PupilPattern::hexapolar(9),        // 271 rays
        PupilPattern::hexapolar(15),       // 721 rays
        PupilPattern::rectangular(64, 64), // 4096 rays
    ] {
        let rays = pattern.count();
        let one = per_call(runs, |_| {
            black_box(
                serial
                    .install(|| Wavefront::compute_with(&launcher, field, pattern))
                    .expect("the wavefront computes"),
            );
        });
        let many = per_call(runs, |_| {
            black_box(
                eight
                    .install(|| Wavefront::compute_with(&launcher, field, pattern))
                    .expect("the wavefront computes"),
            );
        });
        println!("  {rays:>6} {one:>10.4} {many:>10.4} {:>8.2}", one / many);
    }
}

#[test]
#[ignore = "cost measurement, run in release with --ignored --nocapture"]
fn the_stages_of_a_cooke_zernike_fit() {
    // The 37-term fit is a design matrix, its Gram matrix and a Cholesky solve;
    // on a grid the crate has already factorised it is a right-hand side, a
    // back-substitution and the fitted surface. `cold` is a different grid on
    // every pass — the same pupil pulled in by a part in `10⁶`, which no cache
    // can answer — so the two columns are the same work as before and after the
    // per-grid cache, not a cold call and its own repeat.
    let catalogue = common::dispersive_catalogue();
    let system = system(&catalogue);
    let launcher = launcher(&system);
    let field = Field::angle_y(FULL_FIELD_DEG);
    let runs = 200;

    for rings in [6usize, 15] {
        let pattern = PupilPattern::hexapolar(rings);
        let wavefront = Wavefront::compute_with(&launcher, field, pattern).expect("the wavefront computes");
        let n = wavefront.used();
        let cold: Vec<Vec<(f64, f64, f64)>> = (0..runs)
            .map(|run| shrunk_grid(&wavefront, 1.0 - 1e-6 + 1e-9 * f64::from(run)))
            .collect();
        let cold_ms = per_call(runs, |run| {
            let samples = cold.get(run as usize).expect("a grid per run");
            black_box(ZernikeFit::fit_samples(samples, ZernikeOrdering::Fringe, 37).expect("the fit runs"));
        });
        let warm_ms = per_call(runs, |_| {
            black_box(ZernikeFit::compute(&wavefront, ZernikeOrdering::Fringe, 37).expect("the fit runs"));
        });
        println!(
            "cooke zernike-37 on {n} samples: cold grid {cold_ms:.4} ms, cached grid {warm_ms:.4} ms ({runs} runs)"
        );
    }
}

/// A grid the cache has never seen: every pupil point pulled in by `scale`.
fn shrunk_grid(wavefront: &Wavefront, scale: f64) -> Vec<(f64, f64, f64)> {
    wavefront
        .samples
        .iter()
        .filter_map(|sample| {
            sample
                .opd_waves
                .map(|waves| (sample.pupil.px * scale, sample.pupil.py * scale, waves))
        })
        .collect()
}

#[test]
#[ignore = "cost measurement, run in release with --ignored --nocapture"]
fn the_stages_of_a_cooke_diffraction_mtf() {
    // The plan's bench in parts: a 64 × 64 pupil (4096 rays), the 256-padded
    // transform and the autocorrelation, one thread against eight.
    let catalogue = common::dispersive_catalogue();
    let system = system(&catalogue);
    let launcher = launcher(&system);
    let field = Field::angle_y(FULL_FIELD_DEG);
    let pupil_size = 64;
    let grid = 256;
    let serial = pool(1);
    let eight = pool(8);
    let runs = 200;

    let pupil = PupilFunction::compute(&launcher, field, pupil_size).expect("the pupil traces");
    let serial_pupil = per_call(runs, |_| {
        black_box(
            serial
                .install(|| PupilFunction::compute(&launcher, field, pupil_size))
                .expect("the pupil traces"),
        );
    });
    let eight_pupil = per_call(runs, |_| {
        black_box(
            eight
                .install(|| PupilFunction::compute(&launcher, field, pupil_size))
                .expect("the pupil traces"),
        );
    });
    let psf = per_call(runs, |_| {
        black_box(DiffractionPsf::from_pupil(&pupil, grid).expect("the PSF transforms"));
    });
    let mtf = per_call(runs, |_| {
        black_box(Mtf::diffraction(&pupil));
    });
    println!("cooke diffraction mtf, {pupil_size}x{pupil_size} pupil, {grid} padded, {runs} runs:");
    println!("  pupil, 1 thread  {serial_pupil:8.4} ms");
    println!("  pupil, 8 threads {eight_pupil:8.4} ms");
    println!("  psf              {psf:8.4} ms");
    println!("  mtf              {mtf:8.4} ms");
}

/// The trace loop exactly as commit `86e7533` had it — one record vector and one
/// outgoing buffer per ray, no record-keeping parameter, every field accounted —
/// so the profile above compares two shapes in one process rather than across
/// sessions. The only edits are `t_min()` spelled `0.0` and the return value.
fn trace_before(system: &ResolvedSystem, ray: &taffeta_core::types::Ray, indices: &Indices) -> (f64, usize) {
    use taffeta_core::fresnel::Index;
    use taffeta_core::interaction::{BranchKind, InteractionKind};
    use taffeta_seq::system::SurfaceRole;
    use taffeta_seq::trace::BlockReason;

    let mut current = *ray;
    let mut n_current: Index = indices.object();
    let mut records: Vec<taffeta_seq::SurfaceRecord> = Vec::with_capacity(system.len());
    let mut opl_mm = 0.0;
    let mut path_mm = 0.0;
    let mut throughput = 1.0;
    let mut tir = 0usize;
    let mut blocked: Option<BlockReason> = None;
    let mut outgoing: Vec<taffeta_core::Outgoing> = Vec::with_capacity(2);
    for (index, s) in system.surfaces().iter().enumerate() {
        let n_next: Index = indices
            .after(index)
            .unwrap_or_else(|| s.medium_after.nk(ray.wavelength_nm));
        outgoing.clear();
        let Some(hit) = s
            .surface
            .trace(&current, 0.0, n_current, n_next, &mut outgoing)
            .expect("the surface traces")
        else {
            if s.role == SurfaceRole::Dummy {
                continue;
            }
            blocked = Some(BlockReason::Miss { surface: s.index });
            break;
        };
        let segment_mm = hit.global.t;
        if segment_mm < 0.0 {
            if s.role == SurfaceRole::Dummy {
                continue;
            }
            blocked = Some(BlockReason::Miss { surface: s.index });
            break;
        }
        let segment_opl = n_current.re * segment_mm;
        opl_mm += segment_opl;
        path_mm += segment_mm;

        let primary = outgoing.first().copied();
        let crossing = primary.is_some_and(|o| o.kind.crosses());
        let n_after_record = if crossing { n_next } else { n_current };
        let direction = primary.map_or(current.direction, |o| o.ray.direction);
        let cos_i = (-current.direction.dot(&hit.global.normal)).clamp(-1.0, 1.0);
        records.push(taffeta_seq::SurfaceRecord {
            index: s.index,
            point: hit.global.point,
            local: hit.local.point,
            normal: hit.global.normal,
            incoming: current.direction,
            direction,
            kind: primary.map(|o| o.kind),
            segment_mm,
            opl_mm: segment_opl,
            cumulative_opl_mm: opl_mm,
            n_before: n_current.re,
            n_after: n_after_record.re,
            vignetted: hit.vignetted,
            incident_angle_deg: cos_i.acos().to_degrees(),
        });

        match primary {
            None => {
                blocked = Some(match s.kind() {
                    InteractionKind::Diffract => BlockReason::Evanescent { surface: s.index },
                    _ => BlockReason::Absorbed { surface: s.index },
                });
                break;
            }
            Some(out) => {
                let incoming_energy = current.energy;
                if incoming_energy > 0.0 {
                    throughput *= out.ray.energy / incoming_energy;
                }
                if out.kind == BranchKind::TotalInternalReflection {
                    tir += 1;
                }
                if crossing {
                    n_current = n_next;
                }
                current = out.ray;
            }
        }

        if hit.vignetted {
            blocked = Some(BlockReason::Aperture { surface: s.index });
            break;
        }
    }
    let _ = (path_mm, throughput, tir, blocked);
    (opl_mm, records.len())
}
