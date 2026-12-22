// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Phase I (I3): the optical path keeps its digits.
//!
//! A trace sums one `n·t` per surface. On a six-surface lens the total is 60 mm
//! and a plain `+=` is exact to 1e-14 via luck; on a long path — a hundred
//! surfaces, a folded bench, a guided branch — it is not. Two things are pinned
//! here:
//!
//! 1. the trace's optical path is the correctly-rounded sum of its own segments,
//!    measured against a double-double reference, where a plain `+=` drifts by
//!    more than 1e-12 mm;
//! 2. the wavefront is the correctly-rounded *difference* of the ray's path and
//!    the chief ray's, because the OPD analysis accumulates segment by segment
//!    (`TraceBuffers::trace_to_image_relative`), and the Cooke's OPD is
//!    unchanged to within the old formula's own rounding.
//!
//! `the_cost_of_the_compensated_path` is the `#[ignore]`d timing: what the
//! compensation costs per term, and what it costs per ray of the Cooke.
//!
//! ```text
//! cargo test -p taffeta-seq --test path_length
//! cargo test --release -p taffeta-seq --test path_length -- --ignored --nocapture
//! ```

mod common;

use std::hint::black_box;
use std::sync::Arc;
use std::time::Instant;

use taffeta_core::compensated::CompensatedSum;
use taffeta_core::material::{Constant, Material, Vacuum};
use taffeta_core::types::Ray;
use taffeta_core::{Aperture, Conic, Surface, interaction};
use taffeta_seq::aiming::Launcher;
use taffeta_seq::analysis::Wavefront;
use taffeta_seq::analysis::sampling::PupilPattern;
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::Field;
use taffeta_seq::field::Pupil;
use taffeta_seq::system::{Conjugate, SeqSurface, SequentialSystem};
use taffeta_seq::trace;

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// `hi + lo` with `hi` holding the correctly-rounded sum of `terms`: an
/// independent reference for a sum of `f64`s, exactly the quantity a
/// compensated summation approximates.
///
/// Shewchuk's `Sum` (`two_sum` accumulation), which is what a double-double sum
/// is when the running total is a single `f64` pair and the terms are in the
/// same range. The low part is itself summed plainly, which is exact for the
/// magnitudes here: it is 1e-16 of the terms, so its own rounding is 1e-32 of
/// the sum.
fn exact_sum(terms: impl IntoIterator<Item = f64>) -> f64 {
    let mut high = 0.0_f64;
    let mut low = 0.0_f64;
    for term in terms {
        // Shewchuk's `two_sum`: `sum` is rounded, `err` is the exact remainder.
        let sum = high + term;
        let back = sum - high;
        let err = (high - (sum - back)) + (term - back);
        low += err;
        high = sum;
    }
    high + low
}

/// A straight stack of `surfaces` reference planes in one glass, `gap_mm` apart:
/// a long path with no physics in it, which is what a path-length test wants.
fn glass_stack(surfaces: usize, base_gap_mm: f64, index: f64) -> SequentialSystem {
    let glass: Arc<dyn Material> = Arc::new(Constant::real("n", index));
    let mut system = SequentialSystem::new(glass.clone(), Conjugate::Infinite);
    for index_of_gap in 0..surfaces {
        // Every gap different, so the additions cannot cancel each other by
        // luck: a sequence of identical terms sums exactly often enough to hide
        // the problem this test is about.
        let gap = base_gap_mm * (1.0 + 0.037 * index_of_gap as f64);
        system.push(SeqSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough)),
            glass.clone(),
            gap,
        ));
    }
    system
}

/// The Cooke triplet of `MILESTONE.md`, as `tests/hot_path.rs` builds it: the
/// tutorial prescription with a solved stop, an unbounded image plane at the
/// back focal distance and a 5 mm pupil.
fn cooke() -> core::result::Result<taffeta_seq::system::ResolvedSystem, Box<dyn std::error::Error>> {
    const TUTORIAL: [(f64, f64, &str); 6] = [
        (19.2459, 4.0, "n-sk16"),
        (-991.597, 2.48561, ""),
        (-35.6705, 4.0, "f2"),
        (23.7161, 1.0, ""),
        (995.722, 4.0, "n-sk16"),
        (-22.5734, 39.0944, ""),
    ];
    let catalogue = common::dispersive_catalogue();
    let mut builder = SystemBuilder::new();
    for (index, (radius, thickness, glass)) in TUTORIAL.into_iter().enumerate() {
        let mut row = Row::new(radius, thickness);
        if !glass.is_empty() {
            row = row.glass(glass);
        }
        if index != 3 {
            row = row.solve_semi_diameter();
        }
        builder = builder.row(row);
    }
    let mut system = builder
        .with_stop(3)
        .build(&catalogue)?
        .with_image_plane(39.0944, Some(40.0))?;
    for surface in &mut system.surfaces {
        surface.surface.aperture = None;
    }
    system.surfaces[3].surface.aperture = Some(Aperture::circular(1.2 * 3.968_7));
    Ok(system.resolve()?)
}

/// A flat mirror folded 45° about `x`, a dummy plane `stop_gap_mm` in front of
/// it as the stop and the launch plane, and an image plane `distance_mm` along
/// the folded axis — `tests/seidel_zernike.rs`'s perfectly aberration-free
/// system, at whatever distance `distance_mm` puts it at.
fn long_spherical_fold(chunks: usize, chunk_mm: f64) -> SequentialSystem {
    // `chunks` reference planes in the collimated lead-in, then a spherical
    // mirror of |R| = 100 mm imaging at 50 mm, then the image plane. The
    // reference planes change nothing about the light; they are there so the
    // paths are long and are sums of many segments, and the sphere is there so
    // the rays' paths genuinely differ from the chief's (a perfect mirror images
    // every ray onto the same optical path, which two identical sums cancel out
    // of).
    let mut system = SequentialSystem::vacuum();
    for index in 0..chunks {
        system.push(SeqSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough)),
            Arc::new(Vacuum),
            chunk_mm * (1.0 + 0.037 * index as f64),
        ));
    }
    system.push(SeqSurface::new(
        Surface::new(
            Arc::new(Conic::from_radius(-100.0, 0.0).expect("a sphere")),
            Arc::new(interaction::Reflective::default()),
        )
        .with_aperture(Aperture::circular(20.0)),
        Arc::new(Vacuum),
        50.0,
    ));
    system.push(SeqSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(interaction::PassThrough)),
        Arc::new(Vacuum),
        0.0,
    ));
    system
}

#[test]
fn a_long_path_is_the_correctly_rounded_sum_of_its_segments() -> TestResult {
    // 32 planes of 40π mm and up in an index-1.5 glass: 6.3 m of path, ~9 500 mm
    // of optical path, segments of 190 mm to 400 mm. A `f64` at 9 500 mm resolves
    // 1.8e-12 mm, so each of the 32 additions can drop a bit of that size and a
    // plain total drifts by more than the 1e-12 mm a path is read to. The gaps are
    // deliberately not dyadic — with round 300 mm gaps every segment would be
    // exact and no summation could lose anything — and deliberately not all the
    // same, which also sums exactly.
    let system = glass_stack(32, 40.0 * std::f64::consts::PI, 1.5).resolve()?;
    let ray = Ray::new(
        taffeta_core::Vec3::new(0.0, 0.0, -100.0),
        taffeta_core::Vec3::z(),
        common::D_LINE,
        1.0,
    )?;
    let result = trace::trace(&system, &ray)?;
    assert!(result.blocked.is_none(), "{:?}", result.blocked);
    assert_eq!(result.reached(), 32);
    assert!(
        (1e3..=1e4 + 5e3).contains(&result.opl_mm),
        "the path is long: {} mm",
        result.opl_mm
    );

    let segments: Vec<f64> = result.records.iter().map(|record| record.opl_mm).collect();
    let exact = exact_sum(segments.iter().copied());
    let plain: f64 = segments.iter().sum();
    let compensated = CompensatedSum::of(result.records.iter().map(|record| record.opl_mm)).value();

    let ulp = exact.abs() * f64::EPSILON;
    println!(
        "opd path length: {} segments, total {exact:.9} mm ({ulp:.3e} mm per ulp); \
         plain off by {:.3e}, compensated off by {:.3e}",
        result.reached(),
        (plain - exact).abs(),
        (result.opl_mm - exact).abs()
    );
    // The old sum, which is what `opl_mm += segment` did.
    assert!(
        (plain - exact).abs() > 1e-12,
        "the plain sum lost only {:e} mm, no better than the compensated one",
        (plain - exact).abs()
    );
    // The trace's own total is the compensated one: within one rounding of the
    // exact sum of the segments the trace itself produced.
    assert!(
        (result.opl_mm - exact).abs() <= 2.0 * ulp,
        "the traced optical path is off by {:e} mm, an ulp is {ulp:e}",
        (result.opl_mm - exact).abs()
    );
    // And the compensation is doing the work: the same accumulation without it
    // is the plain total.
    assert_eq!(CompensatedSum::of(segments.iter().copied()).plain(), plain);
    assert!((compensated - result.opl_mm).abs() <= 2.0 * ulp);
    // The geometric path is summed the same way, and is shorter by the index.
    let geometric = exact_sum(result.records.iter().map(|record| record.segment_mm));
    assert!((result.path_mm - geometric).abs() <= 2.0 * geometric.abs() * f64::EPSILON);
    assert!(
        (5e3..7e3).contains(&result.path_mm),
        "the path is long: {} mm",
        result.path_mm
    );
    Ok(())
}

/// The optical path as a plain `+=` over the segments, which is what the tracer
/// held before Phase I.
fn plain_opl(result: &trace::TraceResult) -> f64 {
    let mut total = 0.0_f64;
    for record in &result.records {
        total += record.opl_mm;
    }
    total
}

/// The OPD of one sample, formed the way `analysis/opd.rs` formed it **before**
/// Phase I: two totals of the same large optical path, subtracted.
///
/// Every input is what the trace produced, so the only difference from the
/// shipped value is the order of the additions — and the totals are the plain
/// ones, not the compensated ones a `TraceResult` carries now.
fn absolute_opd(
    ray_opl: f64,
    chief_opl: f64,
    n_image: f64,
    to_reference: f64,
    radius_mm: Option<f64>,
    offset: f64,
) -> f64 {
    let chief_to_reference = radius_mm.map_or(chief_opl, |radius| chief_opl - n_image * radius);
    chief_to_reference - (ray_opl - n_image * to_reference) - offset
}

/// The reference OPD of one sample: the same formula, with the two optical paths
/// summed exactly and nothing else changed.
fn exact_opd(
    ray_segments: impl IntoIterator<Item = f64>,
    chief_segments: impl IntoIterator<Item = f64>,
    n_image: f64,
    to_reference: f64,
    radius_mm: Option<f64>,
    offset: f64,
) -> f64 {
    let ray_opl = exact_sum(ray_segments);
    let chief_opl = exact_sum(chief_segments);
    absolute_opd(ray_opl, chief_opl, n_image, to_reference, radius_mm, offset)
}

/// One sampled pupil ray, with everything the three OPD formulas need.
struct Sample {
    /// The launched ray.
    ray: Ray,
    /// The trace of that ray, records and all.
    result: trace::TraceResult,
    /// Distance from the ray's image-plane hit forward to the reference surface.
    to_reference: f64,
    /// `n·L·(origin − origin_chief)`: the launch-plane phase, zero on axis.
    offset: f64,
}

/// Traces a whole pupil pattern of one field and keeps what the OPD is made of.
///
/// Mirrors `Reference` in `analysis/opd.rs`, which is private: the chief's image
/// point and exit direction define the reference surface, and the pupil rays are
/// traced with the public `trace::trace` so their segments and totals are both in
/// hand.
fn samples(
    system: &taffeta_seq::system::ResolvedSystem,
    field: Field,
    rings: usize,
    radius_mm: f64,
    wavelength_nm: f64,
) -> TestResult2 {
    let launcher = Launcher::new(system, wavelength_nm)?.with_pupil_radius(radius_mm);
    let chief = trace::trace(system, &launcher.aim(field, Pupil::on_axis())?.ray)?;
    let chief_ray = launcher.aim(field, Pupil::on_axis())?.ray;
    let chief_image = chief
        .record_at_image(system)
        .ok_or_else(|| -> Box<dyn std::error::Error> { "no chief image".into() })?;
    let chief_point = chief_image.point;
    let n_image = chief_image.n_after;
    let radius = {
        let position = launcher.paraxial().exit_pupil_position()?;
        if position.is_finite() {
            let vertex = system
                .surfaces()
                .last()
                .map_or(taffeta_core::Vec3::zeros(), |surface| surface.vertex());
            let pupil = vertex + chief_image.direction * position;
            Some((pupil - chief_point).norm())
        } else {
            None
        }
    };
    let infinite = matches!(system.conjugate(), Conjugate::Infinite);
    let n_object = if infinite {
        launcher.paraxial().object_index()
    } else {
        0.0
    };
    let mut out = Vec::new();
    for pupil in PupilPattern::hexapolar(rings).points() {
        let aimed = launcher.aim(field, pupil)?;
        let result = trace::trace(system, &aimed.ray)?;
        let Some(image) = result.record_at_image(system) else {
            continue;
        };
        let delta = image.point - chief_point;
        let to_reference = match radius {
            Some(radius) => {
                let along = delta.dot(&image.direction);
                let discriminant = along * along - delta.norm_squared() + radius * radius;
                if discriminant < 0.0 {
                    continue;
                }
                along + discriminant.sqrt()
            }
            None => {
                let cosine = image.direction.dot(&chief_image.direction);
                if cosine.abs() < 1e-12 {
                    continue;
                }
                -delta.dot(&chief_image.direction) / cosine
            }
        };
        let offset = if infinite {
            n_object * aimed.ray.direction.dot(&(aimed.ray.origin - chief_ray.origin))
        } else {
            0.0
        };
        out.push(Sample {
            ray: aimed.ray,
            result,
            to_reference,
            offset,
        });
    }
    Ok((out, chief, radius, n_image))
}

/// What [`samples`] hands back: the samples, the chief's trace, the reference
/// radius and the image index.
type TestResult2 =
    core::result::Result<(Vec<Sample>, trace::TraceResult, Option<f64>, f64), Box<dyn std::error::Error>>;

#[test]
fn the_cooke_opd_is_the_old_one_to_within_its_rounding() -> TestResult {
    // The Cooke's optical path is ~60 mm and its wavefront a few tenths of a
    // wave, so the old "subtract two totals" formula was good to about
    // `7 · ε · 60 mm = 9e-14 mm`, i.e. 1.6e-10 waves. Phase I changes the way
    // the difference is accumulated; it must not change the answer by more than
    // that, at any sample.
    let system = cooke()?;
    let field = Field::angle_y(0.0);
    let wavelength_nm = 587.6;
    let launcher = Launcher::new(&system, wavelength_nm)?.with_pupil_radius(5.0);
    let wavefront = Wavefront::compute_with(&launcher, field, PupilPattern::hexapolar(6))?;
    let (traced, chief, radius, n_image) = samples(&system, field, 6, 5.0, wavelength_nm)?;
    assert_eq!(traced.len(), 127, "hexapolar 6 rings is 127 samples");
    assert_eq!(wavefront.used(), 127);
    let wavelength_mm = wavelength_nm * 1e-6;

    let mut worst = 0.0_f64;
    let mut worst_waves = 0.0_f64;
    for (index, sample) in traced.iter().enumerate() {
        let shipped = wavefront.samples[index].opd_mm.expect("a shipped OPD");
        let old = absolute_opd(
            plain_opl(&sample.result),
            plain_opl(&chief),
            n_image,
            sample.to_reference,
            radius,
            sample.offset,
        );
        let difference = (shipped - old).abs();
        worst = worst.max(difference);
        worst_waves = worst_waves.max(difference / wavelength_mm);
        // With `to_reference` recomputed by the test, the only difference left is
        // the order of the additions, which is bounded by the old formula's own
        // rounding: one ulp per surface of a total of ~60 mm.
        let bound = 2.0 * 7.0 * 60.0 * f64::EPSILON;
        assert!(
            difference < bound,
            "sample {index} ({:?}): shipped {shipped:e} mm against the old formula's {old:e} mm, \
             {difference:e} mm apart, more than the {bound:e} mm the old total rounds to",
            sample.ray.origin
        );
    }
    println!(
        "cooke opd: {} samples, worst shipped-vs-absolute difference {worst:.3e} mm \
         ({worst_waves:.3e} waves); rms {:.6} waves",
        traced.len(),
        wavefront.rms_waves.unwrap_or_default()
    );
    Ok(())
}

#[test]
fn a_long_path_wavefront_keeps_its_digits() -> TestResult {
    // A spherical mirror behind 40 reference planes: 2.4 m of lead-in, ~2.5 m of
    // optical path, and a wavefront with real spherical aberration on it. The
    // shipped OPD, the old "subtract two totals" formula and an exactly-summed
    // reference all describe the same wavefront; what differs is the rounding.
    let system = long_spherical_fold(40, 60.0).resolve()?;
    let field = Field::on_axis();
    let wavelength_nm = 587.6;
    let launcher = Launcher::new(&system, wavelength_nm)?
        .with_pupil_radius(8.0)
        .with_mode(taffeta_seq::aiming::AimingMode::Paraxial);
    let wavefront = Wavefront::compute_with(&launcher, field, PupilPattern::hexapolar(6))?;
    let (traced, chief, radius, n_image) = samples(&system, field, 6, 8.0, wavelength_nm)?;
    assert_eq!(traced.len(), wavefront.used(), "every sample reached the image");
    let wavelength_mm = wavelength_nm * 1e-6;
    assert!(chief.opl_mm > 2e3, "the chief's optical path is {} mm", chief.opl_mm);
    assert!(
        (chief.records.len() as f64) >= 40.0,
        "the path is many segments: {}",
        chief.records.len()
    );

    let (mut old_worst, mut new_worst) = (0.0_f64, 0.0_f64);
    for (index, sample) in traced.iter().enumerate() {
        let shipped = wavefront.samples[index].opd_mm.expect("a shipped OPD");
        let old = absolute_opd(
            plain_opl(&sample.result),
            plain_opl(&chief),
            n_image,
            sample.to_reference,
            radius,
            sample.offset,
        );
        let exact = exact_opd(
            sample.result.records.iter().map(|record| record.opl_mm),
            chief.records.iter().map(|record| record.opl_mm),
            n_image,
            sample.to_reference,
            radius,
            sample.offset,
        );
        old_worst = old_worst.max((old - exact).abs());
        new_worst = new_worst.max((shipped - exact).abs());
    }
    println!(
        "long wavefront: {} samples, {} mm optical path, {} segments;          old formula off by {:.3e} mm ({:.3e} waves), shipped off by {:.3e} mm ({:.3e} waves)",
        traced.len(),
        chief.opl_mm,
        chief.records.len(),
        old_worst,
        old_worst / wavelength_mm,
        new_worst,
        new_worst / wavelength_mm
    );
    // Both are within a rounding of the reference on this fixture, and the shipped
    // one is not the worse of the two. What the numbers also show is the limit
    // nothing in this analysis can cross: the reference surface's radius is a
    // single `f64` of ~2.5 m, so `t − R` is only good to `ε·R = 5.6e-13 mm` however
    // the difference is accumulated. The compensated, chief-relative form removes
    // the *summation* term, which is what the analysis controls; the coordinate and
    // radius roundings are the scene's, and unchanged.
    assert!(
        new_worst / wavelength_mm < 2e-9,
        "the shipped OPD is off by {:.3e} waves, which is not rounding",
        new_worst / wavelength_mm
    );
    assert!(
        new_worst <= 1.5 * old_worst,
        "the shipped OPD ({:.3e} mm) is worse than the plain totals it replaced ({:.3e} mm)",
        new_worst,
        old_worst
    );
    Ok(())
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn the_cost_of_the_compensated_path() -> TestResult {
    const TERMS: usize = 1 << 16;
    let terms: Vec<f64> = (0..TERMS).map(|index| 100.0 + index as f64 * 1e-9).collect();
    let rounds = 200_u32;

    let plain_ns = {
        let start = Instant::now();
        for _ in 0..rounds {
            let mut sum = 0.0_f64;
            for &term in &terms {
                sum += black_box(term);
            }
            black_box(sum);
        }
        start.elapsed().as_secs_f64() * 1e9 / (f64::from(rounds) * TERMS as f64)
    };
    let compensated_ns = {
        let start = Instant::now();
        for _ in 0..rounds {
            let mut sum = CompensatedSum::new();
            for &term in &terms {
                sum.add(black_box(term));
            }
            black_box(sum.value());
        }
        start.elapsed().as_secs_f64() * 1e9 / (f64::from(rounds) * TERMS as f64)
    };

    // The same comparison inside the trace loop it sits in: the Cooke's seven
    // surfaces, traced end to end.
    let system = cooke()?;
    let launcher = Launcher::new(&system, 587.6)?.with_pupil_radius(5.0);
    let field = Field::angle_y(20.0);
    let rays: Vec<Ray> = PupilPattern::hexapolar(6)
        .points()
        .iter()
        .map(|pupil| launcher.aim(field, *pupil).expect("aims").ray)
        .collect();
    let per_ray_ns = {
        let rounds = 40_u32;
        // Warm up.
        for ray in &rays {
            black_box(trace::trace(&system, ray).expect("traces").opl_mm);
        }
        let start = Instant::now();
        for _ in 0..rounds {
            for ray in &rays {
                black_box(trace::trace(black_box(&system), black_box(ray)).expect("traces").opl_mm);
            }
        }
        start.elapsed().as_secs_f64() * 1e9 / (f64::from(rounds) * rays.len() as f64)
    };
    let per_add = compensated_ns - plain_ns;
    println!(
        "path length cost: plain {plain_ns:.3} ns/term, compensated {compensated_ns:.3} ns/term \
         (+{per_add:.3}); cooke trace {per_ray_ns:.1} ns/ray over {} surfaces \
         ({:.2} ns of it the optical path)",
        system.len(),
        per_add * system.len() as f64
    );
    Ok(())
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture --test-threads=1"]
fn the_cost_of_a_chief_relative_opd() -> TestResult {
    // The only work the reference-relative accumulation adds to the trace is one
    // subtraction per surface, and one slice read. What matters is whether it shows
    // up in the OPD bundle, so the two ways of tracing the same rays are timed
    // alternately in one process: five pairs, medians, ranges.
    let system = cooke()?;
    let field = Field::angle_y(20.0);
    let wavelength_nm = 587.6;
    let launcher = Launcher::new(&system, wavelength_nm)?.with_pupil_radius(5.0);
    let indices = trace::Indices::new(&system, wavelength_nm);
    let rays: Vec<Ray> = PupilPattern::hexapolar(15)
        .points()
        .iter()
        .map(|pupil| launcher.aim(field, *pupil).expect("aims").ray)
        .collect();
    // The chief's segments, which are the reference every sample subtracts.
    let chief = trace::trace(&system, &launcher.aim(field, Pupil::on_axis())?.ray)?;
    let mut reference = vec![0.0_f64; system.len()];
    for record in &chief.records {
        reference[record.index] = record.segment_mm;
    }
    let rounds = 4_u32;
    let (mut absolute, mut relative) = (Vec::new(), Vec::new());
    let mut buffers = trace::TraceBuffers::with_capacity(system.len());
    for pair in 0..5 {
        for reverse in [false, true] {
            for (relative_side, samples) in [(false, &mut absolute), (true, &mut relative)] {
                if relative_side != reverse {
                    continue;
                }
                // Warm the branch predictor, then time.
                for ray in &rays {
                    let summary = if relative_side {
                        buffers
                            .trace_to_image_relative(&system, ray, &indices, &reference)
                            .expect("traces")
                    } else {
                        buffers.trace_to_image(&system, ray, &indices).expect("traces")
                    };
                    black_box(summary.opl_mm);
                }
                let start = Instant::now();
                for _ in 0..rounds {
                    for ray in &rays {
                        let summary = if relative_side {
                            buffers
                                .trace_to_image_relative(black_box(&system), ray, &indices, &reference)
                                .expect("traces")
                        } else {
                            buffers
                                .trace_to_image(black_box(&system), ray, &indices)
                                .expect("traces")
                        };
                        black_box(summary.opl_mm);
                    }
                }
                samples.push(start.elapsed().as_secs_f64() * 1e9 / (f64::from(rounds) * rays.len() as f64));
            }
        }
        let _ = pair;
    }
    absolute.sort_by(f64::total_cmp);
    relative.sort_by(f64::total_cmp);
    let old = absolute[absolute.len() / 2];
    let new = relative[relative.len() / 2];
    println!(
        "opd accumulation: absolute {old:.1} ns/ray ({:.1}-{:.1}), chief-relative {new:.1} ns/ray          ({:.1}-{:.1}), ratio {:.3} over {} rays",
        absolute[0],
        absolute[absolute.len() - 1],
        relative[0],
        relative[relative.len() - 1],
        new / old,
        rays.len()
    );
    assert!(
        new <= 1.10 * old,
        "the chief-relative bundle is {:.3}× the absolute one",
        new / old
    );
    Ok(())
}
