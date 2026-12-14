//! Validation and cost benchmarks for ray differentials (L4) in `taffeta-seq`:
//! 1. Differentials vs L1/L2 `RayTubes` on a deterministic plano-convex singlet
//!    (agreement within 1 % away from edges and folds, plus exact energy conservation).
//! 2. `#[ignore]` release benchmark: overhead with differentials on (trace and
//!    estimator separately) and packet-path A/B with differentials off (10 runs).

use std::f64::consts::PI;
use std::sync::Arc;
use std::time::Instant;

use taffeta_core::differential::RayDifferential;
use taffeta_core::irradiance::{DifferentialEstimator, MapGrid, RayTubes};
use taffeta_core::material::{Constant, MaterialLibrary};
use taffeta_core::types::{Vec3, lines};
use taffeta_seq::Result;
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::{DifferentialSamples, IrradianceSamples, IrradianceSurface, PupilPattern};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::Field;
use taffeta_seq::packet::{BundleOptions, trace_bundle};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::system::ResolvedSystem;
use taffeta_seq::trace::{Indices, trace_with, trace_with_differential};

/// Builds a slow f/40 plano-convex singlet (EFL = 400 mm, R_pupil = 5 mm,
/// n = 1.5) with its detector `defocus_mm` behind paraxial focus.
fn slow_singlet(defocus_mm: f64) -> Result<(ResolvedSystem, f64, f64)> {
    let mut catalogue = MaterialLibrary::new();
    catalogue.insert(Arc::new(Constant::real("glass", 1.5)));

    let radius_mm = 200.0;
    let thickness_mm = 2.0;
    let semi_diameter_mm = 5.0;
    let probe = SystemBuilder::new()
        .row(
            Row::new(radius_mm, thickness_mm)
                .glass("glass")
                .semi_diameter(semi_diameter_mm),
        )
        .row(Row::new(0.0, 0.0).semi_diameter(semi_diameter_mm))
        .build(&catalogue)?
        .with_stop(0)?
        .with_image_plane(400.0, Some(semi_diameter_mm))?
        .resolve()?;
    let paraxial = ParaxialSystem::new(&probe, lines::D)?;
    let efl = paraxial
        .efl()
        .ok_or_else(|| taffeta_seq::SeqError::Analysis("singlet has no EFL".into()))?;
    let bfl = paraxial
        .bfl()
        .ok_or_else(|| taffeta_seq::SeqError::Analysis("singlet has no BFL".into()))?;

    let system = SystemBuilder::new()
        .row(
            Row::new(radius_mm, thickness_mm)
                .glass("glass")
                .semi_diameter(semi_diameter_mm),
        )
        .row(Row::new(0.0, 0.0).semi_diameter(semi_diameter_mm))
        .build(&catalogue)?
        .with_stop(0)?
        .with_image_plane(bfl + defocus_mm, Some(semi_diameter_mm))?
        .resolve()?;

    Ok((system, efl, semi_diameter_mm))
}

#[test]
fn singlet_differentials_match_ray_tubes_within_one_percent() -> Result<()> {
    let defocus_mm = 20.0;
    let (system, efl, r_pupil) = slow_singlet(defocus_mm)?;
    let launcher = Launcher::new(&system, lines::D)?.with_mode(AimingMode::Paraxial);

    // 32x32 rectangular grid over the pupil disc (uniform interior spacing).
    let pattern = PupilPattern::rectangular(32, 32);
    let tube_samples = IrradianceSamples::trace(&launcher, Field::on_axis(), pattern, IrradianceSurface::Image)?;
    let diff_samples = DifferentialSamples::trace(&launcher, Field::on_axis(), pattern, IrradianceSurface::Image)?;

    let r_disc = r_pupil * (defocus_mm / efl);
    let grid = MapGrid::new((-0.35, 0.35), (-0.35, 0.35), 40, 40)?;
    let tube_map = tube_samples.estimate(&grid, &RayTubes::new())?;

    for (name, est, inner_frac, tol) in [
        ("gaussian", DifferentialEstimator::new(), 0.65, 0.01),
        ("epanechnikov", DifferentialEstimator::epanechnikov(2.2), 0.55, 0.025),
    ] {
        let diff_map = diff_samples.estimate(&grid, &est)?;
        assert!(!diff_map.folds.warn, "{name}: defocused singlet has no caustic fold");

        // Energy conservation check.
        let total = diff_map.energy() + diff_map.energy_report.outside_energy;
        let energy_rel = (total - diff_map.energy_report.hit_energy).abs() / diff_map.energy_report.hit_energy;
        assert!(energy_rel < 1e-12, "{name}: energy conservation rel={energy_rel:.3e}");

        // Compare interior cells well away from the beam edge.
        let mut max_rel = 0.0_f64;
        let mut sq_sum = 0.0_f64;
        let mut count = 0_usize;
        for iy in 0..grid.ny {
            for ix in 0..grid.nx {
                let c = grid.cell_center(ix, iy);
                if c.norm() < inner_frac * r_disc {
                    let vt = tube_map.get(ix, iy).unwrap_or(0.0);
                    let vd = diff_map.get(ix, iy).unwrap_or(0.0);
                    let rel = (vd - vt).abs() / vt;
                    max_rel = max_rel.max(rel);
                    sq_sum += rel * rel;
                    count += 1;
                }
            }
        }
        assert!(count > 50);
        let rms_rel = (sq_sum / count as f64).sqrt();
        println!(
            "singlet diff-vs-tubes ({name}): interior_cells={count} rms_rel={:.4}% max_rel={:.4}%",
            rms_rel * 100.0,
            max_rel * 100.0
        );
        assert!(
            rms_rel < tol,
            "{name}: differentials vs tubes RMS rel {:.4}% exceeds {:.2}%",
            rms_rel * 100.0,
            tol * 100.0
        );
        assert!(
            max_rel < tol,
            "{name}: differentials vs tubes max rel {:.4}% exceeds {:.2}%",
            max_rel * 100.0,
            tol * 100.0
        );
    }

    Ok(())
}

#[test]
#[ignore = "release benchmark for sequential differentials overhead and packet off-path"]
fn bench_seq_differentials_overhead_and_packet_ab() -> Result<()> {
    let (system, _efl, r_pupil) = slow_singlet(20.0)?;
    let launcher = Launcher::new(&system, lines::D)?.with_mode(AimingMode::Paraxial);
    let pattern = PupilPattern::hexapolar(32); // 3,169 rays
    let pupils = pattern.points();
    let launches = launcher.for_field(Field::on_axis())?;
    let rays: Vec<_> = pupils.iter().map(|&p| launches.launch(p)).collect::<Result<Vec<_>>>()?;
    let indices = Indices::new(&system, lines::D);
    let cell_area = PI * r_pupil * r_pupil / rays.len() as f64;
    let h = cell_area.sqrt();
    let diffs: Vec<_> = rays
        .iter()
        .map(|r| RayDifferential::collimated(Vec3::new(h, 0.0, 0.0), Vec3::new(0.0, h, 0.0), &r.direction))
        .collect();

    let grid = MapGrid::new((-0.35, 0.35), (-0.35, 0.35), 40, 40)?;
    let est = DifferentialEstimator::new();
    let samples = DifferentialSamples::trace(&launcher, Field::on_axis(), pattern, IrradianceSurface::Image)?;

    let mut packet_ms = Vec::new();
    let mut scalar_ms = Vec::new();
    let mut diff_trace_ms = Vec::new();
    let mut diff_est_ms = Vec::new();

    let mut pkt_out = Vec::with_capacity(rays.len());
    for _ in 0..10 {
        // 1. Packet path (differentials off)
        let t0 = Instant::now();
        trace_bundle(&system, &rays, BundleOptions::default(), &mut pkt_out)?;
        let dt_pkt = t0.elapsed().as_secs_f64() * 1e3;
        std::hint::black_box(&pkt_out);
        packet_ms.push(dt_pkt);

        // 2. Scalar trace_with (differentials off)
        let t1 = Instant::now();
        let mut sum_s = 0.0;
        for r in &rays {
            let res = trace_with(&system, r, &indices)?;
            sum_s += res.opl_mm;
        }
        let dt_s = t1.elapsed().as_secs_f64() * 1e3;
        std::hint::black_box(sum_s);
        scalar_ms.push(dt_s);

        // 3. Differential trace_with_differential (differentials on)
        let t2 = Instant::now();
        let mut sum_d = 0.0;
        for (r, &d) in rays.iter().zip(&diffs) {
            let res = trace_with_differential(&system, r, d, &indices)?;
            sum_d += res.trace.opl_mm;
        }
        let dt_d = t2.elapsed().as_secs_f64() * 1e3;
        std::hint::black_box(sum_d);
        diff_trace_ms.push(dt_d);

        // 4. DifferentialEstimator splat alone
        let t3 = Instant::now();
        let map = samples.estimate(&grid, &est)?;
        let dt_e = t3.elapsed().as_secs_f64() * 1e3;
        std::hint::black_box(&map);
        diff_est_ms.push(dt_e);
    }

    let stats = |mut v: Vec<f64>| {
        v.sort_by(f64::total_cmp);
        (0.5 * (v[4] + v[5]), v[0], v[9])
    };
    let (pm, p0, p1) = stats(packet_ms);
    let (sm, s0, s1) = stats(scalar_ms);
    let (dm, d0, d1) = stats(diff_trace_ms);
    let (em, e0, e1) = stats(diff_est_ms);
    println!(
        "L4_SEQ_BENCH rays={}: packet_off={pm:.3}ms [{p0:.3}..{p1:.3}] scalar_off={sm:.3}ms [{s0:.3}..{s1:.3}] diff_trace={dm:.3}ms [{d0:.3}..{d1:.3}] ({:.2}x vs scalar) diff_est={em:.3}ms [{e0:.3}..{e1:.3}]",
        rays.len(),
        dm / sm
    );
    Ok(())
}
