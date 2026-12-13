//! Sequential optical tests and cost benchmark for `taffeta_seq::analysis::irradiance`.

use std::f64::consts::PI;
use std::sync::Arc;
use std::time::Instant;

use taffeta_core::irradiance::{Binning, Estimator, MapGrid, RayTubes, SubBin};
use taffeta_core::material::{Constant, MaterialLibrary};
use taffeta_core::types::lines;
use taffeta_seq::Result;
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::{
    DEFAULT_AUTO_GRID_PADDING, IrradianceAnalysis, IrradianceSamples, IrradianceSurface, PupilPattern,
};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::Field;
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::system::ResolvedSystem;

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
fn defocused_disc_matches_analytic_irradiance_and_beats_binning_noise() -> Result<()> {
    let defocus_mm = 20.0;
    let (system, efl, r_pupil) = slow_singlet(defocus_mm)?;
    let launcher = Launcher::new(&system, lines::D)?.with_mode(AimingMode::Paraxial);

    // 11 hexapolar rings = 397 rays.
    let pattern = PupilPattern::hexapolar(11);
    let traced = IrradianceSamples::trace(&launcher, Field::on_axis(), pattern, IrradianceSurface::Image)?;

    // Analytic disc radius and interior irradiance:
    // At normal incidence on two n=1.5 interfaces, T_Fresnel = (1 - 0.04)^2 = 0.9216.
    let r_disc = r_pupil * (defocus_mm / efl);
    let t_normal = (1.0_f64 - ((1.5_f64 - 1.0) / (1.5_f64 + 1.0)).powi(2)).powi(2);
    let analytic = t_normal / (PI * r_disc * r_disc);

    // Grid covering ±0.35 mm at 40×40 resolution (cell size 0.0175 mm).
    let grid = MapGrid::new((-0.35, 0.35), (-0.35, 0.35), 40, 40)?;
    let tube_map = traced.estimate(&grid, &RayTubes::new())?;
    let bin_map = traced.estimate(&grid, &Binning::cloud_in_cell())?;

    // Collect cell centres well inside the defocused disc (r < 0.75 * r_disc).
    let mut tube_vals = Vec::new();
    let mut bin_vals = Vec::new();
    for iy in 0..grid.ny {
        for ix in 0..grid.nx {
            let c = grid.cell_center(ix, iy);
            if c.norm() < 0.75 * r_disc {
                tube_vals.push(tube_map.get(ix, iy).unwrap_or(f64::NAN));
                bin_vals.push(bin_map.get(ix, iy).unwrap_or(f64::NAN));
            }
        }
    }
    assert!(tube_vals.len() > 100);

    let tube_mean = tube_vals.iter().sum::<f64>() / tube_vals.len() as f64;
    let tube_max_rel = tube_vals
        .iter()
        .map(|&v| (v - analytic).abs() / analytic)
        .fold(0.0_f64, f64::max);
    let tube_rms_rel = (tube_vals
        .iter()
        .map(|&v| ((v - analytic) / analytic).powi(2))
        .sum::<f64>()
        / tube_vals.len() as f64)
        .sqrt();

    let bin_rms_rel = (bin_vals
        .iter()
        .map(|&v| ((v - analytic) / analytic).powi(2))
        .sum::<f64>()
        / bin_vals.len() as f64)
        .sqrt();

    assert!(
        (tube_mean - analytic).abs() / analytic < 0.01,
        "tube mean {tube_mean:.6} vs analytic {analytic:.6} (max_rel={tube_max_rel:.4})"
    );
    assert!(
        tube_max_rel < 0.01,
        "tube interior max relative error {tube_max_rel:.4} exceeds 1%"
    );
    // At ~400 rays on a 40×40 grid, binning has far higher RMS noise than tubes.
    assert!(
        bin_rms_rel > 5.0 * tube_rms_rel,
        "expected binning noise ({bin_rms_rel:.4}) >> tube error ({tube_rms_rel:.4})"
    );

    // Energy closure on the lens: tube_energy + margin_energy equals hit_energy within 1%.
    let energy_rel_err =
        (tube_map.energy() - tube_map.energy_report.hit_energy).abs() / tube_map.energy_report.hit_energy;
    println!(
        "DEFOCUSED_DISC analytic={analytic:.6} tube_mean={tube_mean:.6} tube_mean_err={:.4}% tube_max_err={:.4}% tube_rms={:.4}% bin_rms={:.4}% energy_err={:.6}%",
        100.0 * (tube_mean - analytic).abs() / analytic,
        100.0 * tube_max_rel,
        100.0 * tube_rms_rel,
        100.0 * bin_rms_rel,
        100.0 * energy_rel_err,
    );
    assert!(
        energy_rel_err < 0.01,
        "lens energy closure error {energy_rel_err:.6} exceeds 1%"
    );
    assert!(!tube_map.folds.warn);
    Ok(())
}

#[test]
fn tubes_at_400_rays_agree_with_dense_cloud_in_cell_binning() -> Result<()> {
    let defocus_mm = 20.0;
    let (system, efl, r_pupil) = slow_singlet(defocus_mm)?;
    let launcher = Launcher::new(&system, lines::D)?.with_mode(AimingMode::Paraxial);

    let r_disc = r_pupil * (defocus_mm / efl);
    // 25×25 grid over ±0.35 mm (~250+ dense rays per cell inside the disc).
    let grid = MapGrid::new((-0.35, 0.35), (-0.35, 0.35), 25, 25)?;

    // Tubes: 11 rings = 397 rays.
    let tube_res = IrradianceAnalysis::compute_with(
        &launcher,
        Field::on_axis(),
        PupilPattern::hexapolar(11),
        IrradianceSurface::Image,
        &grid,
        &RayTubes::new(),
    )?;

    // Dense CloudInCell binning: 182 hexapolar rings = 99,919 rays.
    let bin_res = IrradianceAnalysis::compute_with(
        &launcher,
        Field::on_axis(),
        PupilPattern::hexapolar(182),
        IrradianceSurface::Image,
        &grid,
        &Binning::cloud_in_cell(),
    )?;

    let mut diff_sq = 0.0;
    let mut ref_sq = 0.0;
    let mut count = 0;
    for iy in 0..grid.ny {
        for ix in 0..grid.nx {
            let c = grid.cell_center(ix, iy);
            if c.norm() < 0.70 * r_disc {
                let tv = tube_res.map.get(ix, iy).unwrap_or(f64::NAN);
                let bv = bin_res.map.get(ix, iy).unwrap_or(f64::NAN);
                diff_sq += (tv - bv).powi(2);
                ref_sq += bv * bv;
                count += 1;
            }
        }
    }
    assert!(count > 40);
    let rms_rel = (diff_sq / ref_sq).sqrt();
    println!("TUBES_VS_DENSE_BINNING cells={count} rms_rel={:.4}%", 100.0 * rms_rel);
    assert!(
        rms_rel < 0.02,
        "400-ray tubes vs 100k-ray CloudInCell binning interior RMS diff {rms_rel:.4} exceeds 2%"
    );
    Ok(())
}

#[test]
fn vignetting_aperture_keeps_clipped_region_dark() -> Result<()> {
    let mut catalogue = MaterialLibrary::new();
    catalogue.insert(Arc::new(Constant::real("glass", 1.5)));

    // Slow singlet with an annular baffle 5 mm behind the lens that blocks the
    // central r < 2.0 mm core (so a naive hit triangulation would bridge light
    // across the central shadow, whereas ray tubes tear and keep it dark).
    let mut seq = SystemBuilder::new()
        .row(Row::new(100.0, 2.0).glass("glass").semi_diameter(5.0))
        .row(Row::new(0.0, 5.0).semi_diameter(5.0))
        .row(Row::new(0.0, 0.0).semi_diameter(5.0))
        .build(&catalogue)?
        .with_stop(0)?
        .with_image_plane(203.6667, Some(5.0))?;
    seq.surfaces[2].surface = seq.surfaces[2]
        .surface
        .clone()
        .with_aperture(taffeta_core::Aperture::annular(2.0, 5.0));
    let system = seq.resolve()?;

    let launcher = Launcher::new(&system, lines::D)?;
    let grid = MapGrid::new((-0.35, 0.35), (-0.35, 0.35), 40, 40)?;

    let res = IrradianceAnalysis::compute_with(
        &launcher,
        Field::on_axis(),
        PupilPattern::rectangular(31, 31),
        IrradianceSurface::Image,
        &grid,
        &RayTubes::new(),
    )?;

    // At 10 mm behind focus, the annular beam maps r in [2.0, 5.0] mm to
    // roughly r_det in [0.10, 0.25] mm. Inside the central shadow (r_det < 0.06),
    // every cell must be strictly 0.0; inside the lit ring (0.14 < r_det < 0.21),
    // every cell must be bright.
    let mut dark_checked = 0;
    let mut lit_checked = 0;
    for iy in 0..grid.ny {
        for ix in 0..grid.nx {
            let r = grid.cell_center(ix, iy).norm();
            let v = res.map.get(ix, iy).unwrap_or(f64::NAN);
            if r < 0.06 {
                assert_eq!(v, 0.0, "clipped central shadow at r={r:.3} leaked light: {v}");
                dark_checked += 1;
            }
            if r > 0.14 && r < 0.21 {
                assert!(v > 1.0, "lit ring at r={r:.3} should be bright, got {v}");
                lit_checked += 1;
            }
        }
    }
    assert!(dark_checked > 10);
    assert!(lit_checked > 40);
    Ok(())
}

#[test]
fn intermediate_surface_auto_grid_and_pattern_errors() -> Result<()> {
    let (system, _efl, _r_pupil) = slow_singlet(20.0)?;
    let launcher = Launcher::new(&system, lines::D)?;

    // Intermediate surface (back face of singlet, index 1) with auto-sized grid.
    let auto = IrradianceAnalysis::compute_auto_with(
        &launcher,
        Field::on_axis(),
        PupilPattern::hexapolar(6),
        IrradianceSurface::Index(1),
        20,
        20,
        DEFAULT_AUTO_GRID_PADDING,
        &RayTubes::new(),
    )?;
    assert_eq!(auto.surface, 1);
    assert!(auto.map.energy() > 0.8);

    // Cross and Sobol return clear errors for RayTubes, and succeed with Binning.
    let grid = MapGrid::new((-0.35, 0.35), (-0.35, 0.35), 10, 10)?;
    for pattern in [PupilPattern::cross(8), PupilPattern::Sobol { points: 64, seed: 42 }] {
        let res = IrradianceAnalysis::compute_with(
            &launcher,
            Field::on_axis(),
            pattern,
            IrradianceSurface::Image,
            &grid,
            &RayTubes::new(),
        );
        let err = match res {
            Err(e) => e,
            Ok(_) => panic!("expected RayTubes to reject {pattern:?}"),
        };
        let msg = err.to_string();
        assert!(
            msg.contains("Binning") || msg.contains("mesh"),
            "unexpected error message for {pattern:?}: {msg}"
        );

        let bin = IrradianceAnalysis::compute_with(
            &launcher,
            Field::on_axis(),
            pattern,
            IrradianceSurface::Image,
            &grid,
            &Binning::new(SubBin::Nearest) as &dyn Estimator,
        )?;
        assert!(bin.map.energy() > 0.8);
    }
    Ok(())
}

#[test]
#[ignore = "release cost measurement for L1 (~10^4 rays)"]
fn cost_ray_tubes_vs_trace_10k_rays() -> Result<()> {
    let (system, _efl, _r_pupil) = slow_singlet(20.0)?;
    let launcher = Launcher::new(&system, lines::D)?.with_mode(AimingMode::Paraxial);

    // 58 hexapolar rings = 1 + 3 * 58 * 59 = 10,267 rays.
    let pattern = PupilPattern::hexapolar(58);
    let grid = MapGrid::new((-0.35, 0.35), (-0.35, 0.35), 64, 64)?;
    let tubes = RayTubes::new();

    // Warm-up.
    let warm = IrradianceSamples::trace(&launcher, Field::on_axis(), pattern, IrradianceSurface::Image)?;
    let _ = warm.estimate(&grid, &tubes)?;

    let runs = 5;
    let mut trace_ms = Vec::with_capacity(runs);
    let mut est_ms = Vec::with_capacity(runs);
    for _ in 0..runs {
        let t0 = Instant::now();
        let traced = IrradianceSamples::trace(&launcher, Field::on_axis(), pattern, IrradianceSurface::Image)?;
        let dt_trace = t0.elapsed().as_secs_f64() * 1e3;

        let t1 = Instant::now();
        let map = traced.estimate(&grid, &tubes)?;
        let dt_est = t1.elapsed().as_secs_f64() * 1e3;
        assert!(map.energy() > 0.8);

        trace_ms.push(dt_trace);
        est_ms.push(dt_est);
    }
    trace_ms.sort_by(f64::total_cmp);
    est_ms.sort_by(f64::total_cmp);
    let med_trace = trace_ms[runs / 2];
    let med_est = est_ms[runs / 2];
    let pct = 100.0 * med_est / med_trace;
    println!(
        "L1_COST rays={} grid={}x{} trace_ms={:.3} ({:.3}..{:.3}) estimate_ms={:.3} ({:.3}..{:.3}) ratio={:.1}%",
        pattern.count(),
        grid.nx,
        grid.ny,
        med_trace,
        trace_ms[0],
        trace_ms[runs - 1],
        med_est,
        est_ms[0],
        est_ms[runs - 1],
        pct
    );
    Ok(())
}
