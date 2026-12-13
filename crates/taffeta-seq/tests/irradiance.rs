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

    // Cross has no 2-D topology: RayTubes rejects it with a clear error, while
    // Binning succeeds.
    let grid = MapGrid::new((-0.35, 0.35), (-0.35, 0.35), 10, 10)?;
    let cross = PupilPattern::cross(8);
    let res = IrradianceAnalysis::compute_with(
        &launcher,
        Field::on_axis(),
        cross,
        IrradianceSurface::Image,
        &grid,
        &RayTubes::new(),
    );
    let err = match res {
        Err(e) => e,
        Ok(_) => panic!("expected RayTubes to reject {cross:?}"),
    };
    let msg = err.to_string();
    assert!(
        msg.contains("Binning") || msg.contains("mesh"),
        "unexpected error message for {cross:?}: {msg}"
    );

    let bin = IrradianceAnalysis::compute_with(
        &launcher,
        Field::on_axis(),
        cross,
        IrradianceSurface::Image,
        &grid,
        &Binning::new(SubBin::Nearest) as &dyn Estimator,
    )?;
    assert!(bin.map.energy() > 0.8);

    // Sobol now builds a Delaunay tube mesh and works with both RayTubes and Binning.
    let sobol = PupilPattern::Sobol { points: 64, seed: 42 };
    let sobol_tubes = IrradianceAnalysis::compute_with(
        &launcher,
        Field::on_axis(),
        sobol,
        IrradianceSurface::Image,
        &grid,
        &RayTubes::new(),
    )?;
    assert!(sobol_tubes.map.energy() > 0.8);
    let sobol_bin = IrradianceAnalysis::compute_with(
        &launcher,
        Field::on_axis(),
        sobol,
        IrradianceSurface::Image,
        &grid,
        &Binning::new(SubBin::Nearest) as &dyn Estimator,
    )?;
    assert!(sobol_bin.map.energy() > 0.8);
    Ok(())
}

#[test]
fn sobol_defocused_disc_agrees_with_hexapolar_within_one_percent() -> Result<()> {
    let defocus_mm = 20.0;
    let (system, efl, r_pupil) = slow_singlet(defocus_mm)?;
    let launcher = Launcher::new(&system, lines::D)?.with_mode(AimingMode::Paraxial);

    let r_disc = r_pupil * (defocus_mm / efl);
    let grid = MapGrid::new((-0.35, 0.35), (-0.35, 0.35), 40, 40)?;

    let hex_res = IrradianceAnalysis::compute_with(
        &launcher,
        Field::on_axis(),
        PupilPattern::hexapolar(11),
        IrradianceSurface::Image,
        &grid,
        &RayTubes::new(),
    )?;

    let sobol_res = IrradianceAnalysis::compute_with(
        &launcher,
        Field::on_axis(),
        PupilPattern::Sobol { points: 512, seed: 42 },
        IrradianceSurface::Image,
        &grid,
        &RayTubes::new(),
    )?;

    let mut hex_sum = 0.0_f64;
    let mut sobol_sum = 0.0_f64;
    let mut diff_sq = 0.0_f64;
    let mut ref_sq = 0.0_f64;
    let mut count = 0_usize;
    for iy in 0..grid.ny {
        for ix in 0..grid.nx {
            let c = grid.cell_center(ix, iy);
            if c.norm() < 0.75 * r_disc {
                let hv = hex_res.map.get(ix, iy).unwrap_or(f64::NAN);
                let sv = sobol_res.map.get(ix, iy).unwrap_or(f64::NAN);
                hex_sum += hv;
                sobol_sum += sv;
                diff_sq += (sv - hv).powi(2);
                ref_sq += hv * hv;
                count += 1;
            }
        }
    }
    assert!(count > 100);
    let hex_mean = hex_sum / count as f64;
    let sobol_mean = sobol_sum / count as f64;
    let mean_rel_diff = (sobol_mean - hex_mean).abs() / hex_mean;
    let rms_rel_diff = (diff_sq / ref_sq).sqrt();
    let energy_rel_err = (sobol_res.map.energy() - sobol_res.map.energy_report.hit_energy).abs()
        / sobol_res.map.energy_report.hit_energy;

    println!(
        "SOBOL_VS_HEX points=512 hex_mean={hex_mean:.6} sobol_mean={sobol_mean:.6} mean_diff={:.4}% rms_diff={:.4}% energy_err={:.4}%",
        100.0 * mean_rel_diff,
        100.0 * rms_rel_diff,
        100.0 * energy_rel_err,
    );

    assert!(
        mean_rel_diff < 0.01,
        "512-point Sobol interior mean differed from hexapolar by {:.3}% (limit 1%)",
        100.0 * mean_rel_diff
    );
    assert!(
        rms_rel_diff < 0.01,
        "512-point Sobol interior RMS differed from hexapolar by {:.3}% (limit 1%)",
        100.0 * rms_rel_diff
    );
    assert!(
        energy_rel_err < 0.01,
        "Sobol energy closure error {:.3}% exceeds 1%",
        100.0 * energy_rel_err
    );
    assert!(!sobol_res.map.folds.warn);
    Ok(())
}

#[test]
#[ignore = "release cost measurement for L2 (~10^4 rays, 1 vs N threads, with/without uncertainty)"]
fn cost_ray_tubes_vs_trace_10k_rays() -> Result<()> {
    let (system, _efl, _r_pupil) = slow_singlet(20.0)?;
    let launcher = Launcher::new(&system, lines::D)?.with_mode(AimingMode::Paraxial);

    // 58 hexapolar rings = 1 + 3 * 58 * 59 = 10,267 rays.
    let pattern = PupilPattern::hexapolar(58);
    let grid = MapGrid::new((-0.35, 0.35), (-0.35, 0.35), 64, 64)?;
    let tubes_plain = RayTubes::new();
    let tubes_unc = RayTubes::new().with_uncertainty(true);

    let pool_1 = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .map_err(|e| taffeta_seq::SeqError::Analysis(format!("pool build failed: {e}")))?;
    let n_threads = rayon::current_num_threads();

    // Warm-up.
    let warm = IrradianceSamples::trace(&launcher, Field::on_axis(), pattern, IrradianceSurface::Image)?;
    let _ = warm.estimate(&grid, &tubes_plain)?;
    let _ = warm.estimate(&grid, &tubes_unc)?;

    let runs = 5;
    let mut trace_ms = Vec::with_capacity(runs);
    let mut est_1t_plain = Vec::with_capacity(runs);
    let mut est_nt_plain = Vec::with_capacity(runs);
    let mut est_1t_unc = Vec::with_capacity(runs);
    let mut est_nt_unc = Vec::with_capacity(runs);

    for _ in 0..runs {
        let t0 = Instant::now();
        let traced = IrradianceSamples::trace(&launcher, Field::on_axis(), pattern, IrradianceSurface::Image)?;
        trace_ms.push(t0.elapsed().as_secs_f64() * 1e3);

        let t1 = Instant::now();
        let m1 = pool_1.install(|| traced.estimate(&grid, &tubes_plain))?;
        est_1t_plain.push(t1.elapsed().as_secs_f64() * 1e3);
        assert!(m1.energy() > 0.8);

        let t2 = Instant::now();
        let m2 = traced.estimate(&grid, &tubes_plain)?;
        est_nt_plain.push(t2.elapsed().as_secs_f64() * 1e3);
        assert!(m2.energy() > 0.8);

        let t3 = Instant::now();
        let m3 = pool_1.install(|| traced.estimate(&grid, &tubes_unc))?;
        est_1t_unc.push(t3.elapsed().as_secs_f64() * 1e3);
        assert!(m3.uncertainty.is_some());

        let t4 = Instant::now();
        let m4 = traced.estimate(&grid, &tubes_unc)?;
        est_nt_unc.push(t4.elapsed().as_secs_f64() * 1e3);
        assert!(m4.uncertainty.is_some());
    }

    let stats = |v: &mut Vec<f64>| -> (f64, f64, f64) {
        v.sort_by(f64::total_cmp);
        (v[v.len() / 2], v[0], v[v.len() - 1])
    };
    let (med_tr, lo_tr, hi_tr) = stats(&mut trace_ms);
    let (med_1p, lo_1p, hi_1p) = stats(&mut est_1t_plain);
    let (med_np, lo_np, hi_np) = stats(&mut est_nt_plain);
    let (med_1u, lo_1u, hi_1u) = stats(&mut est_1t_unc);
    let (med_nu, lo_nu, hi_nu) = stats(&mut est_nt_unc);

    println!(
        "L2_COST rays={} grid={}x{} threads={} trace_ms={med_tr:.3} ({lo_tr:.3}..{hi_tr:.3})",
        pattern.count(),
        grid.nx,
        grid.ny,
        n_threads
    );
    println!(
        "L2_COST_ROW mode=plain       threads=1   est_ms={med_1p:.3} ({lo_1p:.3}..{hi_1p:.3}) ratio={:.1}%",
        100.0 * med_1p / med_tr
    );
    println!(
        "L2_COST_ROW mode=plain       threads={n_threads:<3} est_ms={med_np:.3} ({lo_np:.3}..{hi_np:.3}) ratio={:.1}%",
        100.0 * med_np / med_tr
    );
    println!(
        "L2_COST_ROW mode=uncertainty threads=1   est_ms={med_1u:.3} ({lo_1u:.3}..{hi_1u:.3}) ratio={:.1}%",
        100.0 * med_1u / med_tr
    );
    println!(
        "L2_COST_ROW mode=uncertainty threads={n_threads:<3} est_ms={med_nu:.3} ({lo_nu:.3}..{hi_nu:.3}) ratio={:.1}%",
        100.0 * med_nu / med_tr
    );
    Ok(())
}
