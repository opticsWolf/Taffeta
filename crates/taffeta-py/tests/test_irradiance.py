"""Numerical tests for L1-L5 irradiance estimators, M2 control variates, and M3 weight windows."""

from __future__ import annotations

import math

import numpy as np
import pytest

import taffeta


def _analytic_gaussian(x: np.ndarray, y: np.ndarray, cx: float = 1.0, cy: float = 0.0, sigma: float = 2.0) -> np.ndarray:
    inv_2s2 = 0.5 / (sigma * sigma)
    norm = 1.0 / (2.0 * math.pi * sigma * sigma)
    result: np.ndarray = norm * np.exp(-((x - cx) ** 2 + (y - cy) ** 2) * inv_2s2)
    return result


def test_gaussian_kde_accuracy_energy_closure_and_lower_bound() -> None:
    """Adaptive KDE beats Opossum's fixed Silverman (33/17/7%) and closes energy to 1e-12."""
    sigma = 2.0
    cx, cy = 1.0, 0.0
    peak_true = 1.0 / (2.0 * math.pi * sigma * sigma)
    grid = taffeta.MapGrid((-7.125, 9.125), (-8.125, 8.125), 65, 65)

    rng = np.random.default_rng(12345)
    n_hits = 10_000
    pts = rng.normal(loc=(cx, cy), scale=sigma, size=(n_hits, 2))
    energies = np.full(n_hits, 1.0 / n_hits, dtype=np.float64)

    for est in [taffeta.AdaptiveKde.knn(), taffeta.AdaptiveKde.abramson()]:
        m = est.estimate_points(grid, pts, energies)
        assert m.values.shape == (65, 65)
        assert m.extent == (-7.125, 9.125, -8.125, 8.125)
        assert m.uncertainty is None
        assert m.corrected_values is None
        assert m.peak_is_lower_bound is True
        assert any("lower bound" in w for w in m.warnings)

        # Peak error at 10^4 hits must beat Opossum's 7% fixed-Silverman error.
        peak_err = abs(m.peak - peak_true) / peak_true
        assert peak_err < 0.06, f"{est}: peak_err={peak_err:.4f} >= 6%"

        # Energy closure to 1e-12.
        er = m.energy_report
        total = m.energy + er.outside_energy
        assert abs(total - er.hit_energy) / er.hit_energy < 1e-12


def test_progressive_kde_converges_and_closes_energy() -> None:
    """ProgressiveKde (Hachisuka et al. 2008) shrinks bandwidth and lowers RMS across passes."""
    sigma = 2.0
    cx, cy = 1.0, 0.0
    peak_true = 1.0 / (2.0 * math.pi * sigma * sigma)
    grid = taffeta.MapGrid((-7.125, 9.125), (-8.125, 8.125), 65, 65)

    xs = np.linspace(-7.125 + 0.125, 9.125 - 0.125, 65)
    ys = np.linspace(-8.125 + 0.125, 8.125 - 0.125, 65)
    xx, yy = np.meshgrid(xs, ys)
    exact = _analytic_gaussian(xx, yy, cx, cy, sigma)
    mask = np.hypot(xx - cx, yy - cy) <= 3.0 * sigma

    rng = np.random.default_rng(777)
    prog = taffeta.ProgressiveKde(grid, taffeta.AdaptiveKde.knn(), alpha=0.7)

    rms_1 = 0.0
    rms_16 = 0.0
    for p in range(1, 17):
        pts = rng.normal(loc=(cx, cy), scale=sigma, size=(1_000, 2))
        energies = np.full(1_000, 1.0 / 1_000, dtype=np.float64)
        prog.push_points(pts, energies)
        if p == 1:
            m1 = prog.current_map()
            rms_1 = float(np.sqrt(np.mean((m1.values[mask] - exact[mask]) ** 2))) / peak_true
        if p == 16:
            m16 = prog.current_map()
            rms_16 = float(np.sqrt(np.mean((m16.values[mask] - exact[mask]) ** 2))) / peak_true
            assert m16.peak_is_lower_bound is True
            er = m16.energy_report
            assert abs(m16.energy + er.outside_energy - er.hit_energy) / er.hit_energy < 1e-12

    assert prog.passes == 16
    assert prog.next_bandwidth_scale < 0.70
    assert rms_16 < 0.65 * rms_1, f"RMS did not drop enough: 1-pass={rms_1:.4f}, 16-pass={rms_16:.4f}"


def test_ray_tubes_with_uncertainty_on_gaussian() -> None:
    """RayTubes with uncertainty closes most of the Gaussian peak gap."""
    sigma = 2.0
    cx, cy = 1.0, 0.0
    peak_true = 1.0 / (2.0 * math.pi * sigma * sigma)
    grid = taffeta.MapGrid((-7.125, 9.125), (-8.125, 8.125), 65, 65)

    n_side = 32
    coords = np.linspace(-8.0, 8.0, n_side)
    h = float(coords[1] - coords[0])
    xx, yy = np.meshgrid(coords, coords)
    src = np.column_stack([xx.ravel(), yy.ravel()])
    # Interior Voronoi area h^2; edge cells have half/quarter area (exact for uniform grid).
    wx = np.full(n_side, h)
    wx[0] = wx[-1] = 0.5 * h
    wy = np.full(n_side, h)
    wy[0] = wy[-1] = 0.5 * h
    areas = np.outer(wy, wx).ravel()
    energies = _analytic_gaussian(src[:, 0], src[:, 1], cx, cy, sigma) * areas

    m = taffeta.RayTubes(compute_uncertainty=True).estimate_rectangular(
        grid, src, src, energies, n_side, n_side
    )
    assert m.uncertainty is not None
    assert m.corrected_values is not None
    assert m.peak_uncertainty is not None
    assert m.peak_is_lower_bound is False

    raw_gap = abs(m.peak - peak_true)
    corr_peak = float(np.max(m.corrected_values))
    corr_gap = abs(corr_peak - peak_true)
    assert corr_gap < 0.30 * raw_gap, f"uncertainty closed too little: raw={raw_gap:.6e}, corr={corr_gap:.6e}"


def test_waveguide_tubes_vs_differentials_and_batches() -> None:
    """Waveguide Eyebox.irradiance_map agrees between RayTubes and DifferentialEstimator."""
    glass = taffeta.Material.constant("glass", 1.8)
    air = taffeta.Material.constant("air", 1.0)
    plate = (
        taffeta.SlabBuilder(glass, air, 1.0)
        .size(12.0, 4.0)
        .region(
            taffeta.Face.bottom(),
            taffeta.GratingSpec(
                taffeta.Aperture.rectangular(1.0, 3.0).decentered(1.0, 0.0),
                380e-6,
                0.0,
                [(1, 1.0)],
            ),
        )
        .region(
            taffeta.Face.top(),
            taffeta.GratingSpec(
                taffeta.Aperture.rectangular(5.0, 3.0).decentered(7.0, 0.0),
                380e-6,
                0.0,
                [(-1, 0.3)],
            ),
        )
        .walls(taffeta.EdgeWalls.open())
        .build()
    )
    eye_id = plate.add_detector(taffeta.Detector("eye", 5.0, 5.0, 3.0, center_x_mm=7.0))
    source = (
        taffeta.SourceGrid((1.0, 0.0, -5.0), (0.0, 0.0, 1.0), [532.0])
        .with_pupil(taffeta.PupilGrid.square(0.4, 0.4, 11, 11))
    )
    eyebox = taffeta.Eyebox.from_source(eye_id, source, 60, 36, 5.0, 3.0)

    cfg = taffeta.TraceConfig.deterministic()
    batch = taffeta.Tracer(cfg).trace_source(plate, source)
    # Non-unit PupilGrid (0.8 x 0.8 mm, 11x11 -> cell_area ~ 0.0064 mm^2 != 1.0):
    # with_differentials() derives the launch cell area from source.pupil automatically.
    diff_batch = taffeta.Tracer(cfg).with_differentials().trace_source(plate, source)

    tube_map = eyebox.irradiance_map(taffeta.RayTubes(), plate, source, batch)
    diff_map = eyebox.irradiance_map(taffeta.DifferentialEstimator(), plate, source, diff_batch)
    bin_map = eyebox.irradiance_map(taffeta.Binning.cloud_in_cell(), plate, source, batch)
    kde_map = eyebox.irradiance_map(taffeta.AdaptiveKde.knn(), plate, source, batch)

    # All four estimators conserve total energy to < 1e-12 (tubes may have small corner mitre diff).
    for name, m in [("diff", diff_map), ("bin", bin_map), ("kde", kde_map)]:
        er = m.energy_report
        assert abs(m.energy + er.outside_energy - er.hit_energy) / er.hit_energy < 1e-12, name

    # Tubes and Differentials must agree in total energy, peak, and absolute interior irradiance.
    assert abs(tube_map.energy - diff_map.energy) / tube_map.energy < 0.01
    assert abs(diff_map.peak - tube_map.peak) / tube_map.peak < 0.02
    # Interior cells (where all 4 cardinal neighbours are also lit) avoid step-edge smoothing.
    lit = tube_map.values > 0.5 * tube_map.peak
    interior = np.zeros_like(lit)
    interior[1:-1, 1:-1] = lit[1:-1, 1:-1] & lit[:-2, 1:-1] & lit[2:, 1:-1] & lit[1:-1, :-2] & lit[1:-1, 2:]
    assert int(np.sum(interior)) >= 6
    rel_interior = float(
        np.sqrt(np.mean((diff_map.values[interior] - tube_map.values[interior]) ** 2)) / tube_map.peak
    )
    assert rel_interior < 0.02, f"absolute interior irradiance differed from tubes: {rel_interior:.4f}"
    assert tube_map.sheets.sheet_count >= 1
    assert tube_map.sheets.live_tubes > 0
    assert diff_map.energy_report.invalid_rays == 0

    # Raw ray batch with_differentials() without cell_area_mm2 must refuse rather than guess 1.0 mm^2.
    stoch = (
        taffeta.StochasticSource((1.0, 0.0, -5.0), (0.0, 0.0, 1.0), 532.0)
        .with_pupil(taffeta.PupilDomain.rectangle(0.4, 0.4))
        .with_sequence(taffeta.Sequence.sobol())
    )
    with pytest.raises(ValueError, match="cell_area_mm2"):
        taffeta.Tracer(cfg).with_differentials().trace_rays(plate, stoch.sample_batch(16, 1))

    # Uniformity & pupil sweep helpers work on IrradianceMap.
    unif = taffeta.Uniformity.from_irradiance(tube_map)
    assert unif.occupied > 0
    p0 = taffeta.pupil_power_from_map(tube_map, (0.0, 0.0), 1.0)
    sweep = taffeta.pupil_sweep_from_map(tube_map, [(-1.0, 0.0), (0.0, 0.0), (1.0, 0.0)], 1.0)
    assert sweep.shape == (3,)
    assert abs(float(sweep[1]) - p0) < 1e-12

    # Stochastic differential batches + 95% Student-t CI (with explicit cell_area_mm2).
    stoch_cell_area = (0.8 * 0.8) / 64.0
    batches = []
    for b in range(6):
        rb = stoch.sample_batch(64, 100 + b)
        tr = taffeta.Tracer(taffeta.TraceConfig.eyebox_aware(200 + b, eye_id)).with_differentials(
            stoch_cell_area
        )
        batches.append(tr.trace_rays(plate, rb))
    est_ci = eyebox.irradiance_map_batches(taffeta.DifferentialEstimator(), plate, batches)
    assert est_ci.batches == 6
    assert est_ci.se.shape == (36, 60)
    assert est_ci.ci_half_width.shape == (36, 60)
    assert est_ci.t_critical > 2.0
    assert est_ci.mean.energy > 0.0


def test_weight_window_m3_and_control_variates_m2() -> None:
    """M3 WeightWindowConfig and M2 ControlMap + trace_to_target_sampled_cv run and conserve/converge."""
    glass = taffeta.Material.constant("glass", 1.8)
    air = taffeta.Material.constant("air", 1.0)
    plate = (
        taffeta.SlabBuilder(glass, air, 1.0)
        .size(12.0, 4.0)
        .region(
            taffeta.Face.bottom(),
            taffeta.GratingSpec(
                taffeta.Aperture.rectangular(1.0, 3.0).decentered(1.0, 0.0),
                380e-6,
                0.0,
                [(1, 1.0)],
            ),
        )
        .region(
            taffeta.Face.top(),
            taffeta.GratingSpec(
                taffeta.Aperture.rectangular(5.0, 3.0).decentered(7.0, 0.0),
                380e-6,
                0.0,
                [(-1, 0.3)],
            ),
        )
        .walls(taffeta.EdgeWalls.open())
        .build()
    )
    eye_id = plate.add_detector(taffeta.Detector("eye", 5.0, 5.0, 3.0, center_x_mm=7.0))

    # M3 WeightWindowConfig from RouletteGuide.
    guide = taffeta.RouletteGuide(len(plate))
    guide.set_score(0, "total_internal_reflection", True, 0.7, 0.8)
    guide.set_score(1, "reflected", False, 0.7, 0.5)
    ww = taffeta.WeightWindowConfig.from_guide(guide, window_size=50.0, max_splits=8, min_survival=0.1)
    assert ww.window_size == pytest.approx(50.0)
    assert ww.max_splits == 8

    stoch = (
        taffeta.StochasticSource((1.0, 0.0, -5.0), (0.0, 0.0, 1.0), 532.0)
        .with_pupil(taffeta.PupilDomain.rectangle(0.4, 0.4))
        .with_sequence(taffeta.Sequence.sobol())
    )
    rb = stoch.sample_batch(64, 1)
    tr_ww = taffeta.Tracer(taffeta.TraceConfig.eyebox_aware(42, eye_id)).with_weight_window(ww)
    ww_batch = tr_ww.trace_rays(plate, rb)
    assert ww_batch.closes(1e-10)

    # M2 ControlMap + trace_to_target_sampled_cv.
    eyebox = taffeta.Eyebox.new(eye_id, 6, 3, (-5.0, 5.0), (-3.0, 3.0), 1, 1)
    # Build a deterministic scalar control map matching the same eyebox grid.
    source = (
        taffeta.SourceGrid((1.0, 0.0, -5.0), (0.0, 0.0, 1.0), [532.0])
        .with_pupil(taffeta.PupilGrid.square(0.4, 0.4, 9, 9))
    )
    det_batch = taffeta.Tracer(taffeta.TraceConfig.deterministic()).trace_source(plate, source)
    det_eye = taffeta.Eyebox.from_source(eye_id, source, 6, 3, 5.0, 3.0)
    det_eye.accumulate(plate, det_batch)
    ctrl_vals = det_eye.map(0, 0) / det_eye.launched(0, 0)
    ctrl = taffeta.ControlMap.from_bins(ctrl_vals, taffeta.SubBin.nearest())
    assert ctrl.values.shape == (3, 6)
    assert ctrl.total > 0.0

    target = taffeta.TargetError.sampled(0.10).with_batch_rays(32).with_min_batches(4).with_max_rays(1024)
    tr_cv = taffeta.Tracer(taffeta.TraceConfig.eyebox_aware(99, eye_id))
    cv_res = tr_cv.trace_to_target_sampled_cv(
        plate, stoch, eyebox, target, ctrl, jones=(1.0, 0.0), coeff=taffeta.CvCoefficient.unit()
    )
    assert cv_res.map.shape == (3, 6)
    assert cv_res.batches >= 4
    assert cv_res.efficiency > 0.0
    assert cv_res.variance_ratio.efficiency > 0.0
