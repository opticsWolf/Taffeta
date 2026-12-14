"""Tests for per-cell eyebox ColourMap, photometry, uncertainty and KDE in Python."""

from __future__ import annotations

import numpy as np
import pytest

import taffeta


def _free_space_cascade() -> tuple[taffeta.Cascade, int]:
    air = taffeta.Material.constant("air", 1.0)
    cascade = taffeta.CascadeBuilder(air, air, 2.0).size(20.0, 20.0).build()
    det_id = cascade.add_detector(taffeta.Detector("detector", 10.0, 20.0, 20.0))
    return cascade, det_id


def test_achromatic_d65_colour_map_and_photometry() -> None:
    cascade, det_id = _free_space_cascade()
    d65 = taffeta.SpectralSource.d65()
    domain = taffeta.WavelengthDomain.spectral(d65)
    imp = taffeta.HeroImportance(domain, taffeta.HeroDensity.color())

    source = (
        taffeta.StochasticSource((0.0, 0.0, -2.0), (0.0, 0.0, 1.0), 550.0)
        .with_pupil(taffeta.PupilDomain.rectangle(4.0, 4.0))
        .with_wavelength(domain)
        .with_sequence(taffeta.Sequence.sobol())
    )
    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())
    batch = tracer.trace_hero(
        cascade,
        source.sample_hero_batch(4096, 17, imp),
        taffeta.HeroConfig.for_colour(),
    )

    eyebox = taffeta.Eyebox.new(det_id, 4, 4, (-4.0, 4.0), (-4.0, 4.0), 1, 1)
    cal = taffeta.PhotometricCalibration(source_flux_w=2.0, solid_angle_sr=0.1)
    cfg = taffeta.ColourReportConfig(
        white=taffeta.ColourWhite.d65(),
        calibration=cal,
    )
    cmap = eyebox.colour_map_from_hero(cascade, batch, cfg)

    assert cmap.nx == 4
    assert cmap.ny == 4
    assert cmap.extent == (-4.0, 4.0, -4.0, 4.0)
    assert cmap.observer == "1931_2deg"
    assert cmap.batches is None
    assert cmap.xyz_se() is None
    assert cmap.summary_uncertainty is None

    xyz = cmap.xyz()
    xy = cmap.xy()
    uv = cmap.uv_prime()
    cct = cmap.cct_k()
    cct_valid = cmap.cct_valid()
    duv = cmap.delta_uv_prime()
    de = cmap.delta_e2000()
    lum = cmap.luminance()
    excl = cmap.excluded()
    rgb = cmap.display_rgb()

    assert xyz.shape == (4, 4, 3)
    assert xy.shape == (4, 4, 2)
    assert uv.shape == (4, 4, 2)
    assert cct.shape == (4, 4)
    assert cct_valid.shape == (4, 4)
    assert duv.shape == (4, 4)
    assert de.shape == (4, 4)
    assert lum.shape == (4, 4)
    assert excl.shape == (4, 4)
    assert rgb.shape == (4, 4, 3)

    assert not np.any(excl)
    assert np.all(cct_valid)
    assert np.all(np.abs(cct - 6504.0) < 60.0)
    assert cmap.summary.max_delta_uv_prime < 1e-3
    assert cmap.summary.max_delta_e2000 < 0.5
    assert cmap.summary.luminance_unit == "cd_m2"
    assert np.all(lum > 0.0)

    # Energy and XYZ closure (no outside hits since pupil == eyebox).
    assert abs(cmap.outside_energy) < 1e-12
    assert np.isclose(cmap.in_grid_energy + cmap.outside_energy, cmap.delivered_energy, rtol=1e-12)
    assert np.isclose(cmap.in_grid_energy, 2.0 * batch.total_delivered(), rtol=1e-12)
    assert np.isclose(
        np.sum(xyz[:, :, 1]) + cmap.outside_xyz[1],
        cmap.delivered_xyz[1],
        rtol=1e-12,
    )


def test_batched_uncertainty_and_kde_no_false_chroma() -> None:
    cascade, det_id = _free_space_cascade()
    d65 = taffeta.SpectralSource.d65()
    domain = taffeta.WavelengthDomain.spectral(d65)
    imp = taffeta.HeroImportance(domain, taffeta.HeroDensity.color())

    # Hard aperture: illuminate only left half x in [-4, 0].
    source = (
        taffeta.StochasticSource((-2.0, 0.0, -2.0), (0.0, 0.0, 1.0), 550.0)
        .with_pupil(taffeta.PupilDomain.rectangle(2.0, 4.0))
        .with_wavelength(domain)
        .with_sequence(taffeta.Sequence.sobol())
    )
    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())
    hero_cfg = taffeta.HeroConfig.for_colour()
    batches = [
        tracer.trace_hero(cascade, source.sample_hero_batch(512, 50 + b, imp), hero_cfg)
        for b in range(6)
    ]

    eyebox = taffeta.Eyebox.new(det_id, 6, 4, (-4.0, 4.0), (-4.0, 4.0), 1, 1)

    # Binned batched map has dark cells on the right and valid SE/CI arrays.
    binned_cfg = taffeta.ColourReportConfig(white=taffeta.ColourWhite.d65())
    binned = eyebox.colour_map_from_hero_batches(cascade, batches, binned_cfg)
    assert binned.batches == 6
    assert binned.t_critical_95 is not None and binned.t_critical_95 > 2.0
    assert binned.summary.excluded_cells > 0
    assert binned.summary.included_cells > 0

    xyz_se = binned.xyz_se()
    u_se = binned.u_prime_se()
    v_se = binned.v_prime_se()
    de_se = binned.delta_e2000_se()
    lum_se = binned.luminance_se()
    assert xyz_se is not None and xyz_se.shape == (4, 6, 3)
    assert u_se is not None and u_se.shape == (4, 6)
    assert v_se is not None and v_se.shape == (4, 6)
    assert de_se is not None and de_se.shape == (4, 6)
    assert lum_se is not None and lum_se.shape == (4, 6)

    su = binned.summary_uncertainty
    assert su is not None
    assert su.batches == 6
    assert su.max_delta_uv_prime.lower_95 <= su.max_delta_uv_prime.value <= su.max_delta_uv_prime.upper_95
    assert su.mean_delta_e2000.se >= 0.0

    # Shared-bandwidth KDE across the hard luminance edge produces no false chroma
    # in the edge columns (ix = 2, 3) around x = 0.
    kde_cfg = binned_cfg.with_estimator(
        taffeta.ColourEstimator.adaptive_kde(taffeta.AdaptiveKde.abramson(1.4, 0.5))
    )
    kde_map = eyebox.colour_map_from_hero_batches(cascade, batches, kde_cfg)
    assert len(kde_map.warnings) >= 1
    edge_duv = kde_map.delta_uv_prime()[:, 2:4]
    assert float(np.nanmax(edge_duv)) < 1e-3

    # delta_e2000_against returns (ny, nx) array.
    diff = kde_map.delta_e2000_against(binned)
    assert diff.shape == (4, 6)

    # Single batch fails with WaveguideError / ValueError.
    with pytest.raises(taffeta.WaveguideError):
        eyebox.colour_map_from_hero_batches(cascade, [batches[0]], binned_cfg)
