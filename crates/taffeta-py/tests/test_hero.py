"""Tests for multi-line SpectralSource and hero-wavelength tracing in Python."""

from __future__ import annotations

import numpy as np
import pytest

import taffeta


def test_spectral_source_shapes_and_discrete_sets() -> None:
    gauss = taffeta.SpectralLine.gaussian(532.0, 20.0, weight=2.0)
    split = taffeta.SpectralLine.split_gaussian(460.0, 12.0, 28.0, weight=1.0)
    skew = taffeta.SpectralLine.skew_normal(620.0, 18.0, skew=3.0, weight=1.5)
    lorentz = taffeta.SpectralLine.lorentzian(580.0, 10.0, weight=0.5, cutoff=3.0)
    tab = taffeta.SpectralLine.tabulated(
        taffeta.Spectrum([(640.0, 0.0), (655.0, 1.0), (670.0, 0.0)]),
        weight=1.0,
    )

    assert gauss.shape_kind() == "gaussian"
    assert split.shape_kind() == "split_gaussian"
    assert skew.shape_kind() == "skew_normal"
    assert lorentz.shape_kind() == "lorentzian"
    assert tab.shape_kind() == "tabulated"

    # SplitGaussian keeps peak at centre_nm.
    split_src = taffeta.SpectralSource.single(split)
    peak = split_src.pdf(460.0)
    assert split_src.pdf(458.0) < peak
    assert split_src.pdf(462.0) < peak

    # Multi-line discrete sets sum to 1 and match continuous mean/variance.
    src = taffeta.SpectralSource([gauss, split, skew, lorentz, tab])
    assert len(src) == 5
    assert np.isclose(np.sum(src.normalized_weights()), 1.0, atol=1e-14)

    cont_mean = src.mean_wavelength_nm()
    cont_var = src.variance_nm2()

    for spacing in ("equal_power", "wavelength", "wavenumber"):
        wls, ws = src.discrete_samples(spacing=spacing, total=250)
        assert wls.shape == (250,)
        assert ws.shape == (250,)
        assert np.isclose(np.sum(ws), 1.0, atol=1e-13)
        disc_mean = float(np.sum(wls * ws))
        disc_var = float(np.sum(((wls - disc_mean) ** 2) * ws))
        assert abs(disc_mean - cont_mean) < 0.05
        assert abs(disc_var - cont_var) / cont_var < 0.02

    wls_pl, ws_pl = src.discrete_samples(spacing="equal_power", per_line=[4, 4, 4, 4, 4])
    assert wls_pl.shape == (20,)
    assert np.isclose(np.sum(ws_pl), 1.0, atol=1e-13)


def test_visible_pdf_round_trip_from_python() -> None:
    for u in (0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0):
        wl, inv_pdf = taffeta.sample_visible_wavelengths(u)
        u_back = taffeta.visible_wavelengths_cdf(wl)
        assert abs(u_back - u) < 1e-11
        p = taffeta.visible_wavelengths_pdf(wl)
        assert abs(p * inv_pdf - 1.0) < 1e-13


def test_d65_xy_from_python_with_256x4_hero() -> None:
    # Lossless non-dispersive air-to-air cascade + detector.
    air = taffeta.Material.constant("air", 1.0)
    cascade = taffeta.CascadeBuilder(air, air, 2.0).size(10.0, 10.0).build()
    det = taffeta.Detector("detector", 8.0, 10.0, 10.0)
    det_id = cascade.add_detector(det)

    d65 = taffeta.SpectralSource.d65()
    domain = taffeta.WavelengthDomain.spectral(d65)
    assert domain.kind() == "spectral"

    imp = taffeta.HeroImportance(domain, taffeta.HeroDensity.color())
    source = (
        taffeta.StochasticSource((0.0, 0.0, -2.0), (0.0, 0.0, 1.0), 550.0)
        .with_wavelength(domain)
        .with_sequence(taffeta.Sequence.sobol())
    )
    batch = source.sample_hero_batch(256, 42, imp)
    assert len(batch) == 256
    assert batch.wavelengths_nm().shape == (256, 4)
    assert batch.weights().shape == (256, 4)

    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())
    traced = tracer.trace_hero(cascade, batch, taffeta.HeroConfig.for_colour())
    assert traced.terminations() == 0
    assert traced.hit_count() == 256
    assert traced.hit_wavelengths_nm().shape == (256, 4)
    assert traced.hit_weights().shape == (256, 4)
    assert traced.hit_points().shape == (256, 3)

    x, y = taffeta.cie_xy(traced.total_xyz())
    assert abs(x - 0.3127) < 1e-4, f"D65 x = {x:.6f}"
    assert abs(y - 0.3290) < 1e-4, f"D65 y = {y:.6f}"

    eyebox = taffeta.Eyebox.new(det_id, 4, 4, (-10.0, 10.0), (-10.0, 10.0), 1, 1)
    xyz_map = eyebox.xyz_map_from_hero(cascade, traced)
    assert xyz_map.shape == (4, 4, 3)
    map_x, map_y = taffeta.cie_xy(
        (float(np.sum(xyz_map[:, :, 0])), float(np.sum(xyz_map[:, :, 1])), float(np.sum(xyz_map[:, :, 2])))
    )
    assert abs(map_x - 0.3127) < 1e-4
    assert abs(map_y - 0.3290) < 1e-4


def test_hero_prism_terminate_and_split_and_polarized() -> None:
    glass = taffeta.presets().get("N-SF11")
    assert glass is not None
    air = taffeta.Material.constant("air", 1.0)
    section = taffeta.PrismSection.equilateral(20.0)
    prism = taffeta.PrismBuilder(glass, air, section).length_mm(20.0).build()
    det_id = prism.add_detector(
        taffeta.Detector("prism_det", -25.0, 50.0, 50.0, tilt_y_deg=-45.0)
    )

    domain = taffeta.WavelengthDomain.spectral(taffeta.SpectralSource.d65())
    imp = taffeta.HeroImportance(domain, taffeta.HeroDensity.color())
    source = (
        taffeta.StochasticSource.with_axes((-18.0, 5.0, 0.0), (0.95, 0.3122499, 0.0), (0.0, 0.0, 1.0), 550.0)
        .with_wavelength(domain)
    )
    batch = source.sample_hero_batch(64, 7, imp)
    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())

    res_split = tracer.trace_hero(prism, batch, taffeta.HeroConfig.for_colour())
    res_term = tracer.trace_hero(prism, batch, taffeta.HeroConfig.for_flux())
    res_pol = tracer.trace_hero_polarized(prism, batch, (1.0, 0.0), taffeta.HeroConfig.for_colour())

    assert res_split.terminations() > 0
    assert res_split.splits() > 0
    assert res_term.terminations() > 0
    assert res_term.splits() == 0
    assert res_pol.total_delivered() > 0.0

    eyebox = taffeta.Eyebox.new(det_id, 2, 4, (-50.0, 50.0), (-50.0, 50.0), 1, 1)
    xyz_map = eyebox.xyz_map_from_hero(prism, res_split)
    assert xyz_map.shape == (4, 2, 3)
    assert float(np.sum(xyz_map[:, :, 1])) > 0.0

    with pytest.raises(ValueError):
        taffeta.HeroConfig.for_colour().with_policy("unknown")
