"""The ray-differential footprints of hero traces, against Rust.

The Rust side is `crates/taffeta/examples/python_bindings_reference.rs`, run at
test time on the same prism with the same rays. No hero number is written down
here: the roulette seeds may be derived differently in a later version.
"""

from typing import Any

import numpy as np
import pytest

import taffeta
from reference import other_thread_ticks, rust_reference, same

#: The differential launch cell area, mm².
AREA = 0.02


def scene() -> tuple[taffeta.Prism, int]:
    """The Rust `hero_scene()`."""
    glass = taffeta.presets().get("N-SF11")
    assert glass is not None
    air = taffeta.Material.constant("air", 1.0)
    section = taffeta.PrismSection.equilateral(20.0)
    prism = taffeta.PrismBuilder(glass, air, section).length_mm(20.0).build()
    detector = prism.add_detector(taffeta.Detector("prism_det", -25.0, 50.0, 50.0, tilt_y_deg=-45.0))
    return prism, detector


def bundles(count: int = 64) -> taffeta.HeroRayBatch:
    domain = taffeta.WavelengthDomain.spectral(taffeta.SpectralSource.d65())
    importance = taffeta.HeroImportance(domain, taffeta.HeroDensity.color())
    source = taffeta.StochasticSource.with_axes(
        (-18.0, 5.0, 0.0), (0.95, 0.3122499, 0.0), (0.0, 0.0, 1.0), 550.0
    ).with_wavelength(domain)
    return source.sample_hero_batch(count, 7, importance)


def eyebox(detector: int) -> taffeta.Eyebox:
    return taffeta.Eyebox.new(detector, 16, 16, (-50.0, 50.0), (-50.0, 50.0), 1, 1)


@pytest.fixture(scope="module")
def reference() -> dict[str, Any]:
    return rust_reference("hero")


def traced(name: str, prism: taffeta.Prism, rays: taffeta.HeroRayBatch) -> taffeta.HeroTraceBatch:
    """The four cases of the Rust program."""
    if name == "roulette":
        config = taffeta.TraceConfig.roulette(11)
    else:
        config = taffeta.TraceConfig.deterministic()
    tracer = taffeta.Tracer(config).with_differentials(AREA)
    if name == "terminate":
        return tracer.trace_hero(prism, rays, taffeta.HeroConfig.for_flux())
    if name == "polarized":
        return tracer.trace_hero_polarized(prism, rays, (1.0, 0.0), taffeta.HeroConfig.for_colour())
    return tracer.trace_hero(prism, rays, taffeta.HeroConfig.for_colour())


@pytest.mark.parametrize("name", ["split", "terminate", "polarized", "roulette"])
def test_footprints_and_the_map_equal_rust(name: str, reference: dict[str, Any]) -> None:
    prism, detector = scene()
    batch = traced(name, prism, bundles())
    expected = reference[name]

    footprints = batch.detector_footprints()
    hits = batch.hit_count()
    assert len(footprints) == hits > 0
    assert footprints.du.shape == footprints.dv.shape == (hits, 4, 2)
    assert footprints.folded.shape == footprints.valid.shape == (hits, 4)
    assert footprints.folded.dtype == footprints.valid.dtype == np.bool_
    actual = {
        "du": footprints.du.ravel().tolist(),
        "dv": footprints.dv.ravel().tolist(),
        "folded": footprints.folded.ravel().tolist(),
        "valid": footprints.valid.ravel().tolist(),
        "weights": batch.hit_weights().ravel().tolist(),
    }
    assert same(actual, expected["footprints"]) == 8 * hits * 2 + 4 * hits

    estimate = eyebox(detector).irradiance_map_hero_differentials(taffeta.DifferentialEstimator(), prism, batch)
    report = estimate.energy_report
    found = {
        "values": estimate.values.ravel().tolist(),
        "energy": estimate.energy,
        "peak": estimate.peak,
        "hit_energy": report.hit_energy,
        "outside_energy": report.outside_energy,
        "invalid_rays": report.invalid_rays,
    }
    assert same(found, expected["map"]) == 16 * 16 + 4
    assert estimate.values.shape == (16, 16)
    assert estimate.energy > 0.0


def test_without_differentials_there_are_no_footprints() -> None:
    prism, detector = scene()
    batch = taffeta.Tracer(taffeta.TraceConfig.deterministic()).trace_hero(prism, bundles())
    assert batch.hit_count() > 0
    footprints = batch.detector_footprints()
    assert len(footprints) == 0
    assert footprints.du.shape == (0, 4, 2)
    assert footprints.valid.shape == (0, 4)
    with pytest.raises(taffeta.WaveguideError, match="no ray differential footprint"):
        eyebox(detector).irradiance_map_hero_differentials(taffeta.DifferentialEstimator(), prism, batch)


def test_an_unknown_detector_is_refused() -> None:
    prism, _ = scene()
    batch = traced("split", prism, bundles(4))
    with pytest.raises(taffeta.WaveguideError, match="no surface with id 999"):
        eyebox(999).irradiance_map_hero_differentials(taffeta.DifferentialEstimator(), prism, batch)


def test_another_thread_runs_during_a_map() -> None:
    prism, detector = scene()
    batch = traced("split", prism, bundles(20000))
    accumulator = taffeta.Eyebox.new(detector, 1024, 1024, (-50.0, 50.0), (-50.0, 50.0), 1, 1)
    estimator = taffeta.DifferentialEstimator()
    other_thread_ticks(lambda: accumulator.irradiance_map_hero_differentials(estimator, prism, batch))
