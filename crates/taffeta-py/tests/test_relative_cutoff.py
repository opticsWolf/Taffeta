"""The energy cutoff measured against the launch weight.

The physics is checked in Rust
(`crates/taffeta-waveguide/tests/relative_cutoff.rs`). Here the setting is
shown to reach a hero trace: with it, the delivered share of a prism does not
depend on the source power.
"""

import pytest

import taffeta

#: A cutoff coarse enough that the prism's few-percent reflections reach it.
CUTOFF = 0.02


def scene() -> taffeta.Prism:
    glass = taffeta.presets().get("N-SF11")
    assert glass is not None
    air = taffeta.Material.constant("air", 1.0)
    section = taffeta.PrismSection.equilateral(20.0)
    prism = taffeta.PrismBuilder(glass, air, section).length_mm(20.0).build()
    prism.add_detector(taffeta.Detector("prism_det", -25.0, 50.0, 50.0, tilt_y_deg=-45.0))
    return prism


def share(config: taffeta.TraceConfig, flux: float) -> float:
    """The delivered share of 64 hero bundles carrying `flux` together."""
    domain = taffeta.WavelengthDomain.spectral(taffeta.SpectralSource.d65())
    importance = taffeta.HeroImportance(domain, taffeta.HeroDensity.color())
    source = (
        taffeta.StochasticSource.with_axes((-18.0, 5.0, 0.0), (0.95, 0.3122499, 0.0), (0.0, 0.0, 1.0), 550.0)
        .with_wavelength(domain)
        .with_total_flux(flux)
    )
    rays = source.sample_hero_batch(64, 7, importance)
    result = taffeta.Tracer(config).trace_hero(scene(), rays, taffeta.HeroConfig.for_colour())
    return result.total_delivered() / flux


def test_the_default_is_absolute() -> None:
    config = taffeta.TraceConfig.deterministic()
    assert config.cutoff_reference == "absolute"
    relative = config.with_relative_cutoff()
    assert relative.cutoff_reference == "launch"
    assert relative.energy_cutoff == config.energy_cutoff
    assert config.cutoff_reference == "absolute"


def test_relative_shares_do_not_follow_the_source_power() -> None:
    absolute = taffeta.TraceConfig.deterministic().with_energy_cutoff(CUTOFF)
    relative = absolute.with_relative_cutoff()

    reference = share(relative, 1.0)
    assert reference > 0.0
    for flux in (1e-6, 1e3):
        assert share(relative, flux) == pytest.approx(reference, rel=1e-12)

    # The absolute cutoff drops the dim source whole and keeps more of the bright one.
    assert share(absolute, 1e-6) == 0.0
    assert share(absolute, 1e6) > reference
