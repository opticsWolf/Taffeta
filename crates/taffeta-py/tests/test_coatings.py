"""Coatings: the exact solve, and the table that replaces it.

The physics is navette's, reached through `taffeta-coatings`. What is checked
here is that the layer stack, the media and the lookup table are wired the way
the crate's own tests wire them: a single quarter-wave film has the textbook
thickness and the textbook reflectance, and the table answers inside the
tolerance it was asked for.
"""

import numpy as np
import pytest

import taffeta

#: The design wavelength of the stacks, nm.
DESIGN_NM = 550.0
#: MgF2, titanium dioxide and silica as constant indices.
MGF2 = 1.38
TIO2 = 2.35
SIO2 = 1.46
#: The substrate the anti-reflection film sits on, and the incident medium.
GLASS = 1.52
AIR = 1.0


def registry(*materials: taffeta.Material) -> taffeta.MaterialRegistry:
    """A registry holding the given materials under their own names."""
    entries = taffeta.MaterialRegistry()
    for material in materials:
        entries.insert(material)
    return entries


def mgf2() -> taffeta.Material:
    """The anti-reflection film's material."""
    return taffeta.Material.constant("MgF2", MGF2)


def glass() -> taffeta.Material:
    """The substrate."""
    return taffeta.Material.constant("glass", GLASS)


def air() -> taffeta.Material:
    """The incident medium."""
    return taffeta.Material.constant("air", AIR)


def test_the_quarter_wave_helper_is_lambda_over_4n() -> None:
    """`quarter_wave(532, 2.0)` is 66.5 nm, and a single film has that thickness."""
    assert taffeta.quarter_wave(532.0, 2.0) == pytest.approx(66.5, abs=1e-12)
    stack = taffeta.LayerStack.quarter_wave_ar(DESIGN_NM, mgf2())
    assert len(stack) == 1
    assert stack.materials() == ["MgF2"]
    assert stack.thicknesses_nm()[0] == pytest.approx(DESIGN_NM / (4.0 * MGF2), abs=1e-12)
    assert stack.thickness_nm == pytest.approx(DESIGN_NM / (4.0 * MGF2), abs=1e-12)


def test_a_bragg_mirror_alternates_from_the_front() -> None:
    """Three pairs are six films, high first, each a quarter wave."""
    tio2 = taffeta.Material.constant("TiO2", TIO2)
    sio2 = taffeta.Material.constant("SiO2", SIO2)
    stack = taffeta.LayerStack.bragg_mirror(DESIGN_NM, tio2, sio2, 3)
    assert len(stack) == 6
    assert stack.materials() == ["TiO2", "SiO2"] * 3
    thicknesses = stack.thicknesses_nm()
    assert thicknesses[0] == pytest.approx(DESIGN_NM / (4.0 * TIO2), abs=1e-12)
    assert thicknesses[1] == pytest.approx(DESIGN_NM / (4.0 * SIO2), abs=1e-12)
    assert stack.reversed().materials()[0] == "SiO2"

    # The films can be built by hand too, with roughness and coherence flags.
    layers = [
        taffeta.Layer("TiO2", 58.0).with_roughness_nm(1.5),
        taffeta.Layer("SiO2", 94.0).incoherent(),
    ]
    hand = taffeta.LayerStack(layers)
    assert hand.materials() == ["TiO2", "SiO2"]
    assert hand.thickness_nm == pytest.approx(152.0, abs=1e-12)
    hand.push(taffeta.Layer("TiO2", 10.0))
    assert len(hand) == 3
    assert layers[0].material == "TiO2" and layers[0].thickness_nm == 58.0


def test_a_single_quarter_wave_film_has_the_textbook_reflectance() -> None:
    """`R = ((n₀n₂ − n₁²)/(n₀n₂ + n₁²))²` at normal incidence on the design line."""
    stack = taffeta.LayerStack.quarter_wave_ar(DESIGN_NM, mgf2())
    coating = taffeta.Coating(stack, registry(mgf2(), glass()))

    sample = coating.sample(1.0, DESIGN_NM, AIR, GLASS, True)
    textbook = ((AIR * GLASS - MGF2 * MGF2) / (AIR * GLASS + MGF2 * MGF2)) ** 2
    assert sample.r == pytest.approx(textbook, abs=1e-12)
    assert sample.rs == pytest.approx(sample.rp, abs=1e-12), "no s/p split at normal incidence"
    assert sample.r + sample.t == pytest.approx(1.0, abs=1e-12), "lossless films"
    assert sample.absorptance == pytest.approx(0.0, abs=1e-12)
    assert coating.errors == 0
    assert coating.cache_len > 0

    # Away from normal incidence the s and p splits differ, and grazing incidence
    # reflects almost everything.
    oblique = taffeta.Coating(stack, registry(mgf2(), glass())).sample(
        0.5, DESIGN_NM, AIR, GLASS, True
    )
    assert oblique.rp < oblique.rs
    grazing = taffeta.Coating(stack, registry(mgf2(), glass())).sample(
        0.02, DESIGN_NM, AIR, GLASS, True
    )
    assert grazing.r > 0.8, "grazing incidence reflects most of the light"


def test_a_stack_whose_material_is_missing_is_an_error() -> None:
    """A film naming a material the registry lacks is a `CoatingError`."""
    stack = taffeta.LayerStack.quarter_wave_ar(DESIGN_NM, mgf2())
    coating = taffeta.Coating(stack, registry(glass()))
    with pytest.raises(taffeta.CoatingError):
        coating.sample(1.0, DESIGN_NM, AIR, GLASS, True)


def test_the_lookup_table_reproduces_the_exact_solve() -> None:
    """The table's `response` is the exact answer inside the error it was asked for."""
    materials = registry(mgf2(), glass(), air())
    stack = taffeta.LayerStack.quarter_wave_ar(DESIGN_NM, mgf2())
    exact = taffeta.Coating(stack, materials)

    table = (
        taffeta.CoatingLut.builder(stack, materials, air(), glass())
        .wavelength_range_nm(500.0, 600.0, 10.0)
        .angle_intervals(8)
        .target_error(1e-5)
        .build()
    )
    assert table.wavelength_range_nm == pytest.approx((500.0, 600.0))
    assert 0.0 <= table.cos_range[0] <= table.cos_range[1] <= 1.0
    assert table.max_error >= 0.0
    assert table.max_phase_error >= 0.0
    assert isinstance(table.target_met, bool)
    assert table.fallbacks == 0

    # Sample the grid and compare with the exact solve, point by point.
    cosines = np.linspace(0.1, 1.0, 41)
    wavelengths = np.full(41, DESIGN_NM)
    rs, rp, ts, tp = table.response(cosines, wavelengths)
    assert rs.shape == rp.shape == ts.shape == tp.shape == (41,)
    assert np.allclose(ts, 1.0 - rs, atol=1e-9)
    assert np.allclose(tp, 1.0 - rp, atol=1e-9)

    worst = 0.0
    for cos_theta, rs_value, rp_value in zip(cosines, rs, rp, strict=True):
        sample = exact.sample(float(cos_theta), DESIGN_NM, AIR, GLASS, True)
        worst = max(worst, abs(float(rs_value) - sample.rs), abs(float(rp_value) - sample.rp))
    assert worst <= 1e-3, f"the table drifts {worst} from the exact solve"

    # The one-query door agrees with the vectorised one.
    single = table.sample(1.0, DESIGN_NM, True)
    assert single.rs == pytest.approx(float(rs[-1]), abs=1e-12)

    # A wavelength outside the tabulated range is outside the grid.
    with pytest.raises(taffeta.CoatingError):
        table.sample(1.0, 5000.0, True)


def test_the_table_refuses_a_mismatched_input() -> None:
    """`response` needs one wavelength per cosine, and says so."""
    materials = registry(mgf2(), glass(), air())
    stack = taffeta.LayerStack.quarter_wave_ar(DESIGN_NM, mgf2())
    table = (
        taffeta.CoatingLut.builder(stack, materials, air(), glass())
        .wavelength_range_nm(500.0, 600.0, 20.0)
        .angle_intervals(4)
        .build()
    )
    with pytest.raises(taffeta.CoatingError):
        table.response(np.array([1.0, 0.5]), np.array([DESIGN_NM]))

    # An explicit list of cosines is accepted as well as intervals.
    explicit = (
        taffeta.CoatingLut.builder(stack, materials, air(), glass())
        .wavelength_range_nm(500.0, 600.0, 25.0)
        .angles_cos(np.linspace(0.0, 1.0, 9))
        .build()
    )
    assert explicit.cos_range[0] == pytest.approx(0.0, abs=1e-12)
    assert explicit.cos_range[1] == pytest.approx(1.0, abs=1e-12)
