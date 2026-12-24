"""Ghost analysis: screen, traced ghosts and findings, against Rust.

The Rust side is `crates/taffeta/examples/python_reference_ghosts.rs`. It is
run here on the same systems with the same settings, and every float has to be
equal.
"""

import math
from typing import Any

import numpy as np
import pytest

import taffeta
from conftest import D_LINE
from reference import other_thread_ticks, rust_reference, same


def lens(rows: list[taffeta.Row], stop: int | None, image_mm: float) -> taffeta.System:
    """Rows without a catalogue glass, with an image plane."""
    builder = taffeta.SystemBuilder()
    for row in rows:
        builder = builder.row(row)
    if stop is not None:
        builder = builder.with_stop(stop)
    return builder.build(taffeta.MaterialLibrary()).with_image_plane(image_mm)


def triplet() -> taffeta.System:
    """The Rust `triplet()`."""
    sphere = taffeta.Row.sphere
    return lens(
        [
            sphere(30.0189, 4.0).index(1.62041),
            sphere(-63.0945, 4.21698),
            sphere(-18.2466, 4.0).index(1.62004),
            sphere(31.338, 2.17393).semi_diameter(4.0),
            sphere(623.507, 4.0).index(1.62041),
            sphere(-16.4225, 43.5928),
        ],
        3,
        43.5928,
    )


def inner_focus() -> taffeta.System:
    """The Rust `inner_focus()`."""
    sphere = taffeta.Row.sphere
    return lens([sphere(50.0, 15.0).index(1.5).semi_diameter(5.0), sphere(-20.0, 30.0)], 0, 30.0)


@pytest.fixture(scope="module")
def reference() -> dict[str, Any]:
    """What the Rust program prints."""
    return rust_reference("ghost")


def focus(value: taffeta.GhostFocus) -> list[Any]:
    return [value.after_surface, value.leg, value.distance_mm, value.in_element]


def light(value: taffeta.GhostLight) -> list[Any]:
    return [
        value.power,
        value.rms_radius_mm,
        value.geometric_peak,
        value.diffraction_peak,
        value.concentration,
        value.peak(),
    ]


def station(value: taffeta.GhostStation) -> list[Any]:
    inner = value.focus
    return [
        value.kind,
        value.surface,
        value.leg,
        None if inner is None else focus(inner),
        light(value.light),
    ]


def screen(value: taffeta.GhostScreen) -> dict[str, Any]:
    return {
        "wavelength_nm": value.wavelength_nm,
        "pupil_radius_mm": value.pupil_radius_mm,
        "surfaces": value.surfaces,
        "ghosts": [
            {
                "path": [g.path.first, g.path.second],
                "reflectance": list(g.reflectance),
                "image_radius_mm": g.image_radius_mm,
                "image_area_mm2": g.image_area_mm2,
                "image_defocus_mm": g.image_defocus_mm,
                "foci": [focus(f) for f in g.foci],
                "score": g.score,
            }
            for g in value.ghosts
        ],
    }


def analysis(value: taffeta.GhostAnalysis) -> dict[str, Any]:
    traced = []
    for g in value.traced:
        image = g.image
        traced.append(
            {
                "path": [g.path.first, g.path.second],
                "image": None if image is None else light(image),
                "stations": [station(s) for s in g.stations],
            }
        )
    return {
        "screen": screen(value.screen),
        "traced": traced,
        "findings": [[[f.path.first, f.path.second], station(f.station)] for f in value.findings],
    }


def test_the_triplet_equals_rust(reference: dict[str, Any]) -> None:
    result = taffeta.GhostAnalysis.compute(triplet(), D_LINE)
    assert same(analysis(result), reference["triplet"]) > 500
    assert any(f.station.kind == "surface" for f in result.findings)


def test_every_option_and_a_dispersive_lens_equal_rust(reference: dict[str, Any]) -> None:
    system = taffeta.cooke_triplet_50mm(taffeta.presets()).with_image_plane(42.0)
    options = taffeta.GhostOptions(
        top_k=15,
        trace_internal_foci=False,
        field=taffeta.Field.angle_y(3.0),
        pupil_radius_mm=4.0,
        rings=8,
        grid=32,
        surface_concentration_limit=0.5,
    )
    result = taffeta.GhostAnalysis.compute(system, D_LINE, options)
    assert same(analysis(result), reference["cooke"]) > 500


def test_a_polarized_wide_beam_equals_rust(reference: dict[str, Any]) -> None:
    system = taffeta.cooke_triplet_50mm(taffeta.presets()).with_image_plane(42.0)
    state = (1.0 + 0.0j, 0.5 - 2.0j)
    options = taffeta.GhostOptions(
        top_k=15,
        trace_internal_foci=False,
        field=taffeta.Field.angle_y(3.0),
        pupil_radius_mm=4.0,
        rings=8,
        grid=32,
        surface_concentration_limit=0.5,
        polarization=state,
        beam_radius_mm=6.5,
    )
    assert options.polarization == state and options.beam_radius_mm == 6.5
    result = taffeta.GhostAnalysis.compute(system, D_LINE, options)
    assert same(analysis(result), reference["polarized"]) > 500
    # Neither option reaches the screen, and both reach the rays.
    assert screen(result.screen) == screen(taffeta.GhostScreen.compute(system, D_LINE, pupil_radius_mm=4.0))
    assert reference["polarized"]["traced"] != reference["cooke"]["traced"]


def test_the_fourth_order_equals_rust(reference: dict[str, Any]) -> None:
    def pair(path: taffeta.GhostPath | None) -> list[int] | None:
        return None if path is None else [path.first, path.second]

    options = taffeta.GhostOptions(fourth_order_top_k=4, surface_concentration_limit=0.0)
    result = taffeta.GhostAnalysis.compute(triplet(), D_LINE, options)
    found: dict[str, Any] = {
        "screen": [
            {
                "again": pair(g.again),
                "path": pair(g.path),
                "reflectance": list(g.reflectance),
                "again_reflectance": None if g.again_reflectance is None else list(g.again_reflectance),
                "foci": [focus(f) for f in g.foci],
                "score": g.score,
                "internal_peak": g.internal_peak,
            }
            for g in result.screen.fourth_order
        ],
        "traced": [
            [
                pair(g.path),
                pair(g.again),
                None if g.image is None else light(g.image),
                [station(s) for s in g.stations],
            ]
            for g in result.traced
        ],
        "findings": [[pair(f.path), pair(f.again), station(f.station)] for f in result.findings],
    }
    assert same(found, reference["fourth_order"]) > 1000
    alone = taffeta.GhostScreen.compute(triplet(), D_LINE, fourth_order=True)
    assert [g.score for g in alone.fourth_order] == [g["score"] for g in found["screen"]]
    # Off by default, and the second order is the same with or without it.
    plain = taffeta.GhostScreen.compute(triplet(), D_LINE)
    assert plain.fourth_order == [] and screen(plain) == screen(alone)
    assert taffeta.GhostOptions().fourth_order_top_k == 0


def test_a_focus_inside_the_glass_equals_rust(reference: dict[str, Any]) -> None:
    options = taffeta.GhostOptions(top_k=0, pupil_radius_mm=1.0)
    result = taffeta.GhostAnalysis.compute(inner_focus(), D_LINE, options)
    assert same(analysis(result), reference["inner_focus"]) > 30
    assert result.findings[0].station.kind == "in_element"


def test_the_screen_alone_equals_rust(reference: dict[str, Any]) -> None:
    result = taffeta.GhostScreen.compute(triplet(), D_LINE, pupil_radius_mm=3.0)
    assert same(screen(result), reference["screen"]) > 100
    assert len(result) == 15
    np.testing.assert_array_equal(result.scores, [g.score for g in result.ghosts])
    np.testing.assert_array_equal(result.paths, [[g.path.first, g.path.second] for g in result.ghosts])
    np.testing.assert_array_equal(result.reflectances, [list(g.reflectance) for g in result.ghosts])
    np.testing.assert_array_equal(result.image_radii_mm, [g.image_radius_mm for g in result.ghosts])
    assert result.paths.dtype == np.int64
    best = result.ghosts[0]
    found = result.get(best.path)
    assert found is not None and found.score == best.score
    assert result.get(taffeta.GhostPath(0, 0)) is None


def test_paths_hash_and_compare() -> None:
    assert taffeta.GhostPath(2, 1) == taffeta.GhostPath(2, 1)
    assert taffeta.GhostPath(2, 1) != taffeta.GhostPath(1, 2)
    assert len({taffeta.GhostPath(2, 1), taffeta.GhostPath(2, 1), taffeta.GhostPath(1, 0)}) == 2


def test_the_ghost_system_unfolds_the_path() -> None:
    system = triplet()
    unfolded = taffeta.ghost_system(system, taffeta.GhostPath(2, 1))
    # 0 1 2, back 1, forward 2 3 4 5 and the image.
    assert len(unfolded) == 9
    # 0 1 2, back 1, forward 2 3, back 2 1, forward 2 3 4 5 and the image.
    twice = taffeta.ghost_system(system, taffeta.GhostPath(2, 1), taffeta.GhostPath(3, 1))
    assert len(twice) == 13
    with pytest.raises(taffeta.SeqError, match="third reflection"):
        taffeta.ghost_system(system, taffeta.GhostPath(4, 2), taffeta.GhostPath(2, 0))
    with pytest.raises(taffeta.SeqError, match="second reflection"):
        taffeta.ghost_system(system, taffeta.GhostPath(1, 1))
    with pytest.raises(taffeta.SeqError):
        taffeta.ghost_system(system, taffeta.GhostPath(9, 0))


# ------------------------------------------------------------- refusals


def test_refusals_carry_rusts_message(reference: dict[str, Any]) -> None:
    sphere = taffeta.Row.sphere
    mirror = lens([taffeta.Row.mirror(-100.0, 50.0).semi_diameter(5.0)], None, 50.0)
    tilted = lens(
        [sphere(80.0, 4.0).index(1.5).semi_diameter(5.0), sphere(-80.0, 70.0).tilt_deg(1.0, 0.0, 0.0)],
        None,
        70.0,
    )
    builder = taffeta.SystemBuilder()
    for row in [
        sphere(30.0189, 4.0).index(1.62041),
        sphere(-63.0945, 4.21698),
        sphere(-18.2466, 4.0).index(1.62004),
        sphere(31.338, 2.17393).semi_diameter(4.0),
        sphere(623.507, 4.0).index(1.62041),
        sphere(-16.4225, 43.5928),
    ]:
        builder = builder.row(row)
    open_end = builder.with_stop(3).build(taffeta.MaterialLibrary())

    messages = reference["refusals"]
    for name, system, pupil in [
        ("mirror", mirror, None),
        ("tilted", tilted, None),
        ("open", open_end, None),
        ("pupil", triplet(), -1.0),
    ]:
        with pytest.raises(taffeta.SeqError) as caught:
            taffeta.GhostScreen.compute(system, D_LINE, pupil_radius_mm=pupil)
        assert str(caught.value) == messages[name], name


@pytest.mark.parametrize(
    "row",
    [
        taffeta.Row.grating(0.0, 5.0, 0.002, 1).semi_diameter(5.0),
        taffeta.Row.sphere(80.0, -4.0).index(1.5).semi_diameter(5.0),
    ],
    ids=["grating", "negative gap"],
)
def test_other_refused_systems_raise(row: taffeta.Row) -> None:
    system = lens([row, taffeta.Row.sphere(-80.0, 70.0)], 0, 70.0)
    with pytest.raises(taffeta.SeqError, match="ghost|surface"):
        taffeta.GhostAnalysis.compute(system, D_LINE)


def test_options_that_ask_for_nothing_are_refused() -> None:
    with pytest.raises(taffeta.SeqError, match="at least one ring"):
        taffeta.GhostAnalysis.compute(triplet(), D_LINE, taffeta.GhostOptions(rings=0))
    with pytest.raises(taffeta.SeqError, match="polarization"):
        taffeta.GhostAnalysis.compute(triplet(), D_LINE, taffeta.GhostOptions(polarization=(0.0, 0.0)))
    with pytest.raises(taffeta.SeqError, match="beam radius"):
        taffeta.GhostAnalysis.compute(triplet(), D_LINE, taffeta.GhostOptions(beam_radius_mm=0.1))


def test_option_defaults() -> None:
    options = taffeta.GhostOptions()
    assert (options.top_k, options.rings, options.grid) == (5, 16, 64)
    assert options.trace_internal_foci and options.pupil_radius_mm is None
    assert options.polarization is None and options.beam_radius_mm is None
    assert math.isclose(options.surface_concentration_limit, 1.0)


def test_another_thread_runs_during_an_analysis() -> None:
    system = triplet()
    options = taffeta.GhostOptions(top_k=15, rings=160, grid=256)
    other_thread_ticks(lambda: taffeta.GhostAnalysis.compute(system, D_LINE, options))
