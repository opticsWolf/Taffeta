"""Laser gain: pumped media, both tracers, and pulses that use the gain up.

The numbers come from closed forms: Beer-Lambert growth in a slab and the
Frantz-Nodvik solution for a pulse.
"""

import math
from typing import Any

import numpy as np
import numpy.typing as npt
import pytest

import taffeta
from conftest import REPO

Floats = npt.NDArray[np.float64]

NM = 1064.0
LENGTH = 6.0
EXAMPLE = REPO / "crates" / "taffeta-io" / "tests" / "data" / "example-amplifier.assembly.json"


def slab(index: float = 1.0) -> taffeta.ResolvedSystem:
    """A plate from z = 0 to 6 mm and an image plane 2 mm behind it."""
    builder = taffeta.SystemBuilder()
    builder = builder.row(taffeta.Row.sphere(math.inf, LENGTH).index(index))
    builder = builder.row(taffeta.Row.sphere(math.inf, 2.0))
    return builder.build(taffeta.MaterialLibrary()).with_image_plane(2.0).resolve()


def solid(index: float) -> taffeta.Polyhedron:
    """The same plate as a closed box, 20 mm wide."""
    planes = [
        ((-1.0, 0.0, 0.0), 10.0),
        ((1.0, 0.0, 0.0), 10.0),
        ((0.0, -1.0, 0.0), 10.0),
        ((0.0, 1.0, 0.0), 10.0),
        ((0.0, 0.0, -1.0), 0.0),
        ((0.0, 0.0, 1.0), LENGTH),
    ]
    spaces = [taffeta.HalfSpace(normal, offset) for normal, offset in planes]
    crystal = taffeta.Material.constant("crystal", index)
    air = taffeta.Material.constant("air", 1.0)
    return taffeta.PolyhedronBuilder.from_half_spaces(crystal, air, spaces).build()


def rays(xs: list[float]) -> tuple[Floats, Floats]:
    origins = np.array([(x, 0.0, -1.0) for x in xs])
    return origins, np.tile((0.0, 0.0, 1.0), (len(xs), 1))


def pumped(system: taffeta.ResolvedSystem, medium: taffeta.GainMedium) -> taffeta.SystemGain:
    return taffeta.SystemGain(system, {"rod": medium}, {"rod": [0]})


def test_a_uniform_slab_grows_by_beer_lambert() -> None:
    system = slab()
    gain = pumped(system, taffeta.GainMedium.small_signal(0.2).with_host_loss(0.05))
    origins, directions = rays([0.0, 1.0])
    batch = taffeta.trace_with_gain(system, gain, origins, directions, NM, energy=3.0)
    expected = math.exp(0.15 * LENGTH)
    np.testing.assert_allclose(batch.factor, expected, rtol=1e-14)
    np.testing.assert_allclose(batch.energy, 3.0 * expected, rtol=1e-14)
    np.testing.assert_allclose(3.0 + batch.gained - batch.absorbed, batch.energy, rtol=1e-14)
    np.testing.assert_allclose(batch.trace.throughput, expected, rtol=1e-14)
    assert gain.elements == ["rod"]
    assert len(batch) == 2


def test_the_pump_shape_and_the_state_of_polarization() -> None:
    pump = taffeta.Pump.super_gaussian(1.5, order=4.0)
    assert pump.at((1.5, 0.0, 3.0)) == pytest.approx(math.exp(-1.0), rel=1e-15)
    medium = taffeta.GainMedium.small_signal(0.2, pump).with_host_loss(0.0)
    system = slab(1.5)
    xs = [0.0, 0.7, 1.4]
    origins, directions = rays(xs)
    gain = pumped(system, medium)
    batch = taffeta.trace_with_gain(system, gain, origins, directions, NM)
    expected = [math.exp(0.2 * LENGTH * math.exp(-((x / 1.5) ** 4))) for x in xs]
    np.testing.assert_allclose(batch.factor, expected, rtol=1e-12)
    # At normal incidence both states lose the same at the faces.
    for jones in [(1.0, 0.0), (0.6, 0.8)]:
        polarized = taffeta.trace_with_gain(
            system, gain, origins, directions, NM, energy=2.0, jones=jones
        )
        np.testing.assert_allclose(polarized.energy, 2.0 * batch.energy, rtol=1e-12)
        np.testing.assert_allclose(polarized.gained, 2.0 * batch.gained, rtol=1e-12)


def test_absorbed_pump_light_and_a_grid() -> None:
    medium = taffeta.GainMedium.small_signal(0.3, taffeta.Pump.flat().absorbed(0.4))
    factor = medium.pass_factor((0.0, 0.0, 0.0), (0.0, 0.0, LENGTH), NM)
    assert factor == pytest.approx(
        math.exp(0.3 * (1.0 - math.exp(-0.4 * LENGTH)) / 0.4), rel=1e-13
    )
    values = np.zeros((2, 1, 3))
    values[1, 0, :] = (1.0, 0.5, 0.25)
    grid = taffeta.Pump.grid((-1.0, -1.0, 0.0), (1.0, 2.0, 2.0), values)
    assert grid.at((0.5, 0.0, 3.0)) == 0.5
    assert grid.at((-0.5, 0.0, 3.0)) == 0.0
    medium = taffeta.GainMedium.small_signal(0.3, grid)
    factor = medium.pass_factor((0.5, 0.0, 0.0), (0.5, 0.0, LENGTH), NM)
    assert factor == pytest.approx(math.exp(0.3 * 2.0 * 1.75), rel=1e-13)


def test_gain_from_cross_sections() -> None:
    table = taffeta.CrossSections([1000.0, 1100.0], [2e-20, 1e-20], [1e-21, 0.0])
    assert table.range_nm == (1000.0, 1100.0)
    emission, absorption = table.at(1050.0)
    assert (emission, absorption) == pytest.approx((1.5e-20, 5e-22), rel=1e-14)
    medium = taffeta.GainMedium.spectral(table, 1e17, 2e17)
    per_mm = 100.0 * (emission * 1e17 - absorption * 2e17)
    factor = medium.pass_factor((0.0, 0.0, 0.0), (0.0, 0.0, LENGTH), 1050.0)
    assert factor == pytest.approx(math.exp(per_mm * LENGTH), rel=1e-13)
    with pytest.raises(taffeta.GainError):
        medium.pass_factor((0.0, 0.0, 0.0), (0.0, 0.0, LENGTH), 1200.0)
    with pytest.raises(ValueError, match="mccumber"):
        taffeta.CrossSections([1000.0, 1100.0], [2e-20, 1e-20])


def test_both_tracers_agree_on_the_direct_light() -> None:
    medium = taffeta.GainMedium.small_signal(0.2, taffeta.Pump.super_gaussian(1.5))
    system, scene = slab(1.5), solid(1.5)
    scene.add_detector(taffeta.Detector("eye", 8.0, 40.0, 40.0))
    body = taffeta.GainBody.of_material(scene, "crystal")
    assert len(body.sides) == 6
    gain = taffeta.SceneGain(scene, {"rod": medium}, {"rod": body})
    origins, directions = rays([0.0, 0.8])
    config = taffeta.TraceConfig.deterministic().recording(64)
    tracer = taffeta.Tracer(config)
    batch = tracer.with_gain(gain).trace(scene, origins, directions, NM)
    assert batch.closes(1e-12)
    assert (batch.gained > 0.0).all()
    assert (tracer.trace(scene, origins, directions, NM).gained == 0.0).all()
    sequential = taffeta.trace_with_gain(
        system, pumped(system, medium), origins, directions, NM
    )
    direct = {
        path.ray: path.steps[1].energy
        for path in batch.paths
        if [step.kind for step in path.steps] == ["refracted", "refracted"]
    }
    found = [direct[ray] for ray in range(2)]
    np.testing.assert_allclose(found, sequential.energy, rtol=1e-12)


def test_hero_bundles_book_what_they_gain() -> None:
    scene = solid(1.0)
    scene.add_detector(taffeta.Detector("eye", 8.0, 40.0, 40.0))
    body = taffeta.GainBody.of_material(scene, "crystal")
    medium = taffeta.GainMedium.small_signal(0.2)
    gain = taffeta.SceneGain(scene, {"rod": medium}, {"rod": body})
    domain = taffeta.WavelengthDomain.spectral(taffeta.SpectralSource.d65())
    source = taffeta.StochasticSource((0.0, 0.0, -2.0), (0.0, 0.0, 1.0), 550.0)
    batch = source.with_wavelength(domain).sample_hero_batch(
        32, 3, taffeta.HeroImportance(domain, taffeta.HeroDensity.color())
    )
    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())
    config = taffeta.HeroConfig.for_colour()
    passive = tracer.trace_hero(scene, batch, config)
    hot = tracer.with_gain(gain).trace_hero(scene, batch, config)
    assert passive.total_gained() == 0.0
    factor = math.exp(0.2 * LENGTH)
    assert hot.total_delivered() == pytest.approx(passive.total_delivered() * factor, rel=1e-12)
    assert hot.total_gained() == pytest.approx(
        passive.total_delivered() * (factor - 1.0), rel=1e-12
    )


def test_a_closed_path_that_gains_too_much_is_an_error() -> None:
    scene = solid(1.5)
    body = taffeta.GainBody.of_material(scene, "crystal")
    origins, directions = rays([0.0])
    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())

    def run(factor: float) -> taffeta.WaveguideBatch:
        media = {"rod": taffeta.GainMedium.per_pass(factor)}
        gain = taffeta.SceneGain(scene, media, {"rod": body})
        return tracer.with_gain(gain).trace(scene, origins, directions, NM)

    # A face reflects 4 percent, so a factor of 25 per pass balances the loss.
    assert run(20.0).closes(1e-9)
    with pytest.raises(taffeta.WaveguideError):
        run(26.0)


def beam(count: int, half: float) -> tuple[Floats, Floats]:
    """A square grid of parallel rays, in rows along x."""
    axis = np.linspace(-half, half, count)
    origins = np.array([(x, y, -1.0) for y in axis for x in axis])
    return origins, np.tile((0.0, 0.0, 1.0), (len(origins), 1))


SATURATION = 0.02


def strong() -> taffeta.GainMedium:
    medium = taffeta.GainMedium.small_signal(0.25).with_host_loss(0.0)
    return medium.with_saturation((-1.0, -1.0, 0.0), (0.5, 0.5, 1.0), (4, 4, 6), SATURATION)


def test_a_pulse_follows_frantz_and_nodvik_and_empties_the_store() -> None:
    system = slab()
    gain = pumped(system, strong())
    assert strong().saturates
    origins, directions = beam(5, 1.0)
    fluence = 0.03
    pulse = taffeta.Pulse(
        origins, directions, NM, np.full(len(origins), fluence), grid=(5, 5)
    )
    assert pulse.energy == pytest.approx(4.0 * fluence, rel=1e-14)
    assert pulse.triangles.shape == (32, 3)

    store = taffeta.GainStore(system, gain, NM)
    fresh = store.copy()
    before = store.energy("rod")
    assert before == pytest.approx(0.25 * SATURATION * 4.0 * LENGTH, rel=1e-13)
    out = taffeta.amplify(system, pulse, gain, store)
    small = math.exp(0.25 * LENGTH)
    expected = SATURATION * math.log1p(small * math.expm1(fluence / SATURATION))
    assert out.output == pytest.approx(4.0 * expected, rel=1e-12)
    assert out.extracted == pytest.approx(before - store.energy("rod"), rel=1e-12)
    assert out.input + out.extracted == pytest.approx(
        out.output + out.absorbed + out.surfaces + out.clipped, rel=1e-13
    )
    assert out.ray_energy.sum() == pytest.approx(out.output, rel=1e-13)
    assert out.energies.shape == (1, 32)
    assert store.density("rod").shape == (4, 4, 6)
    assert store.saturation_fluence("rod") == SATURATION
    (crossing,) = out.passes
    assert (crossing.gap, crossing.element) == (0, "rod")

    # The same pulse in three slices takes the same from a fresh store.
    sliced = taffeta.amplify(system, pulse.in_time([1.0, 2.0, 1.0]), gain, fresh)
    assert sliced.output == pytest.approx(out.output, rel=1e-12)
    assert sliced.passes[0].slices.shape == (3, 5)
    # The leading slice sees the most gain.
    factors = sliced.passes[0].slices[:, 1] / sliced.passes[0].slices[:, 0]
    assert (np.diff(factors) < 0.0).all()

    # A second pulse finds less.
    again = taffeta.amplify(system, pulse, gain, store)
    assert again.extracted < out.extracted


def test_triangles_by_hand_take_the_mean_of_their_corners() -> None:
    origins = np.array([(0.0, 0.0, -1.0), (1.0, 0.0, -1.0), (0.0, 1.0, -1.0)])
    directions = np.tile((0.0, 0.0, 1.0), (3, 1))
    values = np.array([0.1, 0.2, 0.6])
    pulse = taffeta.Pulse(origins, directions, NM, values, triangles=[(0, 1, 2)])
    assert pulse.energy == pytest.approx(0.5 * 0.3, rel=1e-14)
    assert pulse.with_energy(2.0).energy == pytest.approx(2.0, rel=1e-14)
    with pytest.raises(ValueError, match="grid or triangles"):
        taffeta.Pulse(origins, directions, NM, values)


def test_single_rays_refuse_a_medium_that_saturates() -> None:
    system, scene = slab(), solid(1.5)
    origins, directions = rays([0.0])
    with pytest.raises(taffeta.TaffetaError, match="satur"):
        gain = pumped(system, strong())
        taffeta.trace_with_gain(system, gain, origins, directions, NM)
    body = taffeta.GainBody.of_material(scene, "crystal")
    with pytest.raises(taffeta.TaffetaError, match="satur"):
        taffeta.SceneGain(scene, {"rod": strong()}, {"rod": body})


def test_ghosts_gain_on_every_crossing() -> None:
    builder = taffeta.SystemBuilder()
    builder = builder.row(taffeta.Row.sphere(50.0, 5.0).index(1.5).semi_diameter(6.0))
    builder = builder.row(taffeta.Row.sphere(-80.0, 4.0))
    builder = builder.row(taffeta.Row.sphere(-70.0, 3.0).index(1.6))
    builder = builder.row(taffeta.Row.sphere(400.0, 60.0))
    system = builder.with_stop(0).build(taffeta.MaterialLibrary()).with_image_plane(60.0)
    medium = taffeta.GainMedium.per_pass(3.0).with_host_loss(0.0)
    gain = pumped(system.resolve(), medium)

    passive = taffeta.GhostAnalysis.compute(system, NM)
    hot = taffeta.GhostAnalysis.compute(system, NM, gain=gain)
    crossings = {(g.path.first, g.path.second): g.gain for g in hot.screen.ghosts}
    assert len(crossings) == 6
    for (_, second), factor in crossings.items():
        assert factor == pytest.approx(27.0 if second == 0 else 3.0, rel=1e-13)
    assert all(ghost.gain == 1.0 for ghost in passive.screen.ghosts)
    alone = taffeta.GhostScreen.compute(system, NM, gain=gain)
    np.testing.assert_array_equal(alone.scores, hot.screen.scores)

    routes = taffeta.GhostRouteAnalysis.compute(system, NM, gain=gain)
    before = taffeta.GhostRouteAnalysis.compute(system, NM)
    powers = {tuple(r.route.reflections): r.power for r in before.screened}
    for ghost in routes.screened:
        power, cold = ghost.power, powers[tuple(ghost.route.reflections)]
        assert power is not None and cold is not None
        assert power == pytest.approx(cold * crossings[_pair(ghost.route)], rel=1e-12)


def _pair(route: taffeta.GhostRoute) -> tuple[int, int]:
    first, second = route.reflections
    return first, second


def test_operating_points_of_a_document() -> None:
    document = taffeta.AssemblyDocument.from_file(EXAMPLE)
    points = taffeta.assembly_scenarios(document)
    assert sorted(points) == ["cold", "shaped", "stated", "strong"]
    assert points["strong"]["main"].saturates
    build = document.build()
    system = build.system.resolve()
    origins, directions = rays([0.0, 0.5])

    def energy(name: str) -> Floats:
        gain = taffeta.SystemGain.from_assembly(document, build, system, name)
        return taffeta.trace_with_gain(system, gain, origins, directions, NM).energy

    cold, stated = energy("cold"), energy("stated")
    passive: Any = taffeta.trace(system, origins, directions, NM).throughput
    np.testing.assert_allclose(cold, passive * math.exp(-0.002 * 25.0), rtol=1e-12)
    np.testing.assert_allclose(stated, passive * 4.0, rtol=1e-12)
    with pytest.raises(taffeta.TaffetaError):
        energy("absent")
