"""Glass that absorbs along the path, off by default.

The physics is checked in Rust (`tests/bulk_absorption.rs` of the crates
`taffeta`, `taffeta-seq` and `taffeta-waveguide`, and `tests/beam_absorption.rs`
of the last). Here the setting is shown to reach the tracers from Python, with
the loss the data sheet states.
"""

import math

import numpy as np
import numpy.typing as npt
import pytest

import taffeta

#: Schott prints an internal transmittance of 0.967 for 10 mm of N-BK7 at 350 nm.
NM = 350.0
LENGTH = 10.0
PRINTED = 0.967


def glass() -> taffeta.Material:
    found = taffeta.presets().get("N-BK7")
    assert found is not None
    return found


def window() -> taffeta.System:
    """10 mm of N-BK7 in air and an image plane behind it."""
    builder = taffeta.SystemBuilder()
    builder = builder.row(taffeta.Row.sphere(math.inf, LENGTH).glass("N-BK7"))
    builder = builder.row(taffeta.Row.sphere(math.inf, 2.0))
    return builder.build(taffeta.presets()).with_image_plane(2.0)


def block() -> taffeta.Polyhedron:
    """The same window as a closed box, 20 mm wide."""
    planes = [
        ((-1.0, 0.0, 0.0), 10.0),
        ((1.0, 0.0, 0.0), 10.0),
        ((0.0, -1.0, 0.0), 10.0),
        ((0.0, 1.0, 0.0), 10.0),
        ((0.0, 0.0, -1.0), 0.0),
        ((0.0, 0.0, 1.0), LENGTH),
    ]
    spaces = [taffeta.HalfSpace(normal, offset) for normal, offset in planes]
    air = taffeta.Material.constant("air", 1.0)
    return taffeta.PolyhedronBuilder.from_half_spaces(glass(), air, spaces).build()


def ray() -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    return np.array([[0.0, 0.0, -1.0]]), np.array([[0.0, 0.0, 1.0]])


def test_a_catalogue_glass_knows_its_transmittance() -> None:
    n_bk7 = glass()
    assert n_bk7.nk(NM)[1] == 0.0
    k = n_bk7.bulk_extinction(NM)
    internal = math.exp(-4.0 * math.pi * k * LENGTH * 1e6 / NM)
    assert internal == pytest.approx(PRINTED, abs=1.5e-3)
    assert taffeta.Material.constant("clear", 1.5).bulk_extinction(NM) == 0.0


def test_a_lens_system_absorbs_when_asked() -> None:
    clear = window()
    dark = clear.with_bulk_absorption()
    assert dark.bulk_absorption
    assert not clear.bulk_absorption

    origins, directions = ray()
    through = [
        float(taffeta.trace(system.resolve(), origins, directions, NM).throughput[0])
        for system in (clear, dark)
    ]
    assert through[1] / through[0] == pytest.approx(PRINTED, abs=1.5e-3)


def test_a_scene_absorbs_when_asked() -> None:
    clear = taffeta.TraceConfig.deterministic()
    dark = clear.with_bulk_absorption()
    assert dark.bulk_absorption
    assert not clear.bulk_absorption

    origins, directions = ray()
    scene = block()
    passive = taffeta.Tracer(clear).trace(scene, origins, directions, NM)
    batch = taffeta.Tracer(dark).trace(scene, origins, directions, NM)
    assert passive.absorbed[0] == 0.0
    assert batch.absorbed[0] > 0.0
    assert batch.closes(1e-12)
    # Reflectance of a face, and the series of passes between the faces.
    n = glass().n(NM)
    r = ((n - 1.0) / (n + 1.0)) ** 2
    tau = math.exp(-4.0 * math.pi * glass().bulk_extinction(NM) * LENGTH * 1e6 / NM)
    expected = (1.0 - r) * (1.0 - tau) / (1.0 - r * tau)
    assert batch.absorbed[0] == pytest.approx(expected, rel=1e-9)


def test_beams_absorb_like_rays_and_fall_off_behind_a_wedge() -> None:
    """A block whose exit face leans: the glass is thicker on one side."""
    section = taffeta.PrismSection([(0.0, -10.0), (8.0, -10.0), (12.0, 10.0), (0.0, 10.0)])
    air = taffeta.Material.constant("air", 1.0)
    prism = taffeta.PrismBuilder(glass(), air, section).length_mm(20.0).build()
    prism.add_detector(taffeta.Detector.at("eye", (30.0, 0.0, 0.0), 40.0, 40.0, (0.0, 90.0, 0.0)))

    corners = [(-1.0, -2.0, -1.0), (-1.0, 2.0, -1.0), (-1.0, 2.0, 1.0), (-1.0, -2.0, 1.0)]
    launch = taffeta.BeamLaunch(corners, (1.0, 0.0, 0.0), 300.0)
    dark = taffeta.BeamConfig(bulk_absorption=True)
    assert dark.bulk_absorption
    assert not taffeta.BeamConfig().bulk_absorption
    beams = taffeta.BeamTracer(dark).trace_field(prism, launch)

    # Rays at Gauss points across the beam give its mean loss.
    nodes, weights = np.polynomial.legendre.leggauss(12)
    origins = np.column_stack([np.full(12, -1.0), 2.0 * nodes, np.full(12, 0.1)])
    directions = np.tile([1.0, 0.0, 0.0], (12, 1))
    config = taffeta.TraceConfig.deterministic().with_bulk_absorption()
    rays = taffeta.Tracer(config).trace(prism, origins, directions, 300.0)
    assert beams.absorbed > 0.5
    for got, each in ((beams.delivered, rays.delivered), (beams.absorbed, rays.absorbed)):
        assert got == pytest.approx(float(np.dot(weights, each)) / 2.0, rel=1e-6)

    def slopes(bulk_absorption: bool) -> npt.NDArray[np.float64]:
        config = taffeta.BeamConfig(
            merge="none", polarized=True, bulk_absorption=bulk_absorption
        )
        lit = launch.with_field((0.0, 1.0, 0.0))
        return taffeta.BeamTracer(config).trace_field_with_phase(prism, lit).slopes_per_mm()

    # Fewer footprints than without: the faintest fall below the cutoff.
    assert slopes(True).shape[1] == slopes(False).shape[1] == 2
    assert np.all(slopes(False) == 0.0)
    assert np.abs(slopes(True)).max() > 1e-3
