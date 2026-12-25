"""Glass that absorbs along the path, off by default.

The physics is checked in Rust (`tests/bulk_absorption.rs` of the crates
`taffeta`, `taffeta-seq` and `taffeta-waveguide`). Here the setting is shown to
reach both tracers from Python, with the loss the data sheet states.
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
