"""Detectors: the phase trace, coherent summation and the projecting sensor.

The numbers are compared with Rust, not with themselves. The Rust side is
`crates/taffeta/examples/python_reference_detectors.rs`, which builds the same
scenes. Every float has to be equal.
"""

import json
import math
import shutil
import subprocess
from collections.abc import Iterator
from typing import Any

import numpy as np
import numpy.typing as npt
import pytest

import taffeta
from conftest import REPO
from test_tolerance import same, ticks_inside

LAMBDA_NM = 532.0
AIR = taffeta.Material.constant("air", 1.0)

Trace = taffeta.PhasedBeamResult
Mode = taffeta.CoherenceMode


# ------------------------------------------------------------------- scenes


@pytest.fixture(scope="module")
def reference() -> dict[str, Any]:
    """What the Rust program prints for the same scenes."""
    cargo = shutil.which("cargo")
    if cargo is None:
        pytest.skip("cargo is not on PATH, so the Rust reference cannot be computed here")
    command = [cargo, "run", "--release", "--quiet", "-p", "taffeta"]
    completed = subprocess.run(  # noqa: S603 - a fixed command in this repository
        [*command, "--example", "python_reference_detectors", "--", "detectors"],
        cwd=REPO,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=1800,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    loaded: dict[str, Any] = json.loads(completed.stdout)
    return loaded


@pytest.fixture(scope="module")
def expander() -> tuple[taffeta.Plate, int, int]:
    """A pupil expander whose replicas overlap, a flat and a tilted detector."""

    def grating(half_width: float, centre: float, order: tuple[int, float]) -> taffeta.GratingSpec:
        footprint = taffeta.Aperture.rectangular(half_width, 3.0).decentered(centre, 0.0)
        return taffeta.GratingSpec(footprint, 380e-6, 0.0, [order])

    plate = (
        taffeta.SlabBuilder(taffeta.Material.constant("glass", 1.8), AIR, 1.0)
        .size(14.0, 3.0)
        .region(taffeta.Face.bottom(), grating(2.5, 0.0, (1, 1.0)))
        .region(taffeta.Face.top(), grating(5.0, 7.0, (-1, 0.3)))
        .walls(taffeta.EdgeWalls.absorbing())
        .build()
    )
    eye = plate.add_detector(taffeta.Detector("eye", 5.0, 8.0, 3.0, center_x_mm=7.0))
    tilted = plate.add_detector(
        taffeta.Detector("tilted", 9.0, 4.0, 4.0, tilt_x_deg=12.0, tilt_y_deg=-25.0, tilt_z_deg=40.0)
    )
    return plate, eye, tilted


@pytest.fixture(scope="module")
def tracer() -> taffeta.BeamTracer:
    """The configuration a phase trace needs."""
    return taffeta.BeamTracer(taffeta.BeamConfig(merge="none", polarized=True))


@pytest.fixture(scope="module")
def replicas(expander: tuple[taffeta.Plate, int, int], tracer: taffeta.BeamTracer) -> Trace:
    """The overlapping replicas of one launch."""
    corners = [(-2.0, -1.0, -5.0), (2.0, -1.0, -5.0), (2.0, 1.0, -5.0), (-2.0, 1.0, -5.0)]
    launch = taffeta.BeamLaunch(corners, (0.0, 0.0, 1.0), LAMBDA_NM).with_jones(0.8, 0.0, 0.0, 0.6)
    return tracer.trace_field_with_phase(expander[0], launch)


def wave(
    direction: tuple[float, float, float],
    field: tuple[complex, complex, complex],
    wavelength_nm: float = LAMBDA_NM,
) -> taffeta.BeamLaunch:
    """A square plane wave that starts just before the flat detector."""
    corners = [(6.85, -0.15, 4.95), (7.15, -0.15, 4.95), (7.15, 0.15, 4.95), (6.85, 0.15, 4.95)]
    return taffeta.BeamLaunch(corners, direction, wavelength_nm).with_field(field)


def crossing(plate: taffeta.Plate, tracer: taffeta.BeamTracer, wavelength_nm: float) -> list[Trace]:
    """Two almost parallel beams and a steep one."""
    launches = [
        wave((0.0, 0.0, 1.0), (1.0, 0.3 + 0.4j, 0.0), wavelength_nm),
        wave((0.0, 0.004, 1.0), (0.3 + 0.4j, 0.0, 0.0), wavelength_nm),
        wave((0.6, 0.0, 0.8), (0.8, 0.3 + 0.4j, -0.6), wavelength_nm),
    ]
    return [tracer.trace_field_with_phase(plate, launch) for launch in launches]


def full_sensor() -> taffeta.ProjectingSensor:
    """A coated absorbing medium, an angular acceptance and a mosaic."""
    registry = taffeta.MaterialRegistry()
    registry.insert(taffeta.Material.constant("SiO2", 1.46))
    registry.insert(taffeta.Material.constant("TiO2", 2.35))
    stack = taffeta.LayerStack([taffeta.Layer("SiO2", 90.0), taffeta.Layer("TiO2", 45.0)])
    silicon = taffeta.Material.constant("silicon", 4.1, 0.05)
    return (
        taffeta.ProjectingSensor()
        .with_response(taffeta.SensorResponse(taffeta.Coating(stack, registry), silicon))
        .with_obliquity(taffeta.Obliquity.cosine_power(1.5))
        .with_analyzer_mosaic(2, taffeta.Analyzer.linear_set())
    )


# ------------------------------------------------------------- against Rust


def flat(values: npt.NDArray[Any], shape: tuple[int, ...]) -> list[float]:
    """The numbers of an array of a known shape, complex ones as pairs."""
    assert values.shape == shape
    if np.iscomplexobj(values):
        values = np.stack([values.real, values.imag], axis=-1)
    assert values.dtype == np.float64
    listed: list[float] = values.ravel().tolist()
    return listed


def sensor_ledger(ledger: taffeta.SensorLedger) -> list[float]:
    """A ledger as the Rust program prints it."""
    return [
        ledger.incident,
        ledger.response_loss,
        ledger.projected_away,
        ledger.obliquity_loss,
        ledger.analyzer_loss,
        ledger.outside,
        ledger.recorded,
        ledger.accounted,
    ]


def coherence(detector: taffeta.CoherenceDetector) -> dict[str, Any]:
    """A coherence detector as the Rust program prints it."""
    nx, ny = detector.bins
    ledger = detector.ledger
    return {
        "energy": flat(detector.energy_map(), (ny, nx)),
        "stokes": flat(detector.stokes_map(), (ny, nx, 4)),
        "signal": flat(detector.signal_map(), (ny, nx)),
        "channel": flat(detector.channel(taffeta.Analyzer.circular_right()), (ny, nx)),
        "total": detector.total_energy,
        "kept": [detector.kept_beams, detector.kept_bytes],
        "ledger": None
        if ledger is None
        else {
            "power": sensor_ledger(ledger.power),
            "rest": [ledger.interference, ledger.accounted],
        },
    }


def test_the_phase_trace_equals_rust(replicas: Trace, reference: dict[str, Any]) -> None:
    """Every number of 18 footprints."""
    count = len(replicas)
    assert count == 18
    mine = {
        "wavelength_nm": replicas.wavelength_nm,
        "delivered": replicas.result.delivered,
        "surfaces": replicas.surfaces().tolist(),
        "powers": flat(replicas.powers(), (count,)),
        "directions": flat(replicas.directions(), (count, 3)),
        "fields": flat(replicas.fields(), (count, 3)),
        "paths": flat(replicas.optical_paths_mm((7.25, -0.5)), (count,)),
        "difference": replicas.path_difference_mm(count - 1, 0, (7.25, -0.5)),
        "polygons": [replicas.polygon(index).ravel().tolist() for index in range(count)],
        "holes": [len(replicas.holes(index)) for index in range(count)],
    }
    assert same(mine, reference["trace"]) > 300


def test_the_modes_equal_rust(
    expander: tuple[taffeta.Plate, int, int], replicas: Trace, reference: dict[str, Any]
) -> None:
    """The replicas of an expander, summed in each mode."""
    plate, eye, _ = expander
    modes = [Mode.incoherent(), Mode.coherent(), Mode.partially_coherent(0.2)]
    mine = []
    for mode in modes:
        detector = taffeta.CoherenceDetector(eye, 28, 6, (0.0, 14.0), (-3.0, 3.0), mode)
        detector.accumulate(plate, replicas, 0, 0)
        mine.append(coherence(detector))
    assert same(mine, reference["modes"]) > 3000
    # Interference is not a detail here, so the modes are really different.
    assert abs(mine[1]["total"] - mine[0]["total"]) > 0.05


def test_a_sensor_under_crossing_beams_equals_rust(
    expander: tuple[taffeta.Plate, int, int], tracer: taffeta.BeamTracer, reference: dict[str, Any]
) -> None:
    """Both deposit calls, two wavelengths, and a sensor with every feature."""
    plate, eye, _ = expander
    green, red = crossing(plate, tracer, LAMBDA_NM), crossing(plate, tracer, 633.0)
    mine = []
    for mode in [Mode.incoherent(), Mode.coherent(), Mode.partially_coherent(5.0)]:
        detector = taffeta.CoherenceDetector(
            eye, 5, 3, (6.9, 7.3), (-0.12, 0.1), mode
        ).with_sensor(full_sensor())
        detector.accumulate(plate, green[0], 3, 1)
        detector.accumulate_complete_group(plate, (*green, *red), 4, 0)
        detector.accumulate(plate, green[2], 3, 1)
        ledger = detector.ledger
        assert ledger is not None
        assert ledger.accounted == pytest.approx(ledger.power.incident, rel=1e-12)
        mine.append(coherence(detector))
    assert same(mine, reference["crossing"]) > 300


def test_the_sensor_maps_equal_rust(
    expander: tuple[taffeta.Plate, int, int], reference: dict[str, Any]
) -> None:
    """Ray hits: two colours on the flat detector, oblique rays on the tilted one."""
    plate, eye, tilted = expander
    rays = taffeta.Tracer(taffeta.TraceConfig.deterministic())
    source = taffeta.SourceGrid((0.0, 0.0, -5.0), (0.0, 0.0, 1.0), [500.0, 560.0]).with_pupil(
        taffeta.PupilGrid.square(2.0, 1.0, 9, 5)
    )
    mosaic = taffeta.SensorMap(eye, taffeta.MapGrid((0.0, 13.0), (-2.0, 2.0), 7, 4), full_sensor())
    mosaic.accumulate(plate, rays.trace_polarized_source(plate, source, (0.6, 0.8)))

    index = np.arange(12, dtype=np.float64)
    origins = np.stack([-1.0 + 0.2 * index, 0.1 * index - 0.4, np.full(12, 6.0)], axis=1)
    directions = np.tile([0.28, 0.0, 0.96], (12, 1))
    batch = rays.trace_polarized(plate, origins, directions, 610.0, 0.5, (0.6, -0.8))
    glass = taffeta.SensorResponse.uncoated(taffeta.Material.constant("glass", 1.5))
    spread = taffeta.SensorMap(
        tilted,
        taffeta.MapGrid((-3.0, 5.0), (-4.0, 4.0), 5, 6),
        taffeta.ProjectingSensor().with_response(glass),
        taffeta.SubBin.cloud_in_cell(),
    )
    spread.accumulate(plate, batch, 610.0)

    mine = []
    for sensor_map in (mosaic, spread):
        shape = (sensor_map.grid.ny, sensor_map.grid.nx)
        ledger = sensor_map.ledger
        assert ledger.incident > 0.1
        assert ledger.accounted == pytest.approx(ledger.incident, rel=1e-12)
        mine.append(
            {
                "signal": flat(sensor_map.signal_map(), shape),
                "stokes": flat(sensor_map.stokes_map(), (*shape, 4)),
                "channels": [
                    flat(sensor_map.channel(each), shape) for each in taffeta.Analyzer.full_set()
                ],
                "ledger": sensor_ledger(ledger),
            }
        )
    assert same(mine, reference["maps"]) > 600


@pytest.mark.parametrize("front", [True, False])
def test_a_tabulated_film_reads_like_the_solved_one(
    expander: tuple[taffeta.Plate, int, int], front: bool
) -> None:
    """A cone from either side on an absorbing sensor; outside the table is an error."""
    plate, _, tilted = expander
    registry = taffeta.MaterialRegistry()
    registry.insert(taffeta.Material.constant("SiO2", 1.46))
    registry.insert(taffeta.Material.constant("TiO2", 2.35))
    stack = taffeta.LayerStack([taffeta.Layer("SiO2", 90.0), taffeta.Layer("TiO2", 45.0)])
    silicon = taffeta.Material.constant("silicon", 4.1, 0.05)
    solved = taffeta.SensorResponse(taffeta.Coating(stack, registry), silicon)
    table = taffeta.SensorResponse.tabulated(stack, registry, AIR, silicon, (600.0, 620.0, 2.0))

    lean = np.linspace(-0.5, 0.5, 40)
    side = 1.0 if front else -1.0
    directions = np.stack([lean, 0.2 * lean, np.full(40, side)], axis=1)
    directions /= np.linalg.norm(directions, axis=1, keepdims=True)
    origins = np.array([0.0, 0.0, 9.0]) - directions
    batch = taffeta.Tracer(taffeta.TraceConfig.deterministic()).trace_polarized(
        plate, origins, directions, 611.0, 0.5, (0.6, 0.8)
    )

    def read(response: taffeta.SensorResponse, wavelength_nm: float) -> taffeta.SensorMap:
        sensor = taffeta.ProjectingSensor().with_response(response)
        cells = taffeta.SensorMap(tilted, taffeta.MapGrid((-3.0, 3.0), (-3.0, 3.0), 2, 2), sensor)
        cells.accumulate(plate, batch, wavelength_nm)
        return cells

    want, got = read(solved, 611.0), read(table, 611.0)
    assert want.ledger.recorded > 0.1 * want.ledger.incident > 0.0
    scale = want.ledger.incident
    assert np.abs(got.stokes_map() - want.stokes_map()).max() < 6e-5 * scale
    assert got.ledger.response_loss == pytest.approx(want.ledger.response_loss, abs=6e-5 * scale)
    with pytest.raises(taffeta.WaveguideError, match="outside the tabulated grid"):
        read(table, 599.0)


def test_the_small_functions_equal_rust(reference: dict[str, Any]) -> None:
    """Stokes recovery, the analyzers and the coherence functions."""
    six = [0.31, 0.22, 0.17, 0.26, 0.4, 0.08]
    recovered = [
        flat(taffeta.recover_linear_stokes(six[:4]), (3,)),
        flat(taffeta.recover_stokes(six), (4,)),
    ]
    same(recovered, reference["recovered"])
    analyzers = [flat(each.jones(), (2, 2)) for each in taffeta.Analyzer.full_set()]
    same(analyzers, reference["analyzers"])
    functions = [
        taffeta.gaussian_coherence_length_mm(LAMBDA_NM, 0.2),
        taffeta.gaussian_coherence_weight(0.4, LAMBDA_NM, 0.2),
    ]
    same(functions, reference["coherence"])


# ------------------------------------------------------- the phase trace


def test_a_phase_trace_needs_its_configuration(
    expander: tuple[taffeta.Plate, int, int], replicas: Trace
) -> None:
    """The default merges beams, which loses their phases."""
    launch = wave((0.0, 0.0, 1.0), (1.0, 0.0, 0.0))
    with pytest.raises(taffeta.WaveguideError, match="polarized, unmerged"):
        taffeta.BeamTracer().trace_field_with_phase(expander[0], launch)
    with pytest.raises(IndexError, match="footprint 18 does not exist, the trace has 18"):
        replicas.polygon(18)
    assert repr(replicas).startswith("<PhasedBeamResult 18 footprints at 532 nm")


def test_with_field_sets_the_power(
    expander: tuple[taffeta.Plate, int, int], tracer: taffeta.BeamTracer
) -> None:
    """The power of a launch field is its squared length."""
    trace = tracer.trace_field_with_phase(expander[0], wave((0.0, 0.0, 1.0), (1.0, 2.0j, 0.0)))
    assert trace.result.input == 5.0
    assert trace.powers().tolist() == [5.0]
    assert trace.fields().tolist() == [[1.0, 2.0j, 0.0]]


# -------------------------------------------------------- the coherent detector


def small_detector(eye: int, mode: taffeta.CoherenceMode | None = None) -> taffeta.CoherenceDetector:
    """A few cells inside the footprint of `wave`."""
    return taffeta.CoherenceDetector(eye, 4, 2, (6.9, 7.1), (-0.1, 0.1), mode)


def test_equal_keys_interfere_and_others_do_not(
    expander: tuple[taffeta.Plate, int, int], tracer: taffeta.BeamTracer
) -> None:
    """The same beam twice: four times the energy, or twice."""
    plate, eye, _ = expander
    trace = tracer.trace_field_with_phase(plate, wave((0.0, 0.0, 1.0), (1.0, 0.0, 0.0)))
    detector = small_detector(eye, Mode.coherent())
    detector.accumulate(plate, trace, 0, 0)
    once = detector.energy_map()
    detector.accumulate(plate, trace, 1, 0)
    np.testing.assert_allclose(detector.energy_map(), 2.0 * once, rtol=1e-13)
    detector.accumulate(plate, trace, 1, 0)
    np.testing.assert_allclose(detector.energy_map(), 5.0 * once, rtol=1e-13)
    assert detector.kept_beams == 3
    # The array is a copy, so an earlier one does not change.
    assert not np.array_equal(once, detector.energy_map())


def test_a_completed_key_is_closed(
    expander: tuple[taffeta.Plate, int, int], tracer: taffeta.BeamTracer
) -> None:
    """The error names the key and the reason, and changes nothing."""
    plate, eye, _ = expander
    trace = tracer.trace_field_with_phase(plate, wave((0.0, 0.0, 1.0), (1.0, 0.0, 0.0)))
    detector = small_detector(eye, Mode.coherent())
    detector.accumulate_complete_group(plate, [trace], 7, 1)
    assert detector.kept_beams == detector.kept_bytes == 0
    before = detector.stokes_map()

    reused = (
        "wavelength 532 nm, source point 7, polarization state 1 belongs to a completed group, "
        "so nothing can be added to it"
    )
    with pytest.raises(taffeta.WaveguideError, match=reused):
        detector.accumulate(plate, trace, 7, 1)
    with pytest.raises(taffeta.WaveguideError, match=reused):
        detector.accumulate_complete_group(plate, [trace], 7, 1)
    assert np.array_equal(detector.stokes_map(), before)

    detector.accumulate(plate, trace, 8, 1)
    with pytest.raises(taffeta.WaveguideError, match="already deposited by accumulate"):
        detector.accumulate_complete_group(plate, [trace], 8, 1)


def test_a_group_may_be_any_iterable(
    expander: tuple[taffeta.Plate, int, int], tracer: taffeta.BeamTracer
) -> None:
    """A generator is consumed before the deposit, and may read the detector."""
    plate, eye, _ = expander
    launches = [wave((0.0, 0.001 * k, 1.0), (1.0, 0.0, 0.0)) for k in range(4)]
    detector = small_detector(eye, Mode.coherent())
    seen: list[float] = []

    def on_the_fly() -> Iterator[Trace]:
        for launch in launches:
            seen.append(detector.total_energy)
            yield tracer.trace_field_with_phase(plate, launch)

    detector.accumulate_complete_group(plate, on_the_fly(), 0, 0)
    assert seen == [0.0] * 4

    listed = small_detector(eye, Mode.coherent())
    traces = [tracer.trace_field_with_phase(plate, launch) for launch in launches]
    listed.accumulate_complete_group(plate, traces, 0, 0)
    assert np.array_equal(listed.energy_map(), detector.energy_map())

    # An iterable that fails leaves the detector alone, and the key open.
    def broken() -> Iterator[Trace]:
        yield traces[0]
        raise RuntimeError("the source failed")

    before = detector.energy_map()
    with pytest.raises(RuntimeError, match="the source failed"):
        detector.accumulate_complete_group(plate, broken(), 1, 0)
    wrong: list[Any] = [traces[0], traces[0].result]
    with pytest.raises(TypeError, match="item 1 of the group is not a PhasedBeamResult"):
        detector.accumulate_complete_group(plate, wrong, 1, 0)
    assert np.array_equal(detector.energy_map(), before)
    detector.accumulate_complete_group(plate, [], 1, 0)
    detector.accumulate(plate, traces[0], 1, 0)


def test_a_sensor_lowers_the_contrast_of_crossing_p_beams(
    expander: tuple[taffeta.Plate, int, int], tracer: taffeta.BeamTracer
) -> None:
    """`2 cos θ / (1 + cos² θ)` for one beam along the normal and one at θ.

    Launches with four relative phases sample the fringe in one cell.
    """
    plate, eye, _ = expander
    sin, cos = 0.6, 0.8
    # Both footprints equal the launch polygon, so equal fields give equal irradiance.
    # The cell is a tenth of a fringe wide.
    extent_x = (7.0, 7.0 + 0.1 * LAMBDA_NM * 1e-6 / sin)
    extent_y = (-0.05, 0.05)

    def energy(sign: complex, sensor: taffeta.ProjectingSensor | None) -> tuple[float, float]:
        traces = [
            tracer.trace_field_with_phase(plate, wave((0.0, 0.0, 1.0), (1.0, 0.0, 0.0))),
            tracer.trace_field_with_phase(
                plate, wave((sin, 0.0, cos), (sign * cos, 0.0, -sign * sin))
            ),
        ]
        detector = taffeta.CoherenceDetector(eye, 1, 1, extent_x, extent_y, Mode.coherent())
        reference = taffeta.CoherenceDetector(eye, 1, 1, extent_x, extent_y)
        if sensor is not None:
            detector, reference = detector.with_sensor(sensor), reference.with_sensor(sensor)
        for each in (detector, reference):
            each.accumulate_complete_group(plate, traces, 0, 0)
        return detector.total_energy, reference.total_energy

    ratio: dict[bool, float] = {}
    for with_sensor in (False, True):
        sensor = taffeta.ProjectingSensor() if with_sensor else None
        # Four phases a quarter turn apart give the modulation without its phase.
        values = [energy(sign, sensor) for sign in (1.0, 1.0j, -1.0, -1.0j)]
        swing = math.hypot(values[0][0] - values[2][0], values[1][0] - values[3][0])
        ratio[with_sensor] = swing / (2.0 * values[0][1])
    # The average over a tenth of a fringe is the same factor in both.
    assert ratio[True] / ratio[False] == pytest.approx(2.0 * cos / (1.0 + cos * cos), rel=1e-9)


def test_the_detector_keeps_what_it_is_given(
    expander: tuple[taffeta.Plate, int, int], tracer: taffeta.BeamTracer
) -> None:
    """The getters, the defaults and the refusals."""
    plate, eye, _ = expander
    detector = taffeta.CoherenceDetector(eye, 3, 2, (0.0, 1.0), (-1.0, 1.0))
    assert detector.mode == Mode.incoherent() and detector.mode.spectral_width_nm is None
    assert detector.sensor is None and detector.ledger is None
    assert (detector.detector, detector.bins) == (eye, (3, 2))
    assert (detector.extent_x_mm, detector.extent_y_mm) == ((0.0, 1.0), (-1.0, 1.0))
    assert repr(detector) == "<CoherenceDetector 3x2 cells, incoherent, 0 kept beams>"

    partial = Mode.partially_coherent(2.0)
    assert (partial.kind(), partial.spectral_width_nm) == ("partially_coherent", 2.0)
    assert partial != Mode.partially_coherent(3.0) and partial != Mode.coherent()
    with pytest.raises(taffeta.WaveguideError, match="spectral width"):
        Mode.partially_coherent(0.0)
    with pytest.raises(taffeta.WaveguideError, match="at least one bin"):
        taffeta.CoherenceDetector(eye, 0, 2, (0.0, 1.0), (0.0, 1.0))

    # `with_sensor` gives a new detector, and only an empty one takes a sensor.
    sensed = detector.with_sensor(taffeta.ProjectingSensor())
    assert detector.sensor is None and sensed.sensor is not None
    trace = tracer.trace_field_with_phase(plate, wave((0.0, 0.0, 1.0), (1.0, 0.0, 0.0)))
    sensed.accumulate(plate, trace, 0, 0)
    with pytest.raises(taffeta.WaveguideError, match="before the first deposit"):
        sensed.with_sensor(taffeta.ProjectingSensor())
    glass_face = taffeta.CoherenceDetector(plate.top, 2, 2, (0.0, 1.0), (0.0, 1.0))
    with pytest.raises(taffeta.WaveguideError, match="plain planar detector"):
        glass_face.with_sensor(taffeta.ProjectingSensor()).accumulate(plate, trace, 0, 0)


# --------------------------------------------------------------- the sensor


def test_a_mosaic_repeats_its_tile() -> None:
    """The tile is listed row by row and starts at cell (0, 0)."""
    tile = taffeta.Analyzer.full_set()
    sensor = taffeta.ProjectingSensor().with_analyzer_mosaic(3, tile)
    for iy in range(5):
        for ix in range(7):
            assert sensor.analyzer_at(ix, iy) == tile[(iy % 2) * 3 + ix % 3]
    assert taffeta.ProjectingSensor().analyzer_at(0, 0) is None
    with pytest.raises(taffeta.WaveguideError, match="6 entries cannot be 4 columns wide"):
        sensor.with_analyzer_mosaic(4, tile)
    with pytest.raises(taffeta.WaveguideError, match="exponent"):
        sensor.with_obliquity(taffeta.Obliquity.cosine_power(-1.0))
    with pytest.raises(taffeta.CoreError, match="CoatingLut or a MetalMirror"):
        not_a_coating: Any = "glass"
        taffeta.SensorResponse(not_a_coating, AIR)


def test_an_analyzer_takes_any_passive_matrix() -> None:
    """Nested lists or an array, real or complex."""
    leaky = taffeta.Analyzer.from_jones([[1.0, 0.0], [0.0, 0.1j]])
    assert leaky == taffeta.Analyzer.from_jones(np.array([[1.0, 0.0], [0.0, 0.1j]]))
    assert np.array_equal(leaky.jones(), np.array([[1.0, 0.0], [0.0, 0.1j]]))
    assert leaky.power((1.0, 0.0, 0.0, 0.0)) == pytest.approx(0.505, rel=1e-15)
    assert taffeta.Analyzer.circular_left().power((1.0, 0.0, 0.0, 1.0)) == pytest.approx(1.0)
    with pytest.raises(taffeta.WaveguideError, match="passive"):
        taffeta.Analyzer.from_jones([[1.1, 0.0], [0.0, 0.0]])
    with pytest.raises(taffeta.WaveguideError, match="finite"):
        taffeta.Analyzer.linear(math.nan)
    assert taffeta.Obliquity.cosine_power(2.0).factor(0.5) == 0.25
    assert taffeta.Obliquity.uniform().exponent is None
    assert taffeta.Obliquity.cosine() != taffeta.Obliquity.uniform()


def test_stokes_are_recovered_from_whole_maps(
    expander: tuple[taffeta.Plate, int, int], replicas: Trace
) -> None:
    """The analyzers are the last axis, as the Stokes parameters are."""
    plate, eye, _ = expander
    detector = taffeta.CoherenceDetector(eye, 14, 6, (0.0, 14.0), (-3.0, 3.0), Mode.coherent())
    detector.accumulate(plate, replicas, 0, 0)
    stokes = detector.stokes_map()
    readings = np.stack([detector.channel(each) for each in taffeta.Analyzer.full_set()], axis=-1)
    np.testing.assert_allclose(taffeta.recover_stokes(readings), stokes, atol=1e-15)
    linear = taffeta.recover_linear_stokes(readings[..., :4])
    np.testing.assert_allclose(linear, stokes[..., :3], atol=1e-15)
    with pytest.raises(ValueError, match=r"last axis of 6 analyzers, found shape \[6, 14, 4\]"):
        taffeta.recover_stokes(readings[..., :4])


def test_a_sensor_map_needs_one_wavelength(expander: tuple[taffeta.Plate, int, int]) -> None:
    """Given for rays from arrays, and known for a source grid."""
    plate, eye, _ = expander
    rays = taffeta.Tracer(taffeta.TraceConfig.deterministic())
    origins, directions = np.array([[7.0, 0.0, 2.0]]), np.array([[0.0, 0.0, 1.0]])
    batch = rays.trace_polarized(plate, origins, directions, LAMBDA_NM)
    sensor_map = taffeta.SensorMap(eye, taffeta.MapGrid((6.0, 8.0), (-1.0, 1.0), 2, 2))
    with pytest.raises(ValueError, match="give wavelength_nm"):
        sensor_map.accumulate(plate, batch)
    sensor_map.accumulate(plate, batch, LAMBDA_NM)
    assert sensor_map.ledger.recorded == 1.0
    source = taffeta.SourceGrid((7.0, 0.0, 2.0), (0.0, 0.0, 1.0), [LAMBDA_NM])
    with pytest.raises(ValueError, match="leave out wavelength_nm"):
        sensor_map.accumulate(plate, rays.trace_polarized_source(plate, source), LAMBDA_NM)

    # A refused batch leaves the map as it was.
    before = sensor_map.signal_map()
    with pytest.raises(taffeta.WaveguideError, match="wavelength"):
        sensor_map.accumulate(plate, batch, -1.0)
    assert np.array_equal(sensor_map.signal_map(), before)


# -------------------------------------------------------- curved detectors


def bowl() -> tuple[taffeta.Plate, int, int]:
    """A plate with a sphere of 10 mm around (0, 0, 10), and a plane behind it."""
    glass = taffeta.Material.constant("glass", 1.5)
    plate = taffeta.SlabBuilder(glass, AIR, 1.0).size(5.0, 5.0).build()
    flat_one = taffeta.Detector("screen", 20.0, 20.0, 20.0)
    curved = plate.add_detector(flat_one.with_curvature(-10.0))
    return plate, curved, plate.add_detector(taffeta.Detector("flat", 30.0, 90.0, 90.0))


def from_the_centre(plate: taffeta.Plate, count: int) -> taffeta.PolarizedWaveguideBatch:
    """Rays of unit power, even over the half space, from the centre of the sphere."""
    cos = (np.arange(count) + 0.5) / count
    turn = np.arange(count) * np.pi * (3.0 - np.sqrt(5.0))
    sin = np.sqrt(1.0 - cos**2)
    directions = np.stack([sin * np.cos(turn), sin * np.sin(turn), cos], axis=1)
    origins = np.tile([0.0, 0.0, 10.0], (count, 1))
    return taffeta.Tracer(taffeta.TraceConfig.deterministic()).trace_polarized(
        plate, origins, directions, LAMBDA_NM, 1.0, (0.6, 0.8)
    )


@pytest.mark.parametrize(
    ("coordinates", "half"),
    [
        (taffeta.SensorCoordinates.projected(), 10.5),
        (taffeta.SensorCoordinates.arc_length(), 16.0),
        (taffeta.SensorCoordinates.field_angle(-10.0), 92.0),
    ],
)
def test_a_point_source_lights_a_sphere_evenly(
    coordinates: taffeta.SensorCoordinates, half: float
) -> None:
    """Normal incidence and the irradiance I/R² everywhere, in every mapping."""
    plate, curved, _ = bowl()
    grid = taffeta.MapGrid((-half, half), (-half, half), 9, 9)
    count = 20_000
    sensor_map = taffeta.SensorMap(curved, grid, coordinates=coordinates)
    sensor_map.accumulate(plate, from_the_centre(plate, count), LAMBDA_NM)
    assert sensor_map.coordinates == coordinates
    assert sensor_map.ledger.recorded == pytest.approx(count, rel=1e-11)

    areas = sensor_map.cell_areas_mm2(plate)
    assert areas.sum() == pytest.approx(2.0 * math.pi * 100.0, rel=1e-11)
    same_areas = taffeta.sensor_cell_areas_mm2(plate, curved, grid, coordinates)
    assert np.array_equal(areas, same_areas)
    whole = areas > 0.6 * float(np.max(areas))
    irradiance = sensor_map.irradiance_map(plate)
    even = count / (2.0 * math.pi * 100.0)
    assert np.abs(irradiance[whole] / even - 1.0).max() < 0.05
    np.testing.assert_allclose(irradiance * areas, sensor_map.signal_map(), rtol=1e-12)


def test_curved_detectors_say_what_they_are_and_what_they_cannot_do() -> None:
    """The getters, the flat areas, and the refusals."""
    plane = taffeta.Detector("screen", 20.0, 20.0, 20.0)
    assert (plane.radius_mm, plane.conic_constant) == (math.inf, 0.0)
    curved = plane.with_curvature(-12.0, -0.5)
    assert curved.radius_mm == pytest.approx(-12.0)
    assert (curved.conic_constant, curved.origin_mm) == (-0.5, plane.origin_mm)
    with pytest.raises(taffeta.TaffetaError):
        plane.with_curvature(0.0)
    angle = taffeta.SensorCoordinates.field_angle(-7.0)
    assert (angle.kind, angle.from_z_mm) == ("field_angle", -7.0)
    assert taffeta.SensorCoordinates.arc_length().from_z_mm is None

    plate, sphere, flat_one = bowl()
    grid = taffeta.MapGrid((-1.0, 1.0), (-1.0, 1.0), 4, 2)
    np.testing.assert_allclose(taffeta.sensor_cell_areas_mm2(plate, flat_one, grid), 0.5)
    assert taffeta.sensor_cell_areas_mm2(plate, sphere, grid).shape == (2, 4)
    with pytest.raises(taffeta.WaveguideError, match="other than zero"):
        taffeta.SensorMap(sphere, grid, coordinates=taffeta.SensorCoordinates.field_angle(0.0))
    with pytest.raises(taffeta.WaveguideError, match="folds over"):
        taffeta.sensor_cell_areas_mm2(plate, sphere, grid, taffeta.SensorCoordinates.field_angle(3.0))


# ------------------------------------------------------------------ the GIL


def test_a_long_deposit_lets_other_threads_work(
    expander: tuple[taffeta.Plate, int, int], replicas: Trace
) -> None:
    """Another Python thread makes progress in the middle of one deposit."""
    plate, eye, _ = expander
    copies = 1
    while True:
        detector = taffeta.CoherenceDetector(eye, 280, 60, (0.0, 14.0), (-3.0, 3.0), Mode.coherent())
        group = [replicas] * copies
        ticks, seconds = ticks_inside(
            lambda: detector.accumulate_complete_group(plate, group, 0, 0)
        )
        if seconds > 0.2:
            break
        copies *= 2
    assert ticks >= 5, f"{ticks} ticks in the middle of a {seconds:.2f} s deposit"
