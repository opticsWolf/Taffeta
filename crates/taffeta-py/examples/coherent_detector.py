"""Interference in a pupil expander, and what a flat sensor makes of it.

A pupil expander sends many copies of one beam to the eye. With a laser the
copies interfere; with an LED the path differences between them are longer than
its coherence length, and their powers add. The first part shows both on the same
trace.

The second part crosses two p-polarized beams on a detector, one along the normal
and one at an angle. Their fields are not parallel, so a flat sensor sees fringes
with less contrast than the light carries.

The third part crosses two beams of orthogonal polarization. They make no fringes,
but their polarization changes across the detector. A polarimetric camera, with an
analyzer in front of every cell, measures it.

With matplotlib installed a figure comes with the numbers.

    python crates/taffeta-py/examples/coherent_detector.py
"""

import math
from collections.abc import Iterator

import numpy as np
import numpy.typing as npt

import taffeta

#: The wavelength, nm.
LAMBDA_NM = 532.0
#: The spectral widths of the two sources, nm, full width at half maximum.
LASER_WIDTH_NM, LED_WIDTH_NM = 0.0001, 20.0
#: The eyebox: its cells along x and y, and its extent, mm.
CELLS = (56, 6)
EXTENT_X_MM, EXTENT_Y_MM = (0.0, 14.0), (-3.0, 3.0)
#: The height of the detector above the plate's lower face, mm.
EYE_Z_MM = 5.0
#: Incidence angles of the second crossing beam, degrees.
ANGLES_DEG = (0.0, 30.0, 50.0, 70.0)

Map = npt.NDArray[np.float64]


def expander() -> tuple[taffeta.Plate, int]:
    """A plate whose out-coupled copies overlap, and the detector above it."""
    period_mm = 380e-6
    in_coupler = taffeta.Aperture.rectangular(2.5, 3.0)
    out_coupler = taffeta.Aperture.rectangular(5.0, 3.0).decentered(7.0, 0.0)
    plate = (
        taffeta.SlabBuilder(
            taffeta.Material.constant("glass", 1.8), taffeta.Material.constant("air", 1.0), 1.0
        )
        .size(14.0, 3.0)
        .region(taffeta.Face.bottom(), taffeta.GratingSpec(in_coupler, period_mm, 0.0, [(1, 1.0)]))
        .region(taffeta.Face.top(), taffeta.GratingSpec(out_coupler, period_mm, 0.0, [(-1, 0.3)]))
        .walls(taffeta.EdgeWalls.absorbing())
        .build()
    )
    eye = plate.add_detector(taffeta.Detector("eye", EYE_Z_MM, 8.0, 3.0, center_x_mm=7.0))
    return plate, eye


def copies(plate: taffeta.Plate, eye: int, tracer: taffeta.BeamTracer) -> list[tuple[str, Map]]:
    """The eyebox under a source without interference, an LED and a laser."""
    corners = [(-2.0, -1.0, -5.0), (2.0, -1.0, -5.0), (2.0, 1.0, -5.0), (-2.0, 1.0, -5.0)]
    launch = taffeta.BeamLaunch(corners, (0.0, 0.0, 1.0), LAMBDA_NM).with_jones(1.0, 0.0, 0.0, 0.0)
    trace = tracer.trace_field_with_phase(plate, launch)
    print(f"{len(trace)} footprints on the detector, {trace.result.delivered:.6f} of the power")
    centre = (7.0, 0.0)
    paths = trace.optical_paths_mm(centre)
    print(f"optical paths at {centre} mm: {paths.min():.4f} to {paths.max():.4f} mm")

    maps = []
    for name, mode in [
        ("incoherent", taffeta.CoherenceMode.incoherent()),
        ("LED", taffeta.CoherenceMode.partially_coherent(LED_WIDTH_NM)),
        ("laser", taffeta.CoherenceMode.partially_coherent(LASER_WIDTH_NM)),
    ]:
        detector = taffeta.CoherenceDetector(eye, *CELLS, EXTENT_X_MM, EXTENT_Y_MM, mode)
        detector.accumulate(plate, trace, source_point=0, polarization_state=0)
        maps.append((name, detector.energy_map()))
    reference = maps[0][1]
    lit = reference > 1e-9 * reference.max()
    for name, energy in maps:
        change = float(np.max(np.abs(energy[lit] / reference[lit] - 1.0)))
        width = {"LED": LED_WIDTH_NM, "laser": LASER_WIDTH_NM}.get(name)
        length = "" if width is None else (
            f", coherence length {taffeta.gaussian_coherence_length_mm(LAMBDA_NM, width):.4g} mm"
        )
        print(f"  {name:10s} largest change of a cell by interference {change:.4f}{length}")
    return maps


def crossing_pair(
    plate: taffeta.Plate, tracer: taffeta.BeamTracer, angle_deg: float, phase: complex
) -> Iterator[taffeta.PhasedBeamResult]:
    """Two p-polarized beams of equal irradiance on the detector, traced on demand."""
    for theta, amplitude in ((0.0, 1.0 + 0.0j), (math.radians(angle_deg), phase)):
        sin, cos = math.sin(theta), math.cos(theta)
        field = (amplitude * cos, 0.0j, -amplitude * sin)
        yield tracer.trace_field_with_phase(plate, near_wave((sin, 0.0, cos), field))


def near_wave(
    direction: tuple[float, float, float], field: tuple[complex, complex, complex]
) -> taffeta.BeamLaunch:
    """A square plane wave that starts just before the detector.

    Its footprint is the launch square, so equal fields give equal irradiance.
    """
    corners = [(6.8, -0.2), (7.2, -0.2), (7.2, 0.2), (6.8, 0.2)]
    polygon = [(x, y, EYE_Z_MM - 0.02) for x, y in corners]
    return taffeta.BeamLaunch(polygon, direction, LAMBDA_NM).with_field(field)


def contrast(
    plate: taffeta.Plate, eye: int, tracer: taffeta.BeamTracer, angle_deg: float, flat: bool
) -> float:
    """The fringe contrast in one cell far smaller than a fringe.

    Four relative phases a quarter turn apart sample the fringe.
    """
    extent_x, extent_y = (7.0, 7.0 + 1e-6), (0.0, 0.01)
    energies = []
    for phase in (1.0, 1.0j, -1.0, -1.0j):
        detector = taffeta.CoherenceDetector(
            eye, 1, 1, extent_x, extent_y, taffeta.CoherenceMode.coherent()
        )
        if flat:
            detector = detector.with_sensor(taffeta.ProjectingSensor())
        # One source point is complete after this call, so no beam is kept.
        detector.accumulate_complete_group(
            plate, crossing_pair(plate, tracer, angle_deg, phase), 0, 0
        )
        energies.append(detector.total_energy)
    swing = math.hypot(energies[0] - energies[2], energies[1] - energies[3])
    return 2.0 * swing / sum(energies)


def camera(plate: taffeta.Plate, eye: int, tracer: taffeta.BeamTracer) -> None:
    """A polarimetric camera under two orthogonal beams, and its power ledger."""
    silicon = taffeta.Material.constant("silicon", 4.1, 0.05)
    sensor = (
        taffeta.ProjectingSensor()
        .with_response(taffeta.SensorResponse.uncoated(silicon))
        .with_analyzer_mosaic(2, taffeta.Analyzer.linear_set())
    )
    detector = taffeta.CoherenceDetector(
        eye, 40, 8, (6.9, 7.1), (-0.1, 0.1), taffeta.CoherenceMode.coherent()
    ).with_sensor(sensor)
    # One turn of the relative phase takes 0.3 mm at this angle.
    tilt = math.radians(0.1)
    pair = [
        near_wave((0.0, 0.0, 1.0), (1.0, 0.0, 0.0)),
        near_wave((math.sin(tilt), 0.0, math.cos(tilt)), (0.0, 1.0, 0.0)),
    ]
    traces = (tracer.trace_field_with_phase(plate, launch) for launch in pair)
    detector.accumulate_complete_group(plate, traces, 0, 0)
    ledger = detector.ledger
    assert ledger is not None
    print("polarimetric camera under orthogonal beams, shares of the incident power:")
    for name in ("response_loss", "projected_away", "analyzer_loss", "outside", "recorded"):
        print(f"  {name:15s} {getattr(ledger.power, name) / ledger.power.incident:.6f}")
    print(f"  {'interference':15s} {ledger.interference / ledger.power.incident:+.6f}")
    print(f"  the ledger closes to {abs(ledger.accounted / ledger.power.incident - 1.0):.0e}")

    # The four cells of a tile give its linear Stokes parameters. The cells see
    # slightly different light, so the camera is not exact.
    signal = detector.signal_map()
    tiles = np.stack(
        [signal[0::2, 0::2], signal[0::2, 1::2], signal[1::2, 0::2], signal[1::2, 1::2]], axis=-1
    )
    measured = taffeta.recover_linear_stokes(tiles)[0]
    stokes = detector.stokes_map()
    energy = stokes[0, :, 0]
    print(f"  the energy varies by {np.ptp(energy) / energy.mean():.0e} along x, but S2/S0 turns:")
    print("       x (mm)   camera    light")
    for column in (0, 6, 12, 18):
        light = stokes[0, 2 * column : 2 * column + 2].sum(axis=0)
        ratio = measured[column, 2] / measured[column, 0]
        x = 6.9 + 0.01 * (column + 0.5)
        print(f"       {x:.3f}   {ratio:+.4f}   {light[2] / light[0]:+.4f}")


def main() -> None:
    """Print the analysis, then plot it if matplotlib is there."""
    plate, eye = expander()
    tracer = taffeta.BeamTracer(taffeta.BeamConfig(merge="none", polarized=True))
    maps = copies(plate, eye, tracer)

    print("fringe contrast of two p-polarized beams, one along the normal:")
    print("   angle   arriving   flat sensor   2 cos / (1 + cos^2)")
    for angle_deg in ANGLES_DEG:
        arriving = contrast(plate, eye, tracer, angle_deg, flat=False)
        flat = contrast(plate, eye, tracer, angle_deg, flat=True)
        cos = math.cos(math.radians(angle_deg))
        print(f"  {angle_deg:4.0f} deg  {arriving:.6f}    {flat:.6f}      {2 * cos / (1 + cos * cos):.6f}")

    camera(plate, eye, tracer)
    plot(maps)


def plot(maps: list[tuple[str, Map]]) -> None:
    """The row of cells through the middle, when matplotlib is installed."""
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("\nmatplotlib is not installed: skipping the plot (pip install matplotlib)")
        return

    figure, axes = plt.subplots(figsize=(7.0, 4.0))
    edges = np.linspace(*EXTENT_X_MM, CELLS[0] + 1)
    centres = 0.5 * (edges[:-1] + edges[1:])
    for name, energy in maps:
        axes.step(centres, energy[CELLS[1] // 2], where="mid", label=name)
    axes.set(title="Overlapping copies in an eyebox", xlabel="x (mm)", ylabel="energy per cell")
    axes.legend(fontsize="small")
    axes.grid(alpha=0.3)
    figure.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
