"""A sampled eyebox study: uniformity with error bars at several eye positions.

A continuous source replaces the grid: every ray draws one scrambled Sobol point
from the in-coupler's pupil disc, a 2° field cone and a 24 nm band, so the 5-D
launch space is covered evenly by 256 rays instead of by a grid of the same size.
The run is deterministic, so the source is the only randomness, and the spread
between the eight batches is what the error bar is made of.

The same traced rays are binned into three eye windows, which is what a study of
an eyebox does: one draw, one shared ray set, one map and one uniformity figure
per position, each with the jackknife error bar the batches support.

With matplotlib installed a figure comes with the numbers, and without it the
numbers still do.

    python crates/taffeta-py/examples/sampled_eyebox.py
"""

import numpy as np

import taffeta

#: The wavelength of the guide, nm.
LAMBDA_NM = 532.0
#: The grating period, mm: `λ/Λ = 1.4` inside 1.8, so the guided order leaves at
#: 51° from the face normal and still clears the critical angle.
PERIOD_MM = 380e-6
#: The plate's index, and its thickness, mm.
N_PLATE = 1.8
THICKNESS_MM = 1.0
#: The plate's half width and half height, mm.
HALF_WIDTH_MM = 12.0
HALF_HEIGHT_MM = 3.0
#: The in-coupler's centre on the bottom face, and the out-coupler's span on the
#: top face, mm.
IN_COUPLER_X_MM = 1.0
OUT_COUPLER_FROM_MM = 2.0
OUT_COUPLER_TO_MM = 12.0
#: The out-coupler's per-hit efficiency: `η` in `Σ η(1−η)^k`.
ETA = 0.25
#: The eye windows' distance above the top face, mm.
EYE_RELIEF_MM = 5.0
#: The three eye-pupil positions along x, mm. The out-coupled beam lands between
#: x = 0 and 6 mm at the eye relief, so these walk across it.
EYE_POSITIONS_MM = [(1.5, 0.0), (3.0, 0.0), (4.5, 0.0)]
#: Each window's half sizes, mm, and its bins.
WINDOW_HALF_MM = (1.0, 1.5)
WINDOW_BINS = (4, 3)
#: The source: a 0.8 mm pupil disc, a 10° cone and a 24 nm band.
PUPIL_MM, CONE_DEG = 0.8, 10.0
BAND_NM = (520.0, 544.0)
#: The rays of one batch, and the batches a jackknife needs to be calibrated.
BATCH_RAYS, BATCHES = 256, taffeta.MIN_UNIFORMITY_BATCHES
#: The relative CV error the loop is asked for, and the uniformity metric it
#: stops on: a request of 5 % on the coefficient of variation.
TARGET_RMS = 0.05


def air() -> taffeta.Material:
    """Air, `n = 1`."""
    return taffeta.Material.constant("air", 1.0)


def plate_and_eye() -> tuple[taffeta.Plate, int]:
    """The expansion plate with its in-coupler, out-coupler and eye window."""
    in_coupler = taffeta.GratingSpec(
        taffeta.Aperture.rectangular(0.5, HALF_HEIGHT_MM).decentered(IN_COUPLER_X_MM, 0.0),
        PERIOD_MM,
        0.0,
        [(1, 1.0)],
    )
    out_coupler = taffeta.GratingSpec(
        taffeta.Aperture.rectangular(
            (OUT_COUPLER_TO_MM - OUT_COUPLER_FROM_MM) / 2.0, HALF_HEIGHT_MM
        ).decentered((OUT_COUPLER_TO_MM + OUT_COUPLER_FROM_MM) / 2.0, 0.0),
        PERIOD_MM,
        0.0,
        [(-1, ETA)],
    )
    plate = (
        taffeta.SlabBuilder(
            taffeta.Material.constant("glass1.8", N_PLATE), air(), THICKNESS_MM
        )
        .size(HALF_WIDTH_MM, HALF_HEIGHT_MM)
        .region(taffeta.Face.bottom(), in_coupler)
        .region(taffeta.Face.top(), out_coupler)
        .walls(taffeta.EdgeWalls.open())
        .named("expander")
        .build()
    )
    eye = plate.add_detector(
        taffeta.Detector("eye", EYE_RELIEF_MM, HALF_WIDTH_MM / 2.0, HALF_HEIGHT_MM)
    )
    return plate, eye


def source() -> taffeta.StochasticSource:
    """The continuous source: a disc on the in-coupler, a cone, and a band."""
    return (
        taffeta.StochasticSource(
            (IN_COUPLER_X_MM, 0.0, -1.0), (0.0, 0.0, 1.0), LAMBDA_NM
        )
        .with_pupil(taffeta.PupilDomain.disk(PUPIL_MM))
        .with_field(taffeta.FieldDomain.cone(np.deg2rad(CONE_DEG)))
        .with_wavelength(taffeta.WavelengthDomain.band(*BAND_NM))
        .with_sequence(taffeta.Sequence.sobol())
        .with_total_flux(1.0)
    )


def report(position: taffeta.SampledPosition, centre: tuple[float, float]) -> None:
    """Print one position's efficiency, its map and its uniformity with bars."""
    uniformity = position.uniformity
    print(
        f"eye x = {centre[0]:5.1f} mm: efficiency {position.efficiency:.6f}, "
        f"binned {float(np.sum(position.map)):.6f}, "
        f"{int(np.sum(position.map > 0.0))} of {position.map.size} bins lit"
    )
    print(
        f"                 rms {100.0 * position.rms:.2f} % over {position.bins} bins, "
        f"{position.batches} batches"
    )
    for metric, label in (
        (taffeta.UniformityMetric.min_over_max(), "min/max"),
        (taffeta.UniformityMetric.nine_point(), "9-point"),
        (taffeta.UniformityMetric.cv(), "cv     "),
    ):
        value = uniformity.metric_value(metric)
        error = uniformity.absolute_se(metric)
        print(f"                 {label} {value:.4f} ± {error:.4f}")


def main() -> None:
    """Sample the source once and read the eyebox at three eye positions."""
    plate, eye = plate_and_eye()
    launch = source()
    windows = taffeta.Eyebox.at_positions(
        eye, EYE_POSITIONS_MM, WINDOW_HALF_MM[0], WINDOW_HALF_MM[1], *WINDOW_BINS
    )
    print(
        f"plate: {2.0 * HALF_WIDTH_MM:.1f} x {2.0 * HALF_HEIGHT_MM:.1f} x "
        f"{THICKNESS_MM:.2f} mm, index {N_PLATE}, out-coupler eta {ETA}, open rim"
    )
    print(
        f"source: disc r {PUPIL_MM} mm, cone ±{CONE_DEG:.1f}°, band "
        f"{BAND_NM[0]:.0f}-{BAND_NM[1]:.0f} nm, {launch.sequence.kind()} sequence"
    )
    print(
        f"grid: {WINDOW_BINS[0]} x {WINDOW_BINS[1]} bins of "
        f"{2.0 * WINDOW_HALF_MM[0] / WINDOW_BINS[0]:.2f} mm at "
        f"{len(EYE_POSITIONS_MM)} eye positions"
    )

    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic().with_energy_cutoff(1e-6))
    positions = tracer.trace_sampled_positions(plate, launch, windows, BATCH_RAYS, BATCHES)
    print(
        f"\nmulti-position run: {BATCH_RAYS} rays x {BATCHES} batches, "
        f"one shared ray set for all {len(positions)} windows"
    )
    for position, centre in zip(positions, EYE_POSITIONS_MM):
        report(position, centre)

    # A target-error loop stops on the same figure: here on the relative CV
    # error, which is why it enforces MIN_UNIFORMITY_BATCHES batches first.
    on_axis = taffeta.Eyebox.at_positions(
        eye, [(EYE_POSITIONS_MM[1])], WINDOW_HALF_MM[0], WINDOW_HALF_MM[1], *WINDOW_BINS
    )[0]
    target = (
        taffeta.TargetError.sampled(TARGET_RMS)
        .with_batch_rays(BATCH_RAYS)
        .with_min_batches(4)
        .with_max_rays(16_384)
        .with_stop_metric(taffeta.StopMetric.uniformity_relative(taffeta.UniformityMetric.cv()))
    )
    traced = tracer.trace_to_target_sampled(plate, launch, on_axis, target)
    print(
        f"\ntarget loop: {TARGET_RMS:.0%} relative CV, {traced.batches} batches of "
        f"{BATCH_RAYS} rays ({traced.rays} rays), outcome {traced.outcome} after "
        f"{1000.0 * traced.seconds:.1f} ms"
    )
    print(
        f"             cv {traced.uniformity.value.cv:.4f} ± "
        f"{traced.uniformity.cv_se:.4f}, map rms {100.0 * traced.rms:.2f} %, "
        f"min/max {traced.uniformity.value.min_over_max:.4f} ± "
        f"{traced.uniformity.min_over_max_se:.4f}"
    )
    per_batch = [figure.cv for figure in traced.per_batch_uniformity]
    print(
        f"             per-batch cv spans {min(per_batch):.4f} to {max(per_batch):.4f}: "
        f"the pooled figure is not their average, which is the point of pooling"
    )

    plot(positions)


def plot(positions: list[taffeta.SampledPosition]) -> None:
    """The three maps and their uniformity bars, if matplotlib is here."""
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("\nmatplotlib is not installed: skipping the plot (pip install matplotlib)")
        return

    figure, (map_axes, bar_axes) = plt.subplots(1, 2, figsize=(11.0, 3.8))
    for position, centre in zip(positions, EYE_POSITIONS_MM):
        image = map_axes.imshow(
            position.map,
            origin="lower",
            aspect="auto",
            interpolation="nearest",
            cmap="viridis",
            extent=(
                centre[0] - WINDOW_HALF_MM[0],
                centre[0] + WINDOW_HALF_MM[0],
                -WINDOW_HALF_MM[1],
                WINDOW_HALF_MM[1],
            ),
        )
        figure.colorbar(image, ax=map_axes, label="delivered flux")
    map_axes.set(title="Eyebox maps, one shared ray set", xlabel="x (mm)", ylabel="y (mm)")

    centres = [centre[0] for centre in EYE_POSITIONS_MM]
    values = [position.uniformity.value.min_over_max for position in positions]
    errors = [position.uniformity.min_over_max_se for position in positions]
    bar_axes.errorbar(centres, values, yerr=errors, fmt="o-", capsize=4.0)
    bar_axes.set(
        title="Out-coupled uniformity against eye position",
        xlabel="eye pupil x (mm)",
        ylabel="min/max",
    )
    bar_axes.grid(alpha=0.3)

    figure.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
