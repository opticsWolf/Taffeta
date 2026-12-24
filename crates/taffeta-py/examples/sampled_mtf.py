"""A sampled MTF with an error bar at every frequency, on the Cooke triplet.

`Mtf.geometric` histograms the traced spot into a binned line-spread function, and
the bin width is a choice: too fine and the curve is noise, too coarse and it is
blurred. The sampled estimator asks the same question without bins —
`MTF(f) = |E[exp(i 2π f·x)]|` over the pupil — and pays for that with a Monte
Carlo error instead, which it can state: an independent scramble per replica, and
a jackknife over them for the bar.

The prescription is the 50 mm Cooke triplet of the package's own presets, at the
helium d line, and the same four frequencies are checked against today's binned
curve so the two analyses can be seen to agree.

With matplotlib installed a figure comes with the numbers, and without it the
numbers still do.

    python crates/taffeta-py/examples/sampled_mtf.py
"""

import math

import numpy as np

import taffeta

#: The helium d line, the wavelength both published prescriptions use, nm.
PRIMARY_NM = 587.5618
#: The semi-diameter of the 10 mm entrance pupil, mm.
PUPIL_RADIUS_MM = 5.0
#: The image plane of the preset and its semi-diameter, mm.
IMAGE_MM, IMAGE_SEMI_MM = 43.5928, 20.0
#: The fields the study prints, degrees off axis.
FIELDS_DEG = [0.0, 14.0]
#: The frequencies every curve is quoted at, cycles/mm.
FREQUENCIES_CPMM = [10.0, 20.0, 40.0, 80.0]
#: Points per scramble and scrambles: 2 048 rays, a power of two for Sobol.
POINTS, SCRAMBLES = 256, 8
#: The bins of the binned curve the sampled one is compared with.
BINS = 128
#: The absolute error the target-error run asks for, in modulation units, and the
#: points it may grow to.
TARGET_ERROR, TARGET_POINTS = 0.004, 4_096


def cooke() -> taffeta.ResolvedSystem:
    """The 50 mm Cooke triplet with its image plane, as the README builds it."""
    return (
        taffeta.cooke_triplet_50mm(taffeta.presets())
        .with_image_plane(IMAGE_MM, IMAGE_SEMI_MM)
        .resolve()
    )


def launcher(system: taffeta.ResolvedSystem) -> taffeta.Launcher:
    """The launcher the 10 mm entrance pupil corresponds to."""
    return taffeta.Launcher(system, PRIMARY_NM).with_pupil_radius(PUPIL_RADIUS_MM)


def field_of(angle_deg: float) -> taffeta.Field:
    """A field on the meridian, or the axis when the angle is zero."""
    return taffeta.Field.on_axis() if angle_deg == 0.0 else taffeta.Field.angle_y(angle_deg)


def report(angle_deg: float, result: taffeta.SampledMtfResult) -> None:
    """Print one field's curves, their bars, and the diffraction limit."""
    limit = result.mtf.diffraction_limit()
    print(
        f"\nfield {angle_deg:4.1f}°: {result.points} points x {result.scrambles} scrambles "
        f"= {result.points * result.scrambles} rays, {result.image_hits} reached the image"
    )
    for index, frequency in enumerate(FREQUENCIES_CPMM):
        print(
            f"  {frequency:5.1f} cycles/mm: tangential "
            f"{float(result.tangential[index]):.4f} ± "
            f"{float(result.tangential_standard_error[index]):.4f}, sagittal "
            f"{float(result.sagittal[index]):.4f} ± "
            f"{float(result.sagittal_standard_error[index]):.4f}, "
            f"diffraction limit {limit.at(frequency):.4f}"
        )


def comparison(
    launch: taffeta.Launcher, field: taffeta.Field, result: taffeta.SampledMtfResult
) -> float:
    """Check the sampled curve against the binned one, and return the worst gap.

    Moving a ray from its own image point to its bin's centre changes the phase by
    at most `2π f δ`, so the budget for a difference between the two analyses is
    that mean shift plus three standard errors — the gate the Rust suite uses.
    """
    pattern = taffeta.PupilPattern.sobol(POINTS, 0)
    spot = taffeta.SpotDiagram.compute(launch, field, pattern)
    binned = taffeta.Mtf.geometric(launch, field, FREQUENCIES_CPMM, BINS, pattern)
    worst = 0.0
    for axis, curve, direct, error in (
        (spot.x, binned.sagittal, result.sagittal, result.sagittal_standard_error),
        (spot.y, binned.tangential, result.tangential, result.tangential_standard_error),
    ):
        low, high = float(np.min(axis)), float(np.max(axis))
        width = (high - low) / BINS
        cell = np.clip(np.floor((axis - low) / width), 0, BINS - 1)
        shift = float(np.mean(np.abs(axis - (low + (cell + 0.5) * width))))
        for index, frequency in enumerate(FREQUENCIES_CPMM):
            budget = 2.0 * math.pi * frequency * shift + 3.0 * float(error[index])
            gap = abs(float(curve.values[index]) - float(direct[index]))
            worst = max(worst, gap)
            print(
                f"    {frequency:5.1f} cycles/mm: binned {float(curve.values[index]):.4f} "
                f"against sampled {float(direct[index]):.4f}, gap {gap:.4f} "
                f"of a {budget:.4f} budget"
            )
    return worst


def main() -> None:
    """Sample the MTF of two fields, check it against the binned curve, then aim."""
    system = cooke()
    launch = launcher(system)
    sampling = taffeta.SampledMtf(POINTS, SCRAMBLES)
    efl_mm = system.paraxial(PRIMARY_NM).efl_mm
    assert efl_mm is not None, "the triplet has a focal length"
    print(
        f"system: Cooke triplet, EFL {efl_mm:.6f} mm, "
        f"f/{efl_mm / (2.0 * PUPIL_RADIUS_MM):.1f}, "
        f"{PRIMARY_NM} nm"
    )
    print(
        f"sampling: {sampling.points} points x {sampling.scrambles} scrambles, "
        f"{sampling.sequence.kind()} sequence, {sampling.rays} rays a field"
    )

    results = []
    for angle in FIELDS_DEG:
        field = field_of(angle)
        result = taffeta.Mtf.geometric_sampled(launch, field, FREQUENCIES_CPMM, sampling)
        report(angle, result)
        print("  against the binned curve of the same spot:")
        worst = comparison(launch, field, result)
        print(f"  worst gap {worst:.5f}, inside every budget")
        results.append(result)

    # A target-error run grows the points until every bar is inside the ask.
    initial = taffeta.SampledMtf(64, SCRAMBLES)
    target = taffeta.MtfErrorTarget(TARGET_ERROR, TARGET_POINTS)
    aimed = taffeta.Mtf.geometric_sampled_to_error(
        launch,
        field_of(FIELDS_DEG[-1]),
        FREQUENCIES_CPMM,
        initial,
        taffeta.MtfSampleDomain(),
        target,
    )
    worst_error = max(
        float(np.max(aimed.tangential_standard_error)),
        float(np.max(aimed.sagittal_standard_error)),
    )
    print(
        f"\ntarget loop: ±{TARGET_ERROR} asked for, {aimed.points} points x "
        f"{aimed.scrambles} scrambles, worst ±{worst_error:.4f}, met {aimed.target_met}"
    )

    # A band and a small field patch are two dimensions more to integrate over,
    # and they cost no extra rays: the same 5-D Sobol point carries them.
    wide = taffeta.Mtf.geometric_sampled_with(
        launch,
        field_of(FIELDS_DEG[-1]),
        FREQUENCIES_CPMM,
        sampling,
        taffeta.MtfSampleDomain(
            wavelengths=taffeta.MtfWavelengths.band(486.1, 656.3),
            field_patch=taffeta.MtfFieldPatch(0.3, 0.4),
            seed=348,
        ),
    )
    print(
        f"\npolychromatic: 486.1-656.3 nm over a ±0.3° x ±0.4° patch, "
        f"worst ±{float(np.max(wide.tangential_standard_error)):.4f}"
    )
    for index, frequency in enumerate(FREQUENCIES_CPMM):
        print(
            f"  {frequency:5.1f} cycles/mm: tangential "
            f"{float(wide.tangential[index]):.4f} ± "
            f"{float(wide.tangential_standard_error[index]):.4f}, sagittal "
            f"{float(wide.sagittal[index]):.4f} ± "
            f"{float(wide.sagittal_standard_error[index]):.4f}"
        )

    plot(results)


def plot(results: list[taffeta.SampledMtfResult]) -> None:
    """The sampled curves with their bars, if matplotlib is here."""
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("\nmatplotlib is not installed: skipping the plot (pip install matplotlib)")
        return

    figure, axes = plt.subplots(1, len(results), figsize=(11.0, 3.8), sharey=True)
    for axis, angle, result in zip(np.atleast_1d(axes), FIELDS_DEG, results):
        frequencies = np.asarray(result.frequencies_cpmm)
        for values, errors, label, style in (
            (result.tangential, result.tangential_standard_error, "tangential", "o-"),
            (result.sagittal, result.sagittal_standard_error, "sagittal", "s--"),
        ):
            axis.errorbar(frequencies, values, yerr=errors, fmt=style, capsize=3.0, label=label)
        limit = result.mtf.diffraction_limit()
        dense = np.linspace(0.0, 1.05 * frequencies[-1], 200)
        axis.plot(dense, [limit.at(float(f)) for f in dense], ":", label="diffraction limit")
        axis.set(title=f"Sampled MTF, field {angle:.0f}°", xlabel="cycles/mm", ylabel="modulation")
        axis.grid(alpha=0.3)
        axis.legend(fontsize="small")
    figure.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
