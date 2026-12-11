"""The Cooke triplet through every sequential analysis the wheel carries.

Seidel sums, a Zernike fit, the spot radii at three fields, and the on-axis
point spread and modulation transfer functions — the same tutorial prescription
`crates/taffeta/tests` pins, at the same entrance pupil. The numbers are printed;
with matplotlib installed a summary figure comes with them, and without it the
numbers still do.

    python crates/taffeta-py/examples/cooke_analysis.py
"""

import numpy as np

import taffeta

#: The helium d line, nm: the wavelength the prescription is measured at.
LAMBDA_NM = 587.5618
#: The tutorial's entrance pupil semi-diameter, mm (a 10 mm stop).
PUPIL_RADIUS_MM = 5.0
#: The image distance the tutorial's last row leaves, mm.
IMAGE_MM = 43.5928
#: The fields of the spot diagram, degrees.
FIELDS_DEG = (0.0, 14.0, 20.0)
#: The pupil sampling of the diffraction analysis, and its FFT grid.
PUPIL = 64
GRID = 128
#: The frequencies the MTF is read at, cycles/mm.
MTF_FREQUENCIES = (10.0, 20.0, 30.0, 50.0)
#: The fringe terms the wavefront fit keeps.
ZERNIKE_TERMS = 15


def resolved_system() -> taffeta.ResolvedSystem:
    """The tutorial Cooke triplet, on the image plane and resolved."""
    catalogue = taffeta.presets()
    return taffeta.cooke_triplet_50mm(catalogue).with_image_plane(IMAGE_MM, 20.0).resolve()


def spots(launcher: taffeta.Launcher) -> list[tuple[float, taffeta.SpotDiagram]]:
    """The spot at each field, in degrees."""
    pattern = taffeta.PupilPattern.hexapolar(6)
    diagrams = []
    for field_deg in FIELDS_DEG:
        field = taffeta.Field.on_axis() if field_deg == 0.0 else taffeta.Field.angle_y(field_deg)
        diagrams.append((field_deg, taffeta.SpotDiagram.compute(launcher, field, pattern)))
    return diagrams


def main() -> None:
    """Print the analysis, then plot it if matplotlib is there."""
    resolved = resolved_system()
    paraxial = resolved.paraxial(LAMBDA_NM)
    efl = paraxial.efl_mm if paraxial.efl_mm is not None else float("nan")
    bfl = paraxial.bfl_mm if paraxial.bfl_mm is not None else float("nan")
    f_number = paraxial.f_number if paraxial.f_number is not None else float("nan")
    print(f"paraxial: EFL {efl:.6f} mm, BFL {bfl:.6f} mm, f/{f_number:.3f}")

    sums = taffeta.SeidelSums.compute(resolved, 0.0, LAMBDA_NM)
    print(
        "seidel (on axis): "
        f"S_I {sums.si:+.6e}  S_II {sums.sii:+.3e}  S_III {sums.siii:+.3e}  "
        f"S_IV {sums.siv:+.3e}  S_V {sums.sv:+.3e}"
    )
    print(
        f"                 Petzval sum {sums.petzval_sum:+.6e} 1/mm, "
        f"invariant {sums.invariant:+.6e}"
    )

    launcher = taffeta.Launcher(resolved, LAMBDA_NM).with_pupil_radius(PUPIL_RADIUS_MM)
    wavefront = taffeta.Wavefront.compute(
        launcher, taffeta.Field.on_axis(), taffeta.PupilPattern.hexapolar(6)
    )
    rms = wavefront.rms_waves if wavefront.rms_waves is not None else float("nan")
    peak = wavefront.peak_to_valley_waves if wavefront.peak_to_valley_waves is not None else float("nan")
    print(
        f"wavefront: RMS {rms:.6f} waves, peak-to-valley {peak:.6f} waves "
        f"over {len(wavefront.opd_waves)} samples"
    )

    fit = taffeta.ZernikeFit.compute(wavefront, "fringe", ZERNIKE_TERMS)
    print(
        f"zernike: {ZERNIKE_TERMS} fringe terms over {fit.samples} samples, "
        f"fit RMS {fit.rms_waves:.6f} waves, residual {fit.residual_rms_waves:.6f} waves"
    )
    for index in range(1, 5):
        n, m, value = fit.term(index)
        print(f"         Z({n},{m}) = {value:+.6f} waves")

    diagrams = spots(launcher)
    for field_deg, spot in diagrams:
        print(
            f"spot {field_deg:5.1f} deg: RMS {spot.rms_radius_mm * 1e3:7.4f} um, "
            f"geometric {spot.geometric_radius_mm * 1e3:7.4f} um, "
            f"{spot.used} of {spot.used + spot.blocked} rays"
        )

    psf = taffeta.DiffractionPsf.compute(launcher, taffeta.Field.on_axis(), PUPIL, GRID)
    print(
        f"psf: {psf.grid_size} x {psf.grid_size} at {psf.spacing_mm[0] * 1e3:.3f} x "
        f"{psf.spacing_mm[1] * 1e3:.3f} um per pixel, Strehl {psf.strehl:.4f}"
    )

    pupil = taffeta.PupilFunction.compute(launcher, taffeta.Field.on_axis(), PUPIL)
    mtf = taffeta.Mtf.diffraction(pupil)
    cutoff = mtf.tangential.cutoff_cpmm
    print(f"mtf: diffraction cutoff {cutoff:.2f} cycles/mm")
    for frequency in MTF_FREQUENCIES:
        tangential, sagittal = mtf.at(frequency)
        limit = taffeta.diffraction_limited_mtf(frequency, cutoff)
        print(
            f"     {frequency:4.0f} cycles/mm  tangential {tangential:.4f}  "
            f"sagittal {sagittal:.4f}  diffraction limit {limit:.4f}"
        )

    plot(diagrams, psf, mtf)


def plot(
    diagrams: list[tuple[float, taffeta.SpotDiagram]],
    psf: taffeta.DiffractionPsf,
    mtf: taffeta.Mtf,
) -> None:
    """The same numbers as a figure, when matplotlib is installed."""
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("\nmatplotlib is not installed: skipping the plot (pip install matplotlib)")
        return

    figure, (spot_axes, psf_axes, mtf_axes) = plt.subplots(1, 3, figsize=(13.0, 4.0))
    for field_deg, spot in diagrams:
        spot_axes.plot(spot.x * 1e3, spot.y * 1e3, ".", label=f"{field_deg:g}°")
    spot_axes.set(
        title="Spot diagram",
        xlabel="x (um)",
        ylabel="y (um)",
        aspect="equal",
    )
    spot_axes.legend(fontsize="small")
    spot_axes.grid(alpha=0.3)

    # The PSF is orders of magnitude wide, so log10 of it is what shows.
    samples = np.log10(np.maximum(psf.samples, 1e-30))
    half_x = 0.5 * psf.samples.shape[1] * psf.spacing_mm[0] * 1e3
    half_y = 0.5 * psf.samples.shape[0] * psf.spacing_mm[1] * 1e3
    image = psf_axes.imshow(
        samples,
        origin="lower",
        extent=(-half_x, half_x, -half_y, half_y),
        cmap="inferno",
    )
    figure.colorbar(image, ax=psf_axes, label="log10 intensity")
    psf_axes.set(title=f"Diffraction PSF (Strehl {psf.strehl:.3f})", xlabel="x (um)", ylabel="y (um)")

    frequencies = mtf.tangential.frequencies_cpmm
    mtf_axes.plot(frequencies, mtf.tangential.values, label="tangential")
    mtf_axes.plot(frequencies, mtf.sagittal.values, label="sagittal")
    mtf_axes.plot(frequencies, mtf.diffraction_limit().values, "--", label="diffraction limit")
    mtf_axes.set(title="MTF", xlabel="cycles/mm", ylabel="modulation", ylim=(0.0, 1.05))
    mtf_axes.legend(fontsize="small")
    mtf_axes.grid(alpha=0.3)

    figure.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
