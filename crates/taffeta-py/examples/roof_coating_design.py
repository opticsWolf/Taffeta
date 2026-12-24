"""A phase coating for a roof pentaprism, and the image it saves.

A roof splits the pupil into two halves that meet the two roof faces in opposite
order. Total reflection gives s and p different phases, so the halves leave with
different polarizations and interfere badly: the image blurs across the ridge.

This designs four films that remove most of the phase difference, puts them on the
roof, and compares the image with a bare and with an ideal roof. The same prism
then gets a metal on its flat reflector, and a ridge of finite width.

With matplotlib installed a figure comes with the numbers.

    python crates/taffeta-py/examples/roof_coating_design.py
"""

import math

import numpy as np
import numpy.typing as npt

import taffeta

#: The design band and the wavelength of the image, nm.
BAND_NM = (524.0, 540.0)
LAMBDA_NM = 532.0
#: The prism's face, mm.
FACE_MM = 25.0
#: Incidence cosine of an axial beam on a roof face: acos(cos 22.5° cos 45°) = 49.2°.
ROOF_COS = math.cos(math.radians(22.5)) * math.cos(math.radians(45.0))
#: Launch polarization, linear at -45° in the launch plane.
INPUT = (math.sqrt(0.5) + 0.0j, -math.sqrt(0.5) + 0.0j)
#: Pupil samples across, their extent in mm, and the size of the image grid.
PUPIL, PUPIL_MM, GRID = 32, 6.0, 128


def material(name: str) -> taffeta.Material:
    """A material of the built-in catalogue."""
    found = taffeta.presets().get(name)
    if found is None:
        raise SystemExit(f"{name} is not in the catalogue")
    return found


def design_coating(films: taffeta.MaterialRegistry) -> taffeta.PhaseCoatingDesign:
    """Four films between glass and air, for the whole band and a small cone."""
    return taffeta.optimize_phase_coating(
        [taffeta.PhaseLayer(name, 8.0, 150.0) for name in ("fused silica", "diamond") * 2],
        films,
        wavelengths_nm=np.linspace(*BAND_NM, 9),
        incidence_cosines=ROOF_COS + np.linspace(-0.004, 0.004, 9),
        incident=material("N-BK7"),
        exit=taffeta.Material.vacuum(),
        reflectance_floor=0.999,
    )


def prism(
    roof: taffeta.RoofCoating, metal: taffeta.MetalMirror | None = None
) -> taffeta.RoofPrism:
    """A roof pentaprism in N-BK7. Its flat reflector is ideal without a metal."""
    builder = taffeta.RoofPrismBuilder.pentaprism(
        material("N-BK7"), taffeta.Material.vacuum(), FACE_MM
    ).roof_coating(roof)
    if metal is not None:
        builder = builder.reflector_coating(metal)
    return builder.build()


def pupil(roof: taffeta.RoofPrism, ridge_mm: float = 0.0) -> taffeta.JonesPupil:
    """The polarized pupil behind the prism, with a blocked strip on the ridge."""
    roles = dict(roof.roles)
    head = [roles["entrance"], roles["reflecting"]]
    halves = [roles["roof_a"], roles["roof_b"]]
    routes = [[*head, *order, roles["exit"]] for order in (halves, halves[::-1])]
    # The beam leaves along -x, so the detector faces that way.
    screen = taffeta.Detector.at("exit", (-20.0, 13.0, 0.0), 40.0, 40.0, (0.0, -90.0, 0.0))
    spec = taffeta.PrismPupilSpec(
        launch_origin_mm=(11.0, -8.0, 0.0),
        launch_tilts_deg=(-90.0, 0.0, 0.0),
        size=PUPIL,
        diameter_mm=PUPIL_MM,
        aperture=taffeta.Aperture.rectangular(PUPIL_MM, PUPIL_MM),
        wavelength_nm=LAMBDA_NM,
        detector=roof.add_detector(screen),
        routes=routes,
        output_axes=((0.0, 1.0, 0.0), (0.0, 0.0, 1.0)),
        bandwidth=(0.2, 0.2),
        ridge=taffeta.RidgeMask(roof.ridge, ridge_mm),
    )
    return taffeta.trace_prism_pupil(roof, spec).for_polarization(INPUT)


def report(label: str, light: taffeta.JonesPupil) -> npt.NDArray[np.float64]:
    """Prints the image quality of one prism and returns its point image.

    The MTF is across the ridge, at a shift of a quarter of the pupil. The peak is
    against a lossless pupil, so it also contains the reflection losses.
    """
    mtf = taffeta.Mtf.diffraction_jones(light).tangential
    psf = taffeta.DiffractionPsf.from_jones_pupil(light, GRID)
    print(f"  {label:<32s} {mtf.values[PUPIL // 4]:.4f}   {psf.strehl:.4f}")
    return psf.samples


def main() -> None:
    """Design, compare, then plot if matplotlib is there."""
    films = taffeta.MaterialRegistry()
    for name in ("fused silica", "diamond"):
        films.insert(material(name))
    design = design_coating(films)
    thicknesses = ", ".join(f"{d:.1f}" for d in design.stack.thicknesses_nm())
    print(f"films from the glass: {thicknesses} nm")
    print(f"  worst s-p phase difference in the band: {design.max_retardance_rad:.4f} rad")
    print(f"  smallest reflectance: {design.min_reflectance:.6f}")

    coated = taffeta.RoofCoating.stack(taffeta.Coating(design.stack, films))
    ideal = taffeta.RoofCoating.ideal_phase_corrected()
    print(f"image at {LAMBDA_NM:.0f} nm:")
    print("                                    MTF      peak")
    bare_image = report("bare roof", pupil(prism(taffeta.RoofCoating.bare())))
    coated_image = report("coated roof", pupil(prism(coated)))
    report("ideal roof", pupil(prism(ideal)))
    for metal in (taffeta.MetalMirror.silver(), taffeta.MetalMirror.aluminum()):
        report(f"coated roof, {metal.kind()} reflector", pupil(prism(coated, metal)))
    for ridge_mm in (0.02, 0.2):
        report(f"coated roof, {ridge_mm} mm ridge", pupil(prism(coated), ridge_mm))
    plot(bare_image, coated_image)


def plot(bare: npt.NDArray[np.float64], coated: npt.NDArray[np.float64]) -> None:
    """The point image of the bare and of the coated roof."""
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("\nmatplotlib is not installed: skipping the plot (pip install matplotlib)")
        return
    figure, axes = plt.subplots(1, 2, figsize=(9, 4))
    window = slice(GRID // 2 - 16, GRID // 2 + 16)
    for axis, samples, title in zip(axes, (bare, coated), ("bare roof", "coated roof")):
        shown = axis.imshow(samples[window, window], vmin=0.0, vmax=1.0, origin="lower")
        axis.set_title(title)
        axis.set_xlabel("image x, pixels")
        axis.set_ylabel("image y, pixels")
    figure.colorbar(shown, ax=axes, label="intensity against the ideal peak")
    plt.show()


if __name__ == "__main__":
    main()
