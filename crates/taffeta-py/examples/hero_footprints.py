"""A white beam through a dispersive prism: a light-level map from hero footprints.

Each ray carries four wavelengths drawn from D65. With ray differentials on, every
companion wavelength also carries its own footprint on the detector, and the map
splats each one with its own shape. With matplotlib installed a figure comes with
the numbers.

    python crates/taffeta-py/examples/hero_footprints.py
"""

import numpy as np

import taffeta

#: The launch cell area of the differentials, mm².
CELL_AREA_MM2 = 0.02
#: How many hero bundles.
BUNDLES = 512


def main() -> None:
    """Trace, map and print, then plot if matplotlib is there."""
    glass = taffeta.presets().get("N-SF11")
    assert glass is not None
    air = taffeta.Material.constant("air", 1.0)
    section = taffeta.PrismSection.equilateral(20.0)
    prism = taffeta.PrismBuilder(glass, air, section).length_mm(20.0).build()
    detector = prism.add_detector(taffeta.Detector("screen", -25.0, 50.0, 50.0, tilt_y_deg=-45.0))

    domain = taffeta.WavelengthDomain.spectral(taffeta.SpectralSource.d65())
    importance = taffeta.HeroImportance(domain, taffeta.HeroDensity.color())
    source = taffeta.StochasticSource.with_axes(
        (-18.0, 5.0, 0.0), (0.95, 0.3122499, 0.0), (0.0, 0.0, 1.0), 550.0
    ).with_wavelength(domain)
    rays = source.sample_hero_batch(BUNDLES, 7, importance)

    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic()).with_differentials(CELL_AREA_MM2)
    batch = tracer.trace_hero(prism, rays, taffeta.HeroConfig.for_colour())
    footprints = batch.detector_footprints()
    used = batch.hit_weights() > 0.0
    area = np.abs(footprints.du[..., 0] * footprints.dv[..., 1] - footprints.du[..., 1] * footprints.dv[..., 0])
    print(f"{batch.hit_count()} hits from {len(rays)} bundles, {batch.splits()} splits")
    print(f"median footprint area {np.median(area[used]):.4f} mm2, {int((~footprints.valid[used]).sum())} invalid")

    eyebox = taffeta.Eyebox.new(detector, 64, 64, (-50.0, 50.0), (-50.0, 50.0), 1, 1)
    estimate = eyebox.irradiance_map_hero_differentials(taffeta.DifferentialEstimator(), prism, batch)
    report = estimate.energy_report
    print(f"map energy {estimate.energy:.6f}, peak {estimate.peak:.4e} /mm2")
    print(f"energy on the detector {report.hit_energy:.6f}, outside the window {report.outside_energy:.6f}")
    plot(estimate)


def plot(estimate: taffeta.IrradianceMap) -> None:
    """The light-level map, when matplotlib is installed."""
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("\nmatplotlib is not installed: skipping the plot (pip install matplotlib)")
        return

    figure, axes = plt.subplots(figsize=(6.0, 5.0))
    image = axes.imshow(estimate.values, origin="lower", extent=estimate.extent)
    axes.set(title="Irradiance on the screen", xlabel="x (mm)", ylabel="y (mm)")
    figure.colorbar(image, ax=axes, label="energy/mm²")
    figure.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
