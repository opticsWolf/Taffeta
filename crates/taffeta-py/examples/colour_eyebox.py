"""Eyebox colour uniformity and photometric calibration on a TiO2 partial-mirror cascade.

Traces a D65 white source through a four-mirror graded TiO2 thin-film cascade
using hero-wavelength sampling across independent Sobol batches, builds a
per-cell :class:`taffeta.ColourMap` with leave-one-batch-out jackknife 95 %
confidence intervals, compares binned vs shared-bandwidth L5 adaptive KDE, and
plots the display sRGB image, ``Δu′v′``, ``ΔE₀₀``, and illuminance maps when
matplotlib is installed.
"""

from __future__ import annotations

import numpy as np

import taffeta


def build_tio2_cascade() -> tuple[taffeta.Cascade, int]:
    """Four-mirror cascade with graded TiO2 thin-film coatings (35–78 nm)."""
    glass = taffeta.Material.constant("glass", 1.52)
    air = taffeta.Material.constant("air", 1.0)
    tio2 = taffeta.Material.constant("TiO2", 2.35)
    registry = taffeta.MaterialRegistry()
    registry.insert(tio2)
    registry.insert(glass)

    builder = taffeta.CascadeBuilder(glass, air, 2.0).size(20.0, 6.0)
    for i, t_nm in enumerate((35.0, 48.0, 62.0, 78.0)):
        stack = taffeta.LayerStack([taffeta.Layer("TiO2", t_nm)])
        coating = taffeta.Coating(stack, registry)
        x = -6.0 + 4.0 * i
        spec = taffeta.MirrorSpec((x, 0.0, 1.0), 1.4, 5.0, (0.0, -45.0, 0.0)).coating(coating)
        builder = builder.mirror(spec)

    cascade = builder.build()
    det_id = cascade.add_detector(taffeta.Detector("eyebox", 6.0, 16.0, 6.0))
    return cascade, det_id


def main() -> None:
    cascade, det_id = build_tio2_cascade()
    d65 = taffeta.SpectralSource.d65()
    domain = taffeta.WavelengthDomain.spectral(d65)
    importance = taffeta.HeroImportance(domain, taffeta.HeroDensity.color())

    source = (
        taffeta.StochasticSource.with_axes(
            (-9.0, 0.0, 1.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), 550.0
        )
        .with_pupil(taffeta.PupilDomain.rectangle(0.4, 1.5))
        .with_wavelength(domain)
        .with_sequence(taffeta.Sequence.sobol())
    )

    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())
    hero_cfg = taffeta.HeroConfig.for_colour()

    batches = [
        tracer.trace_hero(cascade, source.sample_hero_batch(512, 100 + b, importance), hero_cfg)
        for b in range(8)
    ]

    eyebox = taffeta.Eyebox.new(det_id, 8, 2, (-8.0, 8.0), (-2.0, 2.0), 1, 1)
    cal = taffeta.PhotometricCalibration(source_flux_w=1.0)
    cfg = taffeta.ColourReportConfig(
        white=taffeta.ColourWhite.d65(),
        calibration=cal,
        estimator=taffeta.ColourEstimator.binned(taffeta.SubBin.cloud_in_cell()),
    )
    cmap = eyebox.colour_map_from_hero_batches(cascade, batches, cfg)

    kde_cfg = cfg.with_estimator(
        taffeta.ColourEstimator.adaptive_kde(taffeta.AdaptiveKde.abramson(1.4, 0.5))
    )
    kde_map = eyebox.colour_map_from_hero_batches(cascade, batches, kde_cfg)

    s = cmap.summary
    u = cmap.summary_uncertainty
    assert u is not None
    print(
        f"colour eyebox ({cmap.nx}x{cmap.ny}, {s.included_cells}/{s.total_cells} lit): "
        f"max du'v' {s.max_delta_uv_prime:.4f} +/- {u.max_delta_uv_prime.half_width_95:.4f}, "
        f"p95 du'v' {s.p95_delta_uv_prime:.4f}, "
        f"max dE00 {s.max_delta_e2000:.2f} +/- {u.max_delta_e2000.half_width_95:.2f}"
    )
    print(
        f"illuminance ({s.luminance_unit}): "
        f"min {s.min_luminance:.1f}, max {s.max_luminance:.1f}, "
        f"min/max {s.luminance_min_over_max:.3f} +/- {u.luminance_min_over_max.half_width_95:.3f}"
    )
    print(
        f"KDE smooth map: max du'v' {kde_map.summary.max_delta_uv_prime:.4f}, "
        f"max dE00 {kde_map.summary.max_delta_e2000:.2f}"
    )

    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed; skipping colour eyebox plot")
        return

    fig, axes = plt.subplots(2, 2, figsize=(10, 6), constrained_layout=True)
    ext = cmap.extent

    axes[0, 0].imshow(np.clip(cmap.display_rgb(), 0.0, 1.0), origin="lower", extent=ext, aspect="auto")
    axes[0, 0].set_title("Display sRGB (auto-exposed)")

    im1 = axes[0, 1].imshow(cmap.delta_uv_prime(), origin="lower", extent=ext, aspect="auto", cmap="viridis")
    axes[0, 1].set_title(r"$\Delta u'v'$ vs D65")
    fig.colorbar(im1, ax=axes[0, 1])

    im2 = axes[1, 0].imshow(cmap.delta_e2000(), origin="lower", extent=ext, aspect="auto", cmap="magma")
    axes[1, 0].set_title(r"$\Delta E_{00}$ vs D65")
    fig.colorbar(im2, ax=axes[1, 0])

    im3 = axes[1, 1].imshow(cmap.luminance(), origin="lower", extent=ext, aspect="auto", cmap="inferno")
    axes[1, 1].set_title(f"Illuminance ({s.luminance_unit})")
    fig.colorbar(im3, ax=axes[1, 1])

    for ax in axes.flat:
        ax.set_xlabel("x (mm)")
        ax.set_ylabel("y (mm)")

    plt.close(fig)


if __name__ == "__main__":
    main()
