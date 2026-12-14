"""Light-level (irradiance) maps: ray tubes, ray differentials and adaptive KDE.

Demonstrates the L-series irradiance estimators from Python:
1. Analytic 2-D Gaussian beam (sigma = 2 mm, peak at x = 1 mm):
   - RayTubes with curvature uncertainty on a rectangular grid;
   - AdaptiveKde (k-NN and Abramson) and ProgressiveKde on scattered hits.
2. Waveguide eyebox irradiance map:
   - RayTubes vs DifferentialEstimator agreement on a 1-D pupil expander,
     plus energy closure and uniformity directly from the irradiance map.

Plotting is skipped when matplotlib is not installed.
"""

from __future__ import annotations

import math

import numpy as np

import taffeta


def gaussian_demo() -> None:
    sigma = 2.0
    cx, cy = 1.0, 0.0
    peak_true = 1.0 / (2.0 * math.pi * sigma * sigma)
    grid = taffeta.MapGrid((-7.125, 9.125), (-8.125, 8.125), 65, 65)

    # 1. Scattered hits (10_000) -> AdaptiveKde (k-NN and Abramson) + ProgressiveKde.
    rng = np.random.default_rng(42)
    n_hits = 10_000
    pts = rng.normal(loc=(cx, cy), scale=sigma, size=(n_hits, 2))
    energies = np.full(n_hits, 1.0 / n_hits, dtype=np.float64)

    knn_map = taffeta.AdaptiveKde.knn().estimate_points(grid, pts, energies)
    abr_map = taffeta.AdaptiveKde.abramson().estimate_points(grid, pts, energies)

    knn_err = (knn_map.peak - peak_true) / peak_true * 100.0
    abr_err = (abr_map.peak - peak_true) / peak_true * 100.0
    closure = abs(
        knn_map.energy + knn_map.energy_report.outside_energy - knn_map.energy_report.hit_energy
    )
    print(
        f"gaussian KDE (10k hits): peak_true={peak_true:.6f} "
        f"knn={knn_map.peak:.6f} ({knn_err:+.2f}%) "
        f"abramson={abr_map.peak:.6f} ({abr_err:+.2f}%) "
        f"lower_bound={knn_map.peak_is_lower_bound} closure={closure:.2e}"
    )

    prog = taffeta.ProgressiveKde(grid, taffeta.AdaptiveKde.knn(), alpha=0.7)
    for _ in range(8):
        p = rng.normal(loc=(cx, cy), scale=sigma, size=(1_000, 2))
        e = np.full(1_000, 1.0 / 1_000, dtype=np.float64)
        prog.push_points(p, e)
    pmap = prog.current_map()
    print(
        f"progressive KDE ({prog.passes} passes): peak={pmap.peak:.6f} "
        f"next_scale={prog.next_bandwidth_scale:.4f}"
    )


def waveguide_demo() -> None:
    glass = taffeta.Material.constant("glass", 1.8)
    air = taffeta.Material.constant("air", 1.0)
    plate = (
        taffeta.SlabBuilder(glass, air, 1.0)
        .size(12.0, 4.0)
        .region(
            taffeta.Face.bottom(),
            taffeta.GratingSpec(
                taffeta.Aperture.rectangular(1.0, 3.0).decentered(1.0, 0.0),
                380e-6,
                0.0,
                [(1, 1.0)],
            ),
        )
        .region(
            taffeta.Face.top(),
            taffeta.GratingSpec(
                taffeta.Aperture.rectangular(5.0, 3.0).decentered(7.0, 0.0),
                380e-6,
                0.0,
                [(-1, 0.3)],
            ),
        )
        .walls(taffeta.EdgeWalls.open())
        .build()
    )
    eye_id = plate.add_detector(taffeta.Detector("eye", 5.0, 5.0, 3.0, center_x_mm=7.0))
    source = (
        taffeta.SourceGrid((1.0, 0.0, -5.0), (0.0, 0.0, 1.0), [532.0])
        .with_pupil(taffeta.PupilGrid.square(0.4, 0.4, 9, 9))
    )
    eyebox = taffeta.Eyebox.from_source(eye_id, source, 24, 12, 5.0, 3.0)

    cfg = taffeta.TraceConfig.deterministic()
    batch = taffeta.Tracer(cfg).trace_source(plate, source)
    # trace_source derives the exact launch cell area from source.pupil automatically.
    diff_batch = taffeta.Tracer(cfg).with_differentials().trace_source(plate, source)

    tube_map = eyebox.irradiance_map(taffeta.RayTubes(), plate, source, batch)
    diff_map = eyebox.irradiance_map(taffeta.DifferentialEstimator(), plate, source, diff_batch)
    unif = taffeta.Uniformity.from_irradiance(tube_map)
    print(
        f"waveguide eyebox: tubes energy={tube_map.energy:.6f} (sheets={tube_map.sheets.sheet_count}) "
        f"diff energy={diff_map.energy:.6f} nine_point={unif.nine_point:.4f}"
    )

    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed; skipping plot.")
        return

    fig, axes = plt.subplots(1, 2, figsize=(9, 3.5))
    axes[0].imshow(tube_map.values, origin="lower", extent=tube_map.extent, aspect="auto")
    axes[0].set_title("RayTubes")
    axes[1].imshow(diff_map.values, origin="lower", extent=diff_map.extent, aspect="auto")
    axes[1].set_title("DifferentialEstimator")
    fig.tight_layout()
    plt.close(fig)


def main() -> None:
    gaussian_demo()
    waveguide_demo()


if __name__ == "__main__":
    main()
