"""The second-order ghosts of a Cooke triplet: screen, real rays and findings.

The paraxial screen ranks every ghost of the lens, second order and on axis. The
best ones, and every ghost that focuses inside a glass element, are then traced
with real rays. A finding is a place to check against the material's damage
threshold, not a verdict: the numbers are per unit of launched power. With
matplotlib installed a figure comes with the numbers.

    python crates/taffeta-py/examples/ghost_analysis.py
"""

import taffeta

#: The helium d line, nm.
LAMBDA_NM = 587.5618


def triplet() -> taffeta.System:
    """A Cooke triplet with model glasses and its image plane."""
    sphere = taffeta.Row.sphere
    builder = taffeta.SystemBuilder()
    for row in [
        sphere(30.0189, 4.0).index(1.62041),
        sphere(-63.0945, 4.21698),
        sphere(-18.2466, 4.0).index(1.62004),
        sphere(31.338, 2.17393).semi_diameter(4.0),
        sphere(623.507, 4.0).index(1.62041),
        sphere(-16.4225, 43.5928),
    ]:
        builder = builder.row(row)
    return builder.with_stop(3).build(taffeta.MaterialLibrary()).with_image_plane(43.5928)


def main() -> None:
    """Print the screen and the findings, then plot if matplotlib is there."""
    analysis = taffeta.GhostAnalysis.compute(triplet(), LAMBDA_NM)
    screen = analysis.screen
    print(f"{len(screen)} ghosts of {screen.surfaces} surfaces, pupil radius {screen.pupil_radius_mm:.4f} mm")
    print("best ranked (first reflection, second reflection):")
    for ghost in screen.ghosts[:5]:
        inside = " focuses inside glass" if ghost.focuses_in_element() else ""
        print(f"  ({ghost.path.first}, {ghost.path.second})  score {ghost.score:.3e} /mm2{inside}")
    print(f"{len(analysis.traced)} ghosts traced, {len(analysis.findings)} findings, brightest first:")
    for finding in analysis.findings[:5]:
        station = finding.station
        where = "inside glass" if station.kind == "in_element" else f"surface {station.surface}"
        print(
            f"  ({finding.path.first}, {finding.path.second})  {where:<13} "
            f"peak {station.light.peak():.3e} /mm2, {station.light.concentration:.1f} x the beam"
        )
    plot(screen)


def plot(screen: taffeta.GhostScreen) -> None:
    """The ranking as bars, when matplotlib is installed."""
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("\nmatplotlib is not installed: skipping the plot (pip install matplotlib)")
        return

    figure, axes = plt.subplots(figsize=(7.0, 4.0))
    labels = [f"{first},{second}" for first, second in screen.paths]
    axes.bar(labels, screen.scores)
    axes.set(title="Ghosts by score", xlabel="surfaces (first, second)", ylabel="score (1/mm²)", yscale="log")
    figure.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
