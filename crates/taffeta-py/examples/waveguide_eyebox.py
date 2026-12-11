"""A 1-D pupil-expansion waveguide: its ledger, its eyebox and its Stokes maps.

An in-coupler turns a collimated beam into a guided one, the guide ferries it
along with total internal reflection, and an out-coupler on the far face lets it
out four times on its way to the eye window 5 mm above the plate. The scalar
trace books every joule and the polarized trace books the same energy as a Stokes
vector per eyebox bin.

With matplotlib installed a figure comes with the numbers, and without it the
numbers still do.

    python crates/taffeta-py/examples/waveguide_eyebox.py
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
ETA = 0.3
#: The eye window's distance above the top face, mm, and its half sizes, mm.
EYE_RELIEF_MM = 5.0
EYE_HALF_WIDTH_MM = 5.0
EYE_HALF_HEIGHT_MM = 3.0
#: Where the eye window sits along x, mm.
EYE_CENTRE_X_MM = 7.0
#: The eyebox's bins: 12 across the window's width, 3 across its height.
EYEBOX_BINS = (12, 3)
#: The eyebox window the bins sample, half sizes in mm.
EYEBOX_HALF_MM = (5.0, 3.0)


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
        taffeta.Detector(
            "eye",
            EYE_RELIEF_MM,
            EYE_HALF_WIDTH_MM,
            EYE_HALF_HEIGHT_MM,
            center_x_mm=EYE_CENTRE_X_MM,
        )
    )
    return plate, eye


def source() -> taffeta.SourceGrid:
    """One ray on axis: the in-coupler's centre, aimed at the plate."""
    return (
        taffeta.SourceGrid(
            (IN_COUPLER_X_MM, 0.0, -EYE_RELIEF_MM), (0.0, 0.0, 1.0), [LAMBDA_NM]
        )
        .with_fields(taffeta.FieldGrid.axial())
        .with_pupil(taffeta.PupilGrid.point())
        .with_total_flux(1.0)
    )


def ledger(name: str, batch: taffeta.WaveguideBatch) -> None:
    """Print the five buckets and whether they add up to the input."""
    total = (
        float(np.sum(batch.delivered))
        + float(np.sum(batch.absorbed))
        + float(np.sum(batch.edge))
        + float(np.sum(batch.cutoff))
        + float(np.sum(batch.escaped))
    )
    gap = total - float(np.sum(batch.input))
    print(
        f"{name}: delivered {float(np.sum(batch.delivered)):.6f}, "
        f"escaped {float(np.sum(batch.escaped)):.6f}, "
        f"absorbed {float(np.sum(batch.absorbed)):.6f}, "
        f"edge {float(np.sum(batch.edge)):.6f}, "
        f"cutoff {float(np.sum(batch.cutoff)):.6f}"
    )
    print(f"{name}: input {float(np.sum(batch.input)):.6f}, ledger gap {gap:+.3e}, closes {batch.closes(1e-12)}")


def main() -> None:
    """Trace the plate scalar first, then one polarization state at a time."""
    plate, eye = plate_and_eye()
    grid = source()
    print(
        f"plate: {2.0 * HALF_WIDTH_MM:.1f} x {2.0 * HALF_HEIGHT_MM:.1f} x "
        f"{THICKNESS_MM:.2f} mm, index {N_PLATE}, {len(plate)} surfaces, open rim"
    )
    print(f"source: {len(grid)} ray at {LAMBDA_NM:.0f} nm, on axis, flux 1.0")

    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())
    batch = tracer.trace_source(plate, grid)
    ledger("scalar", batch)
    print(
        f"scalar: {int(np.sum(batch.tir_count))} total internal reflections, "
        f"deepest tree {int(np.max(batch.max_depth))} interactions, "
        f"{int(np.sum(batch.interactions))} branches in total"
    )

    eyebox = taffeta.Eyebox.from_source(
        eye, grid, EYEBOX_BINS[0], EYEBOX_BINS[1], EYEBOX_HALF_MM[0], EYEBOX_HALF_MM[1]
    )
    eyebox.accumulate(plate, batch)
    low, high, min_over_max, nine_point, occupied, bins = eyebox.uniformity(0, 0)
    energy = eyebox.map(0, 0)
    print(
        f"eyebox: {eyebox.bins[0]} x {eyebox.bins[1]} bins, efficiency "
        f"{eyebox.efficiency(0, 0):.6f}, outside the window {eyebox.outside:.6f}"
    )
    print(
        f"eyebox: {occupied} of {bins} bins lit, {float(np.sum(energy)):.6f} binned, "
        f"min {low:.4f} max {high:.4f} min/max {min_over_max:.4f}, "
        f"9-point {nine_point:.4f}"
    )

    totals = []
    for name, jones in [("s", (1.0, 0.0)), ("p", (0.0, 1.0))]:
        traced = tracer.trace_polarized_source(plate, grid, jones)
        print(
            f"polarized {name}: power {float(np.sum(traced.power)):.6f}, "
            f"retardance {float(np.mean(traced.retardance)):.4f} rad, "
            f"diattenuation {float(np.mean(traced.diattenuation)):.4f}, "
            f"ledger closes {traced.closes(1e-12)}"
        )
        polarized_eyebox = taffeta.Eyebox.from_source(
            eye, grid, EYEBOX_BINS[0], EYEBOX_BINS[1], EYEBOX_HALF_MM[0], EYEBOX_HALF_MM[1]
        ).with_stokes()
        polarized_eyebox.accumulate_polarized(plate, traced)
        maps = polarized_eyebox.stokes_map(0, 0)
        total = polarized_eyebox.stokes_total(0, 0)
        if maps is None or total is None:
            raise RuntimeError("a Stokes eyebox must return a map and a total")
        print(
            f"polarized {name}: S0 {total[0]:.6f} S1 {total[1]:+.6f} "
            f"S2 {total[2]:+.6f} S3 {total[3]:+.6f}, "
            f"degree of polarization {polarized_eyebox.polarization_degree(0, 0):.6f}"
        )
        totals.append(total)
    print(
        f"polarized: S1 is opposite in sign for the two states and their S0 are "
        f"equal, so 0.5*(s + p) is the scalar eyebox ({0.5 * (totals[0][0] + totals[1][0]):.6f})"
    )

    plot(eyebox, totals)


def plot(eyebox: taffeta.Eyebox, totals: list[tuple[float, float, float, float]]) -> None:
    """The eyebox energy map and the two states' Stokes sums, if matplotlib is here."""
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("\nmatplotlib is not installed: skipping the plot (pip install matplotlib)")
        return

    energy = eyebox.map(0, 0)
    figure, (map_axes, stokes_axes) = plt.subplots(1, 2, figsize=(11.0, 3.6))
    image = map_axes.imshow(
        energy,
        origin="lower",
        aspect="auto",
        interpolation="nearest",
        cmap="viridis",
        extent=(
            EYE_CENTRE_X_MM - EYEBOX_HALF_MM[0],
            EYE_CENTRE_X_MM + EYEBOX_HALF_MM[0],
            -EYEBOX_HALF_MM[1],
            EYEBOX_HALF_MM[1],
        ),
    )
    figure.colorbar(image, ax=map_axes, label="delivered flux")
    map_axes.set(title="Eyebox energy", xlabel="x (mm)", ylabel="y (mm)")

    labels = ["S0", "S1", "S2", "S3"]
    width = 0.38
    positions = np.arange(len(labels))
    for offset, (name, total) in zip((-width / 2.0, width / 2.0), zip(("s", "p"), totals)):
        bars = stokes_axes.bar(positions + offset, total, width, label=f"{name} state")
        stokes_axes.bar_label(bars, fmt="%.2f", fontsize="small")
    stokes_axes.set(title="Stokes sums over the eyebox", xticks=positions, ylabel="flux")
    stokes_axes.set_xticklabels(labels)
    stokes_axes.axhline(0.0, color="black", linewidth=0.8)
    stokes_axes.legend(fontsize="small")
    stokes_axes.grid(alpha=0.3, axis="y")

    figure.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
