"""A reflective facet-array waveguide: 40 tilted partial mirrors, one SiO2 film each.

This is the family real reflective waveguides belong to. A 1.5 mm plate of
n = 1.75 guides at n sin theta = 1.40, so theta = 53.13 degrees from the plate
normal and the beam meets a large face every 4.00 mm. An in-coupling prism of
n = 1.70 on the -x end face sets the guided angle; 40 parallel facets, tilted
26.57 degrees from the plate normal — exactly theta/2, the tilt that out-couples
a guided beam to the plate normal — are embedded in the plate 1.2 mm apart, and
each carries one SiO2 film between the plate glass.

The film is what makes the array angle-selective, and it is the whole design:
the up-pass meets a facet at 63.43 degrees from its normal, past the glass/SiO2
critical angle, so the film is a barrier whose reflectance rises with thickness
(4.10 % at 30 nm to 15.11 % at 60 nm), while the down-pass meets the same facet
at 10.30 degrees and passes through it (0.77 % to 2.33 %). Grading the thickness
along the row grades the delivery, which is what a depleting beam wants: a
linear film is a quadratic reflectance ramp.

The trace below is deterministic at a 1e-4 cutoff, the coarsest cutoff of the
bench, so the numbers are the Rust fixture's in
`crates/taffeta-waveguide/tests/facet_array.rs` (report section 17). Then the
same rays are drawn with the eyebox-aware roulette, which follows the branches
that can reach the eye instead of sampling for them, and the two states are
traced polarized so the eyebox carries Stokes sums.

With matplotlib installed a figure comes with the numbers, and without it the
numbers still do.

    python crates/taffeta-py/examples/facet_waveguide.py
"""

import time

import numpy as np

import taffeta

#: The plate's index at the design wavelength, and the prism's: nearly matched,
#: so the in-coupling interface costs 0.1 % and the launch is not a design problem.
N_PLATE = 1.75
N_PRISM = 1.70
#: The film's index, and a high index the registry carries for other stacks
#: (a turn array's partial mirrors are a Bragg ladder); the facet film is SiO2.
N_FILM = 1.46
N_HIGH = 2.35
#: Vacuum wavelength, nm.
LAMBDA_NM = 532.0
#: The guided beam's in-plane momentum `n sin theta` inside the plate.
MOMENTUM = 1.40
#: Plate thickness and half sizes, mm: 1.5 mm of glass, 64 x 16 mm of face.
THICKNESS_MM = 1.5
HALF_WIDTH_MM = 32.0
HALF_HEIGHT_MM = 8.0
#: Facets, their pitch along x and the centre of the first, from x = -24 to
#: +22.8 mm.
FACETS = 40
PITCH_MM = 1.2
FIRST_X_MM = -24.0
#: The film at the near end of the array, and at the far end, nm.
FILM_NEAR_NM = 30.0
FILM_FAR_NM = 60.0
#: The eye plane above the top face, mm, and the eyebox bins across x.
EYE_RELIEF_MM = 8.0
EYEBOX_BINS = (8, 1)
#: The launch bundle on the in-coupling interface: a 5 x 5 pupil of equal shares.
PUPIL = (5, 5)
#: The bench's cutoff: the coarsest one the fixture uses.
CUTOFF = 1e-4
#: Independent seeds of the short draw comparison.
DRAW_SEEDS = 16
#: The relative RMS a trace-to-target loop is asked for, as a fraction.
TARGET_RMS = 0.05


def materials() -> tuple[taffeta.Material, taffeta.Material, taffeta.Material, taffeta.MaterialRegistry]:
    """Air, the plate glass, the prism glass, and the registry the films solve in."""
    air = taffeta.Material.constant("air", 1.0)
    plate = taffeta.Material.constant("plate", N_PLATE)
    prism = taffeta.Material.constant("prism", N_PRISM)
    registry = taffeta.MaterialRegistry()
    registry.insert(taffeta.Material.constant("SiO2", N_FILM))
    registry.insert(taffeta.Material.constant("TiO2", N_HIGH))
    registry.insert(taffeta.Material.constant("plate", N_PLATE))
    return air, plate, prism, registry


def film_nm(index: int) -> float:
    """The film of facet `index`: `FILM_NEAR_NM` to `FILM_FAR_NM`, linearly graded."""
    share = index / max(FACETS - 1, 1)
    return FILM_NEAR_NM + (FILM_FAR_NM - FILM_NEAR_NM) * share


def graded_coatings(registry: taffeta.MaterialRegistry) -> list[taffeta.Coating]:
    """One SiO2 film per facet, 30 nm at the -x end of the array to 60 nm at +x."""
    return [
        taffeta.Coating(
            taffeta.LayerStack([taffeta.Layer("SiO2", film_nm(index))]), registry
        )
        for index in range(FACETS)
    ]


def array_and_eye() -> tuple[taffeta.FacetArray, int]:
    """The bench array with its coupling prism and the eye plane over the array."""
    air, plate, prism, registry = materials()
    # The tilt that out-couples the guided beam to the plate normal: theta/2.
    facet = taffeta.out_coupling_facet(MOMENTUM / N_PLATE)
    row = taffeta.FacetRow(
        (FIRST_X_MM, 0.0, THICKNESS_MM / 2.0),
        (1.0, 0.0, 0.0),
        PITCH_MM,
        facet.normal,
        HALF_HEIGHT_MM,
        graded_coatings(registry),
    )
    array = (
        taffeta.FacetArrayBuilder(plate, air, THICKNESS_MM)
        .size(HALF_WIDTH_MM, HALF_HEIGHT_MM)
        .named("array")
        .row(row)
        .walls(taffeta.EdgeWalls.absorbing())
        .build()
    )
    # The prism is a part, not a builder option: it goes on the -x end face in
    # place of that edge's wall.
    array.attach(
        taffeta.IncouplingPrism(prism, taffeta.GuidedBeam.momentum(MOMENTUM), LAMBDA_NM)
    )
    if array.input_direction is None:
        raise RuntimeError("an in-coupling prism must derive the launch direction")
    eye = array.add_detector(
        taffeta.Detector("eye", THICKNESS_MM + EYE_RELIEF_MM, HALF_WIDTH_MM, HALF_HEIGHT_MM)
    )
    return array, eye


def launch(array: taffeta.FacetArray) -> tuple[np.ndarray, np.ndarray, float]:
    """The 5 x 5 bundle inside the coupling prism, each ray carrying 0.04."""
    if array.input_direction is None:
        raise RuntimeError("an in-coupling prism must derive the launch direction")
    direction = np.array(array.input_direction)
    starts = [
        np.array([-HALF_WIDTH_MM, -1.0 + 2.0 * (j + 0.5) / PUPIL[1], 0.30 + 0.90 * (i + 0.5) / PUPIL[0]])
        - direction * 0.5
        for i in range(PUPIL[0])
        for j in range(PUPIL[1])
    ]
    count = len(starts)
    return np.array(starts), np.tile(direction, (count, 1)), 1.0 / count


def eyebox_extent() -> tuple[tuple[float, float], tuple[float, float]]:
    """The map's extent on the eye plane: the array's footprint."""
    span = PITCH_MM * (FACETS - 1)
    return (FIRST_X_MM, FIRST_X_MM + span), (-HALF_HEIGHT_MM, HALF_HEIGHT_MM)


def limits() -> taffeta.TraceConfig:
    """The bench's limits: the cutoff, and a depth and interaction cap that do not bind."""
    return (
        taffeta.TraceConfig.deterministic()
        .with_energy_cutoff(CUTOFF)
        .with_max_depth(1 << 20)
        .with_max_interactions(40_000_000)
    )


def ledger(name: str, batch: taffeta.WaveguideBatch) -> None:
    """Print the five buckets, the gap that should be zero, and the branch count."""
    buckets = {
        "delivered": float(np.sum(batch.delivered)),
        "absorbed": float(np.sum(batch.absorbed)),
        "edge": float(np.sum(batch.edge)),
        "escaped": float(np.sum(batch.escaped)),
        "cutoff": float(np.sum(batch.cutoff)),
    }
    total = float(np.sum(batch.input))
    gap = sum(buckets.values()) - total
    print(
        f"ledger {name}: delivered {buckets['delivered']:.6f} | edge {buckets['edge']:.6f} | "
        f"escaped {buckets['escaped']:.6f} | cutoff {buckets['cutoff']:.2e}"
    )
    print(
        f"ledger {name}: input {total:.6f}, gap {gap:+.3e}, closes {batch.closes(1e-12)}, "
        f"{float(np.mean(batch.interactions)):.1f} interactions per ray"
    )


def fresh_eyebox(eye: int) -> taffeta.Eyebox:
    """The eyebox's definition — bins and extents — with nothing binned into it."""
    extent_x, extent_y = eyebox_extent()
    return taffeta.Eyebox.new(eye, EYEBOX_BINS[0], EYEBOX_BINS[1], extent_x, extent_y, 1, 1)


def binned(
    array: taffeta.FacetArray, eye: int, batch: taffeta.WaveguideBatch
) -> taffeta.Eyebox:
    """Bin a batch onto the eye plane."""
    box = fresh_eyebox(eye)
    box.accumulate_rays(array, batch)
    return box


def main() -> None:
    """Build the array, trace it deterministically, draw it, and bin both."""
    array, eye = array_and_eye()
    origins, directions, energy = launch(array)
    if array.input_direction is None or array.guided_angle_rad is None:
        raise RuntimeError("an in-coupling prism must derive the guided angle")
    theta = array.guided_angle_rad
    tilt = np.degrees(taffeta.out_coupling_facet(MOMENTUM / N_PLATE).tilt_rad)
    print(
        f"array: {THICKNESS_MM} mm of n = {N_PLATE} at {LAMBDA_NM:.0f} nm, "
        f"{2.0 * HALF_WIDTH_MM:.0f} x {2.0 * HALF_HEIGHT_MM:.0f} mm, "
        f"{len(array.facets)} facets, {len(array)} surfaces"
    )
    print(
        f"guidance: n sin theta = {MOMENTUM}, theta = {np.degrees(theta):.2f} deg from the "
        f"plate normal, facet tilt {tilt:.2f} deg, a face hit every "
        f"{2.0 * THICKNESS_MM * np.tan(theta):.2f} mm"
    )
    print(
        f"coupling: prism n = {N_PRISM}, launch inside it along "
        f"({array.input_direction[0]:.4f}, {array.input_direction[1]:.4f}, "
        f"{array.input_direction[2]:.4f}), {len(origins)} rays of {energy:.2f}"
    )

    tracer = taffeta.Tracer(limits())
    start = time.perf_counter()
    batch = tracer.trace(array, origins, directions, LAMBDA_NM, energy)
    deterministic_seconds = time.perf_counter() - start
    ledger("scalar", batch)
    print(f"scalar: {len(batch)} rays in {1000.0 * deterministic_seconds:.2f} ms")

    box = binned(array, eye, batch)
    low, high, min_over_max, nine_point, occupied, bins = box.uniformity(0, 0)
    delivered = float(np.sum(box.map(0, 0)))
    print(
        f"eyebox: {box.bins[0]} x {box.bins[1]} bins, efficiency {box.efficiency(0, 0):.6f}, "
        f"binned {delivered:.6f}, outside the window {box.outside:.6f}"
    )
    print(
        f"uniformity: min {low:.4f} max {high:.4f}, min/max {min_over_max:.4f}, "
        f"nine-point {nine_point:.4f}, {occupied} of {bins} bins lit"
    )

    # The roulette: the same rays, one chain per hit, with the draw settled
    # exactly wherever a branch can reach the eye. The deterministic map above is
    # the reference, so the drawn mean can be scored against it.
    reference = box.map(0, 0)
    aware = limits().draw(0).with_eyebox(eye)
    drawn = []
    start = time.perf_counter()
    for seed in range(DRAW_SEEDS):
        config = aware.with_seed(seed)
        batch = taffeta.Tracer(config).trace(array, origins, directions, LAMBDA_NM, energy)
        drawn.append(binned(array, eye, batch).map(0, 0))
    draw_seconds = time.perf_counter() - start
    mean = np.mean(drawn, axis=0)
    scale = float(np.max(reference))
    rms = float(np.sqrt(np.mean(((mean - reference) / scale) ** 2)))
    print(
        f"draw: eyebox-aware, {DRAW_SEEDS} seeds x {len(origins)} rays in "
        f"{1000.0 * draw_seconds:.1f} ms ({1000.0 * draw_seconds / DRAW_SEEDS:.3f} ms a batch), "
        f"mean {100.0 * rms:.2f} % RMS from the deterministic map at the same cutoff, "
        f"look-ahead {aware.look_ahead}"
    )

    # The same draw, but the loop decides how many rays it needs: it traces
    # batches until its own estimated error is under the target. The accumulator
    # is a definition here — the loop bins into fresh copies — so it has to be an
    # empty one, and the deterministic map above is left as it stands.
    stats = taffeta.Tracer(aware).trace_to_target(
        array, origins, directions, LAMBDA_NM, fresh_eyebox(eye),
        target_rms=TARGET_RMS, energy=energy,
    )
    measured = float(np.sqrt(np.mean(((stats.map - reference) / scale) ** 2)))
    print(
        f"target: {100.0 * TARGET_RMS:.0f} % requested, outcome {stats.outcome} after "
        f"{stats.batches} batches of {len(origins)} rays ({stats.rays} rays) in "
        f"{1000.0 * stats.seconds:.1f} ms, estimated {100.0 * stats.rms:.2f} % RMS over "
        f"{stats.reported_bins} bins, its mean {100.0 * measured:.2f} % RMS from the "
        f"deterministic map"
    )

    totals = []
    for name, jones in [("s", (1.0, 0.0)), ("p", (0.0, 1.0))]:
        traced = tracer.trace_polarized(array, origins, directions, LAMBDA_NM, energy, jones)
        extent_x, extent_y = eyebox_extent()
        stokes_box = taffeta.Eyebox.new(
            eye, EYEBOX_BINS[0], EYEBOX_BINS[1], extent_x, extent_y, 1, 1
        ).with_stokes()
        stokes_box.accumulate_polarized_rays(array, traced)
        total = stokes_box.stokes_total(0, 0)
        degree = stokes_box.polarization_degree(0, 0)
        if total is None or degree is None:
            raise RuntimeError("a Stokes eyebox must return a total and a degree")
        totals.append(total)
        print(
            f"polarized {name}: delivered {traced.total_delivered():.6f}, "
            f"S0 {total[0]:.6f} S1 {total[1]:+.6f} S2 {total[2]:+.6f} S3 {total[3]:+.6f}, "
            f"degree of polarization {degree:.6f}"
        )
    print(
        f"polarized: the two states' S0 add to the scalar eyebox, "
        f"{0.5 * (totals[0][0] + totals[1][0]):.6f} against {delivered:.6f}"
    )

    plot(reference, mean)


def plot(reference: np.ndarray, mean: np.ndarray) -> None:
    """The 8-bin map and the drawn mean, if matplotlib is here."""
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("\nmatplotlib is not installed: skipping the plot (pip install matplotlib)")
        return

    bins = np.arange(reference.size) + 0.5
    extent_x, _ = eyebox_extent()
    centres = extent_x[0] + (extent_x[1] - extent_x[0]) * bins / reference.size
    width = 0.8 * (extent_x[1] - extent_x[0]) / reference.size
    figure, axes = plt.subplots(figsize=(8.0, 3.6))
    axes.bar(centres - width / 4.0, reference.ravel(), width / 2.0, label="deterministic")
    axes.bar(centres + width / 4.0, mean.ravel(), width / 2.0, label="eyebox-aware draw")
    axes.set(
        title="Out-coupled flux along the array",
        xlabel="x (mm)",
        ylabel="delivered flux per bin",
    )
    axes.legend(fontsize="small")
    axes.grid(alpha=0.3, axis="y")
    figure.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
