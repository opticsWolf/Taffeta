"""The three classical prisms, and the closed forms they are defined by.

A prism is a 2-D section extruded along z, built as a closed solid of plane
facets: the working faces are `Refractive`, so a face refracts with Fresnel's
reflection as a real branch and the total internal reflection at a 45° face is
the true one, critical angle and all. `PrismSection` carries the section on its
own, so the three classical ones are one call each — `equilateral`,
`right_angle`, `dove` — and any other straight-faced outline is its vertices.

Each prism below is traced against the number its geometry promises, measured
from the path the beam took rather than from where a detector happened to be:

- the equilateral prism at minimum deviation, `2*asin(n sin A/2) - A`, where the
  internal ray runs at exactly `A/2` from the base normal;
- the right-angle prism's 90° turn at the 45° hypotenuse, which for n = 1.5 is
  3.2° past the 41.81° critical angle, so the turn is total internal reflection
  and the exit is along -x with no further deviation;
- the Dove prism's parallel exit: a beam entering one 45° end comes out of the
  other parallel to where it came from, and inverted about the long face.

With matplotlib installed a figure of the three sections and the beams comes
with the numbers, and without it the numbers still do.

    python crates/taffeta-py/examples/prism_deviation.py
"""

import math

import numpy as np

import taffeta

#: The glass of every fixture: non-dispersive, so a deviation is one number and
#: the closed forms are exact.
N_GLASS = 1.5
#: Vacuum wavelength, nm.
LAMBDA_NM = 532.0
#: The extrusion of every fixture along z, mm.
LENGTH_MM = 20.0


def glass() -> taffeta.Material:
    """The fixture's glass: n = 1.5, non-dispersive."""
    return taffeta.Material.constant("glass", N_GLASS)


def air() -> taffeta.Material:
    """The ambient: air at 1.0."""
    return taffeta.Material.constant("air", 1.0)


def build(section: taffeta.PrismSection) -> taffeta.Prism:
    """A prism of `section`, n = 1.5 in air, 20 mm along z, its faces named."""
    return (
        taffeta.PrismBuilder(glass(), air(), section)
        .length_mm(LENGTH_MM)
        .named("prism")
        .build()
    )


def screen(
    name: str, *, y_mm: float | None = None, x_mm: float | None = None
) -> taffeta.Detector:
    """A detector crossing the section's plane on the line `y = y_mm` or `x = x_mm`.

    The detector is a plane at ``z = z_mm`` tilted about its own centre, and the
    beams here stay at ``z = 0``, so the plane has to cross that plane on a line
    the beam reaches: a −45° tilt about x puts that line at ``y = z_mm``, the same
    tilt about y puts it at ``x = −z_mm``. Nothing is measured on the detector —
    the path *to* it is what the trace records — so its window is wide.
    """
    if y_mm is not None:
        return taffeta.Detector(name, y_mm, 200.0, 200.0, tilt_x_deg=-45.0)
    assert x_mm is not None, "a screen needs the line it stands on"
    return taffeta.Detector(name, -x_mm, 200.0, 200.0, tilt_y_deg=-45.0)


def trace(
    prism: taffeta.Prism,
    origin: tuple[float, float, float],
    direction: tuple[float, float, float],
) -> taffeta.WaveguideBatch:
    """One ray through `prism`, with the paths to its detector hits recorded."""
    config = taffeta.TraceConfig.deterministic().recording(16)
    return taffeta.Tracer(config).trace(
        prism,
        np.array([origin], dtype=float),
        np.array([direction], dtype=float),
        LAMBDA_NM,
    )


def direction_text(direction: tuple[float, float, float]) -> str:
    """A unit direction as `(x, y, z)`, its zero components written as zeros."""
    parts = ["0" if abs(value) <= 1e-12 else f"{value:.0f}" for value in direction]
    return "(" + ", ".join(parts) + ")"


def path_through(
    batch: taffeta.WaveguideBatch, sequence: list[int]
) -> taffeta.PathRecord:
    """The one recorded path whose steps are exactly this sequence of surfaces."""
    found = [path for path in batch.paths if path.surface_ids.tolist() == sequence]
    if len(found) != 1:
        raise SystemExit(
            f"expected one path through {sequence}, {len(found)} recorded: "
            f"{[path.surface_ids.tolist() for path in batch.paths]}"
        )
    return found[0]


def equilateral() -> tuple[list[np.ndarray], float]:
    """The minimum-deviation path through an equilateral prism, and its deviation."""
    side = 40.0
    apex = math.pi / 3.0
    section = taffeta.PrismSection.equilateral(side)
    prism = build(section)
    # At minimum deviation the internal ray is symmetric about the bisector, so
    # sin theta1 = n sin(A/2) at the entry and the deviation is 2 theta1 - A.
    theta1 = math.asin(N_GLASS * math.sin(apex / 2.0))
    deviation = 2.0 * theta1 - apex
    incoming = (math.sin(theta1), math.cos(theta1), 0.0)
    prism.add_detector(screen("screen", y_mm=25.0))
    batch = trace(
        prism, (-10.0 * incoming[0], -10.0 * incoming[1], 0.0), incoming
    )

    base, face = prism.face(0), prism.face(1)
    path = path_through(batch, [base, face])
    entry, exit_step = path.steps
    traced = math.acos(float(np.dot(incoming, exit_step.direction)))

    print(f"equilateral, side {side:.1f} mm, apex {math.degrees(apex):.1f} deg")
    print(
        f"  minimum deviation, 2*asin(n sin A/2) - A: {math.degrees(deviation):.6f} deg"
    )
    print(f"  traced from the path:                     {math.degrees(traced):.6f} deg")
    print(f"  the two differ by {abs(traced - deviation):.3e} rad")
    print(
        "  the internal ray runs at A/2 to the base normal: "
        f"{math.degrees(math.atan2(entry.direction[0], entry.direction[1])):.6f} deg"
    )
    print(
        "  it leaves the right face at its midpoint "
        f"({exit_step.point[0]:.6f}, {exit_step.point[1]:.6f}) mm"
    )
    print(
        f"  area {section.area_mm2:.6f} mm2, {section.faces} faces, "
        f"{len(prism)} surfaces in the scene"
    )
    print(
        f"  ledger: delivered {float(batch.delivered[0]):.6f} | "
        f"escaped {float(batch.escaped[0]):.6f}, closes: {batch.closes(1e-12)}"
    )
    print()
    return [np.array([entry.point, exit_step.point], dtype=float)], traced


def right_angle() -> tuple[list[np.ndarray], float]:
    """The 90° turn at a right-angle prism's hypotenuse, and the turn measured."""
    leg = 30.0
    prism = build(taffeta.PrismSection.right_angle(leg))
    prism.add_detector(screen("exit", x_mm=-10.0))
    batch = trace(prism, (leg / 2.0, -10.0, 0.0), (0.0, 1.0, 0.0))

    path = path_through(batch, [prism.face(0), prism.face(1), prism.face(2)])
    into, reflected, out = path.steps
    turned = math.acos(float(np.dot((0.0, 1.0, 0.0), out.direction)))

    print(f"right-angle, legs {leg:.1f} mm")
    print(f"  the hypotenuse is met at {math.degrees(math.pi / 4.0):.6f} deg, past the")
    print(
        "  critical angle "
        f"{math.degrees(math.asin(1.0 / N_GLASS)):.6f} deg of n = {N_GLASS}"
    )
    print(f"  the reflection is {reflected.kind}")
    print(
        f"  turn measured from the trace: {math.degrees(turned):.6f} deg, "
        f"exit along {direction_text(out.direction)} at "
        f"({out.point[0]:.6f}, {out.point[1]:.6f}) mm"
    )
    print(
        f"  {int(batch.tir_count[0])} total-internal-reflection steps in the tree, "
        f"delivered {float(batch.delivered[0]):.6f}, closes: {batch.closes(1e-12)}"
    )
    print()
    return [np.array([into.point, reflected.point, out.point], dtype=float)], turned


def dove() -> tuple[list[np.ndarray], list[float]]:
    """Two parallel beams through a Dove prism: parallel out, and inverted."""
    bottom, height = 60.0, 10.0
    dip = math.pi / 4.0 - math.asin(math.sqrt(0.5) / N_GLASS)
    run = 1.0 / math.tan(dip)
    beams: list[np.ndarray] = []
    exits: list[float] = []
    print(f"dove, {bottom:.1f} x {height:.1f} mm: both ends cut at 45 deg")
    for y0 in (5.0, 8.0):
        prism = build(taffeta.PrismSection.dove(bottom, height))
        prism.add_detector(screen("exit", x_mm=bottom + 10.0))
        batch = trace(prism, (-10.0, y0, 0.0), (1.0, 0.0, 0.0))
        path = path_through(batch, [prism.face(3), prism.face(0), prism.face(1)])
        entered, reflected, out = path.steps
        exits.append(float(out.point[1]))
        beams.append(
            np.array([entered.point, reflected.point, out.point], dtype=float)
        )
        print(
            f"  in at y = {y0:.1f} mm, out at y = {out.point[1]:.6f} mm: reflected at "
            f"x = {reflected.point[0]:.6f} mm, direction {direction_text(out.direction)}"
        )
    print(
        f"  the beam turns {math.degrees(dip):.6f} deg inside, so it runs "
        f"{run:.6f} mm along the long face per mm of drop"
    )
    print(
        f"  exit heights {exits[0]:.6f} and {exits[1]:.6f} mm: "
        f"inverted {exits[0] > exits[1]}"
    )
    print()
    return beams, exits


def ends() -> None:
    """The two ends: absorbing by default, refracting when polished."""
    section = taffeta.PrismSection.right_angle(30.0)
    ray = ((7.0, 7.0, -30.0), (0.0, 0.0, 1.0))
    print("ends, a beam along the extrusion and into the section's interior")
    absorbing = build(section)
    batch = trace(absorbing, *ray)
    print(
        f"  absorbing (the default): edge {float(batch.edge[0]):.6f}, "
        f"delivered {float(batch.delivered[0]):.6f}, "
        f"closes: {batch.closes(1e-12)}"
    )
    polished = (
        taffeta.PrismBuilder(glass(), air(), section)
        .length_mm(LENGTH_MM)
        .ends(taffeta.WallBehaviour.polished())
        .build()
    )
    # Two parallel polished ends are a Fabry-Perot cavity; a depth limit ends the
    # ghost tail, which is why the ledger is what is asserted, not a number.
    batch = trace(polished, *ray)
    print(
        f"  polished: edge {float(batch.edge[0]):.6f}, "
        f"escaped {float(batch.escaped[0]):.6f}, "
        f"closes: {batch.closes(1e-12)}"
    )
    print()


def plot(
    sections: list[tuple[str, taffeta.PrismSection, list[np.ndarray]]],
) -> None:
    """The three sections with their traced beams, if matplotlib is here."""
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib is not installed: skipping the plot (pip install matplotlib)")
        return

    figure, axes = plt.subplots(1, 3, figsize=(11.0, 3.6))
    for axis, (title, section, beams) in zip(axes, sections):
        vertices = np.asarray(section.vertices + [section.vertices[0]], dtype=float)
        axis.plot(vertices[:, 0], vertices[:, 1], color="black", linewidth=1.2)
        for beam in beams:
            axis.plot(beam[:, 0], beam[:, 1], linewidth=1.0)
        axis.set(title=title, xlabel="x (mm)", aspect="equal")
        axis.grid(alpha=0.3)
    axes[0].set_ylabel("y (mm)")
    figure.tight_layout()
    plt.show()


def main() -> None:
    """Each prism against the closed form its geometry promises."""
    print(
        f"n = {N_GLASS} glass in air, {LENGTH_MM:.1f} mm of extrusion, "
        f"{LAMBDA_NM:.0f} nm"
    )
    print()

    sections: list[tuple[str, taffeta.PrismSection, list[np.ndarray]]] = []
    beams, _ = equilateral()
    sections.append(
        ("equilateral: minimum deviation", taffeta.PrismSection.equilateral(40.0), beams)
    )
    beams, _ = right_angle()
    sections.append(
        ("right-angle: 90 deg by TIR", taffeta.PrismSection.right_angle(30.0), beams)
    )
    beams, _ = dove()
    sections.append(
        ("dove: parallel out, inverted", taffeta.PrismSection.dove(60.0, 10.0), beams)
    )
    ends()
    plot(sections)


if __name__ == "__main__":
    main()
