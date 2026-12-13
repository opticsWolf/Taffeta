"""Classical prisms: the deviation each one is defined by, against a closed form.

The fixtures are `crates/taffeta-waveguide/tests/prism.rs`'s, reproduced through
the binding: n = 1.5 glass, the working faces left at their default (a real
Fresnel split, so the ghosts of the faces exist too), and the beam identified by
the *sequence of surfaces* it visited rather than by counting detector hits —
exactly one path goes entry to exit, and the ghosts are the paths that do not.

Three closed forms are the gates:

- the equilateral prism's minimum deviation, ``2·asin(n·sin(A/2)) − A``;
- the right-angle prism's 90° turn at the 45° hypotenuse, by total internal
  reflection past the 41.8° critical angle of n = 1.5;
- the Dove prism's parallel, inverted exit.

A path record's steps carry the hit point *and* the direction the branch left
in, so an angle is measured from the trace itself rather than from where a
detector happened to be: the detector only has to be somewhere the beam goes.
"""

import math

import numpy as np
import pytest

import taffeta

#: The glass of every fixture: non-dispersive, so a deviation is one number and
#: the closed forms are exact.
N_GLASS = 1.5
#: The wavelength, nm.
LAMBDA_NM = 532.0
#: The extrusion of every fixture, mm.
LENGTH_MM = 20.0


def glass() -> taffeta.Material:
    """The fixture's glass: n = 1.5, non-dispersive."""
    return taffeta.Material.constant("glass", N_GLASS)


def air() -> taffeta.Material:
    """The ambient: air at 1.0."""
    return taffeta.Material.constant("air", 1.0)


def build(section: taffeta.PrismSection, length_mm: float = LENGTH_MM) -> taffeta.Prism:
    """A prism of `section`, n = 1.5 in air, extruded `length_mm` along z."""
    return taffeta.PrismBuilder(glass(), air(), section).length_mm(length_mm).build()


def screen(
    name: str, *, y_mm: float | None = None, x_mm: float | None = None
) -> taffeta.Detector:
    """A detector that crosses the section's plane on the line `y = y_mm`.

    The Python detector is a plane at ``z = z_mm`` tilted about its own centre,
    and every beam here stays at ``z = 0``, so the plane it makes has to cross
    that plane on a line the beam reaches. A tilt of −45° about x turns the
    plane's normal to ``(0, 1, 1)/√2``, which moves the line ``y = z_mm`` at
    ``z = 0`` — the same tilt about y moves the line ``x = −z_mm``. The window is
    wide because the plane is oblique: nothing is measured *on* the detector, it
    only has to catch the beam so the path to it is recorded.
    """
    if y_mm is not None:
        return taffeta.Detector(name, y_mm, 200.0, 200.0, tilt_x_deg=-45.0)
    assert x_mm is not None, "a screen needs the line it stands on"
    return taffeta.Detector(name, -x_mm, 200.0, 200.0, tilt_y_deg=-45.0)


def trace(
    prism: taffeta.Prism,
    origin: tuple[float, float, float],
    direction: tuple[float, float, float],
    *,
    paths: int = 16,
    depth: int = 64,
) -> taffeta.WaveguideBatch:
    """One ray through `prism`, with the paths to its detector hits recorded."""
    config = (
        taffeta.TraceConfig.deterministic().recording(paths).with_max_depth(depth)
    )
    return taffeta.Tracer(config).trace(
        prism,
        np.array([origin], dtype=float),
        np.array([direction], dtype=float),
        LAMBDA_NM,
    )


def path_through(
    batch: taffeta.WaveguideBatch, sequence: list[int]
) -> taffeta.PathRecord:
    """The one recorded path whose steps are exactly this sequence of surfaces."""
    found = [path for path in batch.paths if path.surface_ids.tolist() == sequence]
    seen = [path.surface_ids.tolist() for path in batch.paths]
    assert len(found) == 1, (
        f"expected one path through {sequence}, {len(found)} in {seen}"
    )
    return found[0]


def assert_close(got: object, want: tuple[float, float, float], what: str) -> None:
    """A 3-vector within 1e-9 of the closed form, printably."""
    actual = np.asarray(got, dtype=float)
    delta = float(np.linalg.norm(actual - np.asarray(want)))
    assert delta <= 1e-9, f"{what}: got {actual}, want {want}, |delta| = {delta:e}"


# ------------------------------------------------------------ the sections
def test_the_classical_sections_are_the_size_and_shape_they_promise() -> None:
    """The three presets: face count, area and perimeter from their vertices."""
    equilateral = taffeta.PrismSection.equilateral(40.0)
    assert equilateral.faces == 3
    assert equilateral.area_mm2 == pytest.approx(
        40.0 * 40.0 * math.sqrt(3.0) / 4.0, abs=1e-9
    )
    assert equilateral.perimeter_mm == pytest.approx(120.0, abs=1e-9)
    # A base on y = 0 under an apex above its centre.
    assert equilateral.vertices == [
        (-20.0, 0.0),
        (20.0, 0.0),
        (0.0, 40.0 * math.sqrt(3.0) / 2.0),
    ]

    right = taffeta.PrismSection.right_angle(30.0)
    assert right.faces == 3
    assert right.area_mm2 == pytest.approx(450.0, abs=1e-12)
    assert right.perimeter_mm == pytest.approx(60.0 + 30.0 * math.sqrt(2.0), abs=1e-12)

    dove = taffeta.PrismSection.dove(60.0, 10.0)
    assert dove.faces == 4
    # A trapezoid: (60 + 40) / 2 × 10.
    assert dove.area_mm2 == pytest.approx(500.0, abs=1e-12)
    assert dove.vertices == [(0.0, 0.0), (60.0, 0.0), (50.0, 10.0), (10.0, 10.0)]

    # Any counter-clockwise polygon is a section; the presets are conveniences.
    pentagon = taffeta.PrismSection(
        [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 2.0), (0.0, 1.0)]
    )
    assert pentagon.faces == 5
    assert pentagon.area_mm2 == pytest.approx(3.0, abs=1e-12)
    assert "5 faces" in repr(pentagon)


def test_a_section_that_is_not_a_counter_clockwise_outline_is_rejected() -> None:
    """The winding, the closure and the outline are checked, with Rust's message."""
    with pytest.raises(ValueError, match="counter-clockwise"):
        taffeta.PrismSection([(0.0, 0.0), (0.0, 30.0), (30.0, 0.0)])
    # Two consecutive vertices coincide: that edge has no direction.
    with pytest.raises(ValueError, match="coincide"):
        taffeta.PrismSection([(0.0, 0.0), (30.0, 0.0), (30.0, 0.0)])
    # The first vertex repeated: the polygon closes implicitly.
    with pytest.raises(ValueError, match="closed implicitly"):
        taffeta.PrismSection([(0.0, 0.0), (30.0, 0.0), (0.0, 30.0), (0.0, 0.0)])
    # A bow tie: the address order is counter-clockwise either way, but the edges
    # cross, so no winding describes one solid. Its two lobes cancel in the
    # signed area, so the winding check is the one that fires here.
    with pytest.raises(ValueError, match="degenerate"):
        taffeta.PrismSection([(0.0, 0.0), (10.0, 10.0), (10.0, 0.0), (0.0, 10.0)])
    # A crossing outline that is counter-clockwise overall is the crossing
    # check's own case.
    with pytest.raises(ValueError, match="cross"):
        taffeta.PrismSection(
            [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0), (0.0, 2.0)]
        )
    with pytest.raises(ValueError, match="at least three vertices"):
        taffeta.PrismSection([(0.0, 0.0), (10.0, 0.0)])
    with pytest.raises(ValueError, match="finite"):
        taffeta.PrismSection([(0.0, 0.0), (math.nan, 0.0), (0.0, 10.0)])


def test_the_sizes_a_preset_needs_are_checked() -> None:
    """A prism's own sizes are refused the way the section's are: a `ValueError`."""
    with pytest.raises(ValueError, match="prism side"):
        taffeta.PrismSection.equilateral(0.0)
    with pytest.raises(ValueError, match="prism leg"):
        taffeta.PrismSection.right_angle(-1.0)
    # 45° ends that meet before the short face has any length.
    with pytest.raises(ValueError, match="dove"):
        taffeta.PrismSection.dove(20.0, 10.0)
    assert taffeta.PrismSection.dove(21.0, 10.0).faces == 4

    section = taffeta.PrismSection.right_angle(30.0)
    builder = taffeta.PrismBuilder(glass(), air(), section)
    with pytest.raises(ValueError, match="prism length"):
        builder.length_mm(0.0)
    # A face is one per section edge; there is no third face on a triangle.
    with pytest.raises(ValueError, match="out of range"):
        builder.face(3, taffeta.WallBehaviour.absorbing())


def test_the_built_prism_reports_its_own_geometry() -> None:
    """`faces`, `face`, `ends`, `section` and `half_length_mm` are the solid's."""
    section = taffeta.PrismSection.dove(60.0, 10.0)
    prism = build(section)
    assert prism.faces == [0, 1, 2, 3]
    assert prism.ends == (4, 5), "the -z end first, the +z end second"
    assert len(prism) == 6, "four faces and two ends"
    assert prism.half_length_mm == pytest.approx(LENGTH_MM / 2.0, abs=1e-12)
    assert prism.section.vertices == section.vertices
    assert "4 faces" in repr(prism)
    with pytest.raises(IndexError, match="out of range"):
        prism.face(4)
    # Adding a detector extends the scene and nothing else.
    eye = prism.add_detector(taffeta.Detector("eye", 40.0, 5.0, 5.0))
    assert eye == 6
    assert len(prism) == 7


# ---------------------------------------------------------------- the optics
def test_an_equilateral_prism_deviates_at_the_minimum_deviation_angle() -> None:
    """The equilateral prism at minimum deviation, `2·asin(n·sin(A/2)) − A`."""
    side = 40.0
    apex = math.pi / 3.0
    prism = build(taffeta.PrismSection.equilateral(side))
    # At minimum deviation the internal ray is symmetric about the bisector, so
    # sin(theta1) = n·sin(A/2) at the entry, and the deviation is 2·theta1 − A.
    theta1 = math.asin(N_GLASS * math.sin(apex / 2.0))
    deviation = 2.0 * theta1 - apex
    incoming = (math.sin(theta1), math.cos(theta1), 0.0)
    # The deviation is turned from the incoming beam, which itself runs at
    # 90° − theta1 from +x, so the exit is at A/2 + theta1.
    exit_angle = apex / 2.0 + theta1
    outgoing = (math.cos(exit_angle), math.sin(exit_angle), 0.0)
    # That path enters the base at its centre and leaves the right face at that
    # face's own midpoint, which is the symmetry the angle describes.
    exit_point = (side / 4.0, side * math.sqrt(3.0) / 4.0, 0.0)

    prism.add_detector(screen("screen", y_mm=25.0))
    batch = trace(prism, (-10.0 * incoming[0], -10.0 * incoming[1], 0.0), incoming)
    assert batch.closes(1e-12), f"ledger: {batch}"
    assert float(batch.delivered[0]) > 0.0, "the beam reaches the screen"

    base = prism.face(0)
    face = prism.face(1)
    path = path_through(batch, [base, face])
    entry = path.steps[0]
    assert entry.kind == "refracted"
    assert_close(entry.point, (0.0, 0.0, 0.0), "the base is met at its centre")
    # Minimum deviation is the symmetric path: the beam runs inside at exactly
    # half the apex angle from the base normal, which is what makes the two faces
    # carry equal internal angles.
    assert_close(
        entry.direction,
        (math.sin(apex / 2.0), math.cos(apex / 2.0), 0.0),
        "the internal ray is at A/2 to the base normal",
    )
    exit_step = path.steps[1]
    assert exit_step.kind == "refracted"
    assert_close(exit_step.point, exit_point, "the exit point is the face's midpoint")
    assert_close(exit_step.direction, outgoing, "the minimum-deviation direction")
    # The deviation from the incoming direction is the closed form itself.
    measured = math.acos(float(np.dot(incoming, exit_step.direction)))
    assert abs(measured - deviation) <= 1e-9, (
        f"deviation {measured} rad against {deviation} rad"
    )
    # The facets' Fresnel ghosts are real branches, so the beam is not all of it.
    assert float(batch.delivered[0]) < 1.0


def test_a_right_angle_prism_turns_the_beam_ninety_degrees_by_tir() -> None:
    """The 45° hypotenuse of a right-angle prism turns the beam by 90°."""
    leg = 30.0
    prism = build(taffeta.PrismSection.right_angle(leg))
    prism.add_detector(screen("exit", x_mm=-10.0))

    entry = (leg / 2.0, 0.0, 0.0)
    turn = (leg / 2.0, leg / 2.0, 0.0)
    exit_point = (0.0, leg / 2.0, 0.0)
    batch = trace(prism, (leg / 2.0, -10.0, 0.0), (0.0, 1.0, 0.0))
    assert int(batch.tir_count[0]) >= 1, "the hypotenuse reflects"
    assert batch.closes(1e-12), f"ledger: {batch}"
    assert float(batch.delivered[0]) > 0.9, "nearly all of it comes out along -x"

    x_leg = prism.face(0)
    hypotenuse = prism.face(1)
    y_leg = prism.face(2)
    path = path_through(batch, [x_leg, hypotenuse, y_leg])
    into = path.steps[0]
    assert into.kind == "refracted"
    # +y into the x leg, perpendicular, so nothing happens there.
    assert_close(into.direction, (0.0, 1.0, 0.0), "perpendicular entry")
    reflected = path.steps[1]
    assert reflected.kind == "total_internal_reflection"
    assert_close(reflected.point, turn, "the hypotenuse is met at its midpoint")
    assert_close(reflected.direction, (-1.0, 0.0, 0.0), "the turn is 90°")
    out = path.steps[2]
    assert out.kind == "refracted"
    assert_close(out.point, exit_point, "the beam leaves the y leg at its midpoint")
    assert_close(out.direction, (-1.0, 0.0, 0.0), "with no further deviation")
    # Two right angles make a straighthrough: the measured turn is pi/2 exactly.
    turned = math.acos(float(np.dot((0.0, 1.0, 0.0), out.direction)))
    assert turned == pytest.approx(math.pi / 2.0, abs=1e-9)
    # And 45° is past the critical angle of n = 1.5, which is what makes it TIR.
    assert math.asin(1.0 / N_GLASS) < math.pi / 4.0


def dove_dip_rad() -> float:
    """The angle the beam drops at inside the Dove, below the horizontal."""
    return math.pi / 4.0 - math.asin(math.sqrt(0.5) / N_GLASS)


def dove_path(y0: float, bottom_mm: float) -> tuple[float, float]:
    """Where a horizontal beam entering at height `y0` leaves the Dove."""
    run = 1.0 / math.tan(dove_dip_rad())
    reflection_x = y0 * (1.0 + run)
    exit_y = (bottom_mm - reflection_x) / (1.0 + run)
    return (bottom_mm - exit_y, exit_y)


def test_a_dove_prism_returns_a_beam_parallel_and_inverted() -> None:
    """A Dove prism sends the beam out parallel to its entry, and inverts it."""
    bottom, height = 60.0, 10.0
    exits = []
    for y0 in (5.0, 8.0):
        prism = build(taffeta.PrismSection.dove(bottom, height))
        # The exit face is where the beam leaves, so the screen stands past the
        # prism entirely: +x of the long face's far end.
        prism.add_detector(screen("exit", x_mm=bottom + 10.0))
        exit_x, exit_y = dove_path(y0, bottom)
        assert 0.0 < exit_y < height, f"the fixture leaves a 45° end, y = {exit_y}"

        left = prism.face(3)
        long_face = prism.face(0)
        right = prism.face(1)
        batch = trace(prism, (-10.0, y0, 0.0), (1.0, 0.0, 0.0))
        assert int(batch.tir_count[0]) >= 1, f"the long face reflects, y0 = {y0}"
        assert batch.closes(1e-12), f"ledger: {batch}"

        path = path_through(batch, [left, long_face, right])
        reflected = path.steps[1]
        assert reflected.kind == "total_internal_reflection"
        reflection_x = y0 * (1.0 + 1.0 / math.tan(dove_dip_rad()))
        assert_close(
            reflected.point,
            (reflection_x, 0.0, 0.0),
            "the reflection point on the long face",
        )
        out = path.steps[2]
        assert_close(out.point, (exit_x, exit_y, 0.0), "the exit point")
        assert_close(
            out.direction,
            (1.0, 0.0, 0.0),
            "the beam comes out parallel to where it went in",
        )
        exits.append(out.point[1])
    # The image is inverted: the higher the beam goes in, the lower it leaves.
    assert exits[0] > exits[1], f"a Dove prism inverts: {exits}"


def test_the_ends_absorb_by_default_and_refract_when_polished() -> None:
    """The ends book their light at an edge by default, and refract when polished."""
    section = taffeta.PrismSection.right_angle(30.0)
    # Along the extrusion, into the section's interior: no working face is in the
    # way, so only the ends can have an opinion.
    ray = ((7.0, 7.0, -30.0), (0.0, 0.0, 1.0))

    absorbing = build(section)
    batch = trace(absorbing, *ray)
    assert float(batch.edge[0]) == pytest.approx(1.0, abs=1e-12), (
        "an absorbing end books the light at the edge"
    )
    assert batch.closes(1e-12), f"ledger: {batch}"

    polished = (
        taffeta.PrismBuilder(glass(), air(), section)
        .length_mm(LENGTH_MM)
        .ends(taffeta.WallBehaviour.polished())
        .build()
    )
    # Two parallel polished ends are a Fabry-Perot cavity: the beam leaves on the
    # first pass and the 4 % ghosts keep bouncing, so the limit ends the tail and
    # the assertions are about the ledger, not it.
    batch = trace(polished, *ray, depth=24)
    assert float(batch.edge[0]) < 1e-15, "nothing is lost at an edge"
    assert float(batch.escaped[0]) > 0.96, "the beam refracts through"
    assert batch.closes(1e-12), f"ledger: {batch}"


def test_the_energy_ledger_closes() -> None:
    """Every bucket of a prism trace adds up to what was launched, per ray.

    The three rays enter the base at normal incidence and are turned round the
    section by total internal reflection, so the fixture exercises the delivery
    and escape buckets rather than one straight pass.
    """
    prism = build(taffeta.PrismSection.equilateral(40.0))
    prism.add_detector(screen("screen", y_mm=25.0))
    origins = np.array([[-5.0, -6.0, 0.0], [0.0, -7.0, 0.0], [5.0, -7.0, 0.0]])
    directions = np.tile(np.array([0.0, 1.0, 0.0]), (3, 1))
    batch = taffeta.Tracer(taffeta.TraceConfig.deterministic()).trace(
        prism, origins, directions, LAMBDA_NM
    )
    buckets = batch.delivered + batch.absorbed + batch.edge + batch.cutoff + batch.escaped
    assert np.allclose(buckets, batch.input, rtol=0.0, atol=1e-12)
    assert np.all(np.abs(batch.imbalance) <= 1e-12), f"imbalance {batch.imbalance}"
    assert batch.closes(1e-12)
    assert float(batch.total_delivered()) > 0.0
    assert float(batch.total_escaped()) > 0.0


def test_a_prism_is_traced_like_a_plate() -> None:
    """A prism's scene takes a source, a detector and an eyebox like a plate's."""
    section = taffeta.PrismSection.right_angle(30.0)
    prism = (
        taffeta.PrismBuilder(glass(), air(), section)
        .length_mm(LENGTH_MM)
        .ends(taffeta.WallBehaviour.polished())
        .named("prism")
        .build()
    )
    # Along the extrusion and out the far end, where the detector waits.
    eye = prism.add_detector(taffeta.Detector("eye", LENGTH_MM + 10.0, 20.0, 20.0))
    assert eye == len(prism) - 1
    source = taffeta.SourceGrid((7.0, 7.0, -30.0), (0.0, 0.0, 1.0), [LAMBDA_NM])
    batch = taffeta.Tracer(taffeta.TraceConfig.deterministic()).trace_source(prism, source)
    assert batch.closes(1e-12), f"ledger: {batch}"
    delivered = float(batch.total_delivered())
    assert delivered > 0.9, "the pair of ends transmits most of a normal beam"

    eyebox = taffeta.Eyebox.from_source(eye, source, 2, 2, 10.0, 10.0)
    eyebox.accumulate(prism, batch)
    assert eyebox.map(0, 0).sum() == pytest.approx(delivered, abs=1e-12)
    # The beam is at (7, 7) on the detector, so it is binned off-centre and the
    # map's four cells carry only the one.
    assert np.count_nonzero(eyebox.map(0, 0)) == 1
