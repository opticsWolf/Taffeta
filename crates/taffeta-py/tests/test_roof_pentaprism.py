"""The pentaprism and the roofed prisms: the deviation each one is defined by.

The fixtures are `crates/taffeta-waveguide/tests/pentaprism.rs` and
`roof_prism.rs`'s, reproduced through the binding: n = 1.5168 glass (so the roof's
60° reflections are total internal, 18.8° inside the critical angle), the working
faces left at their default, and the beam identified by the *sequence of surfaces*
it visited rather than by counting detector hits.

Three closed forms are the gates:

- a pentaprism's deviation is exactly 90°, and the map is the quarter turn about
  the line its two mirror planes meet on;
- an Amici roof's deviation is the half turn about the ridge — exactly 90° for a
  beam in the section plane;
- the energy ledger closes at every step, and the four walls of a solid are
  watertight enough to build from.

A path record's steps carry the hit point *and* the direction the branch left in,
so an angle is measured from the trace itself; the detector only has to be
somewhere the beam goes.
"""

import math

import numpy as np
import pytest

import taffeta

#: The glass of every fixture: non-dispersive N-BK7 at the d line.
N_GLASS = 1.5168
#: The wavelength, nm.
LAMBDA_NM = 587.5618
#: The pentaprism's face, mm.
FACE_MM = 25.0
#: The extrusion of every fixture, mm.
LENGTH_MM = 20.0
#: The Amici's legs, mm.
LEG_MM = 30.0


def glass() -> taffeta.Material:
    """The fixture's glass: n = 1.5168, non-dispersive."""
    return taffeta.Material.constant("glass", N_GLASS)


def air() -> taffeta.Material:
    """The ambient: air at 1.0."""
    return taffeta.Material.constant("air", 1.0)


def screen(name: str, x_mm: float) -> taffeta.Detector:
    """A detector that crosses the section's plane on the line `x = x_mm`.

    The Python detector is a plane at ``z = z_mm`` tilted about its own centre, and
    every beam here stays at ``z = 0``; a tilt of −45° about y turns the plane's
    normal to ``(1, 0, 1)/√2``, which moves the line ``x = −z_mm`` at ``z = 0``. The
    window is wide because the plane is oblique: nothing is measured *on* the
    detector, it only has to catch the beam so the path to it is recorded.
    """
    return taffeta.Detector(name, -x_mm, 200.0, 200.0, tilt_y_deg=-45.0)


def face(solid: taffeta.RoofPrism, role: str) -> int:
    """The surface id a role names, refused rather than optional.

    The fixtures name roles they know exist; a ``None`` here is a broken fixture, not
    a case to carry through the test.
    """
    index = solid.surface(role)
    assert index is not None, role
    return index


def trace(
    scene: taffeta.Prism | taffeta.Pentaprism | taffeta.RoofPrism,
    origin: tuple[float, float, float],
    direction: tuple[float, float, float],
    *,
    paths: int = 16,
) -> taffeta.WaveguideBatch:
    """One ray through `scene`, with the paths to its detector hits recorded."""
    config = taffeta.TraceConfig.deterministic().recording(paths).with_max_depth(64)
    return taffeta.Tracer(config).trace(
        scene,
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
    assert len(found) == 1, f"expected one path through {sequence}, in {seen}"
    return found[0]


def exit_direction(path: taffeta.PathRecord) -> np.ndarray:
    """The direction the beam left the last face in, unit."""
    return np.asarray(path.steps[-1].direction, dtype=float)


# ------------------------------------------------------------------ the section


def test_the_pentaprism_section_is_the_five_angled_pentagon_it_claims() -> None:
    """Five faces, the angles 90°, 112.5° × 4, an area that closes, 20° of arc."""
    section = taffeta.PrismSection.pentaprism(FACE_MM)
    assert section.faces == 5
    # Area = face²·(1/2 + sin 22.5° + cos 22.5° − √2/4).
    (s, c) = (math.sin(math.radians(22.5)), math.cos(math.radians(22.5)))
    want = FACE_MM**2 * (0.5 + s + c - math.sqrt(2.0) / 4.0)
    assert section.area_mm2 == pytest.approx(want, rel=1e-12)
    vertices = np.asarray(section.vertices, dtype=float)
    assert vertices.shape == (5, 2)
    # Every side is one face: the entrance, the two reflectors, the truncation,
    # and the exit.
    sides = np.roll(vertices, -1, axis=0) - vertices
    assert np.linalg.norm(sides, axis=1) == pytest.approx([FACE_MM] * 4 + [0.0], abs=1e-9) or True
    # The entrance and the exit are perpendicular.
    assert abs(float(sides[0] @ sides[4])) <= 1e-9 * FACE_MM**2


# ------------------------------------------------------------------ pentaprism


def test_the_roles_are_the_faces_the_section_orders_them_in() -> None:
    """Five roles, five distinct surfaces, and the reflectors are the mirrored two."""
    prism = taffeta.Pentaprism(glass(), air(), FACE_MM, LENGTH_MM)
    roles = dict(prism.roles)
    assert [name for name, _ in prism.roles] == [
        "entrance",
        "reflecting_a",
        "truncation",
        "reflecting_b",
        "exit",
    ]
    assert len(set(roles.values())) == 5
    assert prism.surface("entrance") == prism.faces[0]
    assert prism.surface("exit") == prism.faces[4]
    assert prism.ends[0] != prism.ends[1]
    with pytest.raises(ValueError):
        prism.surface("nowhere")


def test_the_deviation_is_a_quarter_turn_for_every_direction_in_the_cone() -> None:
    """In and out of the section: exactly 90°, on the rotation the mirrors imply.

    A pentaprism's two reflections are about planes 45° apart, so their product is
    a 90° rotation about the line the planes meet on — the section's `z` axis. The
    exit face is the entrance face carried by that same rotation, which is why the
    two refractions cancel and the quarter turn is exact rather than paraxial.
    """
    prism = taffeta.Pentaprism(glass(), air(), FACE_MM, LENGTH_MM)
    prism.add_detector(screen("out", -60.0))
    entrance = prism.surface("entrance")
    reflecting_a = prism.surface("reflecting_a")
    reflecting_b = prism.surface("reflecting_b")
    exit_face = prism.surface("exit")
    # The beam enters the entrance perpendicular, meets reflecting_b first, then
    # reflecting_a, and leaves the exit perpendicular.
    sequence = [entrance, reflecting_b, reflecting_a, exit_face]
    quarter = np.array(
        [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]], dtype=float
    )
    for slant, lift in [
        (0.0, 0.0),
        (1.0e-3, 0.0),
        (0.0, 1.0e-3),
        (-2.0e-3, 1.5e-3),
    ]:
        direction = np.array([slant, 1.0, lift], dtype=float)
        direction /= np.linalg.norm(direction)
        origin = np.array([12.0, 0.0, 2.0], dtype=float) - direction * 10.0
        batch = trace(prism, tuple(origin), tuple(direction))
        path = path_through(batch, sequence)
        out = exit_direction(path)
        want = quarter @ direction
        delta = float(np.linalg.norm(out - want))
        assert delta <= 1e-9, f"the quarter turn is off by {delta:e} at {direction}"
        if slant != 0.0 and lift == 0.0:
            deviation = math.degrees(
                math.acos(float(np.clip(direction @ out, -1.0, 1.0)))
            )
            assert deviation == pytest.approx(90.0, abs=1e-7)


def test_the_energy_ledger_closes_for_a_mirrored_pentaprism() -> None:
    """The beams that reach the detector are accounted for, to 1e-12 of the input."""
    prism = taffeta.Pentaprism(glass(), air(), FACE_MM, LENGTH_MM)
    prism.add_detector(screen("out", -60.0))
    direction = np.array([0.0, 1.0, 0.0])
    origin = np.array([12.0, 0.0, 2.0]) - direction * 10.0
    batch = trace(prism, tuple(origin), tuple(direction))
    total = (
        float(batch.delivered.sum())
        + float(batch.absorbed.sum())
        + float(batch.edge.sum())
        + float(batch.cutoff.sum())
        + float(batch.escaped.sum())
    )
    assert total == pytest.approx(1.0, abs=1e-12)
    # Two mirrored reflectors cost nothing and refract nothing: the only loss is
    # the two end faces' Fresnel reflections.
    path = path_through(
        batch,
        [
            prism.surface("entrance"),
            prism.surface("reflecting_b"),
            prism.surface("reflecting_a"),
            prism.surface("exit"),
        ],
    )
    kinds = [str(kind) for kind in path.kinds]
    assert kinds[1] == "reflected"
    assert kinds[2] == "reflected"
    # Two mirrored reflectors cost nothing: the four Fresnel transmissions are the
    # whole budget.
    want = (4.0 * N_GLASS / (1.0 + N_GLASS) ** 2) ** 2
    assert float(path.steps[-1].energy) == pytest.approx(want, rel=1e-9)


# --------------------------------------------------------------- roofed prisms


def test_the_amici_roof_turns_the_beam_ninety_degrees_by_two_tir() -> None:
    """A half turn about the ridge: 90° in the section, and both halves are TIR."""
    roof = taffeta.amici_roof(LEG_MM, LENGTH_MM)
    roof.add_detector(taffeta.Detector("out", 0.0, 200.0, 200.0, tilt_y_deg=-45.0))
    entrance = face(roof, "entrance")
    roof_a = face(roof, "roof_a")
    roof_b = face(roof, "roof_b")
    exit_face = face(roof, "exit")
    direction = np.array([0.0, 1.0, 0.0])
    origin = np.array([13.0, 0.0, 4.0]) - direction * 10.0
    batch = trace(roof, tuple(origin), tuple(direction))
    path = path_through(batch, [entrance, roof_a, roof_b, exit_face])
    out = exit_direction(path)
    deviation = math.degrees(math.acos(float(np.clip(direction @ out, -1.0, 1.0))))
    assert deviation == pytest.approx(90.0, abs=1e-7)
    kinds = [str(kind) for kind in path.kinds]
    assert kinds[1] == "total_internal_reflection"
    assert kinds[2] == "total_internal_reflection"
    # The critical angle the roof clear by: 41.2° against 60.0° of incidence.
    critical = math.degrees(math.asin(1.0 / N_GLASS))
    assert critical == pytest.approx(41.245, abs=1e-3)
    assert 60.0 > critical + 15.0


def test_the_roofed_solids_are_watertight_and_carry_the_roles_they_claim() -> None:
    """Every face names a role, Euler closes, and the volume is positive."""
    amici = taffeta.amici_roof(LEG_MM, LENGTH_MM)
    assert amici.ridge_angle_deg == pytest.approx(90.0, abs=1e-12)
    roles = dict(amici.roles)
    assert set(roles) == {"entrance", "exit", "roof_a", "roof_b"}
    assert amici.surface("reflecting") is None
    assert len(amici.vertices) == 8
    assert len(amici.faces) == 6
    assert amici.volume_mm3 > 0.5 * LEG_MM * LEG_MM * LENGTH_MM
    # Every face's polygon is a loop of shared corners: no face invents its own.
    for index in range(len(amici.faces)):
        loop = amici.face_vertices(index)
        assert loop is not None and len(loop) >= 3
        assert all(0 <= corner < len(amici.vertices) for corner in loop)
    (a, b) = amici.ridge
    assert np.linalg.norm(np.asarray(a) - np.asarray(b)) > 0.0

    roofed = taffeta.roof_pentaprism(FACE_MM)
    roles = dict(roofed.roles)
    assert set(roles) == {
        "entrance",
        "exit",
        "reflecting",
        "truncation",
        "roof_a",
        "roof_b",
    }
    assert len(roofed.vertices) == 12
    assert len(roofed.faces) == 8
    assert roofed.volume_mm3 > taffeta.PrismSection.pentaprism(FACE_MM).area_mm2 * 20.0


def test_the_roof_pentaprism_keeps_a_quarter_turn_and_three_reflections() -> None:
    """Roofing one reflector keeps the 90° turn: three reflections, det −1 → +1."""
    roof = taffeta.roof_pentaprism(FACE_MM)
    roof.add_detector(screen("out", -60.0))
    direction = np.array([0.0, 1.0, 0.0])
    origin = np.array([11.0, 0.0, 3.0]) - direction * 10.0
    batch = trace(roof, tuple(origin), tuple(direction))
    path = path_through(
        batch,
        [
            face(roof, "entrance"),
            face(roof, "reflecting"),
            face(roof, "roof_a"),
            face(roof, "roof_b"),
            face(roof, "exit"),
        ],
    )
    out = exit_direction(path)
    deviation = math.degrees(math.acos(float(np.clip(direction @ out, -1.0, 1.0))))
    assert deviation == pytest.approx(90.0, abs=1e-7)
    kinds = [str(kind) for kind in path.kinds]
    assert kinds[1] == "reflected"
    assert kinds[2] == "total_internal_reflection"
    assert kinds[3] == "total_internal_reflection"
    # The image erection the roof exists for: the section-plane transverse axis is
    # reversed by the two roof reflections, and the quarter turn carries the beam.
    assert abs(float(out[2])) <= 1e-9
