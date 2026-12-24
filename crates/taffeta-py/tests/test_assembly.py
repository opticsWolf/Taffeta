"""Compound prisms, against Rust.

The Rust side is `crates/taffeta/examples/python_bindings_reference.rs`, run at
test time. Its cube is the catalogue's `beamsplitter_cube`; here the same cube
is put together with `AssemblyBuilder`.
"""

from typing import Any

import numpy as np
import pytest

import taffeta
from reference import other_thread_ticks, rust_reference, same

#: The helium d line, nm.
NM = 587.5618


@pytest.fixture(scope="module")
def reference() -> dict[str, Any]:
    return rust_reference("assembly")


def air() -> taffeta.Material:
    return taffeta.Material.constant("air", 1.0)


def half_cube(glass: taffeta.Material, name: str, points: list[tuple[float, float]]) -> taffeta.Prism:
    section = taffeta.PrismSection(points)
    return taffeta.PrismBuilder(glass, air(), section).length_mm(25.0).named(name).build()


def coating(glass: taffeta.Material) -> taffeta.Coating:
    """The 50:50 stack of the catalogue's beamsplitter cube."""
    tio2 = taffeta.Material.constant("TiO2", 2.35)
    sio2 = taffeta.Material.constant("SiO2", 1.46)
    registry = taffeta.MaterialRegistry()
    registry.insert(tio2)
    registry.insert(sio2)
    index = glass.n(NM)
    stack = taffeta.LayerStack.partial_mirror(NM, 0.5, index, index, 45.0, tio2, sio2)
    return taffeta.Coating(stack, registry)


def cube() -> taffeta.Assembly:
    glass = taffeta.presets().get("N-BK7")
    assert glass is not None
    first = half_cube(glass, "beamsplitter.first", [(0.0, 0.0), (25.0, 0.0), (0.0, 25.0)])
    second = half_cube(glass, "beamsplitter.second", [(25.0, 0.0), (25.0, 25.0), (0.0, 25.0)])
    joint = taffeta.Joint.coated(taffeta.FaceRef(0, 1), taffeta.FaceRef(1, 2), coating(glass))
    return (
        taffeta.AssemblyBuilder()
        .prism("beamsplitter.first", first)
        .prism("beamsplitter.second", second)
        .joint(joint.named("beamsplitter.cement"))
        .build()
    )


def square(x: float, glass: taffeta.Material) -> taffeta.Prism:
    section = taffeta.PrismSection([(x, 0.0), (x + 10.0, 0.0), (x + 10.0, 10.0), (x, 10.0)])
    return taffeta.PrismBuilder(glass, air(), section).length_mm(10.0).build()


def crown() -> taffeta.Material:
    return taffeta.Material.constant("crown", 1.5)


def flint() -> taffeta.Material:
    return taffeta.Material.constant("flint", 1.7)


def box_spaces() -> list[taffeta.HalfSpace]:
    planes = [
        ((-1.0, 0.0, 0.0), -10.0),
        ((1.0, 0.0, 0.0), 15.0),
        ((0.0, -1.0, 0.0), 0.0),
        ((0.0, 1.0, 0.0), 10.0),
        ((0.0, 0.0, -1.0), 5.0),
        ((0.0, 0.0, 1.0), 5.0),
    ]
    return [taffeta.HalfSpace(normal, offset) for normal, offset in planes]


def box() -> taffeta.Polyhedron:
    return taffeta.PolyhedronBuilder.from_half_spaces(flint(), air(), box_spaces()).named("box").build()


def gap() -> taffeta.Assembly:
    return (
        taffeta.AssemblyBuilder()
        .prism("first", square(0.0, crown()))
        .prism("second", square(10.5, flint()))
        .joint(taffeta.Joint.air_gap(taffeta.FaceRef(0, 1), taffeta.FaceRef(1, 3), 0.5))
        .build()
    )


def cemented() -> taffeta.Assembly:
    return (
        taffeta.AssemblyBuilder()
        .prism("prism", square(0.0, crown()))
        .polyhedron("box", box())
        .joint(taffeta.Joint.cemented(taffeta.FaceRef(0, 1), taffeta.FaceRef(1, 0)).named("cement"))
        .build()
    )


def rays() -> tuple[np.ndarray[Any, np.dtype[np.float64]], np.ndarray[Any, np.dtype[np.float64]]]:
    origins = np.array([(-10.0, 1.5 + step, z) for step in range(8) for z in (-2.0, 2.0)])
    directions = np.tile((1.0, 0.01, 0.005), (len(origins), 1))
    return origins, directions


def traced(assembly: taffeta.Assembly) -> dict[str, Any]:
    """What the Rust program prints for a traced assembly."""
    assembly.add_detector(taffeta.Detector("through", 45.0, 80.0, 80.0, tilt_y_deg=45.0))
    assembly.add_detector(taffeta.Detector("reflected", -20.0, 80.0, 80.0, tilt_x_deg=-45.0))
    config = taffeta.TraceConfig.deterministic().recording(4)
    origins, directions = rays()
    batch = taffeta.Tracer(config).trace(assembly, origins, directions, NM)
    return {
        "names": [assembly.surface_name(i) for i in range(len(assembly))],
        "delivered": batch.delivered.tolist(),
        "absorbed": batch.absorbed.tolist(),
        "escaped": batch.escaped.tolist(),
        "interactions": batch.interactions.tolist(),
        "paths": [
            {
                "surfaces": path.surface_ids.tolist(),
                "energies": path.energies.tolist(),
                "points": [list(step.point) for step in path.steps],
            }
            for path in batch.paths
        ],
    }


def test_the_cube_equals_the_catalogue_cube(reference: dict[str, Any]) -> None:
    assembly = cube()
    parts = [[part.name, part.owned_faces, list(part.ends or ())] for part in assembly.parts]
    actual = {**traced(assembly), "parts": parts}
    assert same(actual, reference["cube"], "cube") > 100
    assert sum(actual["delivered"]) > 0.0 and len(actual["paths"]) > 16


@pytest.mark.parametrize("name", ["gap", "solid"])
def test_air_gaps_and_solids_equal_rust(name: str, reference: dict[str, Any]) -> None:
    assembly = gap() if name == "gap" else cemented()
    parts = [
        [part.name, part.faces, part.owned_faces, None if part.ends is None else list(part.ends)]
        for part in assembly.parts
    ]
    joints = [list(pair) for pair in assembly.joints]
    actual = {**traced(assembly), "parts": parts, "joints": joints}
    assert same(actual, reference[name], name) > 100


def test_joints_say_what_they_share() -> None:
    first, second = gap().joints[0]
    assert first != second
    solid = cemented()
    shared = solid.joints[0]
    assert shared[0] == shared[1] == solid.surface(taffeta.FaceRef(1, 0))
    assert solid.surface_name(shared[0]) == "cement"
    assert solid.parts[1].ends is None and solid.surface(taffeta.FaceRef.end_minus(1)) is None
    assert solid.surface(taffeta.FaceRef(5, 0)) is None


def test_face_refs() -> None:
    assert taffeta.FaceRef(0, 2) == taffeta.FaceRef(0, 2) != taffeta.FaceRef(1, 2)
    assert len({taffeta.FaceRef(0, 2), taffeta.FaceRef(0, 2)}) == 1
    assert str(taffeta.FaceRef(1, 2)) == "part 1 face 2"
    end = taffeta.FaceRef.end_plus(3)
    assert (end.part, end.index, end.end) == (3, None, "plus")
    assert repr(taffeta.FaceRef.end_minus(0)) == "FaceRef.end_minus(0)"


def test_polyhedra_and_roofs() -> None:
    solid = box()
    assert solid.volume_mm3 == pytest.approx(500.0, rel=1e-12)
    assert len(solid) == 6 == len(solid.faces) and len(solid.vertices) == 8
    loop = solid.face_vertices(0)
    assert loop is not None and len(loop) == 4
    with pytest.raises(IndexError):
        solid.face(6)
    builder = taffeta.PolyhedronBuilder(flint(), air()).vertices(
        [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)]
    )
    for loop, label in [([0, 2, 1], "base"), ([0, 1, 3], "a"), ([0, 3, 2], "b"), ([1, 2, 3], "c")]:
        builder = builder.face(loop).named_face(label)
    tetrahedron = builder.build()
    assert tetrahedron.surface_named("base") == tetrahedron.faces[0]
    taffeta.AssemblyBuilder().polyhedron("roof", taffeta.amici_roof(10.0, 10.0)).build()
    taffeta.AssemblyBuilder().prism("penta", taffeta.Pentaprism(crown(), air(), 10.0, 10.0)).build()


def test_refusals_carry_the_engine_message() -> None:
    builder = taffeta.AssemblyBuilder()
    with pytest.raises(ValueError, match="needs at least one part"):
        builder.build()
    one = builder.prism("a", square(0.0, crown()))
    with pytest.raises(ValueError, match="already has a part named `a`"):
        one.prism("a", square(0.0, crown()))
    two = one.prism("b", square(10.5, flint()))
    with pytest.raises(ValueError, match="but the joint declares 0 mm"):
        two.joint(taffeta.Joint.cemented(taffeta.FaceRef(0, 1), taffeta.FaceRef(1, 3))).build()
    section = taffeta.PrismSection([(10.5, 0.0), (20.5, 0.0), (20.5, 10.0), (10.5, 10.0)])
    water = taffeta.Material.constant("water", 1.33)
    wet = taffeta.PrismBuilder(flint(), water, section).length_mm(10.0).build()
    gap_joint = taffeta.Joint.air_gap(taffeta.FaceRef(0, 1), taffeta.FaceRef(1, 3), 0.5)
    with pytest.raises(ValueError, match="two media"):
        one.prism("b", wet).joint(gap_joint).build()
    with pytest.raises(ValueError, match="cannot be joined to itself"):
        two.joint(taffeta.Joint.cemented(taffeta.FaceRef(0, 1), taffeta.FaceRef(0, 3))).build()
    with pytest.raises(ValueError, match="the assembly has 2 parts"):
        two.joint(taffeta.Joint.cemented(taffeta.FaceRef(0, 1), taffeta.FaceRef(7, 3))).build()
    prism = square(0.0, crown())
    prism.add_detector(taffeta.Detector("d", 30.0, 1.0, 1.0))
    with pytest.raises(ValueError, match="add detectors"):
        builder.prism("a", prism)
    with pytest.raises(taffeta.CoreError, match="expected a Prism"):
        builder.prism("a", box())  # type: ignore[arg-type]
    with pytest.raises(IndexError):
        cemented().surface_name(1000)


def test_the_trace_releases_the_interpreter_lock() -> None:
    assembly = cube()
    assembly.add_detector(taffeta.Detector("through", 45.0, 80.0, 80.0, tilt_y_deg=45.0))
    origins, directions = rays()
    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())
    many = (np.tile(origins, (300, 1)), np.tile(directions, (300, 1)))
    other_thread_ticks(lambda: tracer.trace(assembly, many[0], many[1], NM))
