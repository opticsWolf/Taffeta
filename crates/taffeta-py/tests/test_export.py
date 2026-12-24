"""glTF, 2-D sections and STL, written from Python and read back."""

import json
import math
import re
import struct
import threading
import xml.etree.ElementTree as ElementTree
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
import pytest

import taffeta
from conftest import D_LINE, REPO

DATA = REPO / "crates" / "taffeta-io" / "tests" / "data"
SVG = "{http://www.w3.org/2000/svg}"

#: The first bytes of a file of each format.
STARTS = {
    "glb": b"glTF",
    "gltf": b"{",
    "svg": b"<?xml",
    "png": b"\x89PNG",
    "pdf": b"%PDF",
    "dxf": b"999",
    "step": b"ISO-10303-21;",
    "stl": b"Taffeta binary STL",
}


def cooke() -> taffeta.System:
    return taffeta.cooke_triplet_50mm(taffeta.presets()).with_image_plane(43.5928, 10.0)


def doublet() -> taffeta.AssemblyBuild:
    return taffeta.AssemblyDocument.from_file(DATA / "example-doublet.assembly.json").build()


def plate() -> tuple[taffeta.Plate, taffeta.RayBatch]:
    """A plate of glass, and one ray through it."""
    glass = taffeta.Material.constant("glass", 1.5)
    air = taffeta.Material.constant("air", 1.0)
    built = taffeta.SlabBuilder(glass, air, 2.0).size(20.0, 10.0).build()
    rays = taffeta.RayBatch(np.array([[0.0, 0.0, -5.0]]), np.array([[0.0, 0.0, 1.0]]), D_LINE)
    return built, rays


def gltf_json(data: bytes) -> dict[str, Any]:
    magic, version, length = struct.unpack_from("<4sII", data)
    assert (magic, version, length) == (b"glTF", 2, len(data))
    size, kind = struct.unpack_from("<I4s", data, 12)
    assert kind == b"JSON"
    document: dict[str, Any] = json.loads(data[20 : 20 + size])
    return document


def test_glb_names_the_lenses_and_their_index() -> None:
    document = gltf_json(taffeta.export_bytes(cooke(), "glb", taffeta.ExportOptions(name="Cooke")))
    names = {node.get("name") for node in document["nodes"]}
    assert {"Cooke", "Lens 1", "Lens 2", "Lens 3", "Rays"} <= names
    indices = [
        material["extensions"]["KHR_materials_ior"]["ior"]
        for material in document["materials"]
        if "KHR_materials_ior" in material.get("extensions", {})
    ]
    catalogue = taffeta.presets()
    glasses = [catalogue.get(name) for name in ("N-SK16", "F2")]
    wanted = [glass.n(D_LINE) for glass in glasses if glass is not None]
    assert len(wanted) == 2 and len(indices) >= 2
    for index in indices:
        assert min(abs(index - n) for n in wanted) < 1e-12


def test_an_assembly_keeps_its_parts() -> None:
    build = doublet()
    document = gltf_json(taffeta.export_bytes(build, "glb"))
    parts = {node["name"]: node for node in document["nodes"] if node.get("name") in ("L1", "L2")}
    assert set(parts) == set(build.placements)
    # The image plane may be added here, as the build does not carry one.
    options = taffeta.ExportOptions(image_mm=90.0, rays=3)
    text = taffeta.export_text(build, options=options)
    assert "<title>L1</title>" in text
    assert text.count("<title>Ray, ") == 3


def test_svg_arcs_have_the_prescription_radii() -> None:
    component = taffeta.ComponentDocument.from_file(DATA / "example-achromat.component.json")
    radii = [abs(s["geometry"]["radius_mm"]) for s in component.to_dict()["surfaces"]]
    text = taffeta.export_text(component.build(), "svg", taffeta.ExportOptions(rays=0))
    root = ElementTree.fromstring(text)
    assert root.get("width", "").endswith("mm")
    found = [
        float(radius)
        for path in root.iter(f"{SVG}path")
        for radius in re.findall(r" A([\d.]+) ", path.get("d", ""))
    ]
    # The crown, the thin cement and the flint, with two faces each.
    assert len(found) == 6
    for radius in found:
        assert min(abs(radius - r) for r in radii) <= 5e-10


def test_stl_is_closed_and_of_the_right_volume() -> None:
    spec = taffeta.SingletSpec(50.0, "N-BK7").semi_diameter_mm(10.0).thickness_mm(5.0)
    system = taffeta.Singlet.design(spec, taffeta.presets()).build(taffeta.presets())
    data = taffeta.export_bytes(system, "stl", taffeta.ExportOptions(tolerance_mm=0.002))
    (count,) = struct.unpack_from("<I", data, 80)
    assert len(data) == 84 + 50 * count
    facets = np.frombuffer(data, offset=84, dtype=[("n", "<f4", 3), ("p", "<f4", (3, 3)), ("a", "<u2")])
    points = facets["p"].astype(float)
    volume = float(np.einsum("ij,ij->i", points[:, 0], np.cross(points[:, 1], points[:, 2])).sum() / 6)
    edges = {(a.tobytes(), b.tobytes()) for f in facets["p"] for a, b in ((f[0], f[1]), (f[1], f[2]), (f[2], f[0]))}
    assert len(edges) == 3 * count
    assert all((b, a) in edges for a, b in edges)
    # Two spherical caps on a cylinder; the faces have the same radius.
    radius = abs(float(re.findall(r" A([\d.]+) ", taffeta.export_text(system))[0]))
    sag = radius - math.sqrt(radius**2 - 100.0)
    exact = math.pi * 100.0 * (5.0 - 2 * sag) + 2 * math.pi * sag * (300.0 + sag**2) / 6
    assert abs(volume / exact - 1.0) < 1e-3


def test_each_solid_gets_a_file_of_its_own(tmp_path: Path) -> None:
    files = taffeta.export_solids(cooke(), tmp_path / "cooke.stl")
    assert files == [tmp_path / f"cooke-lens-{number}.stl" for number in (1, 2, 3)]
    whole = taffeta.export_bytes(cooke(), "stl")
    assert b"".join(file.read_bytes()[84:] for file in files) == whole[84:]
    with pytest.raises(FileExistsError, match="overwrite=True"):
        taffeta.export_solids(cooke(), tmp_path / "cooke.stl")
    assert taffeta.export_solids(cooke(), tmp_path / "cooke.stl", overwrite=True) == files
    with pytest.raises(ValueError, match="STL"):
        taffeta.export_solids(cooke(), tmp_path / "cooke.glb")


def test_step_holds_exact_faces_and_named_parts() -> None:
    text = taffeta.export_bytes(cooke(), "step", taffeta.ExportOptions(name="Cooke")).decode("ascii")
    assert text.count("=MANIFOLD_SOLID_BREP(") == 3
    assert text.count("=PRODUCT(") == 4
    assert "B_SPLINE" not in text
    radii = {float(r) for r in re.findall(r"SPHERICAL_SURFACE\('',#\d+,([\d.]+)\)", text)}
    assert len(radii) >= 4
    assert taffeta.export_bytes(plate()[0], "stp").count(b"=PLANE(") == 6


def test_a_waveguide_and_its_rays() -> None:
    built, rays = plate()
    options = taffeta.ExportOptions(plane="xz", launch=rays)
    assert taffeta.export_text(built, "dxf", options).endswith("EOF\r\n")
    assert taffeta.export_bytes(built, "stl").startswith(STARTS["stl"])
    wrong: Any = "not a system"
    with pytest.raises(TypeError, match="System"):
        taffeta.export_bytes(wrong, "glb")


def test_files_are_not_replaced_unless_asked(tmp_path: Path) -> None:
    system = cooke()
    for name in taffeta.export_formats():
        path = tmp_path / f"cooke.{name}"
        notes = taffeta.export_file(system, path)
        assert path.read_bytes().startswith(STARTS[name])
        assert all(isinstance(note, str) for note in notes)
        assert bool(notes) == (name in ("step", "stl"))
        with pytest.raises(FileExistsError, match="overwrite=True"):
            taffeta.export_file(system, path)
        taffeta.export_file(system, path, overwrite=True)
        if name != "gltf":
            assert taffeta.export_bytes(system, name) == path.read_bytes()
    assert (tmp_path / "cooke.bin").exists()


def test_a_missing_writer_says_how_to_get_it(tmp_path: Path) -> None:
    formats = taffeta.export_formats()
    assert set(STARTS) - {"png", "pdf"} <= set(formats) <= set(STARTS)
    for name in {"png", "pdf"} - set(formats):
        path = tmp_path / f"x.{name}"
        with pytest.raises(taffeta.TaffetaError, match=f"`{name}` feature") as caught:
            taffeta.export_file(cooke(), path)
        assert "SVG" in str(caught.value) and "maturin" in str(caught.value)
        assert not path.exists()


def test_the_section_plane_and_its_notes(tmp_path: Path) -> None:
    system = cooke()
    side = taffeta.ExportOptions(plane=((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)))
    notes = taffeta.export_file(system, tmp_path / "side.svg", side)
    assert notes == ["8 of 9 rays leave the section plane and are not drawn."]
    assert "8 of 9 rays leave" in (tmp_path / "side.svg").read_text(encoding="utf-8")
    assert taffeta.export_file(system, tmp_path / "xz.svg", taffeta.ExportOptions(plane="xz")) == []
    outside = taffeta.ExportOptions(plane=((50.0, 0.0, 0.0), (0.0, 0.0, 1.0), (0.0, 1.0, 0.0)))
    with pytest.raises(ValueError, match="cuts no element"):
        taffeta.export_text(system, options=outside)


def test_unusable_settings_are_value_errors() -> None:
    system = cooke()
    with pytest.raises(ValueError, match="plane"):
        taffeta.ExportOptions(plane="ab")
    with pytest.raises(ValueError, match="perpendicular"):
        taffeta.ExportOptions(plane=((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (0.0, 1.0, 1.0)))
    with pytest.raises(ValueError, match="unknown format"):
        taffeta.export_bytes(system, "iges")
    with pytest.raises(ValueError, match="two files"):
        taffeta.export_bytes(system, "gltf")
    with pytest.raises(ValueError, match="text"):
        taffeta.export_text(system, "glb")
    for wrong in (0.0, -1.0, math.nan, math.inf):
        with pytest.raises(ValueError, match="^tolerance_mm"):
            taffeta.ExportOptions(tolerance_mm=wrong)
        with pytest.raises(ValueError, match="^curve_tolerance_mm"):
            taffeta.ExportOptions(curve_tolerance_mm=wrong)
    with pytest.raises(ValueError, match="Lens 7"):
        taffeta.export_bytes(system, "stl", taffeta.ExportOptions(solid="Lens 7"))


def test_the_same_bytes_from_every_thread() -> None:
    system = cooke()
    options = taffeta.ExportOptions(fields=[0.0, 5.0], wavelengths_nm=[486.1, D_LINE])
    first = [taffeta.export_bytes(system, name, options) for name in ("glb", "svg", "dxf", "step", "stl")]
    barrier = threading.Barrier(4)

    def write(_: int) -> list[bytes]:
        barrier.wait()
        return [taffeta.export_bytes(system, name, options) for name in ("glb", "svg", "dxf", "step", "stl")]

    with ThreadPoolExecutor(4) as pool:
        for again in pool.map(write, range(4)):
            assert again == first
