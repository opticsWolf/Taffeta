"""Format 1 documents: reading, editing, checking, building, writing and export.

The Rust side of the build comparison is
`crates/taffeta/examples/python_reference_format1.rs`, run at test time.
"""

import json
import math
import random
import struct
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
import pytest

import taffeta
from conftest import D_LINE, REPO
from reference import other_thread_ticks, rust_reference, same

#: The repository's example documents.
DATA = REPO / "crates" / "taffeta-io" / "tests" / "data"
ACHROMAT = DATA / "example-achromat.component.json"
DOUBLET = DATA / "example-doublet.assembly.json"
AIRSPACE = DATA / "example-airspace.assembly.json"
EXAMPLES = sorted(DATA.glob("*.json"))

#: The lens library.
LENSES = sorted(
    path
    for path in (REPO / "data" / "lenses").rglob("*.json")
    if path.name != "index.json" and "licenses" not in path.parts
)

#: Relative and absolute (mm) tolerance of an export round trip. Parts are placed
#: by sums of thicknesses, which round. A glass keeps its stated numbers. The
#: whole lens library holds 1e-12 on Windows; the rest is room for other systems.
ROUND_TRIP = 1e-10

#: `(x, y, direction y)` of the traced rays, the same as in the Rust reference.
RAYS = [
    (0.0, 0.0, 0.0),
    (0.0, 1.0, 0.0),
    (0.0, 5.0, 0.0),
    (3.0, -4.0, 0.0),
    (0.0, 9.0, 0.0),
    (0.0, 2.0, 0.03),
    (1.0, -6.0, -0.05),
]

PARAXIAL = (
    "bfl_mm",
    "efl_mm",
    "f_number",
    "working_f_number",
    "entrance_pupil_mm",
    "entrance_pupil_position_mm",
    "exit_pupil_mm",
    "exit_pupil_position_mm",
)


def paraxial(system: taffeta.System, wavelength_nm: float = D_LINE) -> dict[str, float | None]:
    model = system.resolve().paraxial(wavelength_nm)
    return {name: getattr(model, name) for name in PARAXIAL}


def rays(system: taffeta.System) -> list[list[Any]]:
    origins = np.array([[x, y, -10.0] for x, y, _ in RAYS])
    directions = np.array([[0.0, dy, 1.0] for _, _, dy in RAYS])
    batch = taffeta.trace(system.resolve(), origins, directions, D_LINE)
    columns = [batch.image_x, batch.image_y, batch.opl_mm, batch.path_mm, batch.throughput]
    return [
        [bool(batch.reach_image[i]), *(float(column[i]) for column in columns)]
        for i in range(len(RAYS))
    ]


def build(path: Path) -> taffeta.System:
    document = taffeta.read_document(path)
    return document.build().system


def close(a: Any, b: Any, where: str) -> None:
    """Equal within `ROUND_TRIP`; NaN and None only equal themselves."""
    if isinstance(a, dict):
        assert a.keys() == b.keys(), where
        for key in a:
            close(a[key], b[key], f"{where}.{key}")
    elif isinstance(a, list):
        assert len(a) == len(b), where
        for i, (x, y) in enumerate(zip(a, b)):
            close(x, y, f"{where}[{i}]")
    elif isinstance(a, float) and isinstance(b, float):
        if math.isnan(a) or math.isnan(b):
            assert math.isnan(a) and math.isnan(b), f"{where}: {a!r} against {b!r}"
        else:
            assert math.isclose(a, b, rel_tol=ROUND_TRIP, abs_tol=ROUND_TRIP), (
                f"{where}: {a!r} against {b!r}"
            )
    else:
        assert a == b, f"{where}: {a!r} against {b!r}"


def part() -> dict[str, Any]:
    """The achromat as a dict, to be edited."""
    return taffeta.ComponentDocument.from_file(ACHROMAT).to_dict()


def bits(value: float) -> bytes:
    return struct.pack("<d", value)


# -- reading, checking and the dict round trip ------------------------------


def errors(document: taffeta.ComponentDocument | taffeta.AssemblyDocument) -> list[str]:
    return [f"{d.code} {d.path}" for d in document.validate() if d.is_error]


@pytest.mark.parametrize("path", EXAMPLES, ids=lambda path: path.name)
def test_an_example_loads_validates_and_survives_its_dict(path: Path) -> None:
    document = taffeta.read_document(path)
    again = type(document).from_dict(document.to_dict())
    assert again == document
    assert type(document).from_text(document.to_text()) == document
    assert type(document).from_text(document.to_text(indent=None)) == document
    assert errors(document) == []


def test_an_assembly_reports_the_errors_of_its_parts() -> None:
    document = taffeta.AssemblyDocument.from_file(DOUBLET)
    names = document.component_names
    parts = {name: taffeta.ComponentDocument.from_file(DATA / name) for name in names}
    broken = parts[names[0]].to_dict()
    broken["surfaces"][-1]["to_next_mm"] = 1.0
    parts[names[0]] = taffeta.ComponentDocument.from_dict(broken)
    found = [d for d in document.validate(components=parts) if d.is_error]
    last = len(broken["surfaces"]) - 1
    assert [(d.code, d.path) for d in found] == [
        ("E002", f"instances[0].component.surfaces[{last}].to_next_mm")
    ]


def test_a_model_glass_is_exported_with_its_stated_numbers() -> None:
    catalogue = taffeta.presets()
    catalogue.insert(taffeta.Material.model_glass("LaF", 1.67003, 47.112))
    spec = taffeta.SingletSpec(50.0, "LaF").semi_diameter_mm(8.0).thickness_mm(4.0)
    system = taffeta.Singlet.design(spec, catalogue).build(catalogue)
    export = taffeta.export_system(system, "singlet")
    assert export.component is not None
    medium = export.component.to_dict()["surfaces"][0]["medium_after"]["inline"]
    assert (medium["nd"], medium["vd"]) == (1.67003, 47.112)


def test_every_lens_loads_validates_and_survives_its_dict() -> None:
    assert len(LENSES) > 1900
    for path in LENSES:
        document = taffeta.read_document(path)
        again = type(document).from_dict(document.to_dict())
        assert again == document, path
        assert type(document).from_text(document.to_text()) == document, path
        assert errors(document) == [], path


def test_the_two_classes_and_what_they_say_about_themselves() -> None:
    component = taffeta.read_document(ACHROMAT)
    assert isinstance(component, taffeta.ComponentDocument)
    assert component.format == "taffeta.component/1"
    assert component.name == "example-achromat-100"
    assert component.description is not None
    assert "example-achromat-100" in repr(component)
    assert len(repr(component)) < 120

    assembly = taffeta.parse_document(DOUBLET.read_text(encoding="utf-8"))
    assert isinstance(assembly, taffeta.AssemblyDocument)
    assert assembly.format == "taffeta.assembly/1"
    assert assembly.component_names == ["example-l1.component.json", "example-l2.component.json"]
    # The folder is not part of the value.
    assert assembly == taffeta.AssemblyDocument.from_file(DOUBLET)
    assert component != assembly
    assert component != 3


def test_the_dict_leaves_out_unset_fields_and_keeps_the_schemas_order() -> None:
    document = part()
    assert list(document)[:4] == ["format", "kind", "name", "description"]
    assert "catalogue_order" not in document
    assert "stop" not in document["surfaces"][0]
    assert list(document["meta"]) == sorted(document["meta"])
    # The dict is a copy, so editing it does not change the document.
    original = taffeta.ComponentDocument.from_file(ACHROMAT)
    copy = original.to_dict()
    copy["name"] = "other"
    assert original.name == "example-achromat-100"
    assert taffeta.ComponentDocument.from_dict(copy) != original


def test_diagnostics_are_reported_and_never_raised() -> None:
    document = part()
    document["surfaces"][-1]["to_next_mm"] = 0.0
    found = taffeta.ComponentDocument.from_dict(document).validate()
    assert found
    first = next(d for d in found if d.is_error)
    assert first.severity == "error"
    assert first.code.startswith("E")
    assert first.path == "surfaces[3].to_next_mm"
    assert first.message
    assert first == first
    assert first.code in repr(first)


# -- numbers ----------------------------------------------------------------


def test_floats_go_through_dicts_and_text_bit_for_bit() -> None:
    generator = random.Random(1)
    values = [0.0, -0.0, 0.1, 1e-308, 5e-324, 1.7976931348623157e308, 1.0 / 3.0]
    while len(values) < 8000:
        value = struct.unpack("<d", generator.getrandbits(64).to_bytes(8, "little"))[0]
        if math.isfinite(value):
            values.append(value)
    values += [generator.uniform(-1e3, 1e3) for _ in range(4000)]
    source = part()
    source["meta"] = {"values": values}
    document = taffeta.ComponentDocument.from_dict(source)
    expected = [bits(value) for value in values]
    assert [bits(value) for value in document.to_dict()["meta"]["values"]] == expected
    # The wheel's parser reads with serde_json's `float_roundtrip`, which
    # `navette` switches on. Without it this is where the last bit would move.
    read = taffeta.ComponentDocument.from_text(document.to_text())
    assert [bits(value) for value in read.to_dict()["meta"]["values"]] == expected


def test_every_number_of_the_files_arrives_unchanged() -> None:
    def numbers(value: Any, stated: Any) -> int:
        if isinstance(stated, dict):
            return sum(numbers(value[k], v) for k, v in stated.items() if k in value)
        if isinstance(stated, list):
            return sum(numbers(a, b) for a, b in zip(value, stated))
        if isinstance(stated, float):
            assert bits(value) == bits(stated), f"{value!r} against {stated!r}"
            return 1
        return 0

    checked = 0
    for path in EXAMPLES + LENSES:
        stated = json.loads(path.read_text(encoding="utf-8"))
        checked += numbers(taffeta.read_document(path).to_dict(), stated)
    assert checked > 100_000


def test_numpy_values_are_accepted() -> None:
    source = part()
    source["surfaces"][0]["geometry"]["radius_mm"] = np.float64(61.0)
    source["surfaces"][0]["to_next_mm"] = np.float32(6.5)
    source["surfaces"][3]["tolerances"]["slope"]["peak"] = np.int64(25)
    source["outline"]["shape"]["radius_mm"] = np.float64(12.7)
    source["meta"] = {"a": np.arange(3), "b": (1, 2), "c": np.bool_(True)}
    document = taffeta.ComponentDocument.from_dict(source).to_dict()
    assert document["surfaces"][0]["geometry"]["radius_mm"] == 61.0
    assert document["meta"] == {"a": [0, 1, 2], "b": [1, 2], "c": True}


@pytest.mark.parametrize("value", [math.nan, math.inf, -math.inf, np.float64("nan")])
def test_a_number_json_cannot_hold_is_refused_with_its_path(value: float) -> None:
    source = part()
    source["surfaces"][1]["geometry"]["radius_mm"] = value
    with pytest.raises(taffeta.FormatError, match=r"surfaces\[1\]\.geometry\.radius_mm"):
        taffeta.ComponentDocument.from_dict(source)


def test_a_bool_is_not_a_number() -> None:
    source = part()
    source["surfaces"][0]["to_next_mm"] = True
    with pytest.raises(taffeta.FormatError, match="boolean"):
        taffeta.ComponentDocument.from_dict(source)


# -- errors -----------------------------------------------------------------


@pytest.mark.parametrize(
    ("path", "key"),
    [
        ((), "nmae"),
        (("surfaces", 0), "to_nxt_mm"),
        (("surfaces", 0, "geometry"), "radus_mm"),
        (("surfaces", 0, "interaction"), "efficency"),
        (("outline", "shape"), "radus_mm"),
        (("datums", "A"), "surfce"),
    ],
)
def test_a_misspelt_key_is_an_error_that_names_it(
    path: tuple[str | int, ...], key: str, tmp_path: Path
) -> None:
    source = part()
    target: Any = source
    for step in path:
        target = target[step]
    target[key] = 1.0
    text = json.dumps(source)
    file = tmp_path / "misspelt.json"
    file.write_text(text, encoding="utf-8")
    reads: list[Callable[[], object]] = [
        lambda: taffeta.ComponentDocument.from_dict(source),
        lambda: taffeta.ComponentDocument.from_text(text),
        lambda: taffeta.ComponentDocument.from_file(file),
        lambda: taffeta.parse_document(text),
    ]
    for read in reads:
        with pytest.raises(taffeta.FormatError, match=f"`{key}`"):
            read()


def test_a_wrong_tag_and_a_missing_file_say_so(tmp_path: Path) -> None:
    with pytest.raises(taffeta.FormatError, match="taffeta.component/1"):
        taffeta.ComponentDocument.from_file(DOUBLET)
    with pytest.raises(taffeta.FormatError, match="taffeta.assembly/1"):
        taffeta.AssemblyDocument.from_file(ACHROMAT)
    with pytest.raises(taffeta.FormatError, match="taffeta.component/1"):
        taffeta.parse_document('{"format": "something/1"}')
    with pytest.raises(taffeta.FormatError, match="line 1"):
        taffeta.parse_document("{ not json")
    missing = tmp_path / "missing.json"
    with pytest.raises(taffeta.FormatError, match="missing.json"):
        taffeta.read_document(missing)
    with pytest.raises(taffeta.FormatError, match="missing.json"):
        taffeta.ComponentDocument.from_file(missing)


def test_a_component_nothing_supplies_is_refused_by_the_engine(tmp_path: Path) -> None:
    text = DOUBLET.read_text(encoding="utf-8")
    document = taffeta.AssemblyDocument.from_text(text)
    with pytest.raises(taffeta.TaffetaError, match="the loader did not supply"):
        document.build()
    with pytest.raises(taffeta.TaffetaError, match="example-l1.component.json"):
        document.build(folder=tmp_path)
    # The mapping is enough, and so is the folder.
    names = document.component_names
    parts = {name: taffeta.ComponentDocument.from_file(DATA / name) for name in names}
    by_name = document.build(components=parts)
    by_folder = document.build(folder=DATA)
    from_file = taffeta.AssemblyDocument.from_file(DOUBLET).build()
    assert paraxial(by_name.system) == paraxial(by_folder.system) == paraxial(from_file.system)
    assert [d for d in document.validate(components=parts) if d.is_error] == []


def test_a_system_the_exporter_refuses(presets: taffeta.MaterialLibrary) -> None:
    system = taffeta.SystemBuilder().row(taffeta.Row.dummy(5.0)).build(presets)
    with pytest.raises(taffeta.TaffetaError, match="only reference planes"):
        taffeta.export_system(system, "nothing")


# -- building ---------------------------------------------------------------


@pytest.mark.parametrize(
    ("case", "path"), [("component", ACHROMAT), ("doublet", DOUBLET), ("airspace", AIRSPACE)]
)
def test_python_builds_the_system_rust_builds(case: str, path: Path) -> None:
    reference = rust_reference(case, "python_reference_format1")
    system = build(path).with_image_plane(90.0)
    agreed = same(paraxial(system), reference["paraxial"], "paraxial")
    agreed += same(rays(system), reference["rays"], "rays")
    assert agreed >= 30


def test_a_build_says_where_the_faces_and_parts_are() -> None:
    component = taffeta.ComponentDocument.from_file(ACHROMAT).build()
    assert isinstance(component, taffeta.ComponentBuild)
    assert len(component.system) == 4
    assembly = taffeta.AssemblyDocument.from_file(DOUBLET).build()
    assert isinstance(assembly, taffeta.AssemblyBuild)
    assert len(assembly.faces) == len(assembly.system)
    assert {face[0] for face in assembly.faces if face is not None} == {"L1", "L2"}
    assert set(assembly.placements) == {"L1", "L2"}
    assert len(assembly.placements["L2"]["decenter_mm"]) == 3
    for finding in assembly.findings + component.findings:
        assert finding.kind and finding.detail


def test_a_dict_edit_changes_the_built_system() -> None:
    source = part()
    before = paraxial(taffeta.ComponentDocument.from_dict(source).build().system)
    source["surfaces"][0]["geometry"]["radius_mm"] = 65.0
    after = paraxial(taffeta.ComponentDocument.from_dict(source).build().system)
    assert after["efl_mm"] != before["efl_mm"]


def test_coatings_are_supplied_by_name() -> None:
    source = part()
    source["surfaces"][0]["coating"] = {"ref": "my-ar"}
    document = taffeta.ComponentDocument.from_dict(source)
    with pytest.raises(taffeta.TaffetaError, match="unknown coating `my-ar`"):
        document.build()
    glass = taffeta.presets().get("N-BK7")
    assert glass is not None
    mgf2 = taffeta.Material.constant("MgF2", 1.38)
    sio2 = taffeta.Material.constant("SiO2", 1.46)
    stack = taffeta.LayerStack.partial_mirror(D_LINE, 0.5, 1.0, glass.n(D_LINE), 0.0, mgf2, sio2)
    # The materials of a stack are looked up by name in the catalogue.
    catalogue = taffeta.presets()
    catalogue.insert(mgf2)
    catalogue.insert(sio2)
    document.build(catalogue, coatings={"my-ar": stack})


def test_the_release_of_the_lock_while_reading() -> None:
    source = part()
    source["meta"] = {"values": [1.0 / 3.0] * 2_000_000}
    text = taffeta.ComponentDocument.from_dict(source).to_text(indent=None)
    other_thread_ticks(lambda: taffeta.ComponentDocument.from_text(text))


# -- files ------------------------------------------------------------------


def test_writing_a_document(tmp_path: Path) -> None:
    document = taffeta.ComponentDocument.from_file(ACHROMAT)
    target = tmp_path / "part.json"
    document.write(target)
    data = target.read_bytes()
    assert data.endswith(b"}\n") and b"\r" not in data
    assert data.decode("utf-8") == document.to_text() + "\n"
    with pytest.raises(FileExistsError, match="overwrite=True"):
        document.write(target)
    assert target.read_bytes() == data
    document.write(target, indent=None, overwrite=True)
    assert target.read_bytes().count(b"\n") == 1
    assert taffeta.ComponentDocument.from_file(target) == document


def two_parts(presets: taffeta.MaterialLibrary) -> taffeta.System:
    builder = taffeta.SystemBuilder()
    for row in (
        taffeta.Row.sphere(61.0, 4.0).glass("N-BK7").semi_diameter(12.0),
        taffeta.Row.sphere(-61.0, 2.3).semi_diameter(12.0),
        taffeta.Row.sphere(80.0, 3.1).glass("N-SF5").semi_diameter(12.0),
        taffeta.Row.sphere(-200.0, 90.0).semi_diameter(12.0),
    ):
        builder = builder.row(row)
    return builder.build(presets)


def test_an_export_checks_every_target_before_it_writes(
    presets: taffeta.MaterialLibrary, tmp_path: Path
) -> None:
    export = taffeta.export_system(two_parts(presets), "pair")
    assert export.assembly is not None and export.component is None
    names = list(export.components)
    assert len(names) == 2
    blocked = tmp_path / names[-1]
    blocked.write_bytes(b"keep")
    with pytest.raises(FileExistsError):
        export.write(tmp_path, "pair.assembly.json")
    assert sorted(path.name for path in tmp_path.iterdir()) == [names[-1]]
    assert blocked.read_bytes() == b"keep"

    written = export.write(tmp_path, "pair.assembly.json", overwrite=True)
    assert written[0] == tmp_path / "pair.assembly.json"
    assert sorted(written) == sorted(tmp_path.iterdir())
    for path in written:
        data = path.read_bytes()
        assert data.endswith(b"\n") and b"\r" not in data


@pytest.mark.parametrize("name", ["../out.json", "a/../../out.json"])
def test_an_export_stays_in_its_folder(
    presets: taffeta.MaterialLibrary, tmp_path: Path, name: str
) -> None:
    export = taffeta.export_system(two_parts(presets), "pair")
    folder = tmp_path / "inner"
    with pytest.raises(ValueError, match="inside the target folder"):
        export.write(folder, name)
    with pytest.raises(ValueError, match="inside the target folder"):
        export.write(folder, str(tmp_path / "absolute.json"))
    assert list(tmp_path.iterdir()) == []


def test_an_export_refuses_meta_json_cannot_hold(presets: taffeta.MaterialLibrary) -> None:
    with pytest.raises(taffeta.FormatError, match="meta.x"):
        taffeta.export_system(two_parts(presets), "pair", meta={"x": math.nan})
    with pytest.raises(taffeta.FormatError, match="reference_wavelength_nm"):
        taffeta.export_system(two_parts(presets), "pair", reference_wavelength_nm=math.inf)


def test_an_export_carries_its_options(presets: taffeta.MaterialLibrary) -> None:
    export = taffeta.export_system(
        two_parts(presets),
        "pair",
        description="two parts",
        meta={"sku": "X"},
        reference_wavelength_nm=D_LINE,
        meta_on_components=True,
    )
    export.validate()
    assert export.assembly is not None
    assert export.assembly.name == "pair"
    assert export.assembly.to_dict()["meta"] == {"sku": "X"}
    for component in export.components.values():
        assert component.to_dict()["meta"] == {"sku": "X"}


# -- export round trip ------------------------------------------------------


def round_trip(
    system: taffeta.System,
    folder: Path,
    catalogue: taffeta.MaterialLibrary | None = None,
) -> taffeta.System:
    """Exports, writes, reads and builds again."""
    export = taffeta.export_system(system, "copy", catalogue)
    written = export.write(folder, "copy.json")
    return taffeta.read_document(written[0]).build(catalogue=catalogue).system


def compare(original: taffeta.System, again: taffeta.System, where: str) -> None:
    """The same paraxial data and rays.

    A system that states no image gets the same image plane on both sides, for
    the rays. The paraxial data is taken before that, because the plane ends in
    vacuum and an immersed design does not.
    """
    close(paraxial(again), paraxial(original), f"{where} paraxial")
    if original.image_index is None:
        original = original.with_image_plane(90.0)
    if again.image_index is None:
        again = again.with_image_plane(90.0)
    close(rays(again), rays(original), f"{where} rays")


def test_a_single_part_of_catalogue_glass_comes_back_exactly(
    presets: taffeta.MaterialLibrary, tmp_path: Path
) -> None:
    builder = taffeta.SystemBuilder()
    for row in (
        taffeta.Row.sphere(61.0, 6.5).glass("N-BK7").semi_diameter(12.7),
        taffeta.Row.sphere(-44.0, 3.5).glass("N-SF5").semi_diameter(12.7),
        taffeta.Row.sphere(-120.0, 90.0).semi_diameter(12.7),
    ):
        builder = builder.row(row)
    system = builder.build(presets)
    original = system.with_image_plane(90.0)
    # A component does not say where the image is, so it is added again.
    again = round_trip(original, tmp_path).with_image_plane(90.0)
    assert paraxial(again) == paraxial(original)
    np.testing.assert_array_equal(np.array(rays(again)), np.array(rays(original)))


@pytest.mark.parametrize("path", [ACHROMAT, DOUBLET, AIRSPACE], ids=lambda path: path.name)
def test_an_exported_example_comes_back(path: Path, tmp_path: Path) -> None:
    original = build(path)
    compare(original, round_trip(original, tmp_path), path.name)


def test_a_system_built_in_python_comes_back(
    presets: taffeta.MaterialLibrary, tmp_path: Path
) -> None:
    for number, original in enumerate(
        (
            two_parts(presets),
            taffeta.cooke_triplet_50mm(presets),
            taffeta.double_gauss_100mm(presets),
        )
    ):
        compare(original, round_trip(original, tmp_path / str(number), presets), str(number))


def test_every_lens_comes_back_from_its_export(tmp_path: Path) -> None:
    def check(entry: tuple[int, Path]) -> int:
        number, path = entry
        original = build(path)
        compare(original, round_trip(original, tmp_path / str(number)), path.name)
        return 1

    # One after another this takes over a minute.
    with ThreadPoolExecutor(max_workers=8) as pool:
        assert sum(pool.map(check, enumerate(LENSES))) == len(LENSES)


# -- tolerancing ------------------------------------------------------------

COOKE = REPO / "crates" / "taffeta-py" / "examples" / "data" / "cooke_toleranced.assembly.json"


@pytest.mark.parametrize("path", [COOKE, ACHROMAT, DOUBLET], ids=lambda path: path.name)
def test_a_tolerance_model_from_a_document_equals_the_one_from_its_file(path: Path) -> None:
    from_file = taffeta.ToleranceModel.from_file(path)
    from_document = taffeta.ToleranceModel.from_document(taffeta.read_document(path))
    assert str(from_document) == str(from_file)
    assert repr(from_document.tolerances()) == repr(from_file.tolerances())
    assert str(from_document.findings()) == str(from_file.findings())
    assert str(from_document.build_findings()) == str(from_file.build_findings())
    assert from_document.components == from_file.components
    assert from_document.dimensions == from_file.dimensions
    assert from_document.reference_wavelength_nm == from_file.reference_wavelength_nm
    assert paraxial(from_document.nominal) == paraxial(from_file.nominal)
    errors_ = np.linspace(-1e-3, 1e-3, from_file.components)
    assert paraxial(from_document.system(errors_)) == paraxial(from_file.system(errors_))


def test_a_tolerance_model_takes_components_as_documents() -> None:
    text = DOUBLET.read_text(encoding="utf-8")
    document = taffeta.AssemblyDocument.from_text(text)
    with pytest.raises(taffeta.TaffetaError, match="the loader did not supply"):
        taffeta.ToleranceModel.from_document(document)
    parts = {
        name: taffeta.ComponentDocument.from_file(DATA / name)
        for name in document.component_names
    }
    model = taffeta.ToleranceModel.from_document(document, components=parts)
    assert str(model) == str(taffeta.ToleranceModel.from_file(DOUBLET))


def test_an_edited_assembly_still_finds_its_parts() -> None:
    document = taffeta.AssemblyDocument.from_file(DATA / "example-doublet.assembly.json")
    assert document.folder == DATA
    data = document.to_dict()
    data["description"] = "edited"
    assert taffeta.AssemblyDocument.from_dict(data).folder is None
    edited = taffeta.AssemblyDocument.from_dict(data, folder=document.folder)
    from_text = taffeta.AssemblyDocument.from_text(edited.to_text(), folder=DATA)
    assert edited != document
    assert from_text == edited
    expected = paraxial(document.build().system)
    assert paraxial(edited.build().system) == paraxial(from_text.build().system) == expected
    # The tolerancing takes no folder of its own, so it relies on this one.
    assert len(taffeta.ToleranceModel.from_document(edited).tolerances()) == len(
        taffeta.ToleranceModel.from_document(document).tolerances()
    )
