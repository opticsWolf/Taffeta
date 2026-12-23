"""The import: a `.zmx` file becomes a system, and the report says what it cost.

The numbers come from `crates/taffeta/tests/import.rs`, which pins the same
fixtures against a reference trace the test writes itself. Here they are pinned
against the engine, so a regression on either side of the boundary is caught.
"""

from pathlib import Path

import pytest

import taffeta
from conftest import D_LINE, FIXTURES, fixture

#: The eighteen fixtures and the order the Rust test pins them in.
FIXTURES_18 = [
    "asphere_iso_8859_1.zmx",
    "circular_aperture_example_with_aperture.zmx",
    "cooke_triplet_benchmark.zmx",
    "cooke_triplet_f4_5.zmx",
    "double_gauss_f2_0.zmx",
    "flat_transmission_grating.zmx",
    "inactive_wavelengths.zmx",
    "lens1.zmx",
    "lens2.zmx",
    "lens_floa.zmx",
    "lens_offset_aperture.zmx",
    "one_mirror_up_45deg.zmx",
    "plano_convex_100mm.zmx",
    "simple_fold_mirror_up.zmx",
    "unit_cm.zmx",
    "unit_in.zmx",
    "unit_m.zmx",
    "unit_mm.zmx",
]

#: An `.agf` file with the two glasses the Cooke triplet names: Sellmeier
#: (`formula 2`) with the six published coefficients.
AGF = """\
CC the two glasses the Cooke triplet names
NM N-SK16 2 0 1.62041 60.32 0 3 3 0
CD 1.343177740 0.007046873 0.241144399 0.0229005 0.994317969 92.7508526
NM F2 2 0 1.62004 36.37 0 3 3 0
CD 1.34533359 0.00997743871 0.209073176 0.0470450767 0.937357162 111.886764
"""


def efl(system: taffeta.System, wavelength_nm: float) -> float:
    """The EFL of a system in mm, asserting that it has one."""
    paraxial = system.resolve().paraxial(wavelength_nm)
    assert paraxial.efl_mm is not None, "the design focuses"
    return paraxial.efl_mm


def test_every_fixture_imports(extended_catalogue: taffeta.MaterialLibrary) -> None:
    """All eighteen import, and the set is pinned by name."""
    paths = sorted(path.name for path in Path(FIXTURES).glob("*.zmx"))
    assert paths == FIXTURES_18, "the fixture directory is the pinned set"

    imported = []
    for name in paths:
        system = taffeta.load_zmx(str(fixture(name)), extended_catalogue)
        # An imported design is traceable: it has surfaces, a wavelength and a
        # field, and it resolves.
        assert len(system.system) > 0, f"{name} has surfaces"
        assert len(system.wavelengths_nm) > 0, f"{name} has a wavelength"
        assert len(system.fields) > 0, f"{name} has a field"
        system.system.resolve()
        imported.append(name)

    assert imported == FIXTURES_18, "every fixture in the directory imports"


def test_the_cooke_fixture_traces_its_own_prescription(
    extended_catalogue: taffeta.MaterialLibrary,
) -> None:
    """OpticsLab's f/4.5 Cooke triplet imports to an EFL the Rust test pins."""
    imported = taffeta.load_zmx(str(fixture("cooke_triplet_f4_5.zmx")), extended_catalogue)
    assert imported.primary_wavelength_nm is not None
    focal = efl(imported.system, D_LINE)
    assert focal == pytest.approx(50.02135050591799, abs=1e-9)

    # The preset of the same topology is a different prescription, 0.04 % away:
    # the fixture is OpticsLab's and the preset Optiland's tutorial.
    preset = efl(taffeta.cooke_triplet_50mm(taffeta.presets()), D_LINE)
    assert abs(focal - preset) / abs(preset) < 1e-3
    assert abs(focal - preset) / abs(preset) > 1e-9, "otherwise the comparison is vacuous"


def test_the_report_names_the_surface_it_approximated(
    extended_catalogue: taffeta.MaterialLibrary,
) -> None:
    """A finding names a surface or a line, never a silent drop."""
    imported = taffeta.load_zmx(
        str(fixture("circular_aperture_example_with_aperture.zmx")), extended_catalogue
    )
    warnings = imported.report.warnings()
    assert warnings, "the aperture setup has something to report"
    for warning in warnings:
        assert warning.surface is not None or warning.line is not None, str(warning)
        assert warning.kind and warning.detail
    # The pupil override is reported against the file's own surface number.
    reported = [
        warning
        for warning in warnings
        if warning.kind == "aperture adjusted" and warning.surface is not None
    ]
    assert reported, str(imported.report)
    assert imported.report.about(reported[0].surface or 0), "a named surface is reachable"


def test_a_glass_the_catalogue_lacks_is_refused(presets: taffeta.MaterialLibrary) -> None:
    """A missing glass is an error, not a silent air gap."""
    with pytest.raises(taffeta.TaffetaError) as raised:
        taffeta.load_zmx(str(fixture("double_gauss_f2_0.zmx")), presets)
    assert len(str(raised.value)) > 40, "the message says what is wrong"

    # And the same file imports once the catalogue holds the glass.
    for name, nd, vd in [
        ("N-SSK2", 1.62229, 53.27),
        ("N-SK2", 1.60738, 56.65),
        ("F5", 1.60342, 38.03),
    ]:
        presets.insert_model_glass(name, nd, vd)
    imported = taffeta.load_zmx(str(fixture("double_gauss_f2_0.zmx")), presets)
    assert efl(imported.system, D_LINE) == pytest.approx(50.002162605980374, abs=1e-9)


def test_the_text_reader_matches_the_file_reader(
    extended_catalogue: taffeta.MaterialLibrary,
) -> None:
    """`load_zmx_text` is the same conversion from a string."""
    path = fixture("lens1.zmx")
    from_file = taffeta.load_zmx(str(path), extended_catalogue)
    from_text = taffeta.load_zmx_text(path.read_text(encoding="latin-1"), extended_catalogue)
    assert len(from_file.system) == len(from_text.system)
    assert from_file.wavelengths_nm.tolist() == from_text.wavelengths_nm.tolist()


def test_the_agf_reader_makes_a_catalogue(tmp_path: Path) -> None:
    """An `.agf` file parses into a catalogue a build can resolve names through."""
    catalogue = taffeta.parse_agf_text(AGF)
    assert len(catalogue) == 2
    assert catalogue.names() == ["N-SK16", "F2"]

    library = catalogue.library()
    assert library.contains("F2")
    assert library.get("N-SK16") is not None
    f2 = library.get("F2")
    assert f2 is not None
    # The Sellmeier fit puts F2 near its d-line index at 587.5618 nm.
    assert f2.n(587.5618) == pytest.approx(1.62004, abs=1e-4)

    path = tmp_path / "glasses.agf"
    path.write_text(AGF, encoding="utf-8")
    assert taffeta.AgfCatalog.from_file(str(path)).names() == catalogue.names()
    assert catalogue.findings() == []

    # An unreadable glass is reported, and does not take the others with it.
    partly = taffeta.parse_agf_text(AGF + "NM BAD 2 0 1.5 60 0 3 3 0\nCD _ 1 2\n")
    assert not partly.library().contains("BAD") and partly.library().contains("F2")
    assert any("BAD" in finding for finding in partly.findings())
    with pytest.raises(taffeta.MaterialsError):
        taffeta.parse_agf_text("NM BAD 2 0 1.5 60 0 3 3 0\nCD _ 1 2\n")

    # A model glass and a constant index are the other two ways into a catalogue.
    built = taffeta.presets()
    built.insert_model_glass("MODEL", 1.6, 40.0)
    built.insert_index("FLAT", 1.5)
    model = built.get("MODEL")
    flat = built.get("FLAT")
    assert model is not None and model.name == "MODEL"
    assert model.n(587.5618) > 1.5
    assert flat is not None and flat.n(400.0) == pytest.approx(1.5)
    assert built.closest_name("MODELX") == "MODEL"
    assert len(built) > 0 and "N-SK16" in built.names()


def test_the_glass_files_make_a_catalogue() -> None:
    """The vendor catalogues in the repository load, all of them."""
    root = Path(__file__).parents[2] / "taffeta-materials" / "data" / "glass"
    library = taffeta.MaterialLibrary.from_glass_dir(str(root))
    glass = library.get("N-BK7")
    assert glass is not None and glass.n(D_LINE) == pytest.approx(1.5168, abs=1e-5)
    assert library.contains("H-K9L")


def test_the_optical_materials_extend_the_presets() -> None:
    """Plastics and cements are one call away from a design's catalogue."""
    library = taffeta.presets()
    assert not library.contains("PMMA")
    library.extend(taffeta.MaterialLibrary.optical_materials())
    plastic = library.get("PMMA")
    assert plastic is not None and plastic.n(D_LINE) == pytest.approx(1.4925, abs=1e-4)
    assert library.contains("NOA61") and library.contains("N-BK7")
    # Only a single index is published for this one.
    assert not library.contains("NOA68")


def test_a_catalogue_from_agf_drives_a_build(tmp_path: Path) -> None:
    """The glasses an `.agf` file parses to are enough to design a lens."""
    path = tmp_path / "glasses.agf"
    path.write_text(AGF, encoding="utf-8")
    catalogue = taffeta.AgfCatalog.from_file(str(path)).library()

    singlet = taffeta.Singlet.design(taffeta.SingletSpec(50.0, "F2"), catalogue)
    paraxial = singlet.build(catalogue).resolve().paraxial(D_LINE)
    assert paraxial.efl_mm == pytest.approx(50.0, abs=1e-3)
