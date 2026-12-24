"""Prism coatings: metals, phase design, coated roofs, and the image they give.

The numbers are compared with `crates/taffeta/examples/python_reference_detectors.rs`,
which builds the same prisms. Every float has to be equal.
"""

import json
import math
import shutil
import subprocess
from collections.abc import Sequence
from typing import Any

import numpy as np
import numpy.typing as npt
import pytest

import taffeta
from conftest import REPO
from test_tolerance import same, ticks_inside

LAMBDA_NM = 532.0
AIR = taffeta.Material.constant("air", 1.0)
#: The launch polarization of the image comparisons.
INPUT = (0.6 + 0.0j, -0.8j)

Prism = taffeta.Prism | taffeta.RoofPrism


# ------------------------------------------------------------------- scenes


@pytest.fixture(scope="module")
def reference() -> dict[str, Any]:
    """What the Rust program prints for the same prisms."""
    cargo = shutil.which("cargo")
    if cargo is None:
        pytest.skip("cargo is not on PATH, so the Rust reference cannot be computed here")
    command = [cargo, "run", "--release", "--quiet", "-p", "taffeta"]
    completed = subprocess.run(  # noqa: S603 - a fixed command in this repository
        [*command, "--example", "python_reference_detectors", "--", "coatings"],
        cwd=REPO,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=1800,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    loaded: dict[str, Any] = json.loads(completed.stdout)
    return loaded


def material(name: str) -> taffeta.Material:
    """A material of the built-in catalogue."""
    found = taffeta.presets().get(name)
    assert found is not None, name
    return found


@pytest.fixture(scope="module")
def registry() -> taffeta.MaterialRegistry:
    """The two film materials."""
    films = taffeta.MaterialRegistry()
    films.insert(material("fused silica"))
    films.insert(material("diamond"))
    return films


@pytest.fixture(scope="module")
def design(registry: taffeta.MaterialRegistry) -> taffeta.PhaseCoatingDesign:
    """A phase design with one fixed film, on a small grid."""
    return taffeta.optimize_phase_coating(
        [
            taffeta.PhaseLayer("fused silica", 8.0, 150.0),
            taffeta.PhaseLayer("diamond", 60.0, 60.0),
            taffeta.PhaseLayer("fused silica", 8.0, 150.0),
        ],
        registry,
        wavelengths_nm=[524.0, 532.0, 540.0],
        incidence_cosines=np.array([0.649, 0.653, 0.657]),
        incident=material("N-BK7"),
        exit=taffeta.Material.vacuum(),
        reflectance_floor=0.999,
    )


def surface(prism: taffeta.RoofPrism, role: str) -> int:
    """The surface id of a role the prism has."""
    index = prism.surface(role)
    assert index is not None, role
    return index


def roof_routes(prism: taffeta.RoofPrism) -> list[list[int]]:
    """The two primary paths of a roof prism."""
    reflecting = prism.surface("reflecting")
    head = [surface(prism, "entrance"), *([] if reflecting is None else [reflecting])]
    a, b, end = (surface(prism, role) for role in ("roof_a", "roof_b", "exit"))
    return [[*head, a, b, end], [*head, b, a, end]]


def spec(
    prism: Prism,
    routes: Sequence[Sequence[int]],
    launch_x_mm: float,
    ridge: taffeta.RidgeMask | None = None,
    detector: int | None = None,
) -> taffeta.PrismPupilSpec:
    """The sampling of the Rust program, with its exit detector added."""
    if detector is None:
        exit_plane = taffeta.Detector.at("exit", (-20.0, 13.0, 0.0), 40.0, 40.0, (0.0, -90.0, 0.0))
        detector = prism.add_detector(exit_plane)
    return taffeta.PrismPupilSpec(
        launch_origin_mm=(launch_x_mm, -8.0, 0.0),
        launch_tilts_deg=(-90.0, 0.0, 0.0),
        size=12,
        diameter_mm=6.0,
        aperture=taffeta.Aperture.circular(2.9),
        wavelength_nm=LAMBDA_NM,
        detector=detector,
        routes=routes,
        output_axes=((0.0, 1.0, 0.0), (0.0, 0.0, 1.0)),
        bandwidth=(0.2, 0.15),
        ridge=ridge,
    )


# ------------------------------------------------------------- against Rust


def pairs(values: npt.NDArray[np.complex128]) -> list[float]:
    """Complex numbers as real and imaginary parts."""
    listed: list[float] = np.stack([values.real, values.imag], axis=-1).ravel().tolist()
    return listed


def curve(measured: taffeta.MtfCurve) -> dict[str, Any]:
    """One MTF curve as the Rust program prints it."""
    return {
        "frequencies": measured.frequencies_cpmm.tolist(),
        "values": measured.values.tolist(),
        "cutoff": measured.cutoff_cpmm,
    }


def image(pupil: taffeta.JonesPupil) -> dict[str, Any]:
    """The image of a pupil as the Rust program prints it."""
    psf = taffeta.DiffractionPsf.from_jones_pupil(pupil, 32)
    mtf = taffeta.Mtf.diffraction_jones(pupil)
    assert psf.samples.shape == (32, 32)
    return {
        "mtf": [curve(mtf.tangential), curve(mtf.sagittal)],
        "strehl": psf.strehl,
        "spacing": psf.spacing_mm,
        "psf": psf.samples.ravel().tolist(),
    }


def images(
    prism: Prism, sampling: taffeta.PrismPupilSpec, wavelengths_nm: Sequence[float]
) -> list[dict[str, Any]]:
    """The pupils of a prism as the Rust program prints them."""
    printed = []
    for wavelength_nm in wavelengths_nm:
        pupil = taffeta.trace_prism_pupil(prism, sampling.with_wavelength_nm(wavelength_nm))
        assert (pupil.size, pupil.wavelength_nm) == (12, wavelength_nm)
        assert pupil.jones().shape == (12, 12, 2, 2)
        assert pupil.opd_mm().shape == pupil.ridge_amplitude().shape == (12, 12)
        lit = pupil.transmits()
        assert np.array_equal(np.isnan(pupil.opd_mm()), ~lit)
        assert not pupil.jones()[~lit].any() and not pupil.ridge_amplitude()[~lit].any()
        printed.append(
            {
                "transmits": lit.ravel().tolist(),
                "jones": pairs(pupil.jones()[lit]),
                "opd": pupil.opd_mm()[lit].tolist(),
                "ridge": pupil.ridge_amplitude()[lit].tolist(),
                "image": image(pupil.for_polarization(INPUT)),
            }
        )
    return printed


def roof_images(
    prism: taffeta.RoofPrism, launch_x_mm: float, ridge_mm: float, wavelengths_nm: Sequence[float]
) -> list[dict[str, Any]]:
    """The pupils of a roof prism with a blocked ridge."""
    ridge = taffeta.RidgeMask(prism.ridge, ridge_mm)
    return images(prism, spec(prism, roof_routes(prism), launch_x_mm, ridge), wavelengths_nm)


def test_the_metals_equal_rust(reference: dict[str, Any]) -> None:
    """The index and the reflectance of both presets."""
    measured = []
    for metal in (taffeta.MetalMirror.silver(), taffeta.MetalMirror.aluminum()):
        for wavelength_nm in (400.0, 532.0, 587.6, 700.0):
            index = metal.index(wavelength_nm)
            assert index is not None
            power = metal.sample(0.7, wavelength_nm, 1.52)
            measured.append([index.real, index.imag, power.rs, power.rp, power.ts, power.tp])
    assert same(measured, reference["metals"]) == 48


def test_the_phase_design_equals_rust(
    design: taffeta.PhaseCoatingDesign, reference: dict[str, Any]
) -> None:
    """The thicknesses and the two metrics of a search."""
    printed = {
        "thicknesses": design.stack.thicknesses_nm().tolist(),
        "metrics": [design.max_retardance_rad, design.min_reflectance],
    }
    assert same(printed, reference["design"]) == 5
    assert design.stack.materials() == ["fused silica", "diamond", "fused silica"]


def test_the_coated_amici_roofs_equal_rust(
    design: taffeta.PhaseCoatingDesign, registry: taffeta.MaterialRegistry, reference: dict[str, Any]
) -> None:
    """Every roof treatment: Jones matrices, paths, ridge, PSF and MTF."""
    coating = taffeta.Coating(design.stack, registry)
    treatments = [
        taffeta.RoofCoating.bare(),
        taffeta.RoofCoating.ideal_phase_corrected(),
        taffeta.RoofCoating.stack(coating),
        taffeta.RoofCoating.stack(coating, taffeta.CoatingSide.back()),
        taffeta.RoofCoating.mirror(taffeta.MetalMirror.silver()),
    ]
    printed = [
        roof_images(taffeta.amici_roof_with_coating(30.0, 20.0, each), 13.0, 0.4, [LAMBDA_NM])
        for each in treatments
    ]
    assert same(printed, reference["amici"]) > 5 * 1024
    assert printed[2] != printed[3], "the side of a stack must matter"


def test_the_coated_pentaprisms_equal_rust(
    design: taffeta.PhaseCoatingDesign, registry: taffeta.MaterialRegistry, reference: dict[str, Any]
) -> None:
    """A roof pentaprism with a table and a metal, and a flat one with two metals."""
    glass, vacuum = material("N-BK7"), taffeta.Material.vacuum()
    lut = (
        taffeta.CoatingLut.builder(design.stack, registry, glass, vacuum)
        .angle_intervals(127)
        .wavelength_range_nm(523.0, 541.0, 3.0)
        .build()
    )
    roofed = (
        taffeta.RoofPrismBuilder.pentaprism(glass, vacuum, 25.0)
        .length_mm(18.0)
        .roof_coating(taffeta.RoofCoating.stack(lut))
        .reflector_coating(taffeta.MetalMirror.silver())
        .build()
    )
    printed = roof_images(roofed, 11.0, 0.0, [524.0, 540.0])
    assert same(printed, reference["roof_pentaprism"]) > 2 * 1024
    assert lut.fallbacks == 0, "the table answers every ray"

    mirror = taffeta.WallBehaviour.coated_mirror
    flat = (
        taffeta.PrismBuilder(glass, vacuum, taffeta.PrismSection.pentaprism(25.0))
        .face(1, mirror(taffeta.MetalMirror.aluminum()))
        .face(3, mirror(taffeta.MetalMirror.silver()))
        .build()
    )
    route = [flat.face(index) for index in (0, 3, 1, 4)]
    printed = images(flat, spec(flat, [route], 11.0), [LAMBDA_NM])
    assert same(printed, reference["flat_pentaprism"]) > 1024


def test_a_pupil_from_an_array_equals_rust(reference: dict[str, Any]) -> None:
    """A Jones pupil given sample by sample, with rows along pupil y."""
    t = np.arange(36.0).reshape(6, 6)
    fields = np.stack([1.0 + 0.02j * t, 0.3 - 0.01j * t], axis=-1)
    field = taffeta.Field.angle(1.0, 2.0)
    pupil = taffeta.JonesPupil(fields, 610.0, (0.1, 0.12), field=field, n_image=1.33)
    assert (pupil.size, pupil.wavelength_nm) == (6, 610.0)
    assert same(image(pupil), reference["free"]) > 1024
    # Any memory layout of the same array gives the same pupil.
    turned = taffeta.JonesPupil(
        np.asfortranarray(fields), 610.0, (0.1, 0.12), field=field, n_image=1.33
    )
    assert image(turned) == image(pupil)


# --------------------------------------------------------------- properties


def test_the_pupil_arrays_rebuild_the_pupil() -> None:
    """The formula in the docstring of `for_polarization` gives the same image."""
    prism = taffeta.amici_roof(30.0, 20.0)
    ridge = taffeta.RidgeMask(prism.ridge, 0.4)
    pupil = taffeta.trace_prism_pupil(prism, spec(prism, roof_routes(prism), 13.0, ridge))
    fields = pupil.jones() @ np.array(INPUT)
    phase = np.exp(-2j * math.pi * np.nan_to_num(pupil.opd_mm()) / (LAMBDA_NM * 1e-6))
    fields = fields * (pupil.ridge_amplitude() * phase)[..., np.newaxis]
    rebuilt = taffeta.JonesPupil(fields, LAMBDA_NM, (0.2, 0.15))
    direct = pupil.for_polarization(INPUT)
    ours, theirs = (
        taffeta.DiffractionPsf.from_jones_pupil(each, 64).samples for each in (rebuilt, direct)
    )
    assert np.allclose(ours, theirs, rtol=0.0, atol=1e-12)
    ours, theirs = (
        taffeta.Mtf.diffraction_jones(each).tangential.values for each in (rebuilt, direct)
    )
    assert np.allclose(ours, theirs, rtol=0.0, atol=1e-12)


def test_the_builder_makes_the_named_prisms() -> None:
    """The generic steps give the Amici prism, with its roles."""
    glass = taffeta.Material.constant("N-BK7", 1.5168)
    section = taffeta.PrismSection.right_angle(30.0)
    built = (
        taffeta.RoofPrismBuilder(glass, AIR, section)
        .roof(1)
        .role(0, "entrance")
        .role(2, "exit")
        .named("amici")
        .ends(taffeta.WallBehaviour.absorbing())
        .build()
    )
    named = taffeta.amici_roof(30.0, 20.0)
    assert built.roles == named.roles
    assert built.ridge == named.ridge
    assert built.vertices == named.vertices


def test_a_wider_ridge_blocks_more() -> None:
    """The blocked area is the strip's, and a zero width changes nothing."""
    prism = taffeta.amici_roof(30.0, 20.0)
    plain = spec(prism, roof_routes(prism), 13.0)
    open_pupil = taffeta.trace_prism_pupil(prism, plain)
    zero = plain.with_ridge(taffeta.RidgeMask(prism.ridge, 0.0))
    untouched = taffeta.trace_prism_pupil(prism, zero)
    assert np.array_equal(untouched.ridge_amplitude(), open_pupil.ridge_amplitude())
    masked = plain.with_ridge(taffeta.RidgeMask(prism.ridge, 1.0))
    assert masked.ridge is not None and masked.ridge.width_mm == 1.0
    assert masked.with_ridge(None).ridge is None
    amplitude = taffeta.trace_prism_pupil(prism, masked).ridge_amplitude()
    # The strip lies along a grid axis. Samples outside the circle do not count.
    pitch = 6.0 / 11.0
    column = 12 // 2
    inside = open_pupil.transmits()[:, column]
    assert (1.0 - amplitude[inside, column]).sum() * pitch == pytest.approx(1.0, abs=1e-12)


def test_a_fixed_stack_is_measured_without_a_search(
    design: taffeta.PhaseCoatingDesign, registry: taffeta.MaterialRegistry
) -> None:
    """Equal bounds evaluate a finished stack, and a missed floor is no error."""
    layers = [
        taffeta.PhaseLayer(name, thickness, thickness)
        for name, thickness in zip(design.stack.materials(), design.stack.thicknesses_nm().tolist())
    ]
    assert (layers[1].material, layers[1].min_nm, layers[1].max_nm) == ("diamond", 60.0, 60.0)
    glass, vacuum = material("N-BK7"), taffeta.Material.vacuum()

    def measure(cosines: list[float]) -> taffeta.PhaseCoatingDesign:
        return taffeta.optimize_phase_coating(
            layers,
            registry,
            wavelengths_nm=[524.0, 532.0, 540.0],
            incidence_cosines=cosines,
            incident=glass,
            exit=vacuum,
            reflectance_floor=0.999,
        )

    again = measure([0.649, 0.653, 0.657])
    assert again.max_retardance_rad == design.max_retardance_rad
    assert again.min_reflectance == design.min_reflectance
    assert measure([1.0]).min_reflectance < 0.999


def test_a_metal_in_a_reweighting_design() -> None:
    """`CoatingDesign.set` and `SensorResponse` accept a metal."""
    silver = taffeta.MetalMirror.silver()
    design = taffeta.CoatingDesign()
    design.set(3, silver)
    assert len(design) == 1
    taffeta.SensorResponse(silver, AIR)
    assert silver == taffeta.MetalMirror.silver() != taffeta.MetalMirror.aluminum()
    assert [silver.kind(), taffeta.MetalMirror.aluminum().kind()] == ["silver", "aluminum"]


def test_a_metal_outside_its_band_uses_the_edge() -> None:
    """A trace does not fail there, as the class docstring says."""
    silver = taffeta.RoofCoating.mirror(taffeta.MetalMirror.silver())
    prism = taffeta.amici_roof_with_coating(30.0, 20.0, silver)
    sampling = spec(prism, roof_routes(prism), 13.0)
    edge, beyond = (
        taffeta.trace_prism_pupil(prism, sampling.with_wavelength_nm(nm)).jones()
        for nm in (700.0, 800.0)
    )
    assert np.array_equal(edge, beyond)


def test_a_detector_can_stand_anywhere() -> None:
    """`Detector.at` is the constructor with a free centre."""
    placed = taffeta.Detector.at("exit", (-20.0, 13.0, 1.0), 4.0, 5.0, (0.0, -90.0, 0.0))
    assert placed.origin_mm == (-20.0, 13.0, 1.0)
    assert placed.tilt_deg == (0.0, -90.0, 0.0)
    assert taffeta.Detector("eye", 5.0, 1.0, 1.0).origin_mm == (0.0, 0.0, 5.0)


# ------------------------------------------------------------------ refusals


def test_refusals_keep_their_message(registry: taffeta.MaterialRegistry) -> None:
    """Rust errors arrive as the package's exceptions."""
    silver = taffeta.MetalMirror.silver()
    assert silver.index(399.0) is None
    with pytest.raises(taffeta.CoatingError, match="400–700 nm"):
        silver.sample(0.9, 399.0)
    with pytest.raises(taffeta.CoreError, match="MetalMirror"):
        taffeta.RoofCoating.stack("silver")  # type: ignore[arg-type]

    vacuum = taffeta.Material.vacuum()

    def optimize(layer: taffeta.PhaseLayer, wavelengths_nm: list[float]) -> None:
        taffeta.optimize_phase_coating(
            [layer],
            registry,
            wavelengths_nm=wavelengths_nm,
            incidence_cosines=[0.7],
            incident=material("N-BK7"),
            exit=vacuum,
            reflectance_floor=0.9,
        )

    with pytest.raises(taffeta.CoatingError, match="unobtainium"):
        optimize(taffeta.PhaseLayer("unobtainium", 10.0, 20.0), [532.0])
    with pytest.raises(taffeta.CoatingError, match="thickness bounds"):
        optimize(taffeta.PhaseLayer("diamond", 20.0, 10.0), [532.0])
    with pytest.raises(taffeta.CoatingError, match="increasing order"):
        optimize(taffeta.PhaseLayer("diamond", 10.0, 20.0), [540.0, 532.0])

    builder = taffeta.RoofPrismBuilder(AIR, AIR, taffeta.PrismSection.right_angle(30.0))
    with pytest.raises(ValueError, match="before roof_coating"):
        builder.roof_coating(taffeta.RoofCoating.bare())
    with pytest.raises(ValueError, match="no separate reflector"):
        builder.roof(1).reflector_coating(silver)
    with pytest.raises(ValueError, match="needs a roofed face"):
        builder.build()
    with pytest.raises(ValueError, match="not a roofed face"):
        builder.role(0, "side")


def test_a_bad_pupil_is_refused() -> None:
    """A wrong route, detector, shape or a dark pupil."""
    prism = taffeta.amici_roof(30.0, 20.0)
    good = spec(prism, roof_routes(prism), 13.0)
    detector = len(prism) - 1
    entrance = surface(prism, "entrance")
    for routes, plane, message in [
        ([], detector, "invalid prism pupil routes"),
        ([[entrance]], detector, "no primary prism paths"),
        (roof_routes(prism), entrance, "absorbing exit detector"),
    ]:
        with pytest.raises(ValueError, match=message):
            taffeta.trace_prism_pupil(prism, spec(prism, routes, 13.0, detector=plane))
    with pytest.raises(ValueError, match="calibration"):
        taffeta.trace_prism_pupil(prism, good.with_wavelength_nm(-1.0))
    with pytest.raises(taffeta.SeqError, match="no transmitting samples"):
        taffeta.trace_prism_pupil(prism, good).for_polarization((0.0, 0.0))
    with pytest.raises(ValueError, match=r"\(size, size, 2\)"):
        taffeta.JonesPupil(np.ones((4, 5, 2)), LAMBDA_NM, (0.1, 0.1))
    with pytest.raises(taffeta.SeqError, match="finite and positive"):
        taffeta.JonesPupil(np.ones((4, 4, 2)), LAMBDA_NM, (0.0, 0.1))
    small = taffeta.JonesPupil(np.ones((4, 4, 2)), LAMBDA_NM, (0.1, 0.1))
    with pytest.raises(taffeta.SeqError):
        taffeta.DiffractionPsf.from_jones_pupil(small, 7)


# ------------------------------------------------------------------- the GIL


def test_a_long_design_lets_other_threads_work(registry: taffeta.MaterialRegistry) -> None:
    """Another Python thread makes progress in the middle of a search."""
    points = 5
    glass, vacuum = material("N-BK7"), taffeta.Material.vacuum()
    while True:
        cosines = np.linspace(0.64, 0.67, points)

        def search(cosines: npt.NDArray[np.float64] = cosines) -> None:
            taffeta.optimize_phase_coating(
                [taffeta.PhaseLayer(name, 8.0, 150.0) for name in ("fused silica", "diamond") * 2],
                registry,
                wavelengths_nm=np.linspace(524.0, 540.0, 9),
                incidence_cosines=cosines,
                incident=glass,
                exit=vacuum,
                reflectance_floor=0.999,
            )

        ticks, seconds = ticks_inside(search)
        if seconds >= 0.3:
            break
        points *= 4
    assert ticks >= 5, f"{ticks} ticks in {seconds:.2f} s"
