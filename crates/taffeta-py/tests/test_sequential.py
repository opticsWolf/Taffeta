"""Sequential systems: the pinned Cooke numbers, the analyses and the traces.

Every expectation here is taken from a Rust test that pins the same number:
`crates/taffeta-seq/tests/optiland_cooke.rs` (the Optiland tutorial's spot
radii), `crates/taffeta/tests/import.rs` (the preset's EFL) and
`crates/taffeta-seq/tests/spot.rs` (the independently computed radius). If the
two sides ever disagree, one of them is wrong and this suite says which.
"""

import numpy as np
import pytest

import taffeta
from conftest import D_LINE

#: The tutorial's final prescription, `(radius_mm, thickness_mm, glass)`; the last
#: thickness is the distance to the image plane.
TUTORIAL: list[tuple[float, float, str]] = [
    (19.2459, 4.0, "n-sk16"),
    (-991.597, 2.48561, ""),
    (-35.6705, 4.0, "f2"),
    (23.7161, 1.0, ""),
    (995.722, 4.0, "n-sk16"),
    (-22.5734, 39.0944, ""),
]

#: The tutorial's final image distance, mm.
TUTORIAL_IMAGE_MM = 39.0944

#: The primary wavelength of the tutorial, nm.
TUTORIAL_PRIMARY_NM = 587.6

#: The row of the aperture stop: Optiland's surface 4.
STOP = 3


def tutorial(catalogue: taffeta.MaterialLibrary, solve_apertures: bool) -> taffeta.System:
    """The tutorial's prescription, with the stop at row 3 and an image plane."""
    builder = taffeta.SystemBuilder()
    for index, (radius, thickness, glass) in enumerate(TUTORIAL):
        row = taffeta.Row.sphere(radius, thickness)
        if glass:
            row = row.glass(glass)
        if solve_apertures and index != STOP:
            row = row.solve_semi_diameter()
        builder = builder.row(row)
    system = builder.with_stop(STOP).build(catalogue)
    system = system.with_image_plane(TUTORIAL_IMAGE_MM, 40.0)
    # Optiland's model carries no clear apertures at all, so nothing vignettes.
    return system.without_clear_apertures()


def rms_about_chief(
    resolved: taffeta.ResolvedSystem, field: taffeta.Field, wavelength_nm: float
) -> tuple[float, int, int]:
    """The RMS spot radius about the chief ray, with the tutorial's 10 mm EPD."""
    launcher = taffeta.Launcher(resolved, wavelength_nm).with_pupil_radius(5.0)
    spot = taffeta.SpotDiagram.compute(launcher, field, taffeta.PupilPattern.hexapolar(6))
    chief = spot.chief
    assert chief is not None, "the chief ray reaches the image"
    x = spot.x - chief[0]
    y = spot.y - chief[1]
    assert len(x) == spot.used
    rms = float(np.sqrt(np.mean(x * x + y * y)))
    return rms, spot.used, len(spot.x)


def test_the_cooke_preset_efl_is_the_rust_number(
    d_line_catalogue: taffeta.MaterialLibrary,
) -> None:
    """`cooke_triplet_50mm` with N-SK16 pinned to its d-line index: 50.0013779 mm.

    The published design's SK16 crown is modelled with the current N-SK16
    preset.
    """
    resolved = taffeta.cooke_triplet_50mm(d_line_catalogue).resolve()
    paraxial = resolved.paraxial(D_LINE)
    assert paraxial.efl_mm == pytest.approx(50.001377893984, rel=1e-12)
    assert paraxial.bfl_mm is not None

    # With the glasses as shipped (dispersive N-SK16) the same design lands 8 nm
    # away, which is the difference the Rust test documents.
    dispersive = taffeta.cooke_triplet_50mm(taffeta.presets()).resolve()
    assert dispersive.paraxial(D_LINE).efl_mm == pytest.approx(50.00138590456503, rel=1e-12)


def test_the_optiland_tutorial_on_axis_spot_is_reproduced(
    presets: taffeta.MaterialLibrary,
) -> None:
    """0.031203 mm on axis at 587.6 nm, 127 of 127 rays."""
    resolved = tutorial(presets, solve_apertures=False).resolve()
    rms, used, total = rms_about_chief(resolved, taffeta.Field.on_axis(), TUTORIAL_PRIMARY_NM)
    assert (used, total) == (127, 127), "Optiland clips nothing, so nothing may be lost"
    assert rms == pytest.approx(0.031203, abs=1e-6), f"{rms:.9f} mm"

    # The published table at all three wavelengths, inside 1%.
    for wavelength_nm, published in [(486.1, 0.03072), (587.6, 0.03120), (656.3, 0.03341)]:
        value, _, _ = rms_about_chief(resolved, taffeta.Field.on_axis(), wavelength_nm)
        assert value == pytest.approx(published, rel=0.01), f"{wavelength_nm} nm"


def test_the_optiland_tutorial_off_axis_spots_are_reproduced(
    presets: taffeta.MaterialLibrary,
) -> None:
    """0.022245 mm at 14° and 0.047679 mm at 20°, the tutorial's 0.7 and 1.0 fields."""
    resolved = tutorial(presets, solve_apertures=False).resolve()
    for field_deg, published in [(14.0, 0.02225), (20.0, 0.04768)]:
        rms, used, total = rms_about_chief(
            resolved, taffeta.Field.angle_y(field_deg), TUTORIAL_PRIMARY_NM
        )
        assert (used, total) == (127, 127)
        assert rms == pytest.approx(published, rel=0.01), f"{field_deg}°: {rms:.9f} mm"


def test_the_independently_computed_spot_is_reproduced(
    d_line_catalogue: taffeta.MaterialLibrary,
) -> None:
    """The tpt transcription, against the radius `tests/cross_check.rs` computes.

    `crates/taffeta-seq/tests/spot.rs` pins 0.010743470 mm RMS and 0.015937347 mm
    geometric at 1e-9 mm; the spot is measured about the centroid there, which is
    what `SpotDiagram.rms_radius_mm` is.
    """
    system = taffeta.cooke_triplet_50mm(d_line_catalogue)
    resolved = system.with_image_plane(43.5928, 20.0).resolve()
    launcher = taffeta.Launcher(resolved, D_LINE).with_pupil_radius(5.0).with_mode("paraxial")
    spot = taffeta.SpotDiagram.compute(
        launcher, taffeta.Field.on_axis(), taffeta.PupilPattern.hexapolar(6)
    )
    assert spot.used == len(spot.x) == 127
    assert spot.rms_radius_mm == pytest.approx(0.010743470, abs=1e-9)
    assert spot.geometric_radius_mm == pytest.approx(0.015937347, abs=1e-9)
    assert abs(spot.centroid[0]) < 1e-12 and abs(spot.centroid[1]) < 1e-12


def test_the_wavefront_and_the_zernike_fit_agree_with_themselves(
    d_line_catalogue: taffeta.MaterialLibrary,
) -> None:
    """The OPD, the fit and the residual are the engine's own numbers, consistently."""
    resolved = (
        taffeta.cooke_triplet_50mm(d_line_catalogue).with_image_plane(43.5928, 20.0).resolve()
    )
    launcher = taffeta.Launcher(resolved, D_LINE).with_pupil_radius(5.0)
    pattern = taffeta.PupilPattern.hexapolar(6)
    wavefront = taffeta.Wavefront.compute(launcher, taffeta.Field.on_axis(), pattern)
    assert wavefront.rms_waves is not None and wavefront.rms_waves > 0.0
    assert wavefront.peak_to_valley_waves is not None
    assert wavefront.peak_to_valley_waves >= wavefront.rms_waves
    opd = wavefront.opd_waves
    assert len(opd) == len(wavefront.pupil_x) == len(wavefront.pupil_y)
    assert np.all(np.isfinite(opd))
    assert opd[0] == pytest.approx(0.0), "the chief sample is the reference"

    fit = taffeta.ZernikeFit.compute(wavefront, "fringe", 15)
    assert fit.samples == len(opd)
    assert len(fit.coefficients) == 15
    assert 0.0 <= fit.residual_rms_waves <= fit.rms_waves + 1e-12
    n, m, value = fit.term(0)
    assert (n, m) == (0, 0), "the first fringe term is piston"
    assert value == fit.coefficients[0]
    assert isinstance(fit.summary(), str) and fit.summary()

    with pytest.raises(taffeta.SeqError):
        taffeta.ZernikeFit.compute(wavefront, "fringe", 1000)
    with pytest.raises(taffeta.CoreError):
        taffeta.ZernikeFit.compute(wavefront, "zernike", 15)


def test_the_seidel_sums_are_the_engines(d_line_catalogue: taffeta.MaterialLibrary) -> None:
    """The five sums, the Petzval sum and the invariant come back as numbers."""
    resolved = (
        taffeta.cooke_triplet_50mm(d_line_catalogue).with_image_plane(43.5928, 20.0).resolve()
    )
    sums = taffeta.SeidelSums.compute(resolved, 0.0, D_LINE)
    assert sums.si != 0.0, "a Cooke triplet has spherical aberration"
    assert sums.sii == pytest.approx(0.0, abs=1e-12), "on axis, no coma"
    assert sums.siii == pytest.approx(0.0, abs=1e-12), "on axis, no astigmatism"
    assert sums.wavelength_nm == D_LINE
    assert isinstance(sums.invariant, float)
    assert sums.petzval_sum != 0.0
    rows = sums.surfaces()
    assert rows.ndim == 2 and rows.shape[1] == 7 and rows.shape[0] > 0
    assert float(rows[:, 0].sum()) == pytest.approx(sums.si, rel=1e-9)
    coefficients = sums.wavefront_coefficients()
    assert len(coefficients) == 5
    with_pupil = taffeta.SeidelSums.compute_with_pupil(resolved, 0.0, D_LINE, 5.0)
    assert with_pupil.pupil_radius_mm == pytest.approx(5.0)


def test_a_batch_trace_reports_every_ray(d_line_catalogue: taffeta.MaterialLibrary) -> None:
    """`trace` traces an array of rays and returns arrays back."""
    resolved = (
        taffeta.cooke_triplet_50mm(d_line_catalogue).with_image_plane(43.5928, 20.0).resolve()
    )
    count = 32
    origins = np.zeros((count, 3), dtype=np.float64)
    origins[:, 2] = -50.0
    origins[:, 1] = np.linspace(-4.0, 4.0, count)
    directions = np.zeros((count, 3), dtype=np.float64)
    directions[:, 2] = 1.0

    batch = taffeta.trace(resolved, origins, directions, D_LINE)
    assert len(batch) == count
    assert batch.reach_image.all()
    assert batch.image_x.shape == (count,)
    assert np.all(np.isfinite(batch.image_x))
    assert batch.blocked_surface.tolist() == [-1] * count
    assert batch.blocked_reason == [""] * count
    assert np.all(batch.throughput > 0.0)
    assert np.all(batch.opl_mm > 0.0)
    assert np.all(batch.path_mm > 0.0)
    assert batch.tir.tolist() == [0] * count

    # An axial, displaced bundle converges to a spot on the axis: the spread is
    # aberration, not field.
    assert abs(float(np.mean(batch.image_y))) < 0.05
    assert float(np.ptp(batch.image_y)) < 0.05


def test_the_polarized_trace_returns_its_readouts(
    d_line_catalogue: taffeta.MaterialLibrary,
) -> None:
    """`trace_polarized` gives power, transmission, retardance and diattenuation."""
    resolved = (
        taffeta.cooke_triplet_50mm(d_line_catalogue).with_image_plane(43.5928, 20.0).resolve()
    )
    origins = np.zeros((3, 3), dtype=np.float64)
    origins[:, 2] = -50.0
    origins[:, 1] = [-2.0, 0.0, 2.0]
    directions = np.zeros((3, 3), dtype=np.float64)
    directions[:, 2] = 1.0

    batch = taffeta.trace_polarized(resolved, origins, directions, D_LINE)
    assert len(batch) == 3
    assert np.all(batch.power > 0.0)
    assert np.all(batch.transmission > 0.0)
    assert np.all(batch.transmission <= 1.0 + 1e-12)
    assert np.all(batch.scalar_power > 0.0)
    assert batch.retardance.shape == (3,)
    assert batch.diattenuation.shape == (3,)
    assert batch.signed_retardance.shape == (3,)
    # An uncoated, on-axis axial ray carries no retardance or diattenuation.
    assert abs(batch.diattenuation[1]) < 1e-12


def test_the_row_setters_and_the_launch_path(presets: taffeta.MaterialLibrary) -> None:
    """Rows carry conics, aspheres, tilts and decenters, and `launch` traces one."""
    row = (
        taffeta.Row.even_asphere(20.0, 3.0, [0.0, 0.0, 1e-6, 0.0, 1e-9])
        .glass("N-BK7")
        .conic(-0.5)
        .semi_diameter(6.0)
        .tilt_deg(0.1, 0.2, 0.3)
        .decenter_mm(0.01, 0.02, 0.0)
    )
    assert row.radius_mm == 20.0
    assert row.thickness_mm == 3.0
    assert taffeta.Row.mirror(-100.0, 50.0).radius_mm == -100.0
    assert taffeta.Row.dummy(5.0).thickness_mm == 5.0
    assert taffeta.Row.grating(0.0, 2.0, 0.0004, 1).radius_mm == 0.0
    assert taffeta.Row.sphere(10.0, 1.0).with_grating(0.0004, -1).radius_mm == 10.0
    assert taffeta.Row.sphere(10.0, 1.0).asphere([0.0, 1e-7]).index(1.5).radius_mm == 10.0

    system = (
        taffeta.SystemBuilder()
        .row(taffeta.Row.sphere(60.0, 5.0).glass("N-BK7").semi_diameter(12.0))
        .row(taffeta.Row.sphere(0.0, 90.0).semi_diameter(12.0))
        .with_object_index(1.0)
        .with_stop(0)
        .build(presets)
        .with_image_plane(90.0, 12.0)
    )
    assert system.stop_index == 0
    assert system.image_index is not None
    assert system.semi_diameters_mm()[0] == pytest.approx(12.0)
    resolved = system.resolve()
    launcher = resolved.launcher(D_LINE)
    assert launcher.wavelength_nm == D_LINE
    assert launcher.pupil_radius_mm() == pytest.approx(12.0, rel=1e-6)

    # Pupil coordinates are normalised to the stop, so 1.0 is its rim.
    image = taffeta.launch(launcher, taffeta.Field.on_axis(), 0.0, 0.0)
    assert image is not None
    assert abs(image[0]) < 1e-9 and abs(image[1]) < 1e-9, "the axial chief ray is on the axis"
    rim = taffeta.launch(launcher, taffeta.Field.on_axis(), 1.0, 0.0)
    assert rim is not None
    assert abs(rim[0]) > 1.0, "the pupil's rim lands off axis"
    assert taffeta.launch(launcher, taffeta.Field.on_axis(), 0.5, 0.5) is not None

    for pattern in [
        taffeta.PupilPattern.hexapolar(2),
        taffeta.PupilPattern.rectangular(3, 3),
        taffeta.PupilPattern.cross(9),
    ]:
        assert len(pattern) > 0


def test_a_field_group_and_the_preset_helpers(presets: taffeta.MaterialLibrary) -> None:
    """`FieldGroup` collects fields; the plano-convex preset builds one."""
    group = taffeta.FieldGroup([taffeta.Field.on_axis(), taffeta.Field.angle_y(5.0)])
    assert len(group) == 2
    assert len(taffeta.FieldGroup.on_axis()) == 1
    assert len(taffeta.FieldGroup.fan(10.0, 5)) == 5
    assert group.points()[0] == (0, 0.0, 0.0)

    system = taffeta.plano_convex(presets, 51.68, 12.5, 5.0, "N-BK7", 90.0)
    paraxial = system.resolve().paraxial(D_LINE)
    assert paraxial.efl_mm == pytest.approx(100.0, rel=1e-2)

    double_gauss = taffeta.double_gauss_100mm(presets).resolve()
    assert double_gauss.paraxial(D_LINE).efl_mm is not None


def test_the_semi_diameter_may_be_left_out() -> None:
    system = taffeta.cooke_triplet_50mm(taffeta.presets())
    short, full = system.with_image_plane(40.0), system.with_image_plane(40.0, None)
    assert len(short) == len(full) == len(system) + 1
    assert isinstance(taffeta.fold_mirror(45.0), taffeta.Row)


def navarro_eye() -> taffeta.ResolvedSystem:
    """The eye of `crates/taffeta/examples/schematic_eye.rs`, retina of 12 mm."""
    builder = taffeta.SystemBuilder()
    for radius, conic, thickness, clear, index in [
        (7.72, -0.26, 0.55, 6.0, 1.376),
        (6.50, 0.0, 3.05, 5.0, 1.3374),
        (10.20, -3.1316, 4.00, 1.5, 1.42),
        (-6.00, -1.0, 16.40398, 4.5, 1.336),
    ]:
        row = taffeta.Row.sphere(radius, thickness).conic(conic).index(index)
        builder = builder.row(row.semi_diameter(clear))
    retina = taffeta.Row.sphere(-12.0, 0.0).index(1.336).image()
    return builder.row(retina).with_stop(2).build(taffeta.MaterialLibrary()).resolve()


def test_a_curved_image_is_measured_along_its_surface() -> None:
    """The numbers at 40° are those of the separate trace in the Rust test."""
    launcher = taffeta.Launcher(navarro_eye(), 589.3).with_mode("real")
    field = taffeta.Field.angle_y(40.0)
    pattern = taffeta.PupilPattern.cross(2)
    flat = taffeta.SpotDiagram.compute(launcher, field, pattern)
    spot = taffeta.SurfaceSpot.compute(launcher, field, pattern)
    assert spot.slope_deg == pytest.approx(54.014205, abs=1e-6)
    assert spot.contact == pytest.approx((0.0, 9.709952386, -4.948984140), abs=1e-8)
    assert flat.chief is not None
    upper = (spot.diagram.pupil_x == 0.0) & np.isclose(spot.diagram.pupil_y, 1.0)
    assert 1e3 * (flat.y[upper][0] - flat.chief[1]) == pytest.approx(-68.146263, abs=2e-6)
    assert 1e3 * spot.diagram.y[upper][0] == pytest.approx(-115.215227, abs=2e-6)
    assert flat.rms_radius_mm < spot.diagram.rms_radius_mm < spot.geometric_radius_mm
    assert spot.rms_radius_mm == pytest.approx(spot.diagram.rms_radius_mm, rel=1e-4)
    assert spot.centroid[2] == pytest.approx(spot.contact[2], abs=0.1)
    assert "SurfaceSpot" in repr(spot)

    cutoff = 1.336 / 589.3e-6
    pupil = taffeta.PupilFunction.compute_on_surface(launcher, field, 32)
    assert pupil.bandwidth[1] == pytest.approx(0.139600609, abs=2e-9)
    limit = taffeta.Mtf.diffraction_on_surface(launcher, field, 32)
    assert limit.tangential.cutoff_cpmm == pytest.approx(0.139600609 * cutoff, abs=1e-5)

    # One target on the retina has cos(slope) times the projected frequency.
    projected = np.array([3.0, 6.0])
    along = projected * np.cos(np.radians(spot.slope_deg))
    pattern = taffeta.PupilPattern.rectangular(48, 48)
    a = taffeta.Mtf.geometric(launcher, field, projected, 256, pattern)
    b = taffeta.Mtf.geometric_on_surface(launcher, field, along, 256, pattern)
    np.testing.assert_allclose(a.tangential.values, b.tangential.values, atol=5e-3)
    sampling = taffeta.SampledMtf(1024, 4, taffeta.Sequence.sobol())
    c = taffeta.Mtf.geometric_sampled_on_surface(launcher, field, along, sampling)
    np.testing.assert_allclose(c.tangential, b.tangential.values, atol=2e-2)
    target = taffeta.MtfErrorTarget(0.05, 2048)
    domain = taffeta.MtfSampleDomain()
    d = taffeta.Mtf.geometric_sampled_on_surface(launcher, field, along, sampling, domain, target)
    assert d.target_met


def test_the_cells_of_a_curved_image_have_their_true_area() -> None:
    eye = navarro_eye()
    grid = taffeta.MapGrid((-13.0, 13.0), (-13.0, 13.0), 13, 26)
    areas = eye.surface_cell_areas_mm2(grid)
    assert areas.shape == (26, 13)
    # The grid holds the whole hemisphere.
    assert areas.sum() == pytest.approx(2.0 * np.pi * 144.0, rel=1e-12)
    with pytest.raises(taffeta.SeqError, match="out of range"):
        eye.surface_cell_areas_mm2(grid, 9)
    flat = taffeta.Row.sphere(float("inf"), 0.0).index(1.0).image()
    plane = taffeta.SystemBuilder().row(flat).build(taffeta.MaterialLibrary()).resolve()
    np.testing.assert_array_equal(plane.surface_cell_areas_mm2(grid, 0), 2.0)
