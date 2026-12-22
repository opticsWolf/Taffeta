"""PSF and MTF: the Cooke triplet's, pinned against the Rust suite.

Every number here is one a Rust test pins, and the tolerance is that test's:

- ``crates/taffeta-seq/tests/psf_mtf_optiland.rs`` — the Optiland 0.6.3 Strehl
  ratios, FFT-MTF and geometric-MTF ordinates at the same field points, and the
  wavefront RMS on the ``64 × 64`` pupil grid;
- ``crates/taffeta-seq/tests/psf_mtf.rs`` — the *analytic* gates: an ideal pupil's
  MTF is ``2/π(φ − cosφ sinφ)``, its Strehl exactly one and its grid Parseval-exact,
  a traced parabola is aberration-free, and the diffraction cutoff is what the
  traced rim rays say it is.

The presets' catalogue is the Rust ``common::dispersive_catalogue()``: N-SK16 is
its dispersive Sellmeier fit (modelling the published design's SK16 crown), so
the system is chromatic and the numbers are Optiland's.
"""

import numpy as np
import pytest

import taffeta
from conftest import D_LINE

#: The tutorial's final prescription, `(radius_mm, thickness_mm, glass)`.
TUTORIAL: list[tuple[float, float, str]] = [
    (19.2459, 4.0, "n-sk16"),
    (-991.597, 2.48561, ""),
    (-35.6705, 4.0, "f2"),
    (23.7161, 1.0, ""),
    (995.722, 4.0, "n-sk16"),
    (-22.5734, 39.0944, ""),
]
#: The image distance of the design, mm.
IMAGE_MM = 39.0944
#: The primary wavelength, nm.
PRIMARY_NM = 587.6
#: The row of the aperture stop: Optiland's surface 4.
STOP = 3
#: The tutorial's entrance pupil semi-diameter, mm.
PUPIL_RADIUS_MM = 5.0
#: The full field the oracle used, degrees.
FULL_FIELD_DEG = 20.0
#: The pupil sampling and FFT grid of the diffraction analysis.
PUPIL = 64
GRID = 256

#: Optiland's `ScalarFFTPSF(..., num_rays=64, grid_size=256).strehl_ratio()`.
OPTILAND_STREHL = [0.005_280_772_570, 0.007_738_314_447]

#: Optiland's FFT-MTF frequencies at lags 0, 4, … 60, cycles/mm, `[field][cut]`.
OPTILAND_FFT_FREQ = [
    [0.0, 22.015_519_71, 44.031_039_42, 66.046_559_13, 88.062_078_84, 110.077_598_55,
     132.093_118_25, 154.108_637_96, 176.124_157_67, 198.139_677_38, 220.155_197_09,
     242.170_716_80, 264.186_236_51, 286.201_756_22, 308.217_275_93, 330.232_795_64],
    [0.0, 17.197_273_19, 34.394_546_37, 51.591_819_56, 68.789_092_74, 85.986_365_93,
     103.183_639_12, 120.380_912_30, 137.578_185_49, 154.775_458_67, 171.972_731_86,
     189.170_005_04, 206.367_278_23, 223.564_551_42, 240.761_824_60, 257.959_097_79],
]
#: Optiland's `FFTMTF.mtf[i][1]`, the sagittal curve of the 20° field.
OPTILAND_FFT_SAG_20 = [
    0.0, 20.784_353_55, 41.568_707_10, 62.353_060_64, 83.137_414_19, 103.921_767_74,
    124.706_121_29, 145.490_474_83, 166.274_828_38, 187.059_181_93, 207.843_535_48,
    228.627_889_03, 249.412_242_57, 270.196_596_12, 290.980_949_67, 311.765_303_22,
]

#: Optiland's FFT-MTF orderings, `[field][cut]`, at those lags.
OPTILAND_FFT_TANG = [
    [1.0, 0.108_795_390_641, 0.090_206_744_404, 0.033_893_485_684, 0.036_111_677_101,
     0.006_007_458_188, 0.002_599_010_546, 0.007_127_575_254, 0.004_869_575_543,
     0.003_334_854_315, 0.006_087_515_187, 0.001_280_350_653, 0.002_051_432_160,
     0.002_419_405_590, 0.001_426_928_819, 0.007_691_310_050],
    [1.0, 0.220_940_327_720, 0.074_461_268_599, 0.024_515_668_551, 0.042_926_807_414,
     0.026_751_512_327, 0.009_804_028_123, 0.016_718_269_614, 0.011_322_786_792,
     0.005_494_456_842, 0.005_638_762_856, 0.004_863_959_851, 0.002_589_383_444,
     0.007_855_374_076, 0.002_386_006_869, 0.009_043_196_648],
]
OPTILAND_FFT_SAG = [
    OPTILAND_FFT_TANG[0],
    [1.0, 0.110_773_053_793, 0.031_835_887_440, 0.018_798_011_218, 0.001_571_510_509,
     0.003_598_718_363, 0.004_329_381_507, 0.005_879_717_039, 0.003_857_127_512,
     0.004_111_318_581, 0.004_515_122_393, 0.001_386_108_078, 0.004_425_537_724,
     0.000_879_070_148, 0.003_462_022_974, 0.009_350_672_457],
]

#: Optiland's `GeometricMTF(scale=False)` frequency samples, cycles/mm.
OPTILAND_GEOM_FREQ = [
    0.0, 21.353_213_377_454, 42.706_426_754_907, 64.059_640_132_361, 85.412_853_509_814,
    106.766_066_887_268, 128.119_280_264_721, 149.472_493_642_175, 170.825_707_019_629,
    192.178_920_397_082, 213.532_133_774_536, 234.885_347_151_989, 256.238_560_529_443,
    277.591_773_906_896, 298.944_987_284_350, 320.298_200_661_804,
]
#: Optiland's unscaled geometric MTF, `[field][cut]`, at those frequencies.
OPTILAND_GEOM_TANG = [
    [1.0, 0.170_622_500_744, 0.075_466_929_320, 0.037_867_121_163, 0.010_585_045_023,
     0.024_172_439_948, 0.028_801_037_965, 0.014_570_313_279, 0.002_926_202_126,
     0.010_542_690_369, 0.017_939_283_054, 0.014_231_212_650, 0.004_363_048_772,
     0.003_580_978_062, 0.017_490_895_542, 0.009_132_052_104],
    [1.0, 0.144_433_767_597, 0.091_077_452_956, 0.056_414_711_901, 0.010_578_081_406,
     0.022_410_409_835, 0.030_598_343_436, 0.023_330_573_522, 0.004_935_478_910,
     0.006_282_047_965, 0.013_608_569_688, 0.013_573_101_351, 0.006_634_304_724,
     0.000_618_577_830, 0.011_831_026_869, 0.011_008_926_157],
]
OPTILAND_GEOM_SAG = [
    OPTILAND_GEOM_TANG[0],
    [1.0, 0.091_280_898_339, 0.033_511_673_580, 0.015_105_002_421, 0.007_154_291_656,
     0.003_430_701_696, 0.000_549_202_715, 0.000_305_559_617, 0.001_832_189_796,
     0.000_326_580_738, 0.001_725_681_495, 0.013_553_380_829, 0.007_780_183_759,
     0.014_564_756_500, 0.001_714_131_319, 0.007_526_187_181],
]


def tutorial(catalogue: taffeta.MaterialLibrary) -> taffeta.ResolvedSystem:
    """The tutorial's prescription as Optiland models it: no clear apertures."""
    builder = taffeta.SystemBuilder()
    for index, (radius, thickness, glass) in enumerate(TUTORIAL):
        row = taffeta.Row.sphere(radius, thickness)
        if glass:
            row = row.glass(glass)
        if index != STOP:
            row = row.solve_semi_diameter()
        builder = builder.row(row)
    system = (
        builder.with_stop(STOP)
        .build(catalogue)
        .with_image_plane(IMAGE_MM, 40.0)
        .without_clear_apertures()
    )
    return system.resolve()


def cooke_launcher(system: taffeta.ResolvedSystem) -> taffeta.Launcher:
    """The launcher the oracle's 10 mm EPD corresponds to."""
    return taffeta.Launcher(system, PRIMARY_NM).with_pupil_radius(PUPIL_RADIUS_MM)


def parabola(image_mm: float, semi_diameter_mm: float = 20.0) -> taffeta.ResolvedSystem:
    """A `-100` mm paraboloid and a plane image: a perfect on-axis imager."""
    return (
        taffeta.SystemBuilder()
        .row(taffeta.Row.mirror(-100.0, 50.0).conic(-1.0).semi_diameter(semi_diameter_mm))
        .with_stop(0)
        .build(taffeta.presets())
        .with_image_plane(image_mm, semi_diameter_mm)
        .resolve()
    )


def disc_count(size: int) -> int:
    """The cells of a `size × size` grid inside the unit disc.

    It is the Rust suite's own helper: an unvignetted ideal pupil's transmitting
    count, so a mask that lost a sample to the trace is visible as a difference.
    """
    grid = -1.0 + 2.0 * np.arange(size) / (size - 1)
    return int(np.count_nonzero(grid[:, None] ** 2 + grid[None, :] ** 2 <= 1.0))


def pinned_fields() -> list[tuple[str, taffeta.Field]]:
    """The two fields the oracle printed."""
    return [("on axis 0°", taffeta.Field.on_axis()), ("full field 20°", taffeta.Field.angle_y(FULL_FIELD_DEG))]


def assert_mtf(actual: float, want: float, tolerance: float, relative: float, what: str) -> None:
    """Agreement at `tolerance` absolute plus `relative` of the wanted value.

    The Rust test's own gate: the curves are of order one and their small entries
    are the floor two different glass fits set, not a number either code owns.
    """
    allowance = tolerance + relative * abs(want)
    assert abs(actual - want) <= allowance, f"{what}: {actual:.12f} against Optiland's {want:.12f}"


def test_the_cooke_strehl_ratio_matches_optiland(presets: taffeta.MaterialLibrary) -> None:
    """0.0052808 on axis and 0.0077383 at 20°, each within 2 %."""
    launcher = cooke_launcher(tutorial(presets))
    for index, (label, field) in enumerate(pinned_fields()):
        psf = taffeta.DiffractionPsf.compute(launcher, field, PUPIL, GRID)
        want = OPTILAND_STREHL[index]
        assert psf.strehl == pytest.approx(want, rel=2e-2), f"{label}: {psf.strehl:.12f}"
        assert psf.pupil_size == PUPIL and psf.grid_size == GRID
        samples = psf.samples
        assert samples.shape == (GRID, GRID)
        assert np.all(np.isfinite(samples)) and psf.total() > 0.0
        # The Strehl ratio *is* the brightest pixel's intensity, wherever defocus
        # puts that pixel; only an unaberrated pupil peaks at the grid's centre.
        column, row = psf.peak_index
        assert float(samples[row, column]) == pytest.approx(psf.strehl, rel=1e-12)
        assert psf.spacing_mm[0] > 0.0 and psf.spacing_mm[1] > 0.0
        if index == 0:
            # On axis the cone is circular, so the two pixels are the same size.
            assert psf.spacing_mm[0] == pytest.approx(psf.spacing_mm[1], rel=1e-12)
        else:
            # At 20° the tangential bandwidth is the shorter one, so its pixel is
            # the wider: the two axes are not interchangeable.
            assert psf.spacing_mm[0] < psf.spacing_mm[1]


def test_the_cooke_fft_mtf_matches_optiland(presets: taffeta.MaterialLibrary) -> None:
    """The diffraction MTF's axes and values at lags 0, 4, … 60 of both fields."""
    launcher = cooke_launcher(tutorial(presets))
    worst = 0.0
    for index, (label, field) in enumerate(pinned_fields()):
        pupil = taffeta.PupilFunction.compute(launcher, field, PUPIL)
        mtf = taffeta.Mtf.diffraction(pupil)
        assert mtf.kind == "diffraction"
        assert len(mtf.tangential) == PUPIL, "one lag per pupil sample"
        for cut, name in [(0, "tangential"), (1, "sagittal")]:
            curve = mtf.tangential if cut == 0 else mtf.sagittal
            frequencies = OPTILAND_FFT_FREQ[index] if cut == 0 else (
                OPTILAND_FFT_FREQ[0] if index == 0 else OPTILAND_FFT_SAG_20
            )
            wanted = OPTILAND_FFT_TANG[index] if cut == 0 else OPTILAND_FFT_SAG[index]
            values = curve.values
            axes = curve.frequencies_cpmm
            for sample, lag in enumerate(range(0, PUPIL, 4)):
                # Each code calibrates its own axis from its own traced rim rays.
                assert axes[lag] == pytest.approx(frequencies[sample], rel=1e-4), (
                    f"{label}, {name} lag {lag}: the frequency"
                )
                assert_mtf(float(values[lag]), wanted[sample], 2e-3, 2e-2,
                           f"{label}, {name} MTF at lag {lag}")
                worst = max(worst, abs(float(values[lag]) - wanted[sample]))
        if index == 0:
            # On axis the pupil is a circle, so the two cuts are one curve.
            assert np.array_equal(mtf.tangential.values, mtf.sagittal.values)
        assert curve.cutoff_cpmm > 0.0
    assert worst < 2e-3, f"the worst of 128 pinned values is {worst:.3e}"


def test_the_cooke_geometric_mtf_matches_optiland(presets: taffeta.MaterialLibrary) -> None:
    """The spot-density MTF, against Optiland's 100 × 100 grid and 257 bins."""
    launcher = cooke_launcher(tutorial(presets))
    grid = taffeta.Mtf.frequency_grid(340.316838, 256)
    worst = 0.0
    for index, (label, field) in enumerate(pinned_fields()):
        mtf = taffeta.Mtf.geometric(
            launcher, field, grid, 257, taffeta.PupilPattern.rectangular(100, 100)
        )
        assert mtf.kind == "geometric"
        assert len(mtf.tangential) == 256
        for cut in (0, 1):
            curve = mtf.tangential if cut == 0 else mtf.sagittal
            wanted = OPTILAND_GEOM_TANG[index] if cut == 0 else OPTILAND_GEOM_SAG[index]
            values = curve.values
            for sample, frequency in enumerate(OPTILAND_GEOM_FREQ):
                # Optiland's own listing is every sixteenth sample of its axis.
                lag = 16 * sample
                assert float(curve.frequencies_cpmm[lag]) == pytest.approx(frequency, rel=1e-9)
                assert_mtf(float(values[lag]), wanted[sample], 2e-3, 5e-2,
                           f"{label}, geometric MTF at {frequency:.3f} cycles/mm")
                worst = max(worst, abs(float(values[lag]) - wanted[sample]))
    assert worst < 2e-3, f"the worst of 64 pinned values is {worst:.3e}"


def test_the_cooke_wavefront_on_the_pupil_grid_is_pinned(presets: taffeta.MaterialLibrary) -> None:
    """1.449245184 waves is the RMS over the 64 × 64 disc, as the Rust test pins."""
    launcher = cooke_launcher(tutorial(presets))
    wavefront = taffeta.Wavefront.compute(
        launcher, taffeta.Field.on_axis(), taffeta.PupilPattern.rectangular(PUPIL, PUPIL)
    )
    inside = wavefront.pupil_x**2 + wavefront.pupil_y**2 <= 1.0
    values = wavefront.opd_waves[inside]
    assert values.size == 3096, "the 64 × 64 disc holds 3096 cells"
    mean = float(np.mean(values))
    sigma = float(np.sqrt(np.mean((values - mean) ** 2)))
    assert sigma == pytest.approx(1.449_245_184, abs=1e-6)
    # And the pupil function's own transmitting count is that same disc.
    pupil = taffeta.PupilFunction.compute(launcher, taffeta.Field.on_axis(), PUPIL)
    assert pupil.transmitting == values.size


def test_an_ideal_pupil_has_the_diffraction_limited_mtf_and_unit_strehl() -> None:
    """`2/π(φ − cosφ sinφ)` to 1e-3 at 256 samples, Strehl exactly one."""
    pupil = taffeta.PupilFunction.ideal(256)
    assert pupil.size == 256 and pupil.transmitting > 0
    mtf = taffeta.Mtf.diffraction(pupil)
    assert mtf.kind == "diffraction"
    cutoff = mtf.tangential.cutoff_cpmm
    assert mtf.sagittal.cutoff_cpmm == pytest.approx(cutoff, rel=1e-12)
    frequencies = mtf.tangential.frequencies_cpmm
    tangential = mtf.tangential.values
    sagittal = mtf.sagittal.values
    want = np.array([taffeta.diffraction_limited_mtf(float(f), cutoff) for f in frequencies])
    worst = float(max(np.max(np.abs(tangential - want)), np.max(np.abs(sagittal - want))))
    # 3.5e-4 is the 256-sample disc's own staircase on the square grid.
    assert worst < 1e-3, f"the discrete disc's MTF differs from the continuous one by {worst:e}"
    assert float(tangential[0]) == pytest.approx(1.0, abs=1e-15)

    psf = taffeta.DiffractionPsf.from_pupil(pupil, 256)
    assert psf.strehl == pytest.approx(1.0, abs=1e-12)
    assert psf.peak_index == (128, 128)
    # Parseval: the grid sums to `grid²/transmitting`, so no energy was invented.
    assert psf.total() == pytest.approx(256 * 256 / pupil.transmitting, rel=1e-12)
    # The same curve as a function, at the frequencies a report asks for.
    assert taffeta.diffraction_limited_mtf(0.0, cutoff) == pytest.approx(1.0, abs=1e-15)
    assert taffeta.diffraction_limited_mtf(cutoff, cutoff) == pytest.approx(0.0, abs=1e-15)
    assert taffeta.diffraction_limited_mtf(2.0 * cutoff, cutoff) == pytest.approx(0.0, abs=1e-15)


def test_a_traced_parabola_is_aberration_free() -> None:
    """A perfect paraboloid's wavefront is flat, so its Strehl ratio is one."""
    launcher = taffeta.Launcher(parabola(50.0), 587.5618).with_pupil_radius(10.0)
    pupil = taffeta.PupilFunction.compute(launcher, taffeta.Field.on_axis(), 128)
    assert pupil.transmitting == disc_count(128), "the mask is the nominal disc"
    psf = taffeta.DiffractionPsf.from_pupil(pupil, 256)
    assert psf.strehl == pytest.approx(1.0, abs=1e-6)
    # The trace adds 1e-11 waves, so the MTF is the limit's own staircase.
    mtf = taffeta.Mtf.diffraction(pupil)
    cutoff = mtf.tangential.cutoff_cpmm
    assert cutoff == pytest.approx(674.039_061_015, rel=1e-9)
    want = np.array(
        [taffeta.diffraction_limited_mtf(float(f), cutoff) for f in mtf.tangential.frequencies_cpmm]
    )
    assert float(np.max(np.abs(mtf.tangential.values - want))) < 2e-3
    # And `1/(λ·F/#)` for a 20 mm parabola at 50 mm is 1 % away, from the trace.
    assert cutoff == pytest.approx(1.0 / (587.5618e-6 * 2.5), rel=2e-2)


def test_a_known_defocus_has_the_marechal_strehl_ratio() -> None:
    """`Strehl ≈ exp(−(2πσ)²)` from the traced σ, on a defocused parabola."""
    for defocus_um in (2.0, 4.0):
        system = parabola(50.0 + defocus_um * 1e-3)
        launcher = taffeta.Launcher(system, 587.5618).with_pupil_radius(10.0)
        pupil = taffeta.PupilFunction.compute(launcher, taffeta.Field.on_axis(), 64)
        psf = taffeta.DiffractionPsf.from_pupil(pupil, 256)
        wavefront = taffeta.Wavefront.compute(
            launcher, taffeta.Field.on_axis(), taffeta.PupilPattern.rectangular(64, 64)
        )
        inside = wavefront.pupil_x**2 + wavefront.pupil_y**2 <= 1.0
        values = wavefront.opd_waves[inside]
        sigma = float(np.std(values))
        marechal = float(np.exp(-((2.0 * np.pi * sigma) ** 2)))
        assert sigma > 0.01, "the defocus must actually wrong the wavefront"
        assert (psf.strehl - marechal) / marechal == pytest.approx(0.0, abs=0.03)


def test_the_psf_transform_and_the_pupil_autocorrelation_agree() -> None:
    """The MTF is the pupil's autocorrelation and the transform of the PSF."""
    launcher = taffeta.Launcher(parabola(50.002), 587.5618).with_pupil_radius(10.0)
    pupil = taffeta.PupilFunction.compute(launcher, taffeta.Field.on_axis(), 64)
    psf = taffeta.DiffractionPsf.from_pupil(pupil, 256)
    mtf = taffeta.Mtf.diffraction(pupil)
    samples = psf.samples
    size = psf.grid_size
    rows = samples.sum(axis=1)
    columns = samples.sum(axis=0)
    total = float(rows.sum())

    def transform(lines: np.ndarray, lag: int) -> float:
        phase = -2.0 * np.pi * (lag * np.arange(size)) / size
        return float(np.hypot(*(np.stack([lines * np.cos(phase), lines * np.sin(phase)]).sum(axis=1))))

    worst = 0.0
    for lag in range(16):
        worst = max(
            worst,
            abs(transform(rows, lag) / total - float(mtf.tangential.values[lag])),
            abs(transform(columns, lag) / total - float(mtf.sagittal.values[lag])),
        )
    assert worst < 1e-9, f"the transform of the PSF and the autocorrelation differ by {worst:e}"


def test_the_geometric_psf_is_the_spot_density(presets: taffeta.MaterialLibrary) -> None:
    """64 cells of the 20° spot: the fractions sum to one and integrate to one."""
    launcher = cooke_launcher(tutorial(presets))
    psf = taffeta.GeometricPsf.compute(
        launcher, taffeta.Field.angle_y(FULL_FIELD_DEG), 64, taffeta.PupilPattern.rectangular(80, 80)
    )
    samples = psf.samples
    assert samples.shape == (64, 64)
    assert float(np.sum(samples)) == pytest.approx(1.0, abs=1e-12)
    assert psf.rays > 4000, "the disc holds most of an 80 × 80 grid"
    assert psf.peak() == pytest.approx(float(np.max(samples)), rel=1e-12)
    density = psf.density_per_mm2
    assert float(np.sum(density)) * psf.spacing_mm**2 == pytest.approx(1.0, abs=1e-12)
    # The same grid from the spot diagram it came from, with no second trace.
    spot = taffeta.SpotDiagram.compute(
        launcher, taffeta.Field.angle_y(FULL_FIELD_DEG), taffeta.PupilPattern.rectangular(80, 80)
    )
    again = taffeta.GeometricPsf.from_spot(spot, 64)
    assert np.array_equal(again.samples, samples)
    assert again.origin == pytest.approx(psf.origin, rel=1e-12, abs=1e-12)
    # And the geometric MTF of that same diagram, from its own cutoff.
    cutoff = (psf.spacing_mm, psf.spacing_mm)
    mtf = taffeta.Mtf.geometric_from_spot(
        spot, taffeta.Mtf.frequency_grid(340.316838, 256), 257, cutoff
    )
    assert mtf.kind == "geometric"
    assert mtf.tangential.cutoff_cpmm == pytest.approx(psf.spacing_mm, rel=1e-12)
    assert float(mtf.tangential.values[0]) == pytest.approx(1.0, abs=1e-12)


def test_a_curve_reports_its_own_interpolations(presets: taffeta.MaterialLibrary) -> None:
    """`at`, `frequency_at`, `area` and `diffraction_limit` on the Cooke curves."""
    launcher = cooke_launcher(tutorial(presets))
    pupil = taffeta.PupilFunction.compute(launcher, taffeta.Field.on_axis(), 32)
    mtf = taffeta.Mtf.diffraction(pupil)
    curve = mtf.tangential
    frequencies = curve.frequencies_cpmm
    values = curve.values

    # `at` interpolates between two samples and clamps at the ends.
    first, second = float(frequencies[1]), float(frequencies[2])
    midpoint = 0.5 * (first + second)
    assert curve.at(midpoint) == pytest.approx(
        0.5 * (float(values[1]) + float(values[2])), rel=1e-12
    )
    assert curve.at(-1.0) == pytest.approx(float(values[0]), rel=1e-12)
    assert curve.at(1.0e9) == pytest.approx(float(values[-1]), rel=1e-12)
    # The area is the trapezoid rule over the samples.
    area = 0.5 * sum(
        (float(frequencies[i + 1]) - float(frequencies[i])) * (float(values[i + 1]) + float(values[i]))
        for i in range(len(values) - 1)
    )
    assert curve.area() == pytest.approx(area, rel=1e-12)
    # And the frequency a curve falls to half its value at, on the limit curve. A
    # clear circular pupil's MTF is 0.5 at `ρ = 0.4043…` of the cutoff, which is
    # the standard number and not this crate's.
    limit = mtf.diffraction_limit()
    assert float(limit.values[0]) == pytest.approx(1.0, abs=1e-15)
    half_band = limit.frequency_at(0.5)
    assert half_band is not None
    assert half_band / limit.cutoff_cpmm == pytest.approx(0.4043, abs=1e-3)


def test_the_analysis_modes_and_their_refusals(presets: taffeta.MaterialLibrary) -> None:
    """The one-call door agrees with the two-step one, and a bad grid is refused."""
    launcher = cooke_launcher(tutorial(presets))
    direct = taffeta.DiffractionPsf.compute(launcher, taffeta.Field.on_axis(), 32, 128)
    stepped = taffeta.DiffractionPsf.from_pupil(
        taffeta.PupilFunction.compute(launcher, taffeta.Field.on_axis(), 32), 128
    )
    assert direct.strehl == stepped.strehl
    assert np.array_equal(direct.samples, stepped.samples)

    one_call = taffeta.Mtf.diffraction_with(launcher, taffeta.Field.on_axis(), 32)
    two_calls = taffeta.Mtf.diffraction(
        taffeta.PupilFunction.compute(launcher, taffeta.Field.on_axis(), 32)
    )
    assert np.array_equal(one_call.tangential.values, two_calls.tangential.values)

    with pytest.raises(taffeta.SeqError):
        taffeta.DiffractionPsf.from_pupil(taffeta.PupilFunction.ideal(32), 24)
    with pytest.raises(taffeta.SeqError):
        taffeta.PupilFunction.compute(launcher, taffeta.Field.on_axis(), 1)
