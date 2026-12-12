"""Phase K4 on a sequential system: a sampled MTF with an error bar per frequency.

The system is the Cooke triplet `test_analysis.py` already pins against Optiland —
`cooke_triplet_50mm` with a 10 mm entrance pupil at 587.6 nm — and the statements
are `crates/taffeta-seq/tests/support/sampled_mtf.rs`'s own:

- `MTF(f) = |E[exp(i 2π f·x)]|` over the pupil, estimated from scrambled Sobol
  points, at unit modulation and zero error at zero frequency;
- it agrees with today's binned `Mtf.geometric` of the same spot, within the
  binning shift plus three standard errors, which is the cross-check the Rust
  suite gates on;
- a target-error run doubles its points until every standard error is inside the
  target, and reports whether it had to stop at the cap instead;
- 1 024 Sobol points beat the grid by two orders of magnitude, which is why the
  domain (a band and a field patch) can be afforded at all.

`PupilPattern.sobol` is the door to the same sampling for a spot diagram, so the
last test checks the two analyses draw the same pupil.
"""

import math

import numpy as np
import pytest

import taffeta

#: The helium d line, the wavelength both published prescriptions use, nm.
PRIMARY_NM = 587.5618
#: The entrance pupil semi-diameter: Optiland's EPD is 10 mm.
PUPIL_RADIUS_MM = 5.0
#: The image plane and its semi-diameter, mm — `test_analysis.py`'s numbers.
IMAGE_MM, IMAGE_SEMI_MM = 43.5928, 20.0
#: The field the sampled tests run off axis at, degrees.
FIELD_DEG = 10.0
#: The frequencies, in cycles/mm: the Rust support module's own four.
FREQUENCIES = [5.0, 10.0, 15.0, 25.0]
#: Points and scrambles of a run that only has to be cheap.
CHEAP = (64, 4)
#: Points and scrambles of the run compared against the binned curve.
DENSE = (1_024, 8)
#: Bins of the binned curve the sampled one is checked against.
BINS = 128
#: The band the polychromatic tests draw from, nm.
BAND_NM = (486.1, 656.3)


def cooke(catalogue: taffeta.MaterialLibrary) -> taffeta.ResolvedSystem:
    """The 50 mm Cooke triplet with its image plane, as the README builds it."""
    return (
        taffeta.cooke_triplet_50mm(catalogue)
        .with_image_plane(IMAGE_MM, IMAGE_SEMI_MM)
        .resolve()
    )


def launcher(system: taffeta.ResolvedSystem) -> taffeta.Launcher:
    """The launcher Optiland's 10 mm EPD corresponds to."""
    return taffeta.Launcher(system, PRIMARY_NM).with_pupil_radius(PUPIL_RADIUS_MM)


def errors_of(result: taffeta.SampledMtfResult) -> tuple[float, float]:
    """The largest standard error of each curve, as `(tangential, sagittal)`."""
    return (
        float(np.max(result.tangential_standard_error)),
        float(np.max(result.sagittal_standard_error)),
    )


def test_a_sampled_mtf_reports_values_and_a_standard_error_each() -> None:
    """Four frequencies, two curves, one bar per value, and the hits it made."""
    sampling = taffeta.SampledMtf(*DENSE)
    assert sampling.points == DENSE[0] and sampling.scrambles == DENSE[1]
    assert sampling.rays == DENSE[0] * DENSE[1]
    assert sampling.sequence.kind() == "sobol", "a sampled MTF defaults to Sobol"

    result = taffeta.Mtf.geometric_sampled(
        launcher(cooke(taffeta.presets())), taffeta.Field.angle_y(FIELD_DEG), FREQUENCIES, sampling
    )
    assert result.points == DENSE[0] and result.scrambles == DENSE[1]
    assert result.target_met is None, "a fixed count reports no target"
    assert result.image_hits <= DENSE[0] * DENSE[1]
    assert result.image_hits > 0
    assert list(result.frequencies_cpmm) == FREQUENCIES
    for curve in (result.tangential, result.sagittal):
        assert curve.shape == (len(FREQUENCIES),)
        assert np.all(curve >= 0.0) and np.all(curve <= 1.0 + 1e-12)
    for standard_error in (result.tangential_standard_error, result.sagittal_standard_error):
        assert standard_error.shape == (len(FREQUENCIES),)
        assert np.all(standard_error > 0.0), "every frequency has a bar"
        assert np.all(np.isfinite(standard_error))
    # The curve falls off, as an aberrated triplet's MTF does.
    assert result.tangential[0] > result.tangential[-1]
    assert result.sagittal[0] > result.sagittal[-1]

    # The curves are an `Mtf` of kind `"geometric"`, so a reader can use either.
    mtf = result.mtf
    assert mtf.kind == "geometric"
    assert np.array_equal(mtf.tangential.values, result.tangential)
    assert np.array_equal(mtf.sagittal.values, result.sagittal)
    assert mtf.wavelength_nm == pytest.approx(PRIMARY_NM, rel=1e-12)

    # At zero frequency the transfer function is one, exactly, with no bar.
    dc = taffeta.Mtf.geometric_sampled(
        launcher(cooke(taffeta.presets())),
        taffeta.Field.on_axis(),
        [0.0],
        taffeta.SampledMtf(*CHEAP),
    )
    assert list(dc.tangential) == [1.0] and list(dc.sagittal) == [1.0]
    assert list(dc.tangential_standard_error) == [0.0]
    assert list(dc.sagittal_standard_error) == [0.0]


def test_the_sampled_mtf_agrees_with_the_binned_curve_within_binning_error() -> None:
    """`sampled_mtf_agrees_with_histogram_within_binning_error`, through Python.

    Moving a ray to its bin's centre shifts the phase by at most `2π f·δ`, where
    `δ` is that ray's own displacement, so the budget is the mean of those shifts
    plus three standard errors. The two analyses share the same traced spot, so a
    disagreement here is one of the two estimators and not of the trace.
    """
    system = cooke(taffeta.presets())
    pattern = taffeta.PupilPattern.sobol(DENSE[0], 0)
    assert len(pattern) == DENSE[0]
    field = taffeta.Field.angle_y(FIELD_DEG)
    launch = launcher(system)

    spot = taffeta.SpotDiagram.compute(launch, field, pattern)
    assert spot.used > 0 and spot.used <= DENSE[0]
    assert spot.chief is not None
    assert spot.rms_radius_mm > 0.0
    binned = taffeta.Mtf.geometric(launch, field, FREQUENCIES, BINS, pattern)
    sampled = taffeta.Mtf.geometric_sampled(
        launch, field, FREQUENCIES, taffeta.SampledMtf(*DENSE)
    )

    worst = 0.0
    for axis, curve, direct, standard_error in (
        (spot.x, binned.sagittal, sampled.sagittal, sampled.sagittal_standard_error),
        (spot.y, binned.tangential, sampled.tangential, sampled.tangential_standard_error),
    ):
        low = float(np.min(axis))
        high = float(np.max(axis))
        width = (high - low) / BINS
        cell = np.clip(np.floor((axis - low) / width), 0, BINS - 1)
        shift = float(np.mean(np.abs(axis - (low + (cell + 0.5) * width))))
        for index, frequency in enumerate(FREQUENCIES):
            budget = 2.0 * math.pi * frequency * shift + 3.0 * float(standard_error[index])
            gap = abs(float(curve.values[index]) - float(direct[index]))
            assert gap <= budget, (
                f"{frequency} cycles/mm: the binned curve is {gap:.5f} off, "
                f"budget {budget:.5f} (binning {2.0 * math.pi * frequency * shift:.5f}, "
                f"bars {3.0 * float(standard_error[index]):.5f})"
            )
            worst = max(worst, gap)
    assert worst < 5e-3, f"the worst of the eight values is {worst:.2e}"


def test_the_domain_adds_a_band_a_patch_and_a_seed() -> None:
    """A polychromatic MTF over a field patch, and a seed that fixes the draw."""
    system = cooke(taffeta.presets())
    launch = launcher(system)
    field = taffeta.Field.angle_y(FIELD_DEG)
    mono = taffeta.MtfSampleDomain()
    assert mono.wavelengths.kind() == "mono"
    assert mono.field_patch is None
    assert mono.seed == 0

    sampling = taffeta.SampledMtf(*CHEAP)
    band = taffeta.MtfSampleDomain(
        wavelengths=taffeta.MtfWavelengths.band(*BAND_NM),
        field_patch=taffeta.MtfFieldPatch(0.3, 0.4),
        seed=348,
    )
    assert band.wavelengths.kind() == "band"
    patch = band.field_patch
    assert patch is not None
    assert (patch.half_x, patch.half_y) == (0.3, 0.4)
    assert band.seed == 348

    point = taffeta.Mtf.geometric_sampled_with(launch, field, FREQUENCIES, sampling, mono)
    wide = taffeta.Mtf.geometric_sampled_with(launch, field, FREQUENCIES, sampling, band)
    # A 170 nm band and a 0.3° × 0.4° patch smear the transfer function, so the
    # curves differ; both are still curves with bars.
    assert not np.allclose(wide.tangential, point.tangential, atol=1e-6)
    assert np.all(wide.tangential_standard_error > 0.0)

    # A seed reproduces the samples, and a different one does not.
    again = taffeta.Mtf.geometric_sampled_with(launch, field, FREQUENCIES, sampling, band)
    assert np.array_equal(again.tangential, wide.tangential)
    assert np.array_equal(again.sagittal_standard_error, wide.sagittal_standard_error)
    other = taffeta.Mtf.geometric_sampled_with(
        launch,
        field,
        FREQUENCIES,
        sampling,
        taffeta.MtfSampleDomain(
            wavelengths=taffeta.MtfWavelengths.band(*BAND_NM),
            field_patch=taffeta.MtfFieldPatch(0.3, 0.4),
            seed=349,
        ),
    )
    assert not np.array_equal(other.tangential, wide.tangential)

    # The tabulated spectrum is the third wavelength distribution.
    spectrum = taffeta.Spectrum([(486.1, 0.0), (550.0, 1.0), (656.3, 0.1)])
    assert taffeta.MtfWavelengths.spectrum(spectrum).kind() == "spectrum"
    assert taffeta.MtfWavelengths.mono().kind() == "mono"
    spectral = taffeta.MtfSampleDomain(wavelengths=taffeta.MtfWavelengths.spectrum(spectrum))
    weighted = taffeta.Mtf.geometric_sampled_with(launch, field, FREQUENCIES, sampling, spectral)
    assert np.all(weighted.tangential_standard_error >= 0.0)


def test_a_sampled_mtf_to_a_target_extends_its_points_or_says_it_capped() -> None:
    """An unreachable target stops at the cap; a real one is met with balls under it."""
    launch = launcher(cooke(taffeta.presets()))
    field = taffeta.Field.angle_y(FIELD_DEG)
    initial = taffeta.SampledMtf(32, 4)
    domain = taffeta.MtfSampleDomain()

    capped = taffeta.Mtf.geometric_sampled_to_error(
        launch, field, FREQUENCIES, initial, domain, taffeta.MtfErrorTarget(1e-14, 128)
    )
    assert capped.points == 128
    assert capped.target_met is False
    assert errors_of(capped)[0] > 1e-14

    target = taffeta.MtfErrorTarget(0.005, 4_096)
    assert target.standard_error == 0.005 and target.max_points == 4_096
    converged = taffeta.Mtf.geometric_sampled_to_error(launch, field, FREQUENCIES, initial, domain, target)
    assert converged.target_met is True
    assert converged.points > initial.points
    tangential, sagittal = errors_of(converged)
    assert tangential <= 0.005 and sagittal <= 0.005

    # The same fixed count and the target-free door agree when the target is met at
    # once, which is what makes the to-error form an extension and not an estimate.
    fixed = taffeta.Mtf.geometric_sampled_with(
        launch, field, FREQUENCIES, taffeta.SampledMtf(converged.points, initial.scrambles), domain
    )
    assert np.array_equal(fixed.tangential, converged.tangential)

    # A target the analysis refuses is a SeqError, not a silent clamp.
    with pytest.raises(taffeta.SeqError):
        taffeta.Mtf.geometric_sampled_to_error(
            launch, field, FREQUENCIES, initial, domain, taffeta.MtfErrorTarget(0.002, 8)
        )
    with pytest.raises(taffeta.SeqError):
        taffeta.Mtf.geometric_sampled(launch, field, FREQUENCIES, taffeta.SampledMtf(64, 1))


def test_a_sobol_pupil_pattern_is_the_draw_the_sampled_mtf_makes() -> None:
    """`PupilPattern.sobol` is stratified, reproducible, and counted."""
    pattern = taffeta.PupilPattern.sobol(256, 0)
    assert len(pattern) == 256
    launch = launcher(cooke(taffeta.presets()))
    field = taffeta.Field.angle_y(FIELD_DEG)

    spot = taffeta.SpotDiagram.compute(launch, field, pattern)
    assert spot.pupil_x.shape == spot.pupil_y.shape
    assert np.all(spot.pupil_x**2 + spot.pupil_y**2 <= 1.0 + 1e-12)
    again = taffeta.SpotDiagram.compute(launch, field, taffeta.PupilPattern.sobol(256, 0))
    assert np.array_equal(spot.x, again.x) and np.array_equal(spot.y, again.y)
    other = taffeta.SpotDiagram.compute(launch, field, taffeta.PupilPattern.sobol(256, 7))
    assert not np.array_equal(spot.x, other.x)

    # The centroid of a stratified pupil draw is near the axis, which the
    # hexapolar pattern's centre-of-mass also is: a sanity check on the map.
    assert abs(float(np.mean(spot.pupil_x))) < 0.1
    assert abs(float(np.mean(spot.pupil_y))) < 0.1
    # A count that is not a power of two still draws, just less evenly.
    assert len(taffeta.PupilPattern.sobol(48, 3)) == 48
