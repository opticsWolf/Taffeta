"""Phase K3 and J4 on a waveguide: a sampled source, error bars, and the settings.

The fixture is `crates/taffeta-waveguide/tests/support/mod.rs`'s expansion plate —
the same one `test_waveguide.py` runs — and the statements here are the Rust
tests' own, reproduced through the binding:

- `tests/sampled_source.rs`'s domains: a disc, a cone and a band sample inside
  themselves, the batch sums to the source's flux, and a rectangle with a
  tabulated spectrum and a back-off lands on the coupling plane;
- its unbiasedness gate: a 512-ray sampled run's map sits within four estimated
  standard errors of a 4 096-ray reference, bin by bin, and every ray's ledger
  closes in both trace modes;
- its uniformity gate: a uniformity stop metric raises the batch count to
  `MIN_UNIFORMITY_BATCHES` and the run then meets a 5 % relative CV target;
- `multi_position_helper_matches_separate_runs_bit_for_bit`: the multi-position
  helper returns exactly what separate runs of the same seed return, scalar and
  polarized.

The two settings J4 folds in are checked on the same fixture: the cutoff policy
moves what is booked when a branch is weak, and the detector's tilt turns the
plane the eye is binned on.
"""

import math

import numpy as np
import pytest

import taffeta

#: The wavelength every study here runs at, nm.
LAMBDA_NM = 532.0
#: The grating period, mm: `λ/Λ = 1.4` and the guided order sits 51° off normal.
PERIOD_MM = 380e-6
#: The plate index of the diffractive studies.
N_PLATE = 1.8
#: The expansion fixture's geometry, mm.
THICKNESS, HALF_WIDTH, IN_X, OUT_FROM, OUT_TO, DETECTOR_Z = 1.0, 12.0, 1.0, 2.0, 12.0, 5.0
#: The out-coupler's order efficiency the fixture runs at.
ETA = 0.25
#: The 3 × 1 eyebox of the Rust K3 tests, mm.
EYE_BINS = (3, 1)
EYE_EXTENT = ((1.0, 11.0), (-2.0, 2.0))
#: The source: a 0.8 mm pupil disc on a 2° cone over a 24 nm band.
PUPIL_MM, CONE_DEG = 0.8, 2.0
BAND_NM = (520.0, 544.0)
#: The reference the maps are judged against, and the run compared with it.
REFERENCE = ("sampled", 1e-9, 16, 256, 4_096)
COMPARISON = ("sampled", 0.05, 8, 64, 512)
#: The cutoff a bias test needs: coarse enough that most branches are below it.
COARSE_CUTOFF = 0.2


def index_material(name: str, index: float) -> taffeta.Material:
    """A non-dispersive material."""
    return taffeta.Material.constant(name, index)


def air() -> taffeta.Material:
    """Air, `n = 1`."""
    return taffeta.Material.constant("air", 1.0)


def expansion_plate(tilt: dict[str, float] | None = None) -> tuple[taffeta.Plate, int]:
    """The 1-D pupil-expansion fixture with a detector at the eye relief."""
    in_coupler = taffeta.GratingSpec(
        taffeta.Aperture.rectangular(0.5, 3.0).decentered(IN_X, 0.0), PERIOD_MM, 0.0, [(1, 1.0)]
    )
    out_coupler = taffeta.GratingSpec(
        taffeta.Aperture.rectangular((OUT_TO - OUT_FROM) / 2.0, 3.0).decentered(
            (OUT_TO + OUT_FROM) / 2.0, 0.0
        ),
        PERIOD_MM,
        0.0,
        [(-1, ETA)],
    )
    plate = (
        taffeta.SlabBuilder(index_material("glass1.8", N_PLATE), air(), THICKNESS)
        .size(HALF_WIDTH, 3.0)
        .region(taffeta.Face.bottom(), in_coupler)
        .region(taffeta.Face.top(), out_coupler)
        .walls(taffeta.EdgeWalls.open())
        .named("slab")
        .build()
    )
    detector = plate.add_detector(
        taffeta.Detector(
            "detector",
            DETECTOR_Z,
            (OUT_TO - OUT_FROM) / 2.0,
            3.0,
            center_x_mm=(OUT_TO + OUT_FROM) / 2.0,
            **(tilt or {}),
        )
    )
    return plate, detector


def stochastic(sequence: taffeta.Sequence | None = None) -> taffeta.StochasticSource:
    """The 5-D continuous source of the Rust K3 tests: disc, cone, band."""
    source = (
        taffeta.StochasticSource((0.0, 0.0, -2.0), (0.0, 0.0, 1.0), LAMBDA_NM)
        .with_pupil(taffeta.PupilDomain.disk(PUPIL_MM))
        .with_field(taffeta.FieldDomain.cone(math.radians(CONE_DEG)))
        .with_wavelength(taffeta.WavelengthDomain.band(*BAND_NM))
    )
    return source if sequence is None else source.with_sequence(sequence)


def eyebox(detector: int) -> taffeta.Eyebox:
    """The 3 × 1 window the Rust K3 tests bin into, as a definition."""
    return taffeta.Eyebox.new(detector, *EYE_BINS, *EYE_EXTENT, 1, 1)


def fixed_target(rows: int) -> taffeta.TargetError:
    """A target no run can meet, so the loop stops on its ray cap at a fixed count."""
    return (
        taffeta.TargetError.sampled(1e-12)
        .with_batch_rays(rows)
        .with_min_batches(4)
        .with_max_rays(rows * 4)
    )


def test_a_stochastic_source_samples_the_domains_it_was_given() -> None:
    """A disc, a cone and a band: the batch lands inside all three, and sums to 2.5."""
    source = (
        taffeta.StochasticSource((0.0, 0.0, -5.0), (0.0, 0.0, 1.0), LAMBDA_NM)
        .with_pupil(taffeta.PupilDomain.disk(2.0))
        .with_field(taffeta.FieldDomain.cone(math.radians(5.0)))
        .with_wavelength(taffeta.WavelengthDomain.band(500.0, 600.0))
        .with_total_flux(2.5)
    )
    assert source.total_flux == pytest.approx(2.5, abs=1e-15)
    assert source.sequence.kind() == "sobol", "a sampled source defaults to Sobol"
    assert source.pupil.kind() == "disk" and source.field.kind() == "cone"
    assert source.wavelength.kind() == "band"
    assert source.origin == (0.0, 0.0, -5.0)

    rays = source.sample_batch(64, 42)
    assert len(rays) == 64
    assert float(np.sum(rays.energy())) == pytest.approx(2.5, abs=1e-12)
    origins = rays.origins()
    assert np.all(origins[:, 0] ** 2 + origins[:, 1] ** 2 <= 4.0 + 1e-12)
    assert np.all(origins[:, 2] == -5.0)
    wavelengths = rays.wavelengths_nm()
    assert np.all(wavelengths >= 500.0) and np.all(wavelengths <= 600.0)
    assert np.all(rays.directions()[:, 2] >= math.cos(math.radians(5.0)) - 1e-12)

    # Stateless and index-based: the same seed is the same batch, and a different
    # one is a different batch.
    again = source.sample_batch(64, 42)
    assert np.array_equal(again.origins(), origins)
    assert np.array_equal(again.wavelengths_nm(), wavelengths)
    assert not np.array_equal(source.sample_batch(64, 43).origins(), origins)

    # The pseudo stream covers the same domains, and its flux is spread the same.
    pseudo = source.with_sequence(taffeta.Sequence.pseudo()).sample_batch(32, 7)
    assert len(pseudo) == 32
    assert float(np.sum(pseudo.energy())) == pytest.approx(2.5, abs=1e-12)
    assert not np.array_equal(pseudo.origins(), source.sample_batch(32, 7).origins())

    # A rectangle pupil and field with a tabulated spectrum, held 1 mm off the
    # coupling plane: `origin + direction` is the point on the face.
    spectrum = taffeta.Spectrum([(480.0, 0.2), (532.0, 1.0), (620.0, 0.1)])
    rectangle = (
        taffeta.StochasticSource((1.0, 2.0, 0.0), (0.0, 0.0, 1.0), LAMBDA_NM)
        .with_pupil(taffeta.PupilDomain.rectangle(1.0, 0.5))
        .with_field(taffeta.FieldDomain.rectangle(math.radians(3.0), math.radians(2.0)))
        .with_wavelength(taffeta.WavelengthDomain.spectrum(spectrum))
        .with_backoff(1.0)
    )
    assert rectangle.wavelength.kind() == "spectrum"
    faces = rectangle.sample_batch(32, 99)
    assert len(faces) == 32
    face = faces.origins() + faces.directions()
    assert np.all(np.abs(face[:, 2]) < 1e-12), "the back-off lands on z = 0"
    assert np.all(np.abs(face[:, 0] - 1.0) <= 1.0 + 1e-12)
    assert np.all(np.abs(face[:, 1] - 2.0) <= 0.5 + 1e-12)
    drawn = faces.wavelengths_nm()
    assert np.all(drawn >= 480.0) and np.all(drawn <= 620.0)


def test_a_source_refuses_a_domain_it_cannot_sample() -> None:
    """A domain outside its measure is a ValueError, and the spectrum's is a CoreError."""
    source = taffeta.StochasticSource((0.0, 0.0, -5.0), (0.0, 0.0, 1.0), LAMBDA_NM)
    with pytest.raises(ValueError):
        source.with_pupil(taffeta.PupilDomain.disk(-1.0))
    with pytest.raises(ValueError):
        source.with_field(taffeta.FieldDomain.cone(math.pi))
    with pytest.raises(ValueError):
        source.with_field(taffeta.FieldDomain.rectangle(math.pi / 2.0, 0.1))
    with pytest.raises(ValueError):
        source.with_wavelength(taffeta.WavelengthDomain.band(600.0, 500.0))
    with pytest.raises(ValueError):
        source.with_wavelength(taffeta.WavelengthDomain.fixed(0.0))
    with pytest.raises(ValueError):
        source.with_total_flux(-1.0)
    with pytest.raises(ValueError):
        source.sample_batch(0, 1)
    with pytest.raises(taffeta.CoreError):
        taffeta.Spectrum([(480.0, 1.0)])
    with pytest.raises(taffeta.CoreError):
        taffeta.Spectrum([(532.0, 1.0), (480.0, 1.0)])
    with pytest.raises(taffeta.CoreError):
        taffeta.Spectrum([(480.0, -1.0), (532.0, 1.0)])


def test_a_spectrum_is_the_density_its_knots_describe() -> None:
    """Normalized, monotone in `u`, and its ends are the knots."""
    spectrum = taffeta.Spectrum([(480.0, 0.2), (532.0, 1.0), (620.0, 0.1)])
    assert len(spectrum) == 3
    assert spectrum.bounds() == (480.0, 620.0)
    assert list(spectrum.wavelengths()) == [480.0, 532.0, 620.0]
    assert list(spectrum.weights()) == [0.2, 1.0, 0.1]
    assert spectrum.pdf(400.0) == 0.0 and spectrum.pdf(700.0) == 0.0
    assert spectrum.pdf(532.0) > spectrum.pdf(600.0), "the peak is at the middle knot"
    # A crude integral over the support is one, since the density is normalized.
    grid = np.linspace(480.0, 620.0, 4001)
    density = np.array([spectrum.pdf(float(nm)) for nm in grid])
    steps = np.diff(grid)
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (density[1:] + density[:-1]) * steps)])
    assert float(cdf[-1]) == pytest.approx(1.0, abs=1e-6)
    # `sample` is that CDF's inverse, which is the whole of what it promises.
    for u in (0.1, 0.25, 0.5, 0.75, 0.9):
        nm = spectrum.sample(u)
        assert float(np.interp(nm, grid, cdf)) == pytest.approx(u, abs=2e-3), f"u = {u}"
    drawn = np.array([spectrum.sample(u) for u in np.linspace(0.0, 1.0, 65)])
    assert np.all(np.diff(drawn) >= 0.0), "the inverse CDF is monotone"
    assert drawn[0] == 480.0 and drawn[-1] == 620.0


def test_a_sampled_run_reports_a_map_and_uniformity_with_error_bars() -> None:
    """The map is the delivered fraction, its error the batch spread, and the bars honest."""
    plate, detector = expansion_plate()
    source = stochastic()
    eye = eyebox(detector)
    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic().with_energy_cutoff(1e-6))

    # The dense reference: 16 scrambles of 256 rays, all the cap allows.
    reference = tracer.trace_to_target_sampled(
        plate,
        source,
        eye,
        taffeta.TargetError.sampled(REFERENCE[1])
        .with_batch_rays(REFERENCE[3])
        .with_min_batches(REFERENCE[2])
        .with_max_rays(REFERENCE[4]),
    )
    assert reference.map.shape == (EYE_BINS[1], EYE_BINS[0])
    assert reference.error.shape == reference.map.shape
    assert reference.relative.shape == reference.map.shape
    assert reference.batches == REFERENCE[2] and reference.rays == REFERENCE[4]
    assert 0.0 < reference.rms < 0.05, f"a 4 096-ray reference sits at {reference.rms:.4f}"
    assert reference.bins >= 2, "the RMS is over the bins that hold the map"

    # Three 512-ray runs against it: two Sobol, one pseudo, all within their bars.
    for run, sequence in enumerate(
        (taffeta.Sequence.sobol(), taffeta.Sequence.sobol(), taffeta.Sequence.pseudo())
    ):
        traced = tracer.trace_to_target_sampled(
            plate,
            source.with_sequence(sequence),
            eye,
            taffeta.TargetError.sampled(COMPARISON[1])
            .with_batch_rays(COMPARISON[3])
            .with_min_batches(COMPARISON[2])
            .with_max_rays(COMPARISON[4]),
        )
        # Unbiased within the estimates: the gap is a draw of the two errors.
        gap = traced.map - reference.map
        spread = np.hypot(traced.error, reference.error)
        z = float(np.max(np.abs(gap) / spread))
        assert z < 4.0, f"run {run} is {z:.2f} standard errors off the reference"
        assert traced.batches == COMPARISON[2] and traced.rays == COMPARISON[4]
        assert traced.pilot_rays == 0, "a deterministic trace trains no guide"
        assert np.all(traced.map >= 0.0) and np.all(traced.error >= 0.0)
        assert np.all(traced.relative >= 0.0)
        assert traced.seconds > 0.0

        # The uniformity figure is the pooled map's, and its bars are the batches'.
        # The estimator pools its own running sum, so recomputing the figures from
        # the reported mean map agrees to the last bit of a different summation
        # order rather than exactly.
        uniformity = traced.uniformity
        assert uniformity.batches == traced.batches
        recomputed = taffeta.Uniformity.of(traced.map)
        assert uniformity.value.min == pytest.approx(recomputed.min, rel=1e-12)
        assert uniformity.value.max == pytest.approx(recomputed.max, rel=1e-12)
        assert uniformity.value.min_over_max == pytest.approx(
            recomputed.min_over_max, rel=1e-12
        )
        assert uniformity.value.nine_point == pytest.approx(recomputed.nine_point, rel=1e-12)
        assert uniformity.value.cv == pytest.approx(recomputed.cv, rel=1e-12)
        assert uniformity.value.occupied == recomputed.occupied
        assert uniformity.value.bins == recomputed.bins
        assert len(traced.per_batch_uniformity) == traced.batches
        for figures in traced.per_batch_uniformity:
            assert 0.0 <= figures.min_over_max <= 1.0
            assert figures.occupied >= 1
            assert figures.bins == EYE_BINS[0] * EYE_BINS[1]
            assert figures.min <= figures.max
        for metric in (
            taffeta.UniformityMetric.min_over_max(),
            taffeta.UniformityMetric.nine_point(),
            taffeta.UniformityMetric.cv(),
        ):
            assert uniformity.absolute_se(metric) >= 0.0
            value = uniformity.metric_value(metric)
            if value > 0.0:
                assert uniformity.relative_se(metric) == pytest.approx(
                    uniformity.absolute_se(metric) / value, rel=1e-12
                )

    # The energy ledger stays exact down to the arithmetic, in both trace modes.
    drawn = source.sample_batch(32, 1234)
    for mode in ("deterministic", "roulette"):
        config = (
            taffeta.TraceConfig.deterministic()
            if mode == "deterministic"
            else taffeta.TraceConfig.roulette(99).with_eyebox(detector)
        ).with_energy_cutoff(1e-4)
        ledger = taffeta.Tracer(config).trace_rays(plate, drawn)
        residual = float(np.max(np.abs(ledger.imbalance)))
        assert ledger.closes(1e-10), f"{mode} residual {residual}"


def test_a_uniformity_target_raises_the_batch_floor_and_meets_it() -> None:
    """A CV target enforces `MIN_UNIFORMITY_BATCHES`, then stops on the jackknife bar."""
    plate, detector = expansion_plate()
    eye = eyebox(detector)
    target = (
        taffeta.TargetError.sampled(0.05)
        .with_batch_rays(64)
        .with_min_batches(4)
        .with_max_rays(4_096)
        .with_stop_metric(taffeta.StopMetric.uniformity_relative(taffeta.UniformityMetric.cv()))
    )
    assert target.min_batches >= taffeta.MIN_UNIFORMITY_BATCHES == 8
    assert target.stop_metric.kind() == "uniformity_relative"
    assert target.stop_metric.metric() == taffeta.UniformityMetric.cv()
    assert target.stop_rule == "estimate"

    traced = taffeta.Tracer(taffeta.TraceConfig.deterministic()).trace_to_target_sampled(
        plate, stochastic(), eye, target
    )
    assert traced.met, f"a 5 % CV target reports {traced.outcome}"
    assert traced.batches >= taffeta.MIN_UNIFORMITY_BATCHES
    assert traced.uniformity.batches == traced.batches
    assert traced.uniformity.relative_se(taffeta.UniformityMetric.cv()) <= 0.05
    assert len(traced.per_batch_uniformity) == traced.batches

    # An absolute metric is the same door on the other unit, and `map_rms` is the
    # default the other tests use.
    absolute = target.with_stop_metric(
        taffeta.StopMetric.uniformity_absolute(taffeta.UniformityMetric.min_over_max())
    )
    assert absolute.stop_metric.kind() == "uniformity_absolute"
    assert absolute.stop_metric.metric() == taffeta.UniformityMetric.min_over_max()
    assert taffeta.StopMetric.map_rms().metric() is None


def test_the_caps_and_the_rules_stop_the_loop_and_say_which() -> None:
    """A target nothing can meet stops on the ray cap; a conservative rule still meets."""
    plate, detector = expansion_plate()
    eye = eyebox(detector)
    source = stochastic()
    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())

    capped = tracer.trace_to_target_sampled(
        plate,
        source,
        eye,
        taffeta.TargetError.sampled(1e-9).with_batch_rays(64).with_min_batches(4).with_max_rays(256),
    )
    assert capped.outcome == "ray_cap" and not capped.met
    assert capped.batches == 4 and capped.rays == 256

    for rule in (taffeta.StopRule.estimate(), taffeta.StopRule.conservative()):
        traced = tracer.trace_to_target_sampled(
            plate,
            source,
            eye,
            taffeta.TargetError.sampled(0.05)
            .with_batch_rays(64)
            .with_min_batches(4)
            .with_max_rays(4_096)
            .with_stop_rule(rule),
        )
        assert traced.met, f"{rule.kind()} reports {traced.outcome}"
        assert 0.0 < traced.rms <= 0.05
    assert taffeta.StopRule.estimate().kind() == "estimate"
    assert taffeta.StopRule.conservative().kind() == "conservative"

    # A target names the setting it cannot use before it traces anything.
    with pytest.raises(ValueError):
        taffeta.TargetError.sampled(0.0).validate()
    with pytest.raises(ValueError):
        taffeta.TargetError.sampled(0.01).with_batch_rays(0).validate()
    with pytest.raises(ValueError):
        taffeta.TargetError.sampled(0.01).with_min_batches(1).validate()
    with pytest.raises(ValueError):
        taffeta.TargetError.sampled(0.01).with_batch_rays(64).with_max_rays(32).validate()
    with pytest.raises(ValueError):
        taffeta.TargetError.sampled(0.01).with_max_time(float("nan"))
    # A Sobol batch must be a power of two, because that is what it stratifies.
    with pytest.raises(ValueError):
        tracer.trace_to_target_sampled(
            plate,
            source,
            eye,
            taffeta.TargetError.sampled(0.05).with_batch_rays(25).with_max_rays(1_000),
        )
    # A window with more than one slot, or one that holds a map, is not a definition.
    multi = taffeta.Eyebox.new(detector, *EYE_BINS, *EYE_EXTENT, 2, 1)
    with pytest.raises(ValueError):
        tracer.trace_to_target_sampled(plate, source, multi, taffeta.TargetError.sampled(0.05))
    filled = eyebox(detector)
    batch = tracer.trace_rays(plate, source.sample_batch(8, 3))
    filled.accumulate_rays(plate, batch)
    with pytest.raises(ValueError):
        tracer.trace_to_target_sampled(plate, source, filled, taffeta.TargetError.sampled(0.05))


def test_positions_are_one_ray_set_binned_into_every_window() -> None:
    """`at_positions` plus the multi-position loop is the separate runs, bit for bit."""
    plate, detector = expansion_plate()
    source = stochastic()
    centres = [(3.0, -0.5), (6.0, 0.0), (9.0, 0.5)]
    windows = taffeta.Eyebox.at_positions(detector, centres, 1.5, 1.5, 2, 2)
    assert len(windows) == len(centres)
    assert all(window.bins == (2, 2) for window in windows)
    assert [window.n_fields for window in windows] == [1, 1, 1]

    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic().with_energy_cutoff(1e-6))
    shared = tracer.trace_sampled_positions(plate, source, windows, 64, 4)
    assert len(shared) == len(windows)
    assert shared[0].map.shape == (2, 2)
    for index, (piece, window) in enumerate(zip(shared, windows)):
        separate = tracer.trace_to_target_sampled(plate, source, window, fixed_target(64))
        assert np.array_equal(piece.map, separate.map), f"position {index} map differs"
        assert piece.rms == separate.rms, f"position {index} rms differs"
        assert piece.uniformity.value == separate.uniformity.value
        assert piece.uniformity.batches == separate.batches == 4
        assert piece.bins == separate.bins
        # The efficiency is the map's own total over the source's flux.
        assert piece.efficiency == pytest.approx(
            float(np.sum(separate.map)) / source.total_flux, rel=1e-15
        )
        assert np.all(piece.error >= 0.0) and np.all(piece.relative >= 0.0)

    # The polarized form agrees the same way, one state carried through.
    state = (0.6, 0.8)
    shared_polarized = tracer.trace_sampled_positions_polarized(
        plate, source, windows, 64, 4, jones=state
    )
    for index, (piece, window) in enumerate(zip(shared_polarized, windows)):
        separate = tracer.trace_to_target_sampled_polarized(
            plate, source, window, fixed_target(64), jones=state
        )
        assert np.array_equal(piece.map, separate.map), f"polarized position {index} differs"
        assert piece.uniformity.value == separate.uniformity.value

    # A position list is not something the engine guesses at.
    with pytest.raises(ValueError):
        tracer.trace_sampled_positions(plate, source, [], 64, 4)
    with pytest.raises(ValueError):
        taffeta.Eyebox.at_positions(detector, [], 1.5, 1.5, 2, 2)
    with pytest.raises(ValueError):
        tracer.trace_sampled_positions(plate, source, windows, 0, 4)
    with pytest.raises(ValueError):
        tracer.trace_sampled_positions(plate, source, windows, 25, 4)


def test_the_cutoff_policy_moves_what_is_booked() -> None:
    """At a coarse cutoff, truncation drops what the roulette keeps — and both close."""
    origins = np.array([[IN_X, 0.0, -0.5]])
    directions = np.array([[0.0, 0.0, 1.0]])
    delivered: dict[str, float] = {}
    for label, policy in (
        ("roulette", taffeta.CutoffPolicy.roulette()),
        ("truncate", taffeta.CutoffPolicy.truncate()),
    ):
        plate, detector = expansion_plate()
        config = (
            taffeta.TraceConfig.roulette(7)
            .with_eyebox(detector)
            .with_energy_cutoff(COARSE_CUTOFF)
            .with_cutoff_policy(policy)
        )
        assert config.cutoff_policy == label
        assert policy.kind() == label
        batch = taffeta.Tracer(config).trace(plate, origins, directions, LAMBDA_NM)
        # The ledger closes whatever the policy does with the weak branches: the
        # survivor is re-weighted, so the estimate stays exact per ray.
        assert batch.closes(1e-12)
        delivered[label] = batch.total_delivered()

    assert delivered["roulette"] > delivered["truncate"], (
        "the roulette keeps the sub-cutoff branches the truncation drops, "
        f"delivering {delivered['roulette']:.4f} against {delivered['truncate']:.4f}"
    )

    # A deterministic trace truncates whatever the policy says, so the setting is
    # carried and ignored rather than refused.
    plate, detector = expansion_plate()
    drawn = taffeta.TraceConfig.deterministic().with_cutoff_policy(taffeta.CutoffPolicy.roulette())
    assert drawn.mode == "deterministic" and drawn.cutoff_policy == "roulette"
    exact = taffeta.Tracer(drawn).trace(plate, origins, directions, LAMBDA_NM)
    plain = taffeta.Tracer(taffeta.TraceConfig.deterministic()).trace(
        plate, origins, directions, LAMBDA_NM
    )
    assert np.array_equal(exact.delivered, plain.delivered)


def test_a_guide_and_a_draw_are_settings_the_tracer_carries() -> None:
    """The J3 options: a proposal on the config, a frozen table on the tracer."""
    plate, detector = expansion_plate()
    source = stochastic()
    eye = eyebox(detector)

    assert taffeta.RouletteSampling.eyebox_aware().kind() == "eyebox_aware"
    assert taffeta.RouletteSampling.plain().kind() == "plain"
    assert taffeta.RouletteSampling.guided().kind() == "guided"
    default = taffeta.TraceConfig.roulette(7).with_eyebox(detector)
    assert default.roulette_sampling == "eyebox_aware"
    guided = default.with_roulette_sampling(taffeta.RouletteSampling.guided())
    assert guided.roulette_sampling == "guided"

    # A table of unknown scores is the ordinary draw: it still converges, which is
    # the J3 property that makes a wrong table a speed problem and not a bias.
    guide = taffeta.RouletteGuide(len(plate))
    guide.set_score(plate.top, "refracted", True, 0.95, 0.3)
    guide.set_score(plate.top, "total_internal_reflection", False, 0.4, 0.0)
    guide.set_order_score(plate.top, -1, "transmit", True, 0.9, 2.0)
    guide.set_order_score(plate.bottom, 1, "transmit", True, 0.9, 0.5)
    with pytest.raises(taffeta.CoreError):
        guide.set_score(plate.top, "diffracted", True, 0.9, 1.0)
    with pytest.raises(taffeta.CoreError):
        guide.set_order_score(plate.top, -1, "sideways", True, 0.9, 1.0)

    reference = taffeta.Tracer(taffeta.TraceConfig.deterministic().with_energy_cutoff(1e-4))
    converged = reference.trace_to_target_sampled(
        plate,
        source,
        eye,
        taffeta.TargetError.sampled(1e-9)
        .with_batch_rays(256)
        .with_min_batches(16)
        .with_max_rays(4_096),
    )
    pooled = np.sum(converged.map)
    assert pooled > 0.0

    drawn = (
        taffeta.TraceConfig.roulette(4242)
        .with_eyebox(detector)
        .with_energy_cutoff(1e-4)
        .with_roulette_sampling(taffeta.RouletteSampling.guided())
    )
    frozen = taffeta.Tracer(drawn).with_guide(taffeta.RouletteGuide(len(plate)))
    traced = frozen.trace_to_target_sampled(
        plate,
        source,
        eye,
        taffeta.TargetError.sampled(0.05)
        .with_batch_rays(64)
        .with_min_batches(8)
        .with_max_rays(1_024),
    )
    assert traced.met and traced.rms <= 0.05
    assert traced.pilot_rays == 0, "a supplied table skips the pilot pass"
    assert float(np.sum(traced.map)) == pytest.approx(pooled, rel=0.25)

    # Without a table the same settings train one, and say how many rays it cost.
    piloted = taffeta.Tracer(drawn).trace_to_target_sampled(
        plate,
        source,
        eye,
        taffeta.TargetError.sampled(0.05)
        .with_batch_rays(64)
        .with_min_batches(8)
        .with_max_rays(2_048),
    )
    assert piloted.pilot_rays > 0
    assert piloted.rays > piloted.batches * 64, "the pilot counts toward the rays it spent"

    # `plain` drops the look-ahead, so at the same ray count and seed it is the
    # noisier of the two draws: that is what the eyebox-aware proposal buys.
    budget = (
        taffeta.TargetError.sampled(1e-9)
        .with_batch_rays(256)
        .with_min_batches(8)
        .with_max_rays(2_048)
    )
    aware = taffeta.Tracer(
        drawn.with_roulette_sampling(taffeta.RouletteSampling.eyebox_aware())
    ).trace_to_target_sampled(plate, source, eye, budget)
    plain = taffeta.Tracer(
        drawn.with_roulette_sampling(taffeta.RouletteSampling.plain())
    ).trace_to_target_sampled(plate, source, eye, budget)
    assert plain.rays == aware.rays == 2_048
    assert plain.rms > aware.rms, (
        f"the plain draw estimates {100.0 * plain.rms:.2f} % against "
        f"the eyebox-aware {100.0 * aware.rms:.2f} % at equal rays"
    )


def test_a_detector_carries_the_tilt_of_the_plane_it_is() -> None:
    """A tilted plane is where the tilt says: a turned window catches nothing."""
    flat = taffeta.Detector("eye", DETECTOR_Z, 5.0, 3.0, center_x_mm=7.0)
    assert flat.tilt_deg == (0.0, 0.0, 0.0)
    turned = taffeta.Detector("eye", DETECTOR_Z, 5.0, 3.0, center_x_mm=7.0, tilt_z_deg=90.0)
    assert turned.tilt_deg == (0.0, 0.0, 90.0)
    assert "tilted" in repr(turned) and "tilted" not in repr(flat)

    origins = np.array([[IN_X, 0.0, -0.5]])
    directions = np.array([[0.0, 0.0, 1.0]])
    config = taffeta.TraceConfig.deterministic().with_energy_cutoff(1e-6)
    delivered: dict[str, float] = {}
    escaped: dict[str, float] = {}
    for label, tilt in (("flat", None), ("turned", {"tilt_z_deg": 90.0}), ("leaned", {"tilt_y_deg": 45.0})):
        plate, detector = expansion_plate(tilt)
        batch = taffeta.Tracer(config).trace(plate, origins, directions, LAMBDA_NM)
        assert batch.closes(1e-12)
        delivered[label] = batch.total_delivered()
        escaped[label] = batch.total_escaped()

    # A window turned a quarter about its own normal no longer covers the light.
    assert delivered["turned"] == pytest.approx(0.0, abs=1e-15)
    assert escaped["turned"] == pytest.approx(1.0, abs=1e-15)
    # A plane leaned 45° about y meets the guided beam inside the slab, so it
    # catches light the flat plane at the eye relief never sees.
    assert delivered["leaned"] > delivered["flat"]
    assert delivered["flat"] == pytest.approx(0.683594, rel=1e-6)
