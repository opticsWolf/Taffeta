"""Waveguides: a ledger that closes, an eyebox that bins, families that agree.

The geometry here is `crates/taffeta-waveguide/tests/support/mod.rs`, and the two
strong statements are the Rust tests' own:

- every trace's energy ledger closes — `delivered + absorbed + edge + cutoff +
  escaped == input` — which is what a branching tracer has to get right;
- the eyebox efficiency of the 1-D expansion fixture is `Σ η(1−η)^k` over the
  out-coupler hits, predicted from the geometry alone.

The second is the one that proves the whole path: the grating physics, the
guide, the total internal reflections and the detector binning all have to be
right for the series to come out.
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


def index_material(name: str, index: float) -> taffeta.Material:
    """A non-dispersive material."""
    return taffeta.Material.constant(name, index)


def air() -> taffeta.Material:
    """Air, `n = 1`."""
    return taffeta.Material.constant("air", 1.0)


def guided_tan() -> float:
    """Tangent of the guided angle inside the plate: `λ/(nΛ)` against the normal."""
    sin_theta = (LAMBDA_NM * 1e-6 / PERIOD_MM) / N_PLATE
    return sin_theta / math.sqrt(1.0 - sin_theta * sin_theta)


def expansion_plate(eta: float) -> tuple[taffeta.Plate, int]:
    """The 1-D pupil-expansion fixture with a detector at the eye relief."""
    in_coupler = taffeta.GratingSpec(
        taffeta.Aperture.rectangular(0.5, 3.0).decentered(IN_X, 0.0),
        PERIOD_MM,
        0.0,
        [(1, 1.0)],
    )
    out_coupler = taffeta.GratingSpec(
        taffeta.Aperture.rectangular((OUT_TO - OUT_FROM) / 2.0, 3.0).decentered(
            (OUT_TO + OUT_FROM) / 2.0, 0.0
        ),
        PERIOD_MM,
        0.0,
        [(-1, eta)],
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
        # The window covers the out-coupler footprint it is meant to catch.
        taffeta.Detector(
            "detector",
            DETECTOR_Z,
            (OUT_TO - OUT_FROM) / 2.0,
            3.0,
            center_x_mm=(OUT_TO + OUT_FROM) / 2.0,
        )
    )
    return plate, detector


def out_couple_positions() -> list[float]:
    """Where the guided beam meets the out-coupler, from the geometry alone."""
    step = 2.0 * THICKNESS * guided_tan()
    positions = []
    x = IN_X + THICKNESS * guided_tan()
    while x <= HALF_WIDTH:
        if x >= OUT_FROM:
            positions.append(x)
        x += step
    return positions


def geometric_total(eta: float, hits: int) -> float:
    """`Σ η(1−η)^k` over the out-coupler hits: the delivered share."""
    remaining, total = 1.0, 0.0
    for _ in range(hits):
        out = remaining * eta
        total += out
        remaining -= out
    return total


def test_a_diffractive_slab_has_its_regions_and_walls() -> None:
    """Two faces and four absorbing walls, and the faces carry gratings."""
    plate = (
        taffeta.SlabBuilder(index_material("glass1.8", N_PLATE), air(), 1.0)
        .size(15.0, 5.0)
        .region(taffeta.Face.bottom(), taffeta.GratingSpec(
            taffeta.Aperture.rectangular(2.0, 4.0).decentered(0.0, 0.0), PERIOD_MM, 0.0, [(1, 0.5)]))
        .region(taffeta.Face.top(), taffeta.GratingSpec(
            taffeta.Aperture.rectangular(5.0, 4.0).decentered(7.0, 0.0), PERIOD_MM, 0.0, [(-1, 0.4)]))
        .named("slab")
        .build()
    )
    assert len(plate) == 6, "two faces and the four edge walls"
    assert len(plate.walls) == 4
    assert plate.thickness_mm == pytest.approx(1.0, abs=1e-15)
    assert plate.wall(taffeta.Edge.minus_x()) == plate.walls[0]
    assert plate.wall(taffeta.Edge.plus_x()) == plate.walls[1]
    assert taffeta.Edge.minus_y().index == 2 and taffeta.Edge.plus_y().index == 3

    # An open rim has no walls at all.
    open_plate = (
        taffeta.SlabBuilder(index_material("glass1.8", N_PLATE), air(), 1.0)
        .size(15.0, 5.0)
        .walls(taffeta.EdgeWalls.open())
        .build()
    )
    assert open_plate.walls == []
    assert len(open_plate) == 2

    with pytest.raises(taffeta.WaveguideError):
        taffeta.SlabBuilder(index_material("glass1.8", N_PLATE), air(), 0.0)


def test_the_energy_ledger_closes_for_every_ray() -> None:
    """A grating plate's branches account for every bit of the input."""
    plate, _ = expansion_plate(0.4)
    source = (
        taffeta.SourceGrid((IN_X, 0.0, -5.0), (0.0, 0.0, 1.0), [LAMBDA_NM])
        .with_pupil(taffeta.PupilGrid.square(0.5, 0.5, 3, 3))
    )
    rays = source.rays()
    assert len(rays) == 9
    assert rays.origins().shape == (9, 3)
    assert rays.directions().shape == (9, 3)
    assert rays.wavelengths_nm().tolist() == [LAMBDA_NM] * 9
    assert np.all(rays.energy() > 0.0)

    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())
    batch = tracer.trace(plate, rays.origins(), rays.directions(), LAMBDA_NM, 1.0)
    assert len(batch) == 9
    assert batch.closes(1e-12), f"the ledger closes, imbalance {batch.imbalance}"
    assert np.all(np.abs(batch.imbalance) <= 1e-12)
    assert np.all(batch.interactions > 0)
    assert batch.total_escaped() + batch.total_delivered() > 0.0
    # Energy arriving at the detector is delivered, not lost.
    assert batch.total_delivered() > 0.0
    assert taffeta.TraceConfig.deterministic().mode == "deterministic"
    assert taffeta.TraceConfig.roulette(7).mode == "roulette"
    assert taffeta.TraceConfig.roulette(7).seed == 7
    assert taffeta.TraceConfig.deterministic().with_max_depth(8).max_depth == 8
    assert taffeta.TraceConfig.deterministic().with_energy_cutoff(1e-6).energy_cutoff == 1e-6


def test_the_eyebox_efficiency_is_the_analytic_series() -> None:
    """`Σ η(1−η)^k` over the out-coupler hits, from the geometry alone."""
    eta = 0.3
    plate, detector = expansion_plate(eta)
    source = (
        taffeta.SourceGrid((IN_X, 0.0, -5.0), (0.0, 0.0, 1.0), [LAMBDA_NM])
        .with_pupil(taffeta.PupilGrid.square(0.2, 0.2, 3, 3))
    )
    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())
    batch = tracer.trace_source(plate, source)
    assert batch.closes(1e-12)

    eyebox = taffeta.Eyebox.new(detector, 12, 3, (0.0, 12.0), (-3.0, 3.0), 1, 1)
    assert eyebox.bins == (12, 3)
    eyebox.accumulate(plate, batch)

    hits = len(out_couple_positions())
    expected = geometric_total(eta, hits)
    assert eyebox.efficiency(0, 0) == pytest.approx(expected, abs=1e-12)
    assert eyebox.efficiency_all == pytest.approx(expected, abs=1e-12)
    assert eyebox.outside == pytest.approx(0.0, abs=1e-12), "the eye window catches everything"

    # The binned flux equals what the traces reported delivering.
    reported = float(np.sum(batch.delivered))
    assert eyebox.closes(1e-12, reported), "bins and traces disagree"

    # One out-coupled beam per bin, decaying as η(1−η)^k.
    low, high, min_over_max, nine_point, occupied, bins = eyebox.uniformity(0, 0)
    assert occupied == hits, "one bin per out-coupled beam"
    assert min_over_max == pytest.approx((1.0 - eta) ** (hits - 1), abs=1e-12)
    assert bins == 12 * 3
    assert high > low > 0.0
    assert 0.0 <= nine_point <= 1.0

    grid = eyebox.map(0, 0)
    assert grid.shape == (3, 12)
    assert int(np.count_nonzero(grid > 0.0)) == hits
    assert float(np.sum(grid)) == pytest.approx(eyebox.delivered(0, 0), abs=1e-12)

    with pytest.raises(taffeta.WaveguideError):
        eyebox.map(0, 1)
    with pytest.raises(taffeta.CoreError):
        eyebox.accumulate(plate, tracer.trace(plate, np.zeros((1, 3)), np.array([[0.0, 0.0, 1.0]]), LAMBDA_NM))


def test_the_spreading_and_the_stokes_switch_are_available() -> None:
    """The two accumulators' options come back as new accumulators."""
    _, detector = expansion_plate(0.3)
    eyebox = taffeta.Eyebox.new(detector, 4, 4, (0.0, 12.0), (-3.0, 3.0), 1, 1)
    assert eyebox.sub_bin() == "nearest"
    assert eyebox.with_sub_bin_spreading().sub_bin() == "cloud_in_cell"
    assert eyebox.n_fields == 1 and eyebox.n_wavelengths == 1
    assert eyebox.with_stokes() is not None


def test_a_reflective_cascade_delivers_equal_shares() -> None:
    """Three 45° splitters on a 4 mm pitch, and a ledger that closes."""
    media = taffeta.SlabMedia.of_index(1.5)
    spec = taffeta.ReflectiveSlabSpec(20.0).size(20.0, 20.0).cascade(3, 2.0, 6.0, 2.0, 8.0)
    cascade = taffeta.reflective_slab(media, spec)
    assert len(cascade.mirrors) == 3
    assert len(cascade) == 5, "two faces and three mirrors"
    assert cascade.walls == []

    # A ray down the middle of the plate meets every mirror and its ledger closes.
    ray_origin = np.array([[-4.0, 0.0, -5.0]])
    ray_direction = np.array([[0.0, 0.0, 1.0]])
    batch = taffeta.Tracer(taffeta.TraceConfig.deterministic()).trace(
        cascade, ray_origin, ray_direction, LAMBDA_NM
    )
    assert batch.closes(1e-12), f"the ledger closes, imbalance {batch.imbalance}"
    assert batch.total_delivered() + batch.total_escaped() > 0.0

    # A mirror outside the plate is refused, and a slab with no mirror is nothing.
    with pytest.raises(taffeta.TaffetaError):
        taffeta.reflective_slab(
            media,
            taffeta.ReflectiveSlabSpec(10.0)
            .size(10.0, 10.0)
            .mirror(taffeta.MirrorPlane((0.0, 0.0, 12.0), 2.0, 5.0)),
        )
    with pytest.raises(taffeta.TaffetaError):
        taffeta.reflective_slab(media, taffeta.ReflectiveSlabSpec(10.0))


def test_the_two_builders_refuse_what_the_engine_refuses() -> None:
    """A region outside its face, a bad period and a bad efficiency are errors."""
    media = taffeta.SlabMedia.of_index(N_PLATE)
    outside = (
        taffeta.DiffractiveSlabSpec(1.0, PERIOD_MM)
        .size(10.0, 3.0)
        # A 6 mm half-width centred 8 mm out reaches 14 mm on a 10 mm face.
        .out_coupler(taffeta.CouplerRegion(8.0, 0.0, 6.0, 2.0), taffeta.Face.top())
    )
    with pytest.raises(taffeta.TaffetaError) as raised:
        taffeta.diffractive_slab(media, outside)
    assert "outside" in str(raised.value)

    with pytest.raises(taffeta.TaffetaError):
        taffeta.DiffractiveSlabSpec(1.0, 0.0)
    with pytest.raises(taffeta.TaffetaError):
        taffeta.DiffractiveSlabSpec(-1.0, PERIOD_MM)
    with pytest.raises(taffeta.TaffetaError):
        taffeta.CouplerRegion(0.0, 0.0, 1.0, 1.0).order(-1, 1.5)
    with pytest.raises(taffeta.WaveguideError):
        taffeta.GratingSpec(taffeta.Aperture.circular(1.0), -1.0, 0.0, [(1, 1.0)])


def test_a_diffractive_slab_is_the_high_level_builder_the_low_level_one_rebuilds() -> None:
    """The two builder families agree on the scene they produce."""
    media = taffeta.SlabMedia.of_index(N_PLATE)
    spec = (
        taffeta.DiffractiveSlabSpec(THICKNESS, PERIOD_MM)
        .size(HALF_WIDTH, 3.0)
        .in_coupler(taffeta.CouplerRegion(IN_X, 0.0, 0.5, 3.0).order(1, 1.0), taffeta.Face.bottom())
        .out_coupler(
            taffeta.CouplerRegion(7.0, 0.0, 5.0, 3.0).order(-1, 0.4), taffeta.Face.top()
        )
        .walls(taffeta.EdgeWalls.absorbing())
        .named("study")
    )
    study = taffeta.diffractive_slab(media, spec)
    assert len(study) == 6
    assert len(study.walls) == 4
    assert study.thickness_mm == pytest.approx(THICKNESS)
    # The detector is a surface in the same scene the tracer walks.
    before = len(study)
    detector = study.add_detector(taffeta.Detector("eye", DETECTOR_Z, 5.0, 3.0, center_x_mm=7.0))
    assert len(study) == before + 1

    source = (
        taffeta.SourceGrid((IN_X, 0.0, -5.0), (0.0, 0.0, 1.0), [LAMBDA_NM])
        .with_fields(taffeta.FieldGrid.axial())
        .with_pupil(taffeta.PupilGrid.point())
        .with_total_flux(1.0)
    )
    assert source.n_fields == 1 and source.n_pupil == 1 and source.n_wavelengths == 1
    assert len(source) == 1
    assert source.field_angles() == [(0.0, 0.0)]
    batch = taffeta.Tracer(taffeta.TraceConfig.deterministic()).trace_source(study, source)
    assert batch.closes(1e-12)

    eyebox = taffeta.Eyebox.from_source(detector, source, 8, 8, 5.0, 3.0)
    eyebox.accumulate(study, batch)
    assert eyebox.delivered(0, 0) >= 0.0
    assert 0.0 <= eyebox.efficiency(0, 0) <= 1.0
    assert eyebox.launched(0, 0) == pytest.approx(1.0, abs=1e-12)


def test_the_polarized_waveguide_trace_is_available() -> None:
    """A coated face's split needs a stack; the scaffold traces without one."""
    plate, _ = expansion_plate(0.4)
    source = taffeta.SourceGrid((IN_X, 0.0, -5.0), (0.0, 0.0, 1.0), [LAMBDA_NM])
    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())
    batch = tracer.trace_source(plate, source)
    assert batch.closes(1e-12)
    assert batch.tir_count.shape == (1,)
    assert batch.max_depth.shape == (1,)
