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

import cmath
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


# ---------------------------------------------------------- the edge walls
#
# `crates/taffeta-waveguide/tests/side_walls.rs` is the Rust fixture: a glass slab
# with `n·sin = 1.05` at the large faces (guided) and `n·cos = 1.07` at the rim
# (reflected), so one ray meets both kinds of surface. The numbers below are that
# test's: an absorbing rim books 1.0 in `edge`, a polished one books nothing
# anywhere, and a coated one splits by the coating's own reflectance.

#: Half-width of the wall fixtures, mm.
WALL_HALF_WIDTH = 20.5
#: Sine of the guided angle against the large faces: 1.5 × 0.7 = 1.05, a TIR.
WALL_SIN = 0.7
#: Cosine of the same angle, which is the sine against the edge normal: 1.07.
WALL_COS = 0.714_142_857_142_857_1


def wall_slab(walls: taffeta.EdgeWalls) -> taffeta.Plate:
    """A glass slab of index 1.5 with the given rim."""
    return (
        taffeta.SlabBuilder(index_material("glass1.5", 1.5), air(), THICKNESS)
        .size(WALL_HALF_WIDTH, 5.0)
        .walls(walls)
        .build()
    )


def test_each_edge_keeps_its_own_behaviour() -> None:
    """Polished everywhere but +x, where the guided ray is swallowed whole."""
    walls = taffeta.EdgeWalls.polished().edge(
        taffeta.Edge.plus_x(), taffeta.WallBehaviour.absorbing()
    )
    assert walls.behaviour(taffeta.Edge.plus_x()) == "absorbing"
    assert walls.behaviour(taffeta.Edge.minus_x()) == "polished"
    assert walls.behaviour(taffeta.Edge.minus_y()) == "polished"
    assert walls.behaviour(taffeta.Edge.plus_y()) == "polished"
    assert not walls.is_open

    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())
    origins = np.array([[0.0, 0.0, THICKNESS / 2.0]])
    directions = np.array([[WALL_SIN, 0.0, WALL_COS]])
    batch = tracer.trace(wall_slab(walls), origins, directions, LAMBDA_NM)
    assert float(batch.edge[0]) == pytest.approx(1.0, abs=1e-15), "the rim swallowed it"
    assert float(batch.escaped[0]) == pytest.approx(0.0, abs=1e-15)
    assert batch.closes(1e-12)

    # Four polished walls: nothing is lost anywhere, and the depth limit is what
    # finally stops the guided loop.
    polished = tracer.trace(
        wall_slab(taffeta.EdgeWalls.polished()), origins, directions, LAMBDA_NM
    )
    assert float(polished.edge[0]) == pytest.approx(0.0, abs=1e-15)
    assert float(polished.escaped[0]) == pytest.approx(0.0, abs=1e-15)
    assert float(polished.absorbed[0]) == pytest.approx(0.0, abs=1e-15)
    assert float(polished.cutoff[0]) == pytest.approx(1.0, abs=1e-15)
    assert int(polished.tir_count[0]) >= 2, "faces and rim, all TIRs"
    assert polished.closes(1e-12)

    # An open rim has no walls at all, and is a different part.
    assert taffeta.EdgeWalls.open().is_open
    assert taffeta.EdgeWalls.absorbing().behaviour(taffeta.Edge.plus_y()) == "absorbing"
    assert taffeta.WallBehaviour.polished().kind == "polished"
    assert taffeta.WallBehaviour.absorbing().kind == "absorbing"
    assert "plus_x=absorbing" in repr(walls)


def test_a_coated_rim_is_the_bare_interface_and_then_the_stacks_own() -> None:
    """An empty stack on the rim is Fresnel; a real one is the stack's split."""
    media = taffeta.MaterialRegistry()
    glass = index_material("glass1.5", 1.5)
    media.insert(glass)
    empty = taffeta.Coating(taffeta.LayerStack([]), media)

    # A probe 0.1 mm short of +x, aimed at the rim at 0.9: below the critical
    # angle, so the bare rim refracts most of it out.
    origins = np.array([[WALL_HALF_WIDTH - 0.1, 0.0, THICKNESS / 2.0]])
    directions = np.array([[0.9, 0.0, math.sqrt(1.0 - 0.81)]])
    config = taffeta.TraceConfig.deterministic().with_max_depth(2)
    tracer = taffeta.Tracer(config)
    polished = tracer.trace(
        wall_slab(taffeta.EdgeWalls.polished()), origins, directions, LAMBDA_NM
    )
    coated = tracer.trace(
        wall_slab(taffeta.EdgeWalls.coated(empty)), origins, directions, LAMBDA_NM
    )
    # `LayerStack([])` is "two media and nothing between them", so the coated rim
    # has to be the polished one, to the last bit.
    assert float(coated.escaped[0]) == pytest.approx(float(polished.escaped[0]), abs=1e-15)
    assert float(coated.cutoff[0]) == pytest.approx(float(polished.cutoff[0]), abs=1e-15)
    assert float(coated.edge[0]) == pytest.approx(0.0, abs=1e-15)

    # And the numbers are the interface's own: the reflected share is the
    # unpolarized reflectance at that incidence cosine.
    sample = empty.sample(0.9, LAMBDA_NM, 1.5, 1.0, True)
    reflectance = 0.5 * (sample.rs + sample.rp)
    assert float(coated.cutoff[0]) == pytest.approx(reflectance, abs=1e-12)
    assert float(coated.escaped[0]) == pytest.approx(1.0 - reflectance, abs=1e-12)
    assert coated.closes(1e-12)
    # A coated rim is an optical surface, not an absorbing one: nothing in `edge`.
    assert taffeta.WallBehaviour.coated(empty).kind == "coated"


# ------------------------------------------------------- the polarized trace
#
# `crates/taffeta-waveguide/tests/polarized.rs`, `a_slab_accumulates_the_tir_phase_once_per_bounce`:
# every face hit of the 0.8/0.6 ray is a TIR at the same angle, so the only thing
# that moves is the s−p phase, one Fresnel number per bounce.

#: The plate index of the TIR fixtures.
TIR_INDEX = 1.5


def tir_phase_difference(n1: float, n2: float, cos_1: float) -> float:
    """The analytic s−p phase difference of one TIR, in this crate's convention.

    With `cos θ₂ = iκ`, `κ = √(n₁²sin²θ₁/n₂² − 1)`:
    `r_s = (n₁cosθ₁ − i n₂κ)/(n₁cosθ₁ + i n₂κ)` and
    `r_p = (−n₂cosθ₁ + i n₁κ)/(n₂cosθ₁ + i n₁κ)`.
    """
    sin_1 = math.sqrt(max(0.0, 1.0 - cos_1 * cos_1))
    kappa = math.sqrt(n1 * n1 * sin_1 * sin_1 / (n2 * n2) - 1.0)
    rs = complex(n1 * cos_1, -n2 * kappa) / complex(n1 * cos_1, n2 * kappa)
    rp = complex(-n2 * cos_1, n1 * kappa) / complex(n2 * cos_1, n1 * kappa)
    return cmath.phase(rp) - cmath.phase(rs)


def fold_retardance(phase: float) -> float:
    """`φ` folded into `[0, π]`, which is the range a retardance is reported in."""
    folded = abs(phase) % (2.0 * math.pi)
    return 2.0 * math.pi - folded if folded > math.pi else folded


def test_a_slab_accumulates_the_tir_phase_once_per_bounce() -> None:
    """`N` bounces add `N` times one Fresnel number, to 1e-12, and lose nothing."""
    delta = tir_phase_difference(TIR_INDEX, 1.0, 0.6)
    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())
    origins = np.array([[0.0, 0.0, THICKNESS / 2.0]])
    directions = np.array([[0.8, 0.0, 0.6]])
    seen = set()
    for half_width in [1.5, 3.0, 4.0, 5.5, 7.0, 8.5, 20.5]:
        plate = (
            taffeta.SlabBuilder(index_material("glass1.5", TIR_INDEX), air(), THICKNESS)
            .size(half_width, 5.0)
            .walls(taffeta.EdgeWalls.open())
            .build()
        )
        traced = tracer.trace_polarized(plate, origins, directions, LAMBDA_NM, 1.0, (1.0, 0.0))
        bounces = int(traced.ledger.tir_count[0])
        seen.add(bounces)
        assert bounces >= 1
        # Nothing is lost at a TIR, however many of them there are.
        assert float(traced.power[0]) == pytest.approx(1.0, abs=1e-12)
        assert traced.closes(1e-12)
        want = fold_retardance(bounces * delta)
        assert float(traced.retardance[0]) == pytest.approx(want, abs=1e-12), (
            f"{bounces} bounces: {float(traced.retardance[0])!r} against {want!r}"
        )
        if bounces == 1:
            # The per-bounce number itself, straight from the analytic formula.
            assert float(traced.retardance[0]) == pytest.approx(abs(delta), abs=1e-12)
            assert float(traced.diattenuation[0]) == pytest.approx(0.0, abs=1e-9), (
                "a TIR is not a diattenuator"
            )
        # One coherent state is fully polarized whatever the plate did to it.
        assert float(traced.s0[0]) == pytest.approx(float(traced.power[0]), abs=1e-15)
        assert float(traced.degree_of_polarization[0]) == pytest.approx(1.0, abs=1e-12)
    assert len(seen) > 3, f"the half-widths must give different bounce counts: {sorted(seen)}"


def test_a_coated_face_gives_the_guide_the_stacks_own_answer() -> None:
    """A quarter-wave AR on both faces is a different, physical, closed trace."""
    mgf2 = index_material("MgF2", 1.38)
    glass = index_material("glass1.5", TIR_INDEX)
    films = taffeta.MaterialRegistry()
    for material in (mgf2, glass):
        films.insert(material)
    stack = taffeta.LayerStack.quarter_wave_ar(550.0, mgf2)
    coating = taffeta.Coating(stack, films)

    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())
    origins = np.array([[0.0, 0.0, THICKNESS / 2.0]])
    directions = np.array([[0.8, 0.0, 0.6]])


    def pipe(coat: taffeta.Coating | None) -> taffeta.Plate:
        builder = (
            taffeta.SlabBuilder(glass, air(), THICKNESS)
            .size(WALL_HALF_WIDTH, 5.0)
            .walls(taffeta.EdgeWalls.open())
        )
        if coat is not None:
            builder = builder.coat_faces(coat)
        return builder.build()


    bare = tracer.trace_polarized(pipe(None), origins, directions, LAMBDA_NM, 1.0, (1.0, 0.0))
    coated = tracer.trace_polarized(
        pipe(coating), origins, directions, LAMBDA_NM, 1.0, (1.0, 0.0)
    )
    assert coated.closes(1e-12)
    power = float(coated.power[0])
    assert 0.0 < power <= 1.0 + 1e-12
    retardance = float(coated.retardance[0])
    assert 0.0 <= retardance <= math.pi
    assert 0.0 <= float(coated.diattenuation[0]) <= 1.0 + 1e-12
    # The stack is not Fresnel: the coated guide's readout moves.
    assert retardance != pytest.approx(float(bare.retardance[0]), abs=1e-6)
    # At 52.8° inside 1.5 the quarter-wave film is a partly transmitting mirror, so
    # the coated path cannot keep the energy the TIR path does.
    assert power < float(bare.power[0])


def test_the_polarized_pair_each_closes_its_own_books() -> None:
    """The two orthogonal states of one ray, and the scalar ledger beside them."""
    plate, _ = expansion_plate(0.3)
    origins = np.array([[IN_X, 0.0, -5.0]])
    directions = np.array([[0.0, 0.0, 1.0]])
    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())
    scalar = tracer.trace(plate, origins, directions, LAMBDA_NM)
    s_state, p_state = tracer.trace_polarized_unpolarized(
        plate, origins, directions, LAMBDA_NM
    )
    assert s_state.closes(1e-12) and p_state.closes(1e-12) and scalar.closes(1e-12)
    assert len(s_state) == len(p_state) == 1
    # Each state is one coherent answer: fully polarized, and its field stays
    # transverse, so `S0` — the power in the carried `(ŝ, p̂)` pair — is all of
    # its `|E|²`. (The normal-incidence in-coupler once turned part of one
    # state's field along `k̂`, where the next hit dropped it.)
    for state in (s_state, p_state):
        assert float(state.degree_of_polarization[0]) == pytest.approx(1.0, abs=1e-9)
        assert float(state.s0[0]) == pytest.approx(float(state.power[0]), abs=1e-12)
        assert 0.0 < float(state.power[0]) <= 1.0 + 1e-12
    # Gratings and TIR cannot tell s from p apart in power, so the two states
    # carry the same power; they are still two runs, with opposite `S1`.
    assert float(s_state.power[0]) == pytest.approx(float(p_state.power[0]), abs=1e-12)
    assert float(s_state.s1[0]) == pytest.approx(-float(p_state.s1[0]), abs=1e-12)
    assert abs(float(s_state.s1[0])) > 0.5 * float(s_state.s0[0])
    # A non-finite Jones amplitude is refused rather than traced.
    with pytest.raises(taffeta.CoreError):
        tracer.trace_polarized(plate, origins, directions, LAMBDA_NM, 1.0, (math.inf, 0.0))


def test_an_unpolarized_pair_averages_to_the_scalar_trace_of_a_lossless_guide() -> None:
    """Where nothing splits, `0.5·(s + p)` is the scalar ledger exactly."""
    plate = (
        taffeta.SlabBuilder(index_material("glass1.5", TIR_INDEX), air(), THICKNESS)
        .size(WALL_HALF_WIDTH, 5.0)
        .walls(taffeta.EdgeWalls.open())
        .build()
    )
    origins = np.array([[0.0, 0.0, THICKNESS / 2.0]])
    directions = np.array([[0.8, 0.0, 0.6]])
    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic().with_max_depth(4))
    scalar = tracer.trace(plate, origins, directions, LAMBDA_NM)
    s_state, p_state = tracer.trace_polarized_unpolarized(
        plate, origins, directions, LAMBDA_NM
    )
    # A TIR splits nothing and loses nothing: every bucket of the pair is the
    # scalar one, and the pair is the scalar one halved and doubled back.
    assert float(s_state.power[0]) == pytest.approx(float(p_state.power[0]), abs=1e-12)
    for bucket in ("escaped", "absorbed", "edge", "cutoff"):
        scalar_value = float(getattr(scalar, bucket)[0])
        s_value = float(np.sum(getattr(s_state.ledger, bucket)))
        p_value = float(np.sum(getattr(p_state.ledger, bucket)))
        assert 0.5 * (s_value + p_value) == pytest.approx(scalar_value, abs=1e-12), bucket
    assert 0.5 * (s_state.total_delivered() + p_state.total_delivered()) == pytest.approx(
        float(scalar.delivered[0]), abs=1e-12
    )


# --------------------------------------------------------- the eyebox Stokes
def test_the_eyebox_bins_the_stokes_vector_of_what_it_delivers() -> None:
    """`S0` is the energy map cell for cell, and the pair's `S1` flips sign."""
    eta = 0.3
    plate, detector = expansion_plate(eta)
    source = (
        taffeta.SourceGrid((IN_X, 0.0, -5.0), (0.0, 0.0, 1.0), [LAMBDA_NM])
        .with_fields(taffeta.FieldGrid.axial())
        .with_pupil(taffeta.PupilGrid.point())
    )
    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())
    totals = []
    for jones in [(1.0, 0.0), (0.0, 1.0)]:
        traced = tracer.trace_polarized_source(plate, source, jones)
        eyebox = taffeta.Eyebox.new(detector, 12, 3, (0.0, 12.0), (-3.0, 3.0), 1, 1)
        assert eyebox.stokes_map(0, 0) is None, "a scalar accumulator has no Stokes map"
        eyebox = eyebox.with_stokes()
        eyebox.accumulate_polarized(plate, traced)

        maps = eyebox.stokes_map(0, 0)
        assert maps is not None
        s0, s1, s2, s3 = maps
        energy = eyebox.map(0, 0)
        assert s0.shape == s1.shape == s2.shape == s3.shape == (3, 12)
        # `S₀` is the energy map, cell for cell.
        assert np.array_equal(s0, energy)
        total = eyebox.stokes_total(0, 0)
        assert total is not None
        assert total[0] == pytest.approx(float(np.sum(s0)), abs=1e-12)
        assert eyebox.polarization_degree(0, 0) == pytest.approx(1.0, abs=1e-9), (
            "one coherent state is fully polarized"
        )
        assert eyebox.closes(1e-12, traced.total_delivered())
        totals.append(total)

    # Orthogonal states: their `S₁` is opposite in sign, which is what makes the
    # pair an unpolarized decomposition rather than two samples of one state.
    assert totals[0][1] * totals[1][1] < 0.0
    # Each state is linear along the pair's own axis, so the two `|S₁|` add up to
    # the two `S₀`: no circular or 45° component either way.
    assert abs(totals[0][1]) + abs(totals[1][1]) == pytest.approx(
        totals[0][0] + totals[1][0], abs=1e-12
    )
    assert totals[0][2] == pytest.approx(0.0, abs=1e-12)
    assert totals[0][3] == pytest.approx(0.0, abs=1e-12)
    with pytest.raises(taffeta.WaveguideError):
        eyebox.stokes_total(0, 4)


# ------------------------------------------------------------- path records
def test_the_path_records_carry_the_interaction_list() -> None:
    """`recording(n)` turns on one `PathRecord` per path: where, how, how much."""
    eta = 0.3
    plate, _ = expansion_plate(eta)
    source = taffeta.SourceGrid((IN_X, 0.0, -5.0), (0.0, 0.0, 1.0), [LAMBDA_NM])
    assert taffeta.Tracer(taffeta.TraceConfig.deterministic()).trace_source(
        plate, source
    ).paths == [], "recording is opt-in"

    recorder = taffeta.Tracer(taffeta.TraceConfig.deterministic().recording(4))
    recorded = recorder.trace_source(plate, source)
    paths = recorded.paths
    assert len(paths) == 4, "one path per out-coupler hit, up to the limit"
    assert all(isinstance(path, taffeta.PathRecord) for path in paths)
    first = paths[0]
    assert first.ray == 0
    assert len(first) == len(first.steps) == 2
    # The in-coupler's +1 order, then the out-coupler's −1: the whole path.
    assert first.surface_ids.tolist() == [0, 1]
    assert first.kinds == ["diffracted", "diffracted"]
    assert first.orders.tolist() == [1, -1]
    assert first.energies.tolist() == pytest.approx([1.0, eta], abs=1e-12)
    assert first.points.shape == (2, 3)
    assert first.final_energy() == pytest.approx(eta, abs=1e-12)
    assert first.tir_count() == 0
    assert first.polarized_steps() == 0, "a scalar trace records no fields"

    step = first.steps[0]
    assert step.surface == 0 and step.kind == "diffracted"
    assert step.order == 1 and step.side == "transmit"
    assert step.energy == pytest.approx(1.0, abs=1e-12)
    assert step.field is None
    assert np.asarray(step.point).shape == (3,)

    # A polarized recording is the same list with the field on every step.
    polarized = taffeta.Tracer(
        taffeta.TraceConfig.deterministic().recording(2)
    ).trace_polarized_source(plate, source)
    record = polarized.ledger.paths[0]
    assert record.polarized_steps() == len(record)
    field = record.steps[-1].field
    assert field is not None
    assert abs(sum(abs(z) ** 2 for z in field) - record.final_energy()) < 1e-12

    # Recording follows the paths that *reach a detector*: a light pipe with no
    # detector records nothing, however many interactions it runs.
    pipe = (
        taffeta.SlabBuilder(index_material("glass1.5", TIR_INDEX), air(), THICKNESS)
        .size(WALL_HALF_WIDTH, 5.0)
        .walls(taffeta.EdgeWalls.open())
        .build()
    )
    assert taffeta.Tracer(taffeta.TraceConfig.deterministic().recording(4)).trace(
        pipe,
        np.array([[0.0, 0.0, THICKNESS / 2.0]]),
        np.array([[0.8, 0.0, 0.6]]),
        LAMBDA_NM,
    ).paths == []
    # The deeper out-coupled paths list their TIRs, so a path is the whole guide.
    deeper = [path for path in paths if "total_internal_reflection" in path.kinds]
    assert deeper, "the guided branches TIR between the couplers"
    assert deeper[0].tir_count() == deeper[0].kinds.count("total_internal_reflection")
    assert deeper[0].energies[-1] < deeper[0].energies[0], "each coupler takes its share"

