"""The facet-array waveguide: its ledger, its eyebox and its two draws.

The design is `FacetArrayBuilder`'s bench in
`crates/taffeta-waveguide/tests/facet_array.rs`, reproduced through the binding
and scored against the numbers report section 17 states: 40 facets tilted
26.57 degrees in a 1.5 mm plate of n = 1.75, one SiO2 film each, graded 30 to
60 nm, an in-coupling prism of n = 1.70 on the -x end face and the eye 8 mm
above the top face.

Three statements are the Rust tests' own, and they are the ones that prove the
path:

- the ledger closes, and its buckets are the ones the report prints
  (`delivered 0.527050 | edge 0.210240 | escaped 0.206799 | cutoff 5.591e-2`);
- the out-coupled pupil is roughly uniform (`min/max` 0.466, nine-point 0.466,
  8 of 8 bins lit), and the ungraded array is much worse (0.112), so the grading
  is doing the work;
- the roulette's mean is the deterministic map, per bin, within its own standard
  error — scalar and Stokes — which is what makes a draw worth running.
"""

import math

import numpy as np
import pytest

import taffeta

#: The wavelength every study here runs at, nm.
LAMBDA_NM = 532.0
#: The plate's index at that wavelength, and the coupling prism's.
N_PLATE = 1.75
N_PRISM = 1.70
#: The film's index (a deposited SiO2 layer, stated rather than dispersive) and a
#: high index the registry carries for the stacks that need one.
N_FILM = 1.46
N_HIGH = 2.35
#: The guided beam's in-plane momentum, `n sin theta`, inside the plate.
MOMENTUM = 1.40
#: Plate thickness, mm.
THICKNESS_MM = 1.5
#: The bench plate's half sizes, mm.
HALF_WIDTH_MM = 32.0
HALF_HEIGHT_MM = 8.0
#: The bench array: 40 facets, 1.2 mm pitch, from x = -24 mm.
FACETS = 40
PITCH_MM = 1.2
FIRST_X_MM = -24.0
#: The graded film at the two ends of the row, nm.
FILM_NEAR_NM = 30.0
FILM_FAR_NM = 60.0
#: The eye plane above the top face, mm, and the bins across the array.
EYE_RELIEF_MM = 8.0
BINS = 8
#: The 5 x 5 launch bundle of the bench.
PUPIL = (5, 5)
#: The reduced fixture the statistical tests run on: 8 facets, a 9 mm half
#: width, a steeper film ladder and three rays, enough to fill the bins.
REDUCED_FACETS = 8
REDUCED_HALF_WIDTH_MM = 9.0
REDUCED_FIRST_X_MM = -6.0
REDUCED_FILM_NEAR_NM = 40.0
REDUCED_FILM_FAR_NM = 90.0
REDUCED_PUPIL = (3, 1)
#: The bench's cutoff, and the reference the maps are converged at.
CUTOFF = 1e-4
REFERENCE = 1e-9
#: A depth limit and an interaction cap high enough not to be what stops a
#: branch: the guided path is tens of interactions and the tree is thousands.
MAX_DEPTH = 1 << 20
MAX_INTERACTIONS = 40_000_000
#: Independent seeds of the scalar and the Stokes unbiasedness tests.
SEEDS = 256
STOKES_SEEDS = 64


def air() -> taffeta.Material:
    """Air, `n = 1`."""
    return taffeta.Material.constant("air", 1.0)


def plate_glass() -> taffeta.Material:
    """The plate's glass."""
    return taffeta.Material.constant("plate", N_PLATE)


def prism_glass() -> taffeta.Material:
    """The coupling prism's glass."""
    return taffeta.Material.constant("prism", N_PRISM)


def registry() -> taffeta.MaterialRegistry:
    """The registry the facet stacks are solved in."""
    materials = taffeta.MaterialRegistry()
    materials.insert(taffeta.Material.constant("SiO2", N_FILM))
    materials.insert(taffeta.Material.constant("TiO2", N_HIGH))
    materials.insert(taffeta.Material.constant("plate", N_PLATE))
    return materials


def guided_sine() -> float:
    """`sin theta` of the guided beam: `n sin theta` over the plate's index."""
    return MOMENTUM / N_PLATE


def guided_angle() -> float:
    """The guided angle from the plate normal, radians."""
    return math.asin(guided_sine())


def face_step_mm() -> float:
    """Distance along x between two hits of one large face, mm: `2 t tan theta`."""
    return 2.0 * THICKNESS_MM * math.tan(guided_angle())


class Design:
    """One facet array, as a design rather than as surfaces."""

    def __init__(
        self,
        half_width_mm: float,
        facets: int,
        first_x_mm: float,
        pitch_mm: float,
        film_near_nm: float,
        film_far_nm: float,
        pupil: tuple[int, int],
    ) -> None:
        self.half_width_mm = half_width_mm
        self.facets = facets
        self.first_x_mm = first_x_mm
        self.pitch_mm = pitch_mm
        self.film_near_nm = film_near_nm
        self.film_far_nm = film_far_nm
        self.pupil = pupil

    @classmethod
    def bench(cls, facets: int = FACETS) -> "Design":
        """The bench array, with any facet count the sweep asks for."""
        return cls(
            HALF_WIDTH_MM, facets, FIRST_X_MM, PITCH_MM, FILM_NEAR_NM, FILM_FAR_NM, PUPIL
        )

    @classmethod
    def reduced(cls) -> "Design":
        """The reduced array the statistical tests run on."""
        return cls(
            REDUCED_HALF_WIDTH_MM,
            REDUCED_FACETS,
            REDUCED_FIRST_X_MM,
            PITCH_MM,
            REDUCED_FILM_NEAR_NM,
            REDUCED_FILM_FAR_NM,
            REDUCED_PUPIL,
        )

    def uniform(self) -> "Design":
        """The same array with one film everywhere: the ungraded control."""
        return Design(
            self.half_width_mm,
            self.facets,
            self.first_x_mm,
            self.pitch_mm,
            self.film_far_nm,
            self.film_far_nm,
            self.pupil,
        )

    def film_nm(self, index: int) -> float:
        """The film of facet `index`, graded linearly along the row."""
        share = index / max(self.facets - 1, 1)
        return self.film_near_nm + (self.film_far_nm - self.film_near_nm) * share

    def span_mm(self) -> float:
        """How long the row is along x, mm."""
        return self.pitch_mm * (self.facets - 1)


class Fixture:
    """The built array, its eye, the launch rays and the map's extent."""

    def __init__(self, design: Design) -> None:
        facet = taffeta.out_coupling_facet(guided_sine())
        coatings = [
            taffeta.Coating(
                taffeta.LayerStack([taffeta.Layer("SiO2", design.film_nm(index))]), registry()
            )
            for index in range(design.facets)
        ]
        row = taffeta.FacetRow(
            (design.first_x_mm, 0.0, THICKNESS_MM / 2.0),
            (1.0, 0.0, 0.0),
            design.pitch_mm,
            facet.normal,
            HALF_HEIGHT_MM,
            coatings,
        )
        self.array = (
            taffeta.FacetArrayBuilder(plate_glass(), air(), THICKNESS_MM)
            .size(design.half_width_mm, HALF_HEIGHT_MM)
            .named("array")
            .row(row)
            .walls(taffeta.EdgeWalls.absorbing())
            .build()
        )
        self.array.attach(
            taffeta.IncouplingPrism(
                prism_glass(), taffeta.GuidedBeam.momentum(MOMENTUM), LAMBDA_NM
            )
        )
        self.eye = self.array.add_detector(
            taffeta.Detector(
                "eye", THICKNESS_MM + EYE_RELIEF_MM, design.half_width_mm, HALF_HEIGHT_MM
            )
        )
        direction = self.array.input_direction
        assert direction is not None, "an in-coupling prism derives the launch direction"
        forward = np.array(direction)
        count_x, count_y = design.pupil
        self.origins = np.array(
            [
                np.array(
                    [
                        -design.half_width_mm,
                        -1.0 + 2.0 * (j + 0.5) / count_y,
                        0.30 + 0.90 * (i + 0.5) / count_x,
                    ]
                )
                - forward * 0.5
                for i in range(count_x)
                for j in range(count_y)
            ]
        )
        self.directions = np.tile(forward, (len(self.origins), 1))
        self.energy = 1.0 / len(self.origins)
        self.extent_x = (design.first_x_mm, design.first_x_mm + design.span_mm())
        self.extent_y = (-HALF_HEIGHT_MM, HALF_HEIGHT_MM)


def limits(cutoff: float = CUTOFF) -> taffeta.TraceConfig:
    """The limits every scheme of the fixture runs under."""
    return (
        taffeta.TraceConfig.deterministic()
        .with_max_depth(MAX_DEPTH)
        .with_max_interactions(MAX_INTERACTIONS)
        .with_energy_cutoff(cutoff)
    )


def eyebox(fixture: Fixture, with_stokes: bool = False) -> taffeta.Eyebox:
    """A fresh accumulator on the fixture's eye."""
    box = taffeta.Eyebox.new(
        fixture.eye,
        BINS,
        1,
        fixture.extent_x,
        fixture.extent_y,
        1,
        1,
    )
    return box.with_stokes() if with_stokes else box


def run(
    fixture: Fixture, config: taffeta.TraceConfig
) -> tuple[taffeta.Eyebox, taffeta.WaveguideBatch]:
    """Trace the fixture's rays under `config` and bin them on its eye."""
    batch = taffeta.Tracer(config).trace(
        fixture.array, fixture.origins, fixture.directions, LAMBDA_NM, fixture.energy
    )
    box = eyebox(fixture)
    box.accumulate_rays(fixture.array, batch)
    return box, batch


def stokes_run(
    fixture: Fixture, config: taffeta.TraceConfig, jones: tuple[float, float]
) -> tuple[list[np.ndarray], taffeta.PolarizedWaveguideBatch]:
    """Trace polarized under `config`, and return the four Stokes maps, flat."""
    traced = taffeta.Tracer(config).trace_polarized(
        fixture.array,
        fixture.origins,
        fixture.directions,
        LAMBDA_NM,
        fixture.energy,
        jones,
    )
    box = eyebox(fixture, with_stokes=True)
    box.accumulate_polarized_rays(fixture.array, traced)
    maps = box.stokes_map(0, 0)
    assert maps is not None, "a Stokes accumulator returns four maps"
    return [channel.ravel() for channel in maps], traced


def standard_errors(samples: np.ndarray) -> np.ndarray:
    """The standard error of each bin's mean over the rows of `samples`."""
    return np.asarray(samples).std(axis=0, ddof=1) / math.sqrt(len(samples))


def target_call(
    fixture: Fixture,
    definition: taffeta.Eyebox,
    *,
    mode: str = "aware",
    target_rms: float = 0.05,
    batch_rays: int = 3,
    min_batches: int = 8,
    max_rays: int = 500,
    max_time: float | None = None,
) -> taffeta.TargetedTrace:
    """One trace to a target on the reduced fixture, with a setting to change."""
    if mode == "deterministic":
        config = limits()
    elif mode == "plain":
        config = limits().draw(0)
    else:
        config = limits().draw(0).with_eyebox(fixture.eye)
    return taffeta.Tracer(config).trace_to_target(
        fixture.array,
        fixture.origins,
        fixture.directions,
        LAMBDA_NM,
        definition,
        target_rms=target_rms,
        energy=fixture.energy,
        batch_rays=batch_rays,
        min_batches=min_batches,
        max_rays=max_rays,
        max_time=max_time,
    )


def test_the_design_is_the_geometry_the_report_states() -> None:
    """The tilt is theta/2, the two bands are 53 degrees apart, and the film is a barrier."""
    facet = taffeta.out_coupling_facet(guided_sine())
    theta = guided_angle()
    assert facet.tilt_rad == pytest.approx(theta / 2.0, abs=1e-15)
    assert facet.tilt_deg == pytest.approx(math.degrees(theta / 2.0), abs=1e-12)
    assert facet.tilt_deg == pytest.approx(26.565, abs=1e-3)
    assert math.degrees(theta) == pytest.approx(53.13, abs=0.01)
    assert face_step_mm() == pytest.approx(4.00, abs=0.01), "a face hit every 4.00 mm"

    # The guided beam, up and down: one facet, met at two angles 53 degrees apart.
    up = np.array([math.sin(theta), 0.0, math.cos(theta)])
    down = up * np.array([1.0, 1.0, -1.0])
    normal = np.array(facet.normal)
    cos_out = abs(float(normal @ up))
    cos_ghost = abs(float(normal @ down))
    assert math.degrees(math.acos(cos_out)) == pytest.approx(63.43, abs=0.01)
    assert math.degrees(math.acos(cos_ghost)) == pytest.approx(10.30, abs=0.01)
    # The normal points back along the guided beam, so the stack is listed from
    # the side the guided light meets first.
    assert float(normal @ up) < 0.0
    assert np.linalg.norm(normal) == pytest.approx(1.0, abs=1e-15)

    # The two stacks of the graded design, against the report's own numbers: a
    # low-index film is a barrier above the glass/SiO2 critical angle (56.5 deg)
    # and nearly transparent below it, which is the whole angle selectivity.
    for index, (out_band, ghost_band) in [
        (0, (0.0410, 0.0077)),
        (FACETS - 1, (0.1511, 0.0233)),
    ]:
        stack = taffeta.Coating(
            taffeta.LayerStack([taffeta.Layer("SiO2", Design.bench().film_nm(index))]), registry()
        )
        out = stack.sample(cos_out, LAMBDA_NM, N_PLATE, N_PLATE, True)
        ghost = stack.sample(cos_ghost, LAMBDA_NM, N_PLATE, N_PLATE, True)
        assert out.r == pytest.approx(out_band, abs=5e-5), f"facet {index} in the out band"
        assert ghost.r == pytest.approx(ghost_band, abs=5e-5), f"facet {index} in the ghost band"
        assert out.r > ghost.r, "the out-coupling band reflects more than the ghost band"
        # A lossless film: no absorptance to hide the split in.
        assert out.r + out.t == pytest.approx(1.0, abs=1e-12)

    # The turn facet of a 2-D array is an in-plane 45 degree mirror, and the ideal
    # splitter ladder delivers equal shares.
    turn = np.array(taffeta.turning_normal((1.0, 0.0, 0.0), (0.0, 1.0, 0.0)))
    assert turn == pytest.approx([-math.sqrt(0.5), math.sqrt(0.5), 0.0], abs=1e-12)
    ladder = taffeta.equal_output_reflectances(4)
    assert ladder == pytest.approx([0.25, 1.0 / 3.0, 0.5, 1.0], abs=1e-15)
    remaining, shares = 1.0, []
    for reflectance in ladder:
        shares.append(remaining * reflectance)
        remaining *= 1.0 - reflectance
    assert shares == pytest.approx([0.25] * 4, abs=1e-15)
    assert taffeta.equal_output_reflectances(0) == []


def test_the_ledger_closes_with_the_reports_buckets() -> None:
    """The bench's deterministic trace, at the cutoff the report prints it at."""
    fixture = Fixture(Design.bench())
    assert len(fixture.array.facets) == FACETS
    assert len(fixture.array) == 2 + FACETS + 1 + 3 + 1, (
        "two faces, the facets, the coupler, three walls and the eye"
    )
    assert fixture.array.wall(taffeta.Edge.minus_x()) is None, "the prism closes that end"
    assert fixture.array.wall(taffeta.Edge.plus_x()) is not None

    box, batch = run(fixture, limits())
    assert len(batch) == PUPIL[0] * PUPIL[1]
    assert batch.closes(1e-12), f"the ledger closes: {batch.imbalance}"
    assert np.all(np.abs(batch.imbalance) <= 1e-12)
    assert np.all(batch.interactions > 0)

    # The report's ledger lines, section 17.3, to six decimals.
    assert float(np.sum(batch.input)) == pytest.approx(1.0, abs=1e-12)
    assert float(np.sum(batch.delivered)) == pytest.approx(0.527050, abs=5e-7)
    assert float(np.sum(batch.edge)) == pytest.approx(0.210240, abs=5e-7)
    assert float(np.sum(batch.escaped)) == pytest.approx(0.206799, abs=5e-7)
    # The report prints this one to four significant figures (5.591e-2), so the
    # anchor is worth no more than that.
    assert float(np.sum(batch.cutoff)) == pytest.approx(5.591e-2, abs=2e-6)
    assert float(np.sum(batch.absorbed)) == pytest.approx(0.0, abs=1e-12), "a lossless array"

    # 883.6 interactions per ray at 1e-4, and the tree is not a chain: the mean is
    # far above one interaction per ray and the count is settled by geometry.
    assert float(np.mean(batch.interactions)) == pytest.approx(883.6, abs=0.1)
    assert box.delivered(0, 0) == pytest.approx(float(np.sum(batch.delivered)), abs=1e-12)


def test_the_out_coupled_pupil_is_roughly_uniform() -> None:
    """The graded array lights 8 of 8 bins, and the ungraded one does not."""
    fixture = Fixture(Design.bench())
    box, _ = run(fixture, limits())
    low, high, min_over_max, nine_point, occupied, bins = box.uniformity(0, 0)
    energy = box.map(0, 0)
    assert energy.shape == (1, BINS)
    assert bins == BINS
    assert occupied == bins, "every bin is lit"
    # The report's uniformity row: min/max 0.466, nine-point 0.466.
    assert min_over_max == pytest.approx(0.466, abs=1e-3)
    assert nine_point == pytest.approx(0.466, abs=1e-3)
    assert min_over_max > 0.3 and nine_point > 0.4
    assert float(np.sum(energy)) + box.outside == pytest.approx(box.delivered(0, 0), abs=1e-12)

    # The grading is what does it: one film everywhere is much worse, which is
    # the report's 0.112 against 0.466.
    flat, _ = run(Fixture(Design.bench().uniform()), limits())
    _, _, flat_over_max, flat_nine_point, flat_occupied, _ = flat.uniformity(0, 0)
    assert flat_occupied == BINS, "the ungraded array lights every bin too, unevenly"
    assert flat_over_max == pytest.approx(0.112, abs=2e-3)
    assert flat_nine_point == pytest.approx(0.321, abs=2e-3)
    assert min_over_max > flat_over_max, "the graded design must beat the ungraded one"


def test_the_three_schemes_are_three_configs() -> None:
    """Deterministic, plain draw and eyebox-aware, and what each one is."""
    fixture = Fixture(Design.reduced())
    base = limits(1e-6)
    assert base.mode == "deterministic"
    assert base.seed == taffeta.TraceConfig.deterministic().seed
    assert base.eyebox is None
    assert base.look_ahead == "none"
    assert base.max_interactions == MAX_INTERACTIONS

    # A draw keeps the limits and changes the mode and the seed.
    draw = base.draw(11)
    assert draw.mode == "roulette"
    assert draw.seed == 11
    assert draw.energy_cutoff == base.energy_cutoff
    assert draw.max_depth == base.max_depth
    assert draw.max_interactions == base.max_interactions
    assert draw.eyebox is None and draw.look_ahead == "none"
    assert draw.with_seed(12).seed == 12 and draw.with_seed(12).mode == "roulette"

    # Declaring the eyebox is what turns the look-ahead on.
    aware = draw.with_eyebox(fixture.eye)
    assert aware.eyebox == fixture.eye
    assert aware.look_ahead == "two_surface"
    assert aware.mode == "roulette"
    from_parts = taffeta.TraceConfig.eyebox_aware(11, fixture.eye)
    assert from_parts.eyebox == aware.eyebox
    assert from_parts.seed == aware.seed
    assert from_parts.look_ahead == aware.look_ahead
    assert taffeta.TraceConfig.deterministic().with_eyebox(fixture.eye).look_ahead == "none"

    # A batch from explicit rays carries no field index, so the source-grid door
    # refuses it; `accumulate_rays` is the door for it.
    batch = taffeta.Tracer(base).trace(
        fixture.array, fixture.origins, fixture.directions, LAMBDA_NM, fixture.energy
    )
    with pytest.raises(taffeta.CoreError):
        eyebox(fixture).accumulate(fixture.array, batch)


def test_the_roulette_mean_is_the_deterministic_map() -> None:
    """Both draws are unbiased estimates of the same map, and the aware one is closer."""
    fixture = Fixture(Design.reduced())
    reference, _ = run(fixture, limits(REFERENCE))
    converged = reference.map(0, 0).ravel()

    def draw(seed: int, aware: bool) -> np.ndarray:
        config = limits().draw(seed)
        box, _ = run(fixture, config.with_eyebox(fixture.eye) if aware else config)
        return box.map(0, 0).ravel()

    aware = np.array([draw(seed, True) for seed in range(SEEDS)])
    plain = np.array([draw(seed, False) for seed in range(SEEDS)])
    assert aware.shape == (SEEDS, BINS)

    # The same seed is the same draw, and a different seed is a different one:
    # the roulette's contract is a function of (seed, ray index).
    assert np.array_equal(aware[0], draw(0, True))
    assert not np.array_equal(aware[0], aware[1])

    # Unbiased, on the bins that hold at least 1 % of the peak: the mean is inside
    # four standard errors of the converged map, on both draws.
    held = converged >= 0.01 * float(np.max(converged))
    assert held.sum() >= 4, "the fixture lights at least four bins well"
    for samples, name in ((aware, "eyebox-aware"), (plain, "plain")):
        errors = standard_errors(samples)
        deviation = np.abs(samples.mean(axis=0) - converged)
        worst = float(np.max(deviation[held] / errors[held]))
        assert worst <= 4.0, f"the {name} draw is {worst:.2f} standard errors off"

    # And the look-ahead buys what it is for: at equal rays, the aware mean is
    # closer to the converged map than the plain one (the report's 80x, in
    # estimate quality rather than in time).
    scale = float(np.max(converged))
    aware_rms = float(np.sqrt(np.mean(((aware.mean(axis=0) - converged) / scale) ** 2)))
    plain_rms = float(np.sqrt(np.mean(((plain.mean(axis=0) - converged) / scale) ** 2)))
    assert aware_rms < plain_rms, f"aware {aware_rms:.4f} against plain {plain_rms:.4f}"
    assert aware_rms < 0.01, f"the aware mean is {100.0 * aware_rms:.2f} % RMS off"


def test_the_polarized_draw_keeps_the_stokes_mean() -> None:
    """The same statement for S0 through S3, on a linear s state."""
    fixture = Fixture(Design.reduced())
    reference, traced = stokes_run(fixture, limits(REFERENCE), (1.0, 0.0))
    assert traced.closes(1e-12)
    energy, s1, s2, s3 = reference
    # A linear state through isotropic films: the films add no 45-degree or
    # circular content, and every delivered beam is fully s in its own hit
    # basis, so |S1| <= S0 bin by bin and the two are equal to round-off in a
    # bin that one parity reaches. It is an inequality here because the engine
    # reports Stokes in each hit's own (s, p) pair: at the design angle a bin
    # receives beams of both parities and their S1 partially cancels (0.16 % at
    # worst in this fixture). The old, 2.57-degree-off launch happened to land
    # one parity per bin, which is why this used to hold as an equality.
    assert np.all(np.abs(s1) <= energy + 1e-15)
    assert np.any(np.abs(s1) < energy), "the bins mix both parities"
    assert np.max(energy - np.abs(s1)) < 1e-3
    assert np.allclose(s2, 0.0, atol=0.0) and np.allclose(s3, 0.0, atol=0.0)
    assert np.sum(energy) > 0.0

    draws = np.array(
        [
            stokes_run(fixture, limits().draw(seed).with_eyebox(fixture.eye), (1.0, 0.0))[0]
            for seed in range(STOKES_SEEDS)
        ]
    )
    assert draws.shape == (STOKES_SEEDS, 4, BINS)
    held = energy >= 0.01 * float(np.max(energy))
    for channel, name in ((0, "S0"), (1, "S1")):
        samples = draws[:, channel, :]
        errors = standard_errors(samples)
        deviation = np.abs(samples.mean(axis=0) - reference[channel])
        worst = float(np.max(deviation[held] / errors[held]))
        assert worst <= 4.0, f"the {name} mean is {worst:.2f} standard errors off"


def test_the_two_axis_layout_turns_x_into_y() -> None:
    """The 2-D variant is the same builder: two rows, two orientations."""
    sine = guided_sine()
    cosine = math.sqrt(1.0 - sine * sine)
    guided_dir = np.array([sine, 0.0, cosine])
    turned = np.array([0.0, sine, cosine])
    turn_normal = taffeta.turning_normal(tuple(guided_dir), tuple(turned))
    out_normal = taffeta.turning_normal(tuple(turned), (0.0, 0.0, 1.0))
    # Both beams have the same z, so the turn facet is an in-plane 45° mirror.
    assert abs(turn_normal[2]) < 1e-12
    assert abs(abs(turn_normal[0]) - math.sqrt(0.5)) < 1e-12

    high = taffeta.Material.constant("TiO2", N_HIGH)
    low = taffeta.Material.constant("SiO2", N_FILM)
    turn_row = taffeta.FacetRow(
        (-16.0, 0.0, THICKNESS_MM / 2.0),
        (1.0, 0.0, 0.0),
        1.0,
        turn_normal,
        3.0,
        [
            taffeta.Coating(
                taffeta.LayerStack.bragg_mirror(LAMBDA_NM, high, low, 1 + index // 6), registry()
            )
            for index in range(16)
        ],
    )
    out_row = taffeta.FacetRow(
        (-8.5, 3.0, THICKNESS_MM / 2.0),
        (0.0, 1.0, 0.0),
        1.2,
        out_normal,
        9.0,
        [
            taffeta.Coating(
                taffeta.LayerStack([taffeta.Layer("SiO2", 20.0 + 4.0 * index)]), registry()
            )
            for index in range(10)
        ],
    )
    array = (
        taffeta.FacetArrayBuilder(plate_glass(), air(), THICKNESS_MM)
        .size(20.0, 17.0)
        .named("two_axis")
        .row(turn_row)
        .row(out_row)
        .build()
    )
    array.attach(
        taffeta.IncouplingPrism(
            prism_glass(), taffeta.GuidedBeam.momentum(MOMENTUM), LAMBDA_NM
        )
    )
    assert len(array.facets) == 16 + 10, "both rows, in insertion order"
    eye = array.add_detector(taffeta.Detector("eye", THICKNESS_MM + EYE_RELIEF_MM, 20.0, 17.0))

    direction = array.input_direction
    assert direction is not None
    forward = np.array(direction)
    origins = np.array(
        [
            np.array([-20.0, -1.0 + 2.0 * (j + 0.5) / 3, 0.30 + 0.90 * (i + 0.5) / 3])
            - forward * 0.5
            for i in range(3)
            for j in range(3)
        ]
    )
    directions = np.tile(forward, (len(origins), 1))
    batch = taffeta.Tracer(limits(1e-6)).trace(
        array, origins, directions, LAMBDA_NM, 1.0 / len(origins)
    )
    assert batch.closes(1e-12), f"the 2-D ledger closes: {batch.imbalance}"
    assert float(np.sum(batch.delivered)) > 0.05, "the 2-D array delivers"

    # The second array out-couples towards the eye along +z from a +y-guided
    # beam, so its light is spread along y: one bin across x, eight along y.
    box = taffeta.Eyebox.new(eye, 1, BINS, (-17.0, 17.0), (-20.0, 20.0), 1, 1)
    box.accumulate_rays(array, batch)
    energy = box.map(0, 0)
    assert energy.shape == (BINS, 1)
    _, _, _, _, occupied, bins = box.uniformity(0, 0)
    assert bins == BINS and occupied >= 2, "the 2-D map is spread along y"
    assert float(np.sum(energy)) > 0.0


def test_a_target_error_loop_stops_on_its_own_estimate() -> None:
    """A 5 % request on the reduced fixture reports met, with an estimate under it."""
    fixture = Fixture(Design.reduced())
    definition = eyebox(fixture)
    stats = target_call(fixture, definition)
    assert stats.met, f"a 5 % request reports met, outcome {stats.outcome}"
    assert stats.outcome == "met"
    assert 0.0 < stats.rms <= 0.05, f"the estimate is {100.0 * stats.rms:.2f} %"
    assert stats.batches >= 8 and stats.rays == 3 * stats.batches
    assert stats.map.shape == (1, BINS)
    assert stats.error.shape == (1, BINS)
    assert stats.relative.shape == (1, BINS)
    assert np.all(stats.map >= 0.0) and np.all(stats.error >= 0.0)
    assert np.all(stats.relative >= 0.0)
    assert stats.reported_bins >= 4, "the RMS is taken over the bins that hold the map"
    assert stats.seconds > 0.0
    # The eyebox is a definition, and only a definition: the loop bins into fresh
    # copies of it and refuses one that already holds a map.
    assert np.all(definition.map(0, 0) == 0.0)

    # The mean is a map of this fixture, so its total is the reference's to the
    # noise of eight batches.
    reference, _ = run(fixture, limits(REFERENCE))
    assert float(np.sum(stats.map)) == pytest.approx(
        float(np.sum(reference.map(0, 0))), rel=0.25
    )

    # The caps stop the loop and say which one did. Both are asked for with a
    # minimum batch count the caps cannot reach, so the estimate never decides.
    unreachable = target_call(
        fixture, eyebox(fixture), min_batches=1_000, batch_rays=3, max_rays=6
    )
    assert unreachable.outcome == "ray_cap" and not unreachable.met
    assert unreachable.batches == 2 and unreachable.rays == 6
    timed = target_call(fixture, eyebox(fixture), min_batches=1_000, max_time=0.0)
    assert timed.outcome == "time_cap" and not timed.met
    assert timed.batches == 1, "the cap is checked before a batch, so one is always traced"

    # The field door reaches a target on S0.
    traced = taffeta.Tracer(limits().draw(0).with_eyebox(fixture.eye)).trace_to_target_polarized(
        fixture.array,
        fixture.origins,
        fixture.directions,
        LAMBDA_NM,
        eyebox(fixture),
        target_rms=0.05,
        energy=fixture.energy,
        jones=(1.0, 0.0),
        batch_rays=3,
        min_batches=8,
        max_rays=500,
    )
    assert traced.met and 0.0 < traced.rms <= 0.05
    assert traced.map.shape == (1, BINS)
    assert np.all(traced.map >= 0.0)


def test_a_target_error_refuses_what_it_cannot_report() -> None:
    """A target loop names a bad setting instead of tracing it."""
    fixture = Fixture(Design.reduced())
    # A target is a roulette option: a deterministic trace has no spread.
    with pytest.raises(ValueError):
        target_call(fixture, eyebox(fixture), mode="deterministic")
    for bad in (0.0, -0.1, float("nan")):
        with pytest.raises(ValueError):
            target_call(fixture, eyebox(fixture), target_rms=bad)
    with pytest.raises(ValueError):
        target_call(fixture, eyebox(fixture), batch_rays=0)
    with pytest.raises(ValueError):
        target_call(fixture, eyebox(fixture), min_batches=1)
    with pytest.raises(ValueError):
        target_call(fixture, eyebox(fixture), batch_rays=3, max_rays=2)
    with pytest.raises(ValueError):
        target_call(fixture, eyebox(fixture), max_time=-1.0)
    with pytest.raises(ValueError):
        target_call(fixture, eyebox(fixture), max_time=float("nan"))

    # A map of several fields and wavelengths is not what the loop reports on.
    multi = taffeta.Eyebox.new(
        fixture.eye, BINS, 1, fixture.extent_x, fixture.extent_y, 2, 1
    )
    with pytest.raises(ValueError):
        target_call(fixture, multi)

    # A definition that already holds a map would offset every batch.
    filled = eyebox(fixture)
    batch = taffeta.Tracer(limits().draw(0).with_eyebox(fixture.eye)).trace(
        fixture.array, fixture.origins, fixture.directions, LAMBDA_NM, fixture.energy
    )
    filled.accumulate_rays(fixture.array, batch)
    with pytest.raises(ValueError):
        target_call(fixture, filled)


def test_bad_inputs_raise_value_error() -> None:
    """A parameter Python can pass wrong is a ValueError, not a traceback."""
    facet = taffeta.out_coupling_facet(guided_sine())
    film = taffeta.Coating(taffeta.LayerStack([taffeta.Layer("SiO2", 30.0)]), registry())
    with pytest.raises(ValueError):
        taffeta.FacetArrayBuilder(plate_glass(), air(), 0.0)
    with pytest.raises(ValueError):
        taffeta.FacetArrayBuilder(plate_glass(), air(), THICKNESS_MM).size(-1.0, 8.0)
    with pytest.raises(ValueError):
        taffeta.FacetSpec((0.0, 0.0, 0.75), -1.0, 8.0, facet.normal, facet.through, film)
    with pytest.raises(ValueError):
        taffeta.FacetSpec((0.0, 0.0, 0.75), 1.0, 8.0, (0.0, 0.0, 0.0), facet.through, film)
    with pytest.raises(ValueError):
        taffeta.FacetRow((0.0, 0.0, 0.75), (1.0, 0.0, 0.0), -1.2, facet.normal, 8.0, [film])
    with pytest.raises(ValueError):
        taffeta.FacetRow((0.0, 0.0, 0.75), (1.0, 0.0, 0.0), 1.2, facet.normal, 8.0, [])
    with pytest.raises(ValueError):
        taffeta.out_coupling_facet(1.5)
    with pytest.raises(ValueError):
        taffeta.out_coupling_facet(-0.5)
    with pytest.raises(ValueError):
        taffeta.turning_normal((0.0, 0.0, 1.0), (0.0, 0.0, 1.0))

    # A row parallel to the plate's faces has no thickness to span, and a momentum
    # that does not fit the plate's index is refused when the scene is built.
    flat = taffeta.FacetRow(
        (0.0, 0.0, THICKNESS_MM / 2.0), (1.0, 0.0, 0.0), 1.2, (0.0, 0.0, 1.0), 8.0, [film]
    )
    with pytest.raises(ValueError):
        taffeta.FacetArrayBuilder(plate_glass(), air(), THICKNESS_MM).row(flat)
    too_fast = taffeta.FacetArrayBuilder(plate_glass(), air(), THICKNESS_MM).size(
        HALF_WIDTH_MM, HALF_HEIGHT_MM
    ).build()
    with pytest.raises(ValueError):
        too_fast.attach(
            taffeta.IncouplingPrism(
                prism_glass(), taffeta.GuidedBeam.momentum(2.0), LAMBDA_NM
            )
        )


def test_a_facet_spec_lands_where_it_was_put() -> None:
    """One facet from `FacetSpec` instead of a row: the door a 2-D array needs."""
    facet = taffeta.out_coupling_facet(guided_sine())
    film = taffeta.Coating(taffeta.LayerStack([taffeta.Layer("SiO2", 30.0)]), registry())
    center = (6.0, 0.0, THICKNESS_MM / 2.0)
    spec = taffeta.FacetSpec(
        center, THICKNESS_MM / 2.0 / math.cos(facet.tilt_rad) + 0.05, 3.0, facet.normal,
        facet.through, film,
    )
    assert spec.center == pytest.approx(center, abs=1e-15)
    assert spec.normal == pytest.approx(facet.normal, abs=1e-15)
    assert spec.half_length_mm == pytest.approx(3.0, abs=1e-15)
    assert repr(spec).startswith("<FacetSpec at (6.000, 0.000, 0.750)")

    array = (
        taffeta.FacetArrayBuilder(plate_glass(), air(), THICKNESS_MM)
        .size(10.0, 4.0)
        .facet(spec)
        .walls(taffeta.EdgeWalls.open())
        .build()
    )
    assert len(array.facets) == 1
    assert len(array) == 3, "two faces and the facet, on an open rim"
    assert array.coupler is None
    assert array.input_direction is None and array.guided_direction is None
    assert array.guided_angle_rad is None
    assert array.walls == [None, None, None, None]
    assert array.thickness_mm == pytest.approx(THICKNESS_MM, abs=1e-15)
    assert repr(array).startswith("<FacetArray 1.5 mm thick, 1 facets")
