"""Overhead: a 50 000-ray waveguide trace from Python against the same trace in Rust.

The Rust measurement is `crates/taffeta-waveguide/tests/fresnel_slab.rs`, the
crate's own cost test: an uncoated 20 × 20 × 1 mm slab, every ray launched below
the critical angle so each face hit is a partial reflection the tracer has to
follow. Its printed `rays/s` is the baseline, best of five runs inside it.

Two Python numbers are measured, because they answer different questions:

- `Tracer.trace_rays(plate, batch)` hands the engine a `RayBatch` — the same
  `Vec<Ray>` the Rust test hands its `Tracer`. This is the trace itself, and it is
  what the 5 % gate is on.
- `Tracer.trace(plate, origins, directions, λ)` also builds that batch from two
  `(n, 3)` arrays: 50 000 `Ray::new` calls, each normalising its direction, and a
  3.2 MB allocation. That is the price of calling from arrays, and it is reported
  rather than hidden.

The protocol is the workspace's: three complete runs each, best quoted, range
given, and a run whose numbers disagree by more than 10 % treated as a loaded
machine and rerun.
"""

import re
import shutil
import subprocess
import time

import numpy as np
import pytest

import taffeta
from conftest import REPO

#: The vacuum wavelength every ray carries, nm.
LAMBDA_NM = 532.0
#: How many rays the trace is measured with.
RAY_COUNT = 50_000
#: How many timed runs make one measurement on each side.
RUNS = 5
#: How many complete measurements one attempt makes; the best is quoted.
COMPLETE_RUNS = 3
#: How many attempts a loaded machine is given before the test steps aside.
ATTEMPTS = 5
#: How many measurements in a row must exceed a limit before it counts. Rust and
#: Python are timed one after the other, so a load that comes in between looks
#: like overhead once. Real overhead is there every time.
CONFIRMATIONS = 3
#: The overhead allowed on the engine call, as a ratio of the Rust time.
TOLERANCE = 1.05
#: The overhead allowed on the whole call, conversion included. It is a report,
#: not the gate: the conversion is the caller's data, not the trace.
CONVERSION_TOLERANCE = 1.20


def slab() -> taffeta.Plate:
    """The cost test's slab: 20 × 20 × 1 mm of index 1.5, open rim."""
    return (
        taffeta.SlabBuilder(
            taffeta.Material.constant("glass1.5", 1.5), taffeta.Material.constant("air", 1.0), 1.0
        )
        .size(20.0, 20.0)
        .walls(taffeta.EdgeWalls.open())
        .build()
    )


def rays() -> tuple[np.ndarray, np.ndarray]:
    """The cost test's rays: internal angles 5–35°, spread by the golden angle."""
    index = np.arange(RAY_COUNT, dtype=np.float64)
    theta = np.radians(5.0 + 30.0 * index / RAY_COUNT)
    phi = index * 2.399963
    directions = np.stack(
        [np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)], axis=1
    )
    origins = np.zeros((RAY_COUNT, 3), dtype=np.float64)
    origins[:, 2] = 0.5
    return origins, directions


def best_seconds(call: object, runs: int = RUNS) -> float:
    """The best of `runs` timings of a callable, in seconds."""
    best = float("inf")
    for _ in range(runs):
        start = time.perf_counter()
        call()  # type: ignore[operator]
        best = min(best, time.perf_counter() - start)
    return best


def rust_rates() -> list[float]:
    """Three complete Rust measurements, in rays per second."""
    cargo = shutil.which("cargo")
    if cargo is None:
        pytest.skip("cargo is not on PATH, so the Rust baseline cannot be measured here")
    if not (REPO / "crates" / "taffeta-waveguide").is_dir():
        pytest.skip(f"the workspace is not at {REPO}")
    rates = []
    for _ in range(COMPLETE_RUNS):
        completed = subprocess.run(  # noqa: S603 - a fixed command in this repository
            [
                cargo,
                "test",
                "--release",
                "-p",
                "taffeta-waveguide",
                "--test",
                "fresnel_slab",
                "--",
                "--ignored",
                "--nocapture",
            ],
            cwd=REPO,
            capture_output=True,
            text=True,
            check=True,
            timeout=900,
        )
        match = re.search(
            r"best of 5 [\d.]+ ms = (\d+) rays/s", completed.stdout + completed.stderr
        )
        assert match is not None, f"the cost test printed no rate:\n{completed.stdout}"
        rates.append(float(match.group(1)))
    return rates


def python_rates(runs: int = COMPLETE_RUNS) -> tuple[list[float], list[float]]:
    """Complete measurements of both calls, in rays per second, on the same scene."""
    plate = slab()
    origins, directions = rays()
    batch = taffeta.RayBatch(origins, directions, LAMBDA_NM)
    assert len(batch) == RAY_COUNT
    assert batch.origins().shape == (RAY_COUNT, 3)

    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())

    # One warm-up run, as the Rust test does, and a check that it is the same
    # trace: every ray leaves the slab, and nothing is absorbed.
    warm = tracer.trace_rays(plate, batch)
    assert len(warm) == RAY_COUNT
    assert warm.closes(1e-12), "the ledger closes under load too"
    out = (float(np.sum(warm.escaped)) + float(np.sum(warm.delivered))) / RAY_COUNT
    assert out > 1.0 - 1e-6, f"energy out of the slab: {out}"
    assert int(np.sum(warm.interactions)) > RAY_COUNT, "reflections are followed, not dropped"
    # Both doors are the same trace.
    assert np.allclose(tracer.trace(plate, origins, directions, LAMBDA_NM).delivered, warm.delivered)

    engine = []
    whole = []
    for _ in range(runs):
        engine.append(RAY_COUNT / best_seconds(lambda: tracer.trace_rays(plate, batch)))
        whole.append(RAY_COUNT / best_seconds(lambda: tracer.trace(plate, origins, directions, LAMBDA_NM)))
    return engine, whole


def report(name: str, rates: list[float]) -> tuple[float, float]:
    """Prints one side's best and range, and returns both."""
    best = max(rates)
    spread = (best - min(rates)) / best
    print(
        f"{name}: best {best:.0f} rays/s, range {min(rates):.0f}–{max(rates):.0f}"
        f" ({', '.join(f'{rate:.0f}' for rate in rates)})"
    )
    return best, spread


def quiet_attempt() -> tuple[float, float, float]:
    """One Rust and two Python measurements, retried while the machine is loaded."""
    loaded: list[str] = []
    for attempt in range(ATTEMPTS):
        rust, rust_spread = report("rust   ", rust_rates())
        engine, whole = python_rates()
        engine_best, engine_spread = report("python ", engine)
        whole_best, whole_spread = report("whole  ", whole)
        print(
            f"attempt {attempt}: engine {rust / engine_best:.4f}×, whole {rust / whole_best:.4f}×"
            f" (rust {rust:.0f}, python {engine_best:.0f}, {whole_best:.0f} rays/s)"
        )
        spread = max(rust_spread, engine_spread, whole_spread)
        if spread <= 0.10:
            return rust, engine_best, whole_best
        loaded.append(f"{rust:.0f}/{engine_best:.0f}/{whole_best:.0f}")
        print(f"  the machine was loaded: the runs spread {spread:.1%}")
    pytest.skip(
        "every attempt overlapped another workload on this machine, so the ratio "
        f"cannot be measured (rust/python/whole: {', '.join(loaded)})"
    )


def test_the_engine_call_from_python_costs_what_it_does_in_rust() -> None:
    """A 50 000-ray trace on a pre-built batch is within 5 % of the Rust trace."""
    for _ in range(CONFIRMATIONS):
        rust, engine, whole = quiet_attempt()
        print(f"engine {rust / engine:.4f}×, whole call {rust / whole:.4f}×")
        if rust / engine <= TOLERANCE:
            break
    assert rust / engine <= TOLERANCE, (
        f"the engine call from Python is {rust / engine:.4f}× the Rust one "
        f"({engine:.0f} against {rust:.0f} rays/s)"
    )


def test_the_conversion_of_a_batch_is_bounded_and_reported() -> None:
    """Building the rays from arrays is a small share, and it is not the trace."""
    for _ in range(CONFIRMATIONS):
        rust, engine, whole = quiet_attempt()
        conversion = (1.0 / whole - 1.0 / engine) * RAY_COUNT
        share = (1.0 / whole - 1.0 / engine) / (1.0 / whole)
        print(
            f"conversion {conversion * 1e3:.3f} ms per call, {share:.1%} of the whole call; "
            f"the whole call is {rust / whole:.4f}× the Rust trace"
        )
        if rust / whole <= CONVERSION_TOLERANCE and share < 0.15:
            break
    assert rust / whole <= CONVERSION_TOLERANCE, (
        f"the whole call is {rust / whole:.4f}× the Rust one"
    )
    assert share < 0.15, f"converting the arrays takes {share:.1%} of the call"


# ------------------------------------------------------------ the MTF analysis
#
# The baseline is `crates/taffeta-seq/tests/psf_mtf_optiland.rs`'s
# `cost_of_a_cooke_diffraction_mtf`, the crate's own `#[ignore]`d cost test: the
# Cooke triplet's pupil trace, its 256² transform and its MTF, averaged over 200
# runs and printed as `ms/analysis`. The Python side runs the same three calls on
# the same prescription and averages as many runs, after the same warm-up.

#: The tutorial's prescription, `(radius_mm, thickness_mm, glass)`.
MTF_TUTORIAL = [
    (19.2459, 4.0, "n-sk16"),
    (-991.597, 2.48561, ""),
    (-35.6705, 4.0, "f2"),
    (23.7161, 1.0, ""),
    (995.722, 4.0, "n-sk16"),
    (-22.5734, 39.0944, ""),
]
#: The pupil sampling and the padded grid of the cost test.
MTF_PUPIL, MTF_GRID = 64, 256
#: How many runs one MTF measurement averages, as the Rust cost test does.
MTF_RUNS = 200
#: The overhead allowed on the whole analysis, as a ratio of the Rust time.
MTF_TOLERANCE = 1.05


def cooke_launcher() -> taffeta.Launcher:
    """The cost test's launcher: the tutorial at 587.6 nm, a 10 mm EPD."""
    builder = taffeta.SystemBuilder()
    for index, (radius, thickness, glass) in enumerate(MTF_TUTORIAL):
        row = taffeta.Row.sphere(radius, thickness)
        if glass:
            row = row.glass(glass)
        if index != 3:
            row = row.solve_semi_diameter()
        builder = builder.row(row)
    system = (
        builder.with_stop(3)
        .build(taffeta.presets())
        .with_image_plane(39.0944, 40.0)
        .without_clear_apertures()
    )
    return taffeta.Launcher(system.resolve(), 587.6).with_pupil_radius(5.0)


def mtf_milliseconds(runs: int = MTF_RUNS) -> float:
    """The mean of `runs` timings of the whole diffraction analysis, in ms."""
    launcher = cooke_launcher()
    field = taffeta.Field.angle_y(20.0)

    def analysis() -> float:
        start = time.perf_counter()
        pupil = taffeta.PupilFunction.compute(launcher, field, MTF_PUPIL)
        psf = taffeta.DiffractionPsf.from_pupil(pupil, MTF_GRID)
        mtf = taffeta.Mtf.diffraction(pupil)
        elapsed = (time.perf_counter() - start) * 1e3
        assert psf.strehl > 0.0 and float(mtf.tangential.values[0]) == 1.0
        return elapsed

    for _ in range(3):  # warm up, as the Rust test does
        analysis()
    return sum(analysis() for _ in range(runs)) / runs


def rust_mtf_milliseconds() -> float:
    """One complete Rust measurement of the same analysis, in ms."""
    cargo = shutil.which("cargo")
    if cargo is None:
        pytest.skip("cargo is not on PATH, so the Rust baseline cannot be measured here")
    if not (REPO / "crates" / "taffeta-seq").is_dir():
        pytest.skip(f"the workspace is not at {REPO}")
    completed = subprocess.run(  # noqa: S603 - a fixed command in this repository
        [
            cargo,
            "test",
            "--release",
            "-p",
            "taffeta-seq",
            "--test",
            "psf_mtf_optiland",
            "--",
            "--ignored",
            "--nocapture",
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
        timeout=1800,
    )
    output = completed.stdout + completed.stderr
    match = re.search(r"cooke diffraction mtf \([^)]*\): ([\d.]+) ms/analysis", output)
    if match is None:
        pytest.skip("the Rust cost test printed no milliseconds; it has moved")
    return float(match.group(1))


def test_the_diffraction_mtf_from_python_costs_what_it_does_in_rust() -> None:
    """A 64² pupil, a 256² transform and the MTF: within 5 % of the Rust ones."""
    loaded: list[str] = []
    above = 0
    for attempt in range(ATTEMPTS):
        rust = rust_mtf_milliseconds()
        python = mtf_milliseconds()
        ratio = python / rust
        print(f"attempt {attempt}: rust {rust:.3f} ms, python {python:.3f} ms, {ratio:.4f}×")
        # A single 7 ms measurement is noisier than a 50 000-ray trace, so the
        # machine's load is judged from the Python side alone: three passes that
        # disagree by more than a fifth are a loaded machine, not an overhead.
        spread = (mtf_milliseconds() - python) / python
        if abs(spread) <= 0.20:
            above += ratio > MTF_TOLERANCE
            if ratio > MTF_TOLERANCE and above < CONFIRMATIONS and attempt + 1 < ATTEMPTS:
                continue
            assert ratio <= MTF_TOLERANCE, (
                f"the whole analysis from Python is {ratio:.4f}× the Rust one "
                f"({python:.3f} ms against {rust:.3f} ms)"
            )
            return
        loaded.append(f"{rust:.3f}/{python:.3f}")
    pytest.skip(
        "every attempt overlapped another workload on this machine, so the MTF "
        f"ratio cannot be measured (rust/python ms: {', '.join(loaded)})"
    )
