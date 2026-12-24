"""Shared by the ghost, hero-footprint and assembly tests: the Rust reference,
bit equality and the check that the interpreter lock is released."""

import json
import math
import shutil
import subprocess
import threading
import time
from collections.abc import Callable
from types import ModuleType
from typing import Any

import pytest

from conftest import REPO


def rust_reference(case: str, example: str = "python_reference_ghosts") -> dict[str, Any]:
    """What a reference example, `python_reference_ghosts.rs` by default, prints."""
    cargo = shutil.which("cargo")
    if cargo is None:
        pytest.skip("cargo is not on PATH, so the Rust reference cannot be computed here")
    completed = subprocess.run(  # noqa: S603 - a fixed command in this repository
        [
            cargo,
            "run",
            "--release",
            "--quiet",
            "-p",
            "taffeta",
            "--example",
            example,
            "--",
            case,
        ],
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


def same(python: Any, rust: Any, where: str = "") -> int:
    """Asserts bit equality of nested values and returns how many floats agreed."""
    if isinstance(python, float):
        # Rust prints floats as text, because JSON has no infinity.
        expected = float(rust)
        both_nan = math.isnan(python) and math.isnan(expected)
        assert both_nan or python == expected, f"{where}: {python!r} against {rust}"
        return 1
    if isinstance(python, dict):
        assert python.keys() == rust.keys(), where
        return sum(same(value, rust[key], f"{where}.{key}") for key, value in python.items())
    if isinstance(python, (list, tuple)):
        assert len(python) == len(rust), where
        return sum(same(a, b, f"{where}[{i}]") for i, (a, b) in enumerate(zip(python, rust)))
    assert python == rust, f"{where}: {python!r} against {rust!r}"
    return 0


def ticks_inside(call: Callable[[], object], threads: ModuleType = threading) -> tuple[int, float]:
    """How often another thread ran in the middle half of a call, and its length in s."""
    ticks: list[float] = []
    stop = threads.Event()

    def count() -> None:
        while not stop.is_set():
            ticks.append(time.perf_counter())
            time.sleep(0.001)

    thread = threads.Thread(target=count)
    thread.start()
    try:
        started = time.perf_counter()
        call()
        ended = time.perf_counter()
    finally:
        stop.set()
        thread.join()
    # The ends are left out: a switch there does not need the lock released.
    quarter = 0.25 * (ended - started)
    return sum(started + quarter < tick < ended - quarter for tick in ticks), ended - started


def other_thread_ticks(call: Callable[[], object]) -> None:
    """Fails unless another Python thread makes progress in the middle of `call`.

    The call has to last over 0.1 s, or the check says nothing.
    """
    ticks, seconds = ticks_inside(call)
    assert seconds > 0.1, f"the call took {seconds:.3f} s, too short to judge"
    # The thread ticks every few milliseconds even on a loaded machine. With the
    # lock held for the whole run there is not one tick.
    assert ticks >= 5, f"{ticks} ticks in the middle of a {seconds:.2f} s run"
