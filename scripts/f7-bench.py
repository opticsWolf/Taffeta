#!/usr/bin/env python3
"""Run the benches of item F7 one after another and collect their lines.

    python scripts/f7-bench.py --list
    python scripts/f7-bench.py                      every group but `long` and `pgo`
    python scripts/f7-bench.py hero ghost           a subset
    python scripts/f7-bench.py long                 the two long sweeps
    python scripts/f7-bench.py pgo --baseline BASE.whl --pgo PGO.whl

Every group runs three times (`--runs`). Run it on a quiet machine. Each target
is built before its first run, so a build never overlaps a measurement. All
standard output of every run goes to one file. The `BENCH` lines hold median,
minimum and maximum, the `check:` lines hold the answers that were checked, and
the older benches print their own tables. Progress goes to standard error.
"""

from __future__ import annotations

import argparse
import datetime
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent


def test(package: str, target: str, *filters: str, exact: bool = False):
    """A cargo test invocation as (build command, run command)."""
    base = ["cargo", "test", "--release", "-p", package]
    base += ["--lib"] if target == "lib" else ["--test", target]
    run = base + ["--", *filters, "--ignored", "--nocapture", "--test-threads=1"]
    if exact:
        run.append("--exact")
    return base + ["--no-run"], run


WAVEGUIDE = "taffeta-waveguide"

GROUPS = {
    "hero": [test(WAVEGUIDE, "hero", "f7_")],
    "differentials": [test(WAVEGUIDE, "differentials", "f7_")],
    "pupil": [test("taffeta", "prism_pupil", "f7_")],
    "ghost": [test("taffeta-seq", "ghost", "f7_")],
    "sensor": [test(WAVEGUIDE, "f7_deposit", "f7_projecting_sensor_against")],
    "coherence": [test(WAVEGUIDE, "coherence_sensor", "f7_")],
    "source_points": [test(WAVEGUIDE, "lib", "bench_source_points")],
    "stokes": [test(WAVEGUIDE, "f7_deposit", "f7_stokes_rotation")],
    "facets": [
        test(
            WAVEGUIDE,
            "facet_array",
            "error_against_time_on_the_facet_array",
            "the_target_table",
            "trace_to_target_on_the_facet_array",
            "target_requests_on_the_reduced_fixture",
            exact=True,
        )
    ],
    "long": [
        test(WAVEGUIDE, "facet_array", "k3_b1_table", "k3_uniformity_calibration_sweep", exact=True)
    ],
}
OPT_IN = {"long", "pgo"}


def say(text: str) -> None:
    print(f"f7-bench: {text}", file=sys.stderr, flush=True)


def commit() -> str:
    def git(*args: str) -> str:
        done = subprocess.run(["git", *args], cwd=REPO, capture_output=True, text=True, check=False)
        return done.stdout.strip()

    dirty = "+dirty" if git("status", "--porcelain", "--untracked-files=no") else ""
    return git("rev-parse", "HEAD") + dirty


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("groups", nargs="*", help="groups to run; see --list")
    parser.add_argument("--runs", type=int, default=3)
    parser.add_argument("--out", type=Path, help="default: target/f7-bench/<time>.txt")
    parser.add_argument("--baseline", help="plain wheel, for the pgo group")
    parser.add_argument("--pgo", help="PGO wheel, for the pgo group")
    parser.add_argument("--list", action="store_true")
    args = parser.parse_args()

    if args.list:
        for name, commands in GROUPS.items():
            print(f"{name}{' (opt-in)' if name in OPT_IN else ''}")
            for _, run in commands:
                print(f"    {' '.join(run)}")
        print("pgo (opt-in)\n    python scripts/pgo-compare.py --baseline BASE.whl --pgo PGO.whl")
        return 0

    groups = dict(GROUPS)
    if args.baseline and args.pgo:
        compare = [sys.executable, str(REPO / "scripts" / "pgo-compare.py")]
        compare += ["--baseline", str(Path(args.baseline).resolve())]
        compare += ["--pgo", str(Path(args.pgo).resolve())]
        groups["pgo"] = [(None, compare)]

    chosen = args.groups or [name for name in groups if name not in OPT_IN]
    for name in chosen:
        if name == "pgo" and name not in groups:
            parser.error("the pgo group needs --baseline and --pgo")
        if name not in groups:
            parser.error(f"unknown group {name!r}; see --list")

    now = datetime.datetime.now()
    out = args.out or REPO / "target" / "f7-bench" / f"f7-{now:%Y%m%d-%H%M%S}.txt"
    out.parent.mkdir(parents=True, exist_ok=True)
    failed = []
    with out.open("w", encoding="utf-8", newline="\n") as report:
        report.write(f"# f7-bench {now:%Y-%m-%d %H:%M} commit {commit()}\n")
        report.write(f"# {platform.platform()}, {os.cpu_count()} logical CPUs\n")
        for position, name in enumerate(chosen, 1):
            say(f"[{position}/{len(chosen)}] {name}: building")
            built = all(
                subprocess.run(build, cwd=REPO, check=False).returncode == 0
                for build, _ in groups[name]
                if build
            )
            if not built:
                failed.append(f"{name} (build)")
                report.write(f"== {name}: BUILD FAILED\n")
                continue
            for turn in range(1, args.runs + 1):
                say(f"[{position}/{len(chosen)}] {name}: run {turn}/{args.runs}")
                report.write(f"== {name} run {turn}/{args.runs}\n")
                started = time.monotonic()
                for _, run in groups[name]:
                    report.write(f"$ {' '.join(run)}\n")
                    # Cargo's own messages and pgo-compare's progress go to
                    # standard error and are left on the terminal.
                    done = subprocess.run(
                        run,
                        cwd=REPO,
                        stdout=subprocess.PIPE,
                        text=True,
                        encoding="utf-8",
                        errors="replace",
                        check=False,
                    )
                    report.writelines(f"{line}\n" for line in done.stdout.splitlines() if line.strip())
                    if done.returncode != 0:
                        failed.append(f"{name} run {turn}")
                        report.write(f"== {name} run {turn}: FAILED with {done.returncode}\n")
                seconds = time.monotonic() - started
                report.write(f"# {name} run {turn} took {seconds:.0f} s\n")
                report.flush()
                say(f"[{position}/{len(chosen)}] {name}: run {turn} done in {seconds:.0f} s")
    say(f"wrote {out}")
    if failed:
        say(f"FAILED: {', '.join(failed)}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
