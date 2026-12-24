#!/usr/bin/env python3
"""Compare a baseline wheel with a PGO wheel on several workloads.

    python scripts/pgo-compare.py --baseline BASE.whl --pgo PGO.whl

Build the two wheels from the same source, for example:

    maturin build --release -m crates/taffeta-py/Cargo.toml --out dist-base
    WHEEL_OUT=dist-pgo scripts/pgo-wheel.sh build

Each wheel is unpacked into its own temporary directory. Nothing is installed.
The interpreter needs numpy. Every measurement runs in a new process, with one
thread and with all threads. The two wheels alternate and swap their order every
round. Each process warms up once and times each workload once.

The results of the two wheels must be bit for bit the same, or the script stops.
The scenes come from `crates/taffeta-py/examples`, so they are not restated here.
Times mean something only on a quiet machine.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import statistics
import subprocess
import sys
import tempfile
import time
import zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
EXAMPLES = REPO / "crates" / "taffeta-py" / "examples"


def workloads():
    """Name and a call that returns the arrays its result is checked by."""
    import numpy as np

    import taffeta

    import colour_eyebox
    import cooke_analysis
    import facet_waveguide

    tracer = taffeta.Tracer(taffeta.TraceConfig.deterministic())

    # The 50 000-ray uncoated slab of tests/test_overhead.py.
    count = 50_000
    index = np.arange(count, dtype=np.float64)
    theta = np.radians(5.0 + 30.0 * index / count)
    phi = index * 2.399963
    directions = np.stack(
        [np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)], axis=1
    )
    origins = np.zeros((count, 3))
    origins[:, 2] = 0.5
    slab = (
        taffeta.SlabBuilder(
            taffeta.Material.constant("glass1.5", 1.5), taffeta.Material.constant("air", 1.0), 1.0
        )
        .size(20.0, 20.0)
        .walls(taffeta.EdgeWalls.open())
        .build()
    )
    batch = taffeta.RayBatch(origins, directions, 532.0)

    def slab_trace():
        out = tracer.trace_rays(slab, batch)
        return [out.delivered, out.escaped, out.interactions]

    # Solved thin films and hero wavelengths: the colour eyebox cascade.
    cascade, _ = colour_eyebox.build_tio2_cascade()
    domain = taffeta.WavelengthDomain.spectral(taffeta.SpectralSource.d65())
    importance = taffeta.HeroImportance(domain, taffeta.HeroDensity.color())
    source = (
        taffeta.StochasticSource.with_axes((-9.0, 0.0, 1.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), 550.0)
        .with_pupil(taffeta.PupilDomain.rectangle(0.4, 1.5))
        .with_wavelength(domain)
        .with_sequence(taffeta.Sequence.sobol())
    )
    bundles = source.sample_hero_batch(4_000, 100, importance)
    hero_cfg = taffeta.HeroConfig.for_colour()

    def hero_cascade():
        out = tracer.trace_hero(cascade, bundles, hero_cfg)
        return [np.array(out.total_xyz()), np.array(out.total_delivered())]

    # A deep branch tree and polarization: the 40-facet array.
    array, eye = facet_waveguide.array_and_eye()
    starts, headings, energy = facet_waveguide.launch(array)
    # The same 25 rays 40 times over: long enough to time.
    starts, headings = np.tile(starts, (40, 1)), np.tile(headings, (40, 1))
    deep = taffeta.Tracer(facet_waveguide.limits())

    def facet_tree():
        out = deep.trace(array, starts, headings, facet_waveguide.LAMBDA_NM, energy)
        box = facet_waveguide.binned(array, eye, out)
        return [out.delivered, out.escaped, out.interactions, box.map(0, 0)]

    def facet_polarized():
        out = deep.trace_polarized(
            array, starts, headings, facet_waveguide.LAMBDA_NM, energy, (1.0, 0.0)
        )
        return [np.array(out.total_delivered())]

    # The sequential engine: spots, PSF and MTF of the Cooke triplet.
    launcher = taffeta.Launcher(
        cooke_analysis.resolved_system(), cooke_analysis.LAMBDA_NM
    ).with_pupil_radius(cooke_analysis.PUPIL_RADIUS_MM)

    def sequential():
        values = []
        pattern = taffeta.PupilPattern.hexapolar(60)
        for field_deg in cooke_analysis.FIELDS_DEG:
            field = taffeta.Field.on_axis() if field_deg == 0.0 else taffeta.Field.angle_y(field_deg)
            spot = taffeta.SpotDiagram.compute(launcher, field, pattern)
            values += [spot.rms_radius_mm, spot.geometric_radius_mm]
        axis = taffeta.Field.on_axis()
        values.append(taffeta.DiffractionPsf.compute(launcher, axis, 256, 512).strehl)
        mtf = taffeta.Mtf.diffraction(taffeta.PupilFunction.compute(launcher, axis, 128))
        for frequency in cooke_analysis.MTF_FREQUENCIES:
            values += list(mtf.at(frequency))
        return [np.array(values)]

    return [
        ("slab", slab_trace),
        ("hero_cascade", hero_cascade),
        ("facet_tree", facet_tree),
        ("facet_polarized", facet_polarized),
        ("sequential", sequential),
    ]


def child(package_dir: str, only: list[str]) -> None:
    """One process: warm up, time each workload once, print JSON."""
    sys.path[:0] = [package_dir, str(EXAMPLES)]
    import numpy as np

    import taffeta

    loaded = Path(taffeta.__file__).resolve()
    if Path(package_dir).resolve() not in loaded.parents:
        raise SystemExit(f"loaded {loaded}, not the wheel in {package_dir}")
    out = {}
    for name, call in workloads():
        if only and name not in only:
            continue
        call()
        start = time.perf_counter()
        arrays = call()
        millis = (time.perf_counter() - start) * 1e3
        digest = hashlib.sha256()
        for array in arrays:
            digest.update(np.ascontiguousarray(array).tobytes())
        out[name] = [millis, digest.hexdigest()]
    print("RESULT " + json.dumps(out))


def measure(package_dir: Path, threads: int, only: list[str]) -> dict:
    env = dict(os.environ)
    env.pop("RAYON_NUM_THREADS", None)
    if threads:
        env["RAYON_NUM_THREADS"] = str(threads)
    command = [sys.executable, __file__, "--child", str(package_dir), "--only", ",".join(only)]
    done = subprocess.run(command, env=env, capture_output=True, text=True, check=False)
    if done.returncode != 0:
        raise SystemExit(f"the measurement failed:\n{done.stdout}\n{done.stderr}")
    line = next(line for line in done.stdout.splitlines() if line.startswith("RESULT "))
    return json.loads(line[len("RESULT ") :])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--baseline", help="the plain release wheel")
    parser.add_argument("--pgo", help="the PGO wheel")
    parser.add_argument("--rounds", type=int, default=7)
    parser.add_argument("--only", default="", help="comma-separated workload names")
    parser.add_argument("--child", help=argparse.SUPPRESS)
    args = parser.parse_args()
    only = [name for name in args.only.split(",") if name]
    if args.child:
        child(args.child, only)
        return
    if not (args.baseline and args.pgo):
        parser.error("--baseline and --pgo are required")

    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as scratch:
        wheels = {}
        for name, wheel in [("baseline", args.baseline), ("pgo", args.pgo)]:
            wheels[name] = Path(scratch) / name
            with zipfile.ZipFile(wheel) as archive:
                archive.extractall(wheels[name])
        for threads in (1, 0):
            label = str(threads) if threads else "all"
            times: dict = {}
            digests: dict = {}
            for turn in range(args.rounds):
                order = ["baseline", "pgo"] if turn % 2 == 0 else ["pgo", "baseline"]
                for wheel in order:
                    for name, (millis, digest) in measure(wheels[wheel], threads, only).items():
                        times.setdefault(name, {}).setdefault(wheel, []).append(millis)
                        digests.setdefault(name, set()).add(digest)
                print(f"pgo-compare: threads={label} round {turn + 1}/{args.rounds}", file=sys.stderr)
            for name, by_wheel in times.items():
                if len(digests[name]) != 1:
                    raise SystemExit(f"{name}, threads={label}: the results differ: {digests[name]}")
                for wheel, samples in by_wheel.items():
                    print(
                        f"BENCH pgo_{name} threads={label} | {wheel} "
                        f"median_ms={statistics.median(samples):.3f} min_ms={min(samples):.3f} "
                        f"max_ms={max(samples):.3f} rounds={len(samples)}"
                    )
                ratio = statistics.median(by_wheel["baseline"]) / statistics.median(by_wheel["pgo"])
                print(
                    f"check: pgo_{name} threads={label} same digest {next(iter(digests[name]))[:16]}, "
                    f"speed pgo/baseline={ratio:.3f}"
                )


if __name__ == "__main__":
    main()
