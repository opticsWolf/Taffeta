# B1: opt-in PGO for the wheel

`scripts/pgo-wheel.sh` is the opt-in profile-guided build for the Python wheel.
The **Python wheels** workflow exposes a manual `pgo` input, off by default.
When enabled, the Linux and Windows x86-64 jobs train profiles and build the
wheel that the existing test matrix installs. The workflow uploads artifacts.

## What it does

It is the wheel counterpart of `scripts/pgo-v3.sh` and reuses its PGO
reference recipe:

- `train` runs `cargo pgo test --profiles-dir target/pgo-wheel/profiles --
  --workspace` on the normal Rust test suite, never on benches.
- `prepare` retrains when the `HEAD`+dirty stamp is stale and merges the
  `.profraw` files with the active toolchain's `llvm-profdata` into a
  content-named `.profdata`. Linux CI runs this inside its manylinux2014
  container and uses the resulting profile for the wheel.
- `build` appends `-Cprofile-use=<merged>` to `RUSTFLAGS` and runs
  `maturin build --release -m crates/taffeta-py/Cargo.toml --out dist`
  (`WHEEL_OUT` overrides `dist`; extra arguments go to `maturin build`).
- It adds no `-C target-cpu`, so the wheel keeps the baseline x86-64 target
  rather than `x86-64-v3`. Profiles and build artifacts stay in the ignored
  `target/pgo-wheel`.
- `clean` removes `target/pgo-wheel`.

## Verification

On the current checkout (`6dd424c` plus the shared working tree), Windows
x86_64, Rust 1.100.0, cargo-pgo 0.3.0, maturin 1.14.1, Python 3.13.14:

- `bash scripts/pgo-wheel.sh train`: exit 0; 1,233 passed, 0 failed, 80 ignored
  in the instrumented workspace suite; 106 `.profraw` files written and the
  stamp saved.
- `bash scripts/pgo-wheel.sh build`: exit 0, built
  `dist/taffeta-0.2.0-cp310-abi3-win_amd64.whl`. A second build reused the
  content-named profile and cargo finished in 0.16 s.
- Full wheel suite: `pytest crates/taffeta-py/tests -q` on the PGO wheel,
  **137 passed in 63.94 s**, including the three overhead tests.
- Results unchanged: the baseline wheel (plain `maturin build --release`, no
  PGO flags) and the PGO wheel produced the same SHA-256 digest over the
  escaped, delivered and interaction arrays of the 50 000-ray slab trace
  (`2c88976660b1a6f3c2efd1d541307d3cf4871327a4ecfc5fe08770de1d5c6149`; energy
  `49999.99999998249`, 471 041 interactions).

## Measured wheel gain

The same 50 000-ray uncoated-slab trace as
`crates/taffeta-py/tests/test_overhead.py` was run against extracted baseline
and PGO wheels from the same source, in the same Python environment. Each
process warmed up, then took three complete measurements (best of five runs
each); three pairs were interleaved with alternating order and
`RAYON_NUM_THREADS=1` on this shared machine.

| Wheel | Best rates (rays/s) | Median | Spread |
|---|---:|---:|---:|
| Baseline | 420 683, 431 571, 432 937 | 431 571 | 2.8 % |
| PGO | 476 054, 472 113, 483 012 | 476 054 | 2.3 % |

Median PGO / baseline: **1.103× (+10.3 %)**. This is one workload on a shared
machine, not the full ignored bench suite; the default-thread samples were
noisy and are not claimed. The measured gain sits inside the Phase I PGO
reference range (+5 to +22 %).

## Limits

- The script is for native host builds. Cross-compiled wheels (`linux-aarch64`,
  `macos-universal2`) cannot run their instrumented binaries on the build host
  to train, so they need a separate native training job or stay on the default
  build.
- The profile stamp records the commit and a dirty marker. Run
  `scripts/pgo-wheel.sh train` again after changing code within the same dirty
  checkout.

The wheel build and measurements are indexed in [results.md](results.md).
