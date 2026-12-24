# Rust CI (item F4)

`.github/workflows/rust.yml` is new. `python-wheels.yml` is unchanged. The
first run, on 2026-12-24, found the points under
[First run](#first-run-on-linux-and-macos).

## Jobs

| Job | Runner | What it does | Timeout |
|---|---|---|---|
| `checks` | Linux | fmt, clippy, strict rustdoc, `taffeta-py` check | 30 min |
| `viewer` | Linux | `cargo check --workspace` in `viewer/` | 30 min |
| `test` | Linux, macOS arm64, Windows | `cargo test --workspace` | 45 min |
| `msrv` | Linux | `cargo check --workspace --all-targets` on `rust-version` | 30 min |

- **Toolchain.** Rust 1.100.1 is pinned, so a new stable release cannot fail an
  unchanged commit. `msrv` reads `rust-version` from `Cargo.toml`.
- **`taffeta-py`.** It has `test = false` and no other test target. Cargo's unit
  graph for `cargo test --workspace` contains neither it nor pyo3. So there is no
  extension-module linking and no `--exclude`.
- **Viewer packages.** `libx11-dev`, `libegl-dev`, `libpipewire-0.3-dev`,
  `libclang-dev` and `pkg-config`. The first run failed without `libegl-dev`. They were found by reading the build scripts of the locked Linux
  dependencies.
- **Markdown.** A run is skipped only if every changed file is `*.md`. If a job
  is ever made a required check, such a pull request will wait for it.

## Measured locally (Windows 11, Rust 1.100.1)

| Check | Result |
|---|---|
| `actionlint` 1.7.12 | 0 errors (shellcheck not installed) |
| YAML parse (PyYAML) | ok |
| fmt, clippy, rustdoc, `taffeta-py` check, viewer check | all pass |
| `cargo +1.88 check --workspace --all-targets --locked` | pass |
| clippy `--target x86_64-unknown-linux-gnu` and `aarch64-apple-darwin` | pass |
| Tests, clean clone, CRLF checkout | 1473 passed, 0 failed, 89 ignored |
| Tests, clean clone, LF checkout | 1473 passed, 0 failed, 89 ignored |

With 4 test threads, the test build took 111 s and the tests 1334 s. The machine
has 32 threads and was shared, so this is not a runner time. The estimate for a
4-core runner without cache is 30 to 60 minutes. Set the timeout from the first
run.

Four test binaries take most of the time, all in `taffeta-waveguide`:
`facet_array` 380 s, `weight_window` 351 s, `beam_reweight` 239 s, `beam` 79 s.

## Platform findings

**Numeric risk: bit-exact digests.** These may fail on Linux or macOS. Nothing
was changed.

- `crates/taffeta-waveguide/tests/ledger.rs:155` and `:237`
- `crates/taffeta-waveguide/tests/polarized.rs:737`

They hash every bit of results recorded on Windows. The inputs call `sin` and
`cos` (`ledger.rs:72-76`, `:143-146`), and the math libraries of Windows, glibc
and Apple may differ in the last bit. FMA is an unlikely cause:
`geometry/horner.rs:27` enables `mul_add` only for the x86 `fma` feature. If one
of these fails, compare the values with a tolerance on that platform before
deciding anything. Other numeric tests could not be run off Windows either.

**Tests that pass without testing.** A clean clone has no `.references/` or
`literature/`, so in CI:

- the Optiland database tests in `crates/taffeta-materials/tests/database.rs:18`
  return early;
- `database.rs:122`, the water fit, returns early.

**No portability fault found** in these, so no test was edited:

- file name case: all paths compile and all tests pass on Windows, which would
  not show a case mismatch. No two tracked names differ only in case. Linux CI
  is the real check;
- lockfiles: `Cargo.lock` and `viewer/Cargo.lock` are tracked;
- ignored files: no tracked file matches `.gitignore`;
- path separators: none hard-coded in the Rust sources.

## First run on Linux and macOS

Run 51594407295 on `d927c35b`: 1494 passed, 5 failed on each of Linux and macOS;
Windows passed. No failure was a wrong physical result, and one defect was found
in the engine. Moving the coupler's index by one last bit reproduces the first
three rows on Windows.

| Test | Cause | Change |
|---|---|---|
| `beam.rs`, merge policies | At the edge that the entry face shares with the plate faces, rounding left a sliver `3.6e-14 mm` wide with `9e-29` of the power. It crossed the entry face twice and met the merge key of a real beam with another direction. In a release build, a sliver that came first would have given the real beam its direction | such slivers are booked as cut off and never share a direction with a beam; a unit test covers both orders |
| `control_variates.rs`, variance ratios | One or two of 16 batches reach the darkest cell in the plain run. Leaving one out can empty it, and the error bar of min/max jumps. The Windows pass was luck | the test uses the nine-point ratio, about 257 times on every variant tried. The limit is documented on `UniformityEstimate` |
| `control_variates.rs`, 256 seeds | 2 of 256 seeds reach the darkest cell, too few for an error bar. With 131,072 seeds all cells agree with the exact map within 2 standard errors | a cell is judged only with at least 20 such seeds; an ignored test with 16,384 seeds judges all cells |
| `ledger.rs`, `polarized.rs`, bit digests | `sin` and `cos` round differently | the digests hold on Windows, unchanged. Every platform compares weighted sums to `1e-13` relative plus one rounding step per number |
| `lut_tests.rs`, evanescent exit | transmission `8.4e-19` instead of 0 | limit `1e-15` |

The viewer did not build on Linux. `xattr` 0.2.3, which comes in through gpui,
needs `libc::ENOATTR`, and `libc` 0.2.190 removed it there. `viewer/Cargo.lock`
keeps `libc` at 0.2.189, which holds back `getrandom`, `mio`, `socket2` and
`zruntime` by a few patch versions. A `cargo update` in `viewer/` breaks Linux
again until gpui drops that dependency.

Run 51599658246 on `3840a97f` passed on every system. Its test jobs took 11.5
minutes on Linux, 12.7 on Windows and 13.8 on macOS, so their limit is now 45
minutes instead of 90. The macOS job needed a second start, because GitHub had no
free machine at first. That shows as a cancelled job, not as a test failure.

## Light optimisation for the tests

On `eb3d6312` the Linux tests took 43 of 45 minutes. The inverse tolerancing tests
used 24 of them, and that machine was about a third slower than the one before.
The test job now compiles with `CARGO_PROFILE_DEV_OPT_LEVEL=1`. No test was removed
or shortened, and debug assertions and overflow checks stay on.

Measured on Windows with 16 cores, the same 1,550 tests passing in both cases:

| | Unoptimised | Level 1 |
|---|---|---|
| `inverse_tolerancing.rs` | 176 s | 7 s |
| `taffeta` unit tests | 111 s | 5 s |

At level 1 the build from scratch takes 110 s and the whole suite then runs in 29 s.
The unoptimised numbers come from a run beside other builds, so the gain is a rough
figure. Local `cargo test` is unchanged; set the same variable to get the speed there.

## Proposed amendments

- `crates/taffeta-py/Cargo.toml:20` says `cargo test --workspace` compiles the
  cdylib. It does not.
- `viewer/Cargo.toml` declares Rust 1.88. CI does not check the viewer on 1.88.
- The viewer check reports a future-incompatibility warning in
  `proc-macro-error2` 2.0.1.
