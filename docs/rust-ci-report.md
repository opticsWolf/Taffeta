# Rust CI (item F4)

`.github/workflows/rust.yml` is new. `python-wheels.yml` is unchanged. The
workflow has not run on GitHub yet, so F4's "all jobs pass on `dev`" is open.

## Jobs

| Job | Runner | What it does | Timeout |
|---|---|---|---|
| `checks` | Linux | fmt, clippy, strict rustdoc, `taffeta-py` check | 30 min |
| `viewer` | Linux | `cargo check --workspace` in `viewer/` | 30 min |
| `test` | Linux, macOS arm64, Windows | `cargo test --workspace` | 90 min |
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

## Proposed amendments

- `crates/taffeta-py/Cargo.toml:20` says `cargo test --workspace` compiles the
  cdylib. It does not.
- `viewer/Cargo.toml` declares Rust 1.88. CI does not check the viewer on 1.88.
- The viewer check reports a future-incompatibility warning in
  `proc-macro-error2` 2.0.1.
