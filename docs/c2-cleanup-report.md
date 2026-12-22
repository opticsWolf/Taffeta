# C2 cleanup report (0.2.0 Wave 1)

Date: 2026-12-21

## API alias removal

`PupilSampling` was a Rust-only alias for `PupilPattern` in `taffeta-seq`.

Python inventory: the Python layer (`crates/taffeta-py/python/taffeta/__init__.py`,
`_taffeta.pyi`, the PyO3 `sequential.rs` binding, tests, examples, README and
CHANGELOG) only ever exposes and uses `PupilPattern`; `PupilSampling` does not
appear anywhere Python-facing. No Python deprecation step was needed.

- Removed the alias from `crates/taffeta-seq/src/analysis/sampling.rs` and its
  re-export from `crates/taffeta-seq/src/analysis/mod.rs`.
- Migrated the only caller, `crates/taffeta-seq/tests/support/sampled_mtf.rs`,
  to `PupilPattern`.
- Annotated the K4 nit in `docs/plan-2026-12.md` as removed by this cleanup.

## Documentation corrections

- `docs/plan-2026-12.md`: marked §"Display colour through navette (the viewer
  and plots)" done in `a272d66`.
- `docs/coating-side-report.md` §3: corrected the interface test row's media to
  front `1.75`, back `1.70`, noting the pre-swap reading and §6.

## Checks

All run on the shared checkout with the C2 edits only:

- `cargo fmt --all --check` — clean.
- `cargo clippy --workspace --all-targets -- -D warnings` — clean.
- `cargo test -p taffeta-seq --lib` — 81 passed, 0 failed.
- `cargo test -p taffeta-seq --test psf_mtf` — 10 passed, 0 failed, 1 ignored.
- `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` — clean.
- `cargo check -p taffeta-py` — clean.
- `cd viewer && cargo check --workspace` — clean (existing future-incompat
  warning for `proc-macro-error2` only).

Full `cargo test --workspace` was not run because the checkout is shared with
other Wave 1 workers.

## Proposed `results.md` amendment

In the open-items table, change the `PupilSampling` row from **nit, open** to
closed by the C2 cleanup:

> | `PupilSampling` is a type alias of `PupilPattern` | K4 review nit | could go now that `PupilPattern::Sobol` exists | **closed** in 0.2.0 C2: alias removed; Python only ever bound `PupilPattern` | `docs/c2-cleanup-report.md` |
