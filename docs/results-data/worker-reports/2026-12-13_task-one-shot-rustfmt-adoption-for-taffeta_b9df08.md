# Task: one-shot rustfmt adoption for Taffeta

Task `task_27673db9df08`, first message 2026-12-13. Exported from the Orca inbox.

## worker_done: rustfmt adopted: 9 targeted skips, all checks green

2026-12-13T08:26:09Z · from `term_ef9c575c-6111-4f36-ae37-37c07256284a` to `run:run_50cc0fa66d3a`

One-shot rustfmt adoption done. Added rustfmt.toml at the root (edition = "2024", max_width = 120, stable options only), ran `cargo fmt --all` once over the workspace (taffeta-py included), and added 9 targeted `#[rustfmt::skip]` attributes where the formatter broke a one-row-per-entry data table, restoring each of those items to its HEAD layout. Nothing is committed; the only files touched are rustfmt.toml, the formatter output, those 9 attributes, and the new README section.

Diff: `git diff --shortstat` = 191 files changed, 7771 insertions(+), 4520 deletions(-); `git diff --ignore-cr-at-eol --shortstat` reports the same numbers, so no line endings changed. Nothing changed under viewer/, OpticsLab/, tpt-optics/, Optiland/ or literature/, and okfgraph.toml is untouched.

Checks, all from the root: `cargo fmt --all -- --check` clean; `cargo build --workspace` clean; `cargo test --workspace` 998 passed, 0 failed, 55 ignored (86 test binaries, all ok); `cargo clippy --workspace --all-targets -- -D warnings` 0 warnings; `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` clean; `cargo check -p taffeta-py` clean.

The 9 skips added (all on items or `let` statements, never a module or file):
- crates/taffeta-core/src/geometry/cull_tests.rs — `fn shapes()` (13-row shape fixture table)
- crates/taffeta-io/src/text.rs — `const CP1252_HIGH` (Windows-1252 table, rows of 8 by byte)
- crates/taffeta-io/tests/round_trip.rs — `const FIXTURES` (fixture name and bytes, one per line)
- crates/taffeta-materials/src/agf.rs — `let samples` in `fn every_formula_code_dispatches` (12 formula rows)
- crates/taffeta-materials/src/refindex.rs — `let samples` in `fn every_published_formula_number_loads` (9 formula rows)
- crates/taffeta-waveguide/tests/facet_array.rs — `let cases` in `fn invalid_targets_are_errors`
- crates/taffeta-waveguide/tests/roulette_deep.rs — `fn configs()`
- crates/taffeta-waveguide/tests/roulette_expander.rs — `fn configs()`
- crates/taffeta-waveguide/tests/roulette_loop.rs — `fn configs()`

Two more candidate case tables sit in `for ... in [...]` heads (crates/taffeta-seq/tests/support/sampled_mtf.rs, crates/taffeta-seq/tests/coating_cost.rs). A `#[rustfmt::skip]` there is rejected by stable rustc ("attributes on expressions are experimental", E0658), so they keep the formatter's layout rather than skipping their whole test functions.

Deliberately not skipped: the Sobol JOE_KUO table (unchanged by rustfmt), the one-value-per-line coefficient arrays such as OPTILAND_FRINGE_ON_AXIS and OPTILAND_FFT_FREQ (already that shape at HEAD, so the formatter's layout matches), and the `SellmeierN::from_pairs([...])` glass constructors in crates/taffeta-materials/src/dispersion.rs (the (B, C) pairs stay paired, one term per line).

Doc edited: README.md, a new "## Formatting" section between "## Building" and "## Third-party code" — it names `cargo fmt --all` and the root rustfmt.toml, requires `cargo fmt --all -- --check` to be clean before a commit, and reserves `#[rustfmt::skip]` for hand-aligned data tables.

Left for the coordinator: commit, then add .git-blame-ignore-revs with that hash.

