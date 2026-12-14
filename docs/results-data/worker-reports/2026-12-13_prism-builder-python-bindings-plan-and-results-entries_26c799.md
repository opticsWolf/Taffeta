# Prism builder: Python bindings, plan and results entries

Task `task_06295626c799`, first message 2026-12-13. Exported from the Orca inbox.

## worker_done: Prism builder bound in Python, documented

2026-12-13T23:20:05Z · from `term_e324635d-1eb3-4a31-830a-e15612b4587e` to `run:run_50cc0fa66d3a`

Bound the prism builder in crates/taffeta-py (PrismSection, PrismBuilder, Prism, a Prism scene owner in with_scene, and PathStep.direction so exit angles are measured from recorded paths), added examples/prism_deviation.py and tests/test_prism.py (10 tests pinning minimum deviation 2asin(n sin A/2)-A, the 90 degree TIR turn, the Dove's parallel inverted exit, the ends' edge bucket, the per-ray ledger, the sections' rejection rules and a prism traced through a source grid and eyebox), and wrote the plan entry plus results.md sections 2, 3.7, 4.10, 5.3, 5.8, 7 and 9 with the Frame bug's scope. 1112 Rust tests pass (0 failed, 66 ignored), 105 pytest, and clippy --all-targets -D warnings, cargo doc -D warnings, cargo fmt --check, cargo check -p taffeta-py and mypy --strict are clean on the rebuilt wheel (130 API-reference names); the Frame scope is recorded as verified: looking_along(p,-z) was not affected, only exact-matrix frames, FacetSpec::frame being the only exposed caller on main. Committed on opticsWolf/prism-py as ceb5945, nothing pushed, no publication; roof and pentaprism prisms with per-face coated mirrors and the sequential dispersing-wedge presets reusing PrismSection vertices remain deferred.
