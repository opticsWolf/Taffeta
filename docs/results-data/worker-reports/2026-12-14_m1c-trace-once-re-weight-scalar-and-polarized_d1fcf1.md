# M1c: trace once, re-weight scalar and polarized

Task `task_64bfc1d1fcf1`, first message 2026-12-14. Exported from the Orca inbox.

## worker_done: M1c scalar & polarized re-weighting complete

2026-12-14T10:33:44Z · from `structworker_f23054b3-44cc-4c4f-a32c-da853073e1bc` to `run:run_50cc0fa66d3a`

Implemented M1c trace-once scalar monomial re-weighting (ScalarReweightTable) and polarized prefix-tree Jones/coherency re-weighting (PolarizedReweightTable, SpectralPolarizedReweightTable) with validity checks, spectral CIE XYZ/delta u'v'/chroma-only delta E00 maps, plan-2026-12.md update, full taffeta-py bindings/stubs/CHANGELOG/example/pytest, and docs/m1c-reweighting-report.md across two commits on opticsWolf/m1c (b245a6a, 92c3513). All accuracy, validity, determinism (1/4/8 threads bit-identical), and speed targets passed cleanly: <1e-12 relative Stokes agreement against independent full polarized M1 retrace across 8-facet array and 40-mirror cascade (6 polarization states x 3 coating designs each), 0.0037 ms scalar (<1 ms target), 0.0618 ms polarized Jones at 1e-4 / 0.1322 ms at 1e-6 (<10 ms target), 0.54 ms (16-lambda) and 1.11 ms (64-lambda) spectral, 9.43e-16 max rel Stokes diff on the Python optimisation demo, and all Rust gates (test, clippy -D warnings, doc -D warnings, fmt, taffeta-py check), 122/122 pytest, mypy --strict, and 184/184 API stub checks passing with 0 lines changed in hot trace loops. Nothing is left pending on this branch; review and merge are ready when you are.
