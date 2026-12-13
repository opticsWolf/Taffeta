# L3 follow-up: path-key hot-path A/B, CI coverage breakdown

Task `task_0a6976b6ed4a`, first message 2026-12-13. Exported from the Orca inbox.

## worker_done: L3 follow-up: path_key A/B <= 2% and curved+point CI coverage verified

2026-12-13T20:35:26Z · from `structworker_3f428f54-1e7b-4b8b-abba-dc225c100e8c` to `run:run_50cc0fa66d3a`

Measured trace-only release A/B cost of path_key against 28d4585 layout, optimized non-regional lookup via SceneSurface::is_regional and regional single-scan via Interaction::interact_with_region (bringing facet_8_det_64x64 from +2.42% to -0.49%, plate_2d_det_64x64 from +3.59% to -0.12%, and facet_8_roulette_50k to +0.68%, median of 3 quiet interleaved 1-thread pairs), and removed the temporary cfg switch. Diagnosed the earlier 93.8% curved+point CI coverage as using z=1.96 with B=20 batches (df=19, theoretical coverage 93.5%); switching to B=100 batches of 100k rays (10^7 rays, df=99, 2304 interior cells, 0 edge cells, 0 folds, binomial sigma=0.454%) gives 2196/2304 (95.31%, z1.96: 2187/2304 = 94.92%), well above 95%-2*sigma (94.09%) with an assertion added. Full gate passes (cargo fmt --all --check, cargo test --workspace, clippy -D warnings, doc -D warnings, cargo check -p taffeta-py all clean) with no commits and okfgraph.toml untouched.
