# C review: circular edge-bias reference

Task `task_30755d0e09bb`, first message 2026-12-14. Exported from the Orca inbox.

## worker_done: Review fixes landed (1f9d49d)

2026-12-14T07:36:30Z · from `structworker_ce3b5f6a-513d-4e74-98b1-8760e6ba5f20` to `run:run_50cc0fa66d3a`

Replaced the circular Nearest reference in bench_equal_time_colour_estimators_and_edge_bias with an independent closed-form analytic reference (exact coated/uncoated cell area fractions times S_D65 * T_coated * CMF), added both edge-on-boundary (16x4) and edge-mid-cell (15x4) tables plus an M1 vs 65,536x4 ray-tracer parity check on the expansion plate, and updated docs/colour-eyebox-report.md (commit 1f9d49d on opticsWolf/colour-cells). Measured Nearest true MC error (0.0054/0.1061 dE00 RMS), CIC's alignment-dependent edge bias (2.10 dE00 on a cell boundary vs 0.024 mid-cell alongside its 2.4-3.3x variance reduction), and confirmed M1 uses the exact same grating physics as the ray tracer (rel_Y_diff=3.30e-3, 100-lambda quadrature floor ~0.93 dE00); full Rust gate (fmt, clippy, rustdoc, check -p taffeta-py, cargo test --workspace) and Python gate (mypy --strict, 118/118 pytest) all pass. Nothing left; ready to land.
