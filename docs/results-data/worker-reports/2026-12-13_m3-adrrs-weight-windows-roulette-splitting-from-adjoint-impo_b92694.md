# M3: ADRRS weight windows (roulette + splitting from adjoint importance)

Task `task_813223b92694`, first message 2026-12-13. Exported from the Orca inbox.

## worker_done: M3 ADRRS weight windows implemented and benchmarked

2026-12-13T21:49:14Z · from `structworker_7a28969d-bf00-4fce-a555-7b3283703381` to `run:run_50cc0fa66d3a`

Implemented opt-in ADRRS weight windows (Vorba & Krivanek 2016) across scalar, polarized, and M2 CV loops with AdjointImportance backed by exact M1 forward+backprop BeamAdjointImportance and learned J3 GuideAdjointImportance, plus deterministic split RNG streams and split/cap diagnostics. Full gate passed (1101 passed, 0 failed, 66 ignored; clippy, doc, fmt, taffeta-py clean); M3 meets the >=3x fewer rays vs J3 target on all three scenes (3.97x on 40-facet, >18.7x-42x on 2-D facets, 5.91x on 2-D plate) and stacks with M2 CV for 31.6x-48.1x lower variance/ray, while deterministic remains fastest on shallow planar scenes and M2 CV alone is faster at a loose 1% target due to build overhead. Working tree is uncommitted and okfgraph.toml is untouched.
