# L3: ray-tube light-level maps for the waveguide

Task `task_d2de559169cd`, first message 2026-12-13. Exported from the Orca inbox.

## worker_done: L3 waveguide ray-tube irradiance maps implemented and verified

2026-12-13T20:21:18Z · from `structworker_3f428f54-1e7b-4b8b-abba-dc225c100e8c` to `run:run_50cc0fa66d3a`

Implemented incremental 64-bit path_key on DetectorHit (with regional sub-index), PupilGrid topology meshing and finite-distance point sources, parallel bit-identical multi-sheet RayTubes in taffeta-core, and Eyebox::irradiance_map with Uniformity::from_irradiance and pupil-disc sweeps. All planar benches (partial-mirror cascade, 8-facet array, 2-D grating plate) agree with M1 to <1e-9 in interior cells and conserve energy to <1e-12 (9.99e-16 on the 40-facet cascade with 89 sheets and 9610 torn tubes), curved+point-source maps (refused by M1 by name) match a 10^7-ray roulette reference on 93.8% of cells within 95% CI with caustic folds reported, and 64x64 facet-array map cost is 7.07% of trace time at 32 threads (1.93% at 1 thread) with bit-identical results across 1/4/8 threads. Full gate passes (1085 passed, 0 failed, 59 ignored; fmt, clippy -D warnings, doc -D warnings, cargo check -p taffeta-py all clean) with no commits and okfgraph.toml untouched.
