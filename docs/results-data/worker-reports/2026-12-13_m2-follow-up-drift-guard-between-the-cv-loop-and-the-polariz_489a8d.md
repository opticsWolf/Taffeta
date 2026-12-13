# M2 follow-up: drift guard between the CV loop and the polarized loop

Task `task_1ab890489a8d`, first message 2026-12-13. Exported from the Orca inbox.

## worker_done: M2 drift guard added and bit-for-bit verified

2026-12-13T21:13:05Z · from `structworker_214ff3f5-0a4d-4ffb-afef-0cdecfed5328` to `run:run_50cc0fa66d3a`

Kept trace_one_cv_loop separate from trace_polarized_loop (zero hot-path change), added full target ledger buckets to CvRayResult, aligned RNG consumption and polarized-power-proportional draws with trace_polarized_loop (retaining the 50/50 defensive mixture fallback only when f < 1e-12*g such as Brewster's angle), added cross-referencing drift-guard comments to both loops, and added cv_loop_matches_polarized_loop_bit_for_bit testing deterministic mode and 24 roulette seeds (Plain and EyeboxAware, CutoffPolicy::Roulette and Truncate) on both the reduced H2 facet array and a 2-D grating plate. Every ledger bucket, interaction count, and detector hit (surface, point, energy, and all four Stokes components) matches trace_one_polarized bit for bit across all 196 test cases, and the H2 40-facet release bench improved to 149.8x/279.3x efficiency and 43.1x/206.5x map RMS variance reduction at 0.952x per-ray time. The full gate (cargo fmt --all --check, clippy -D warnings, doc -D warnings, cargo check -p taffeta-py, and all 1095 workspace tests) passes with nothing left.
