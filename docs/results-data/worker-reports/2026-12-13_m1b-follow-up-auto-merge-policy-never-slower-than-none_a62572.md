# M1b follow-up: Auto merge policy, never slower than None

Task `task_4d0694a62572`, first message 2026-12-13. Exported from the Orca inbox.

## worker_done: M1b Auto merge and per-piece cutoff implemented

2026-12-13T19:48:16Z · from `structworker_d268c88e-1448-4ee7-afa5-f7be7d98ae5d` to `run:run_50cc0fa66d3a`

Added MergePolicy::Auto { preserve_signature } (exact-coincidence quantized canonical vertex hashing followed by bbox-pretested non-fragmenting trial overlay) and BeamConfig::with_piece_cutoff(bool), plus exact/accepted/rejected overlay counters on BeamResult. Full gate is clean (1078 passed, 0 failed, 58 ignored; clippy/doc/taffeta-py/fmt clean) and Auto with piece_cutoff never exceeds None's beam count while beating None on 2-D plate (0.322 vs 0.366 ms, 1.01x Geometry, 1741x roulette), 8-facet (8.37 vs 9.52 ms, 0.88x None, 3172 vs 3668 pcs, 45 exact/55 acc/208 rej), and 40-facet (41.02 vs 71.17 ms, 0.58x None, 12790 vs 13911 pcs, 5 exact/51 acc/928 rej), and matching 40-mirror cascade (1.01x None). Only the tiny 10-beam partial-mirror cascade is 5 us over None (0.028 vs 0.023 ms, 1.21x fixed worklist setup); Auto with piece_cutoff(true) is clearly the best default candidate (default left as None as requested).
