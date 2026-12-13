# Taffeta Phase J3: learned survival probabilities for roulette

Task `task_4acffb2c2d35`, first message 2026-12-12. Exported from the Orca inbox.

## worker_done: J3 guided roulette implemented and measured

2026-12-12T08:30:13Z · from `structworker_4fa08894-2c9e-4511-a977-b75b07fed732` to `run:run_50cc0fa66d3a`

Implemented scalar and Stokes guided roulette under RouletteSampling, with a 256-byte-per-surface table plus sparse diffraction rows, independent budgeted pilots, frozen main batches, and a signed ledger correction documented in §19 alongside the APIs and J2 uniform call sites. At the requested 1% RMS, the shared-machine median pairs of rays and milliseconds for plain, aware, and guided respectively were 40 facets 158675/866.43, 1575/145.52, 1189/93.89 (deterministic 25/13.92), 2-D 265959/3015.85, 9261/371.95, 9460/238.13, and fold 197475/1746.06, 3475/59.66, 4064/69.95, with 64 pilot rays included in each guided row and all three performance targets missed. Workspace tests (908 passed, 47 ignored), Clippy, and denied-warning rustdoc passed, with 256-seed deviations of 2.07 SE scalar, 0.59 SE Stokes, 1.86 SE reflection-only, and 1.44 SE randomized, closed ledgers and bitwise 1-versus-4-thread maps, leaving quiet-machine remeasurement for review.
