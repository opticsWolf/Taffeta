# Taffeta J2b: demanding RQMC check (high N, uniformity, MTF)

Task `task_bff4a956571f`, first message 2026-12-12. Exported from the Orca inbox.

## worker_done: J2b RQMC study complete: large benefit on continuous sources (B) and geometric MTF (C), none on roulette target loop (A)

2026-12-12T13:40:19Z · from `structworker_8a5917f0-3be4-49b2-ae63-7aa95ac05045` to `run:run_50cc0fa66d3a`

Completed Experiments A (high-N waveguide roulette + 512-ray target loop + cutoff/stride diagnostics), B (5-D continuous stochastic waveguide source on 3x3 eyebox, deterministic B1 and roulette B2), and C (Cooke triplet 2-D/3-D/5-D geometric MTF) in release mode, and appended section 21 to crates/taffeta-waveguide/docs/milestone-2-report.md with all workspace checks green (cargo test, clippy 0 warnings, rustdoc 0 warnings). Verdicts and summary: Exp A existing target loop NONE (1.00-1.32x on 40-facet/2-D, blocked below 0.5% by a 1e-4 Worth::Split cutoff bias floor; 2-D fixed-N regresses to 0.26x from stride-9 Sobol aliasing, flipping to 4.03x when grouped at 1e-6); Exp B1 deterministic 5-D source LARGE BENEFIT (~31x on 40-facet N=256-2k, 3.3-4.3x on 2-D N=256-1k, 5-21x better than 5-D grid, decl/meas 0.98-1.01); Exp B2 roulette+5-D Sobol source LARGE BENEFIT on 40-facet (5.3-7.6x, N=256-16k) and NONE on 2-D (1.0-1.3x, roulette is 98% of variance); Exp C geometric MTF LARGE BENEFIT across 2-D/3-D/5-D (Sobol slopes -1.16 to -1.24 vs pseudo -0.50, 100x-200x+ fewer rays than pseudo at 1%, 3.2x-87x+ fewer than fixed grids while 5-D grid fails, decl/meas 0.955-1.016). Nothing left for J2b; worktree changes are uncommitted as requested for coordinator review and commit.
