# K1 review: Roulette default + deterministic-path regression

Task `task_1916a9712302`, first message 2026-12-12. Exported from the Orca inbox.

## worker_done: K1 review fixes complete: Roulette default, hot-path regression eliminated (+0.11%/+0.36% vs HEAD)

2026-12-12T18:47:19Z · from `structworker_c5d6eab8-9ca3-406f-ba1a-c03928539e1d` to `run:run_50cc0fa66d3a`

Made CutoffPolicy::Roulette the default for TraceMode::RussianRoulette (deterministic mode still always truncates; CutoffPolicy::Truncate remains available), eliminated the deterministic hot-path regression via const-generic loop specialization (trace_one_loop<const ROULETTE_CUTOFF: bool> and trace_polarized_loop<const ROULETTE_CUTOFF: bool> with a #[cold] #[inline(never)] cutoff_survives helper), and verified cargo test --workspace, clippy (0 warnings), and rustdoc (-D warnings) all green.

1. Re-pin / affected-test list:
- Zero ledger digests or pinned numbers changed across the workspace (tests/ledger.rs passed unchanged).
- tests/facet_array.rs::the_ledger_closes_scalar_and_polarized: updated helper Run::closes to include result.roulette_adjustment alongside the five buckets (matching TraceResult::closes), since cutoff roulette is now active by default.
- tests/roulette_deep.rs::on_the_cascade_the_look_ahead_follows_every_branch_too: set CutoffPolicy::Truncate explicitly on the aware config because the test asserts hit-for-hit equality with the truncating deterministic trace.
- Phase H 1% rows re-run (guided_target_table, 5 seeds, default batches, under Roulette default): 40 facets Estimate aware 1,425 rays / 22.43 ms / meas 0.728% (vs 1,575 / 1.127% in §19), guided 1,564 / 24.85 ms / 0.724%, Conservative aware 3,675 / 0.529%, guided 3,764 / 0.588%; 2-D facets Estimate aware 9,360 rays / 169.33 ms / meas 0.694% (vs 9,252 / 0.630% in §19), guided 9,586 / 148.07 ms / 0.904%, Conservative aware 21,717 / 0.522%, guided 21,871 / 0.486%.

2. Interleaved A/B vs HEAD (82d0140, 10 pairs, direct release test binaries in a detached worktree removed afterwards, --test-threads=1):
- polarized.rs scalar: HEAD 44.30 ms vs NEW 44.35 ms (+0.11%, within ±1.5% target).
- polarized.rs polarized: HEAD 68.70 ms vs NEW 68.95 ms (+0.36%, within ±1.5% target).
- roulette.rs deterministic: HEAD 830,574 vs NEW 844,633 rays/s (+1.69%).
- roulette.rs eyebox-aware: HEAD 728,888 vs NEW 735,294 rays/s (+0.88%).

Docs on CutoffPolicy, TraceConfig, crate root lib.rs, and §22 of milestone-2-report.md are updated. Ready for commit and K3.
