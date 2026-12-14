# L4 review: ThinLens transport, off-path A/B vs main, polarized loop

Task `task_c58b0582d283`, first message 2026-12-14. Exported from the Orca inbox.

## worker_done: L4 review items complete: rebased on c021995, ThinLens, polarized waveguide, zero-regression off-path A/B

2026-12-14T01:00:03Z · from `structworker_e4e2f234-dc84-4b02-b127-78be5a9a260e` to `run:run_50cc0fa66d3a`

Rebased opticsWolf/l4-differentials onto main (c021995), implemented exact ThinLens differential transport plus invalid-differential refusal/reporting for unknown direction-changing Transmitted interactions, added const-generic opt-in differentials to the waveguide polarized loop with Eyebox helpers, moved the report to docs/l4-differentials-report.md, and committed 3b4dcc2. All new validations and interleaved 10-run main-vs-branch off-path A/B benchmarks pass: ThinLens matches whole-ray O(h^2) finite differences (<1e-9 dp, <1e-10 dd) and closed-form f=50 mm focus, unknown Transmitted deflectors are flagged invalid and excluded, polarized vs scalar differential maps match to <1e-12 on polarization-independent coatings, polarized H2 8-facet differential maps match the 10^7-ray polarized binned reference (0.683410 vs 0.683437, 28/30 = 93.3% 95% t-CI coverage), and after splitting taffeta-seq/src/differential.rs and taffeta-waveguide/src/trace_diff.rs into separate CGUs and keeping DetectorHit/LoopScratch identical to main, all 8 off-path workloads (H2 40-facet, 2-D plate, seq scalar/packet) show zero regression beyond noise (-17.5% to +3.2% with overlapping ranges). Full workspace gate (cargo test, clippy -D warnings, rustdoc -D warnings, cargo check -p taffeta-py, fmt --check) is clean; branch is ready for merge review.
