# J3 review: stopping inflation becomes opt-in

Task `task_00d297ee9b79`, first message 2026-12-12. Exported from the Orca inbox.

## worker_done: J3 review complete: opt-in StopRule and two-rule 24-seed tables

2026-12-12T10:17:29Z · from `structworker_5c3f4245-c037-4553-9937-892306065cb0` to `run:run_50cc0fa66d3a`

Added StopRule { Estimate, Conservative } (default Estimate, re-exported at crate root) with TargetError::stop_rule and TargetError::with_stop_rule, keeping TargetedTrace::rms uninflated in both modes, added default_stop_rule_matches_pre_j3_first_crossing while running stopping_rule_honours_binding_target_for_aware_and_guided under StopRule::Conservative, and updated §19 of milestone-2-report.md. Over 24 seeds at CUTOFF=1e-4 (1e-9 reference), StopRule::Estimate restores Phase H cost (40 facets aware: 1475 [1125-1950] rays, 22.63 ms, med 0.780%, 20/24 <=1.1%; guided: 1614 rays, 26.12 ms, med 0.889%, 20/24 <=1.1%; 2-D aware: 9351 rays, 158.58 ms, med 0.967%, 17/24 <=1.1%; guided: 9433 rays, 140.95 ms, med 0.973%, 17/24 <=1.1%; fold aware: 3150 rays, 51.47 ms, med 0.534%, 21/24 <=1.1%; guided: 3539 rays, 55.07 ms, med 0.624%, 21/24 <=1.1%), while StopRule::Conservative achieves >=87.5% <=1.1% at ~2.4x rays (40 facets aware: 3725 rays, 60.42 ms, med 0.573%, 21/24; guided: 3964 rays, 56.88 ms, med 0.530%, 23/24; 2-D aware: 21897 rays, 370.57 ms, med 0.780%, 24/24; guided: 22024 rays, 328.33 ms, med 0.790%, 23/24; fold aware: 7850 rays, 129.13 ms, med 0.429%, 24/24; guided: 8889 rays, 132.56 ms, med 0.460%, 24/24), and guided misses all three plan targets under both rules. Workspace tests, clippy (-D warnings), and rustdoc (-D warnings) all pass with zero warnings; ready for coordinator review and commit.
