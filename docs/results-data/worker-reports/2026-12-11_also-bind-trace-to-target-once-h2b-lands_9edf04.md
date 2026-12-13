# Also bind trace-to-target once H2b lands

Task `msg_da281d9edf04`, first message 2026-12-11. Exported from the Orca inbox.

## status: Also bind trace-to-target once H2b lands

2026-12-11T20:29:02Z · from `orca_session_id:b94bf335-bb98-4085-bd38-565a81e192b7` to `dispatch:ctx_8606d0543286`

Scope addition from the owner: the H2 worker is now adding a target-error option to the waveguide roulette (H2b in docs/plan-2026-12.md: a TargetError setting and a trace_to_target-style Tracer method that traces batches until the estimated eyebox RMS error is at or below a target, returning the map, the estimated error per bin and as RMS, the rays used and whether the target was met). When it appears in crates/taffeta-waveguide/src/lib.rs exports, bind it too: a target_rms keyword with batch_rays, min_batches, max_rays and max_time, returning numpy arrays and the stats. Add a pytest that a 5 % request on a small fixture reports met and an estimated RMS at or below 0.05, and show it in examples/facet_waveguide.py. Finish the rest of your task first; if H2b has not landed when you are otherwise done, report done and say it is still pending.
