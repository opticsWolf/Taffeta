# M2: control variates for stochastic waveguide runs

Task `task_ad95fa086236`, first message 2026-12-13. Exported from the Orca inbox.

## worker_done: M2 control variates implemented and gated

2026-12-13T21:06:40Z · from `structworker_214ff3f5-0a4d-4ffb-afef-0cdecfed5328` to `run:run_50cc0fa66d3a`

Implemented shared-path polarized-vs-scalar control variates (ControlMap from M1 beams, L3 tubes, or deterministic traces; Unit/Fixed/PilotOptimal beta; Tracer::trace_one_cv, trace_cv, trace_to_target_cv, trace_to_target_sampled_cv) and second-tier CRN (Tracer::trace_to_target_sampled_crn) in taffeta-waveguide with zero changes to existing plain or deterministic hot loops. On the H2 40-facet polarized fixture, shared-path CV achieves 133.8x/150.5x efficiency variance reduction (s/p, beta=1), 30.8x/53.8x map RMS, 45.5x/161.1x min/max, 13.6x/39.1x nine-point, and 22.3x/54.4x CV jackknife variance reduction at 0.934x per-ray time (1.47x faster wall-clock to 0.2% RMS including M1 build, 29.5x excluding M1), agrees with a 10^7-ray plain reference within 0.75 sigma across 256 seeds, and shows CRN gains of 1.2x-2.1x on curved vs planar plates with zero bias (z=0.51 over 256 seeds). All 1094 workspace tests, clippy -D warnings, doc -D warnings, cargo check -p taffeta-py, and cargo fmt --all --check pass with nothing left for M2 (Python bindings deferred as specified).
