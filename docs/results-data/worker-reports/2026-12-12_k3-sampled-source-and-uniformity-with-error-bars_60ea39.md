# K3: sampled source and uniformity with error bars

Task `task_c2a17160ea39`, first message 2026-12-12. Exported from the Orca inbox.

## escalation: Worker has made no progress

2026-12-12T19:14:44Z · from `structworker_c5d6eab8-9ca3-406f-ba1a-c03928539e1d` to `run:run_50cc0fa66d3a`

Worker structworker_c5d6eab8-9ca3-406f-ba1a-c03928539e1d has made no progress on task "K3: sampled source and uniformity with error bars" (task_c2a17160ea39) for 10 min. It may be waiting on a slow reply, stuck on a tool, or the machine may be busy. It is still running; nothing was stopped.

## worker_done: Phase K3 complete: StochasticSource, jackknife uniformity error bars, B1 targets met (20.5x / 2.4x)

2026-12-12T19:32:26Z · from `structworker_c5d6eab8-9ca3-406f-ba1a-c03928539e1d` to `run:run_50cc0fa66d3a`

Implemented Phase K3 (StochasticSource, UniformitySpread/UniformityEstimate with leave-one-batch-out jackknife error bars, Tracer::trace_to_target_sampled[_polarized] with optional uniformity stopping, and Eyebox::at_positions / Tracer::trace_sampled_positions[_polarized]), added §23 to crates/taffeta-waveguide/docs/milestone-2-report.md, and verified cargo test --workspace, clippy (0 warnings), and rustdoc (-D warnings) all green.

1. B1 reproduction through public API (deterministic 1e-6, 3x3 eyebox, 5-D StochasticSource, StopRule::Estimate, 16 seeds):
- 40 facets (batch=256, 1.0%, ref 32,768 rays, ref_SE 0.1438%): Pseudo 20,992 rays [18,176-23,552] (29.0s, est 0.994%, meas 0.960%, cal 0.962, 16/16) vs Sobol 1,024 rays [1,024-1,792] (1.76s, est 0.901%, meas 0.939%, cal 1.005, 16/16) => Pseudo/Sobol = 20.50x (target >= 3x MET).
- 2-D facets (ref 16,384 rays, ref_SE 0.1180%): at batch=256 / 1.0%, both hit the 4x256=1,024 floor (Pseudo est 0.884%/meas 0.745%/cal 0.871 vs Sobol est 0.489%/meas 0.544%/cal 1.135, 3.27x lower variance); unfloored at batch=64 / 1.0%: Pseudo 768 [576-960] (est 0.981%, meas 1.040%, cal 1.060) vs Sobol 320 [256-512] (est 0.930%, meas 0.982%, cal 0.996) => 2.40x (target >= 2x MET); at batch=256 / 0.5%: Pseudo 3,328 vs Sobol 1,024 => 3.25x (cal 1.036 / 1.060).

2. Calibration (measured/estimated RMS across 32 seeds; leave-one-batch-out jackknife for uniformity):
- 40 facets (8x256=2,048 rays): Pseudo map 1.044, min/max 0.999, 9pt 0.999, cv 1.067; Sobol map 1.125, min/max 1.212, 9pt 1.212, cv 1.250.
- 2-D facets (4x256=1,024 rays): Pseudo map 1.023, min/max 0.900, 9pt 0.900, cv 0.939; Sobol map 1.089, min/max 1.126, 9pt 1.126, cv 1.254 (boundary at B=4).
- Fast tests in tests/sampled_source.rs verify unbiasedness (0.36 SE Sobol / 0.88 SE Pseudo), ledger closure <= 1e-10, 1- vs 4-thread bit-identity, uniformity target stopping, closed-form jackknife SE, and bit-identical multi-position agreement against separate runs.

3. Interleaved A/B vs e525c41 (8 pairs, detached worktree, direct release binaries, --test-threads=1; no hot-path code touched):
- polarized.rs scalar: 45.50 vs 44.30 ms (-2.64%); polarized: 68.45 vs 70.45 ms (+2.92%, 4/8 wins each, shared-machine jitter).
- roulette.rs det: 840.5k vs 829.2k rays/s (-1.34%); aware: 730.0k vs 735.5k rays/s (+0.75%).

Files changed: crates/taffeta-waveguide/src/{source,eyebox,trace,lib}.rs, crates/taffeta-waveguide/tests/{sampled_source,facet_array}.rs, crates/taffeta-waveguide/docs/milestone-2-report.md. Ready for K3 review.
