# Task G2 of docs/plan-2026-12.md (Phase G): find the regime where roulette sam...

Task `task_f5975c7e6471`, first message 2026-12-11. Exported from the Orca inbox.

## worker_done: G2 done: cutoff-proof fixture, benches, target missed by 7x (2.6x on the 0.1 % row), report §16

2026-12-11T15:33:56Z · from `term_54c21d0d-dd06-47c6-aa52-b79975f40cb8` to `run:run_50cc0fa66d3a`

G2 is done: `crates/taffeta-waveguide/tests/roulette_loop.rs` holds the returning-fold fixture (0.4 mm, n = 1.8, 80 × 24 mm, λ 532 nm, absorbing rim; 380 nm in-coupler at efficiency 1.0, so n sin θ = 1.4 and a face hit every 0.99 mm; a 665 nm fold at ±1/0.40 % whose momentum 1.612 stays inside the plate's 1.8; a 380 nm out-coupler graded 0.30 % → 2.5 % on order −1 plus a −2 ghost at 0.30 % that returns along the ladder; eye 5 mm above an 8 × 1 eyebox over 25 rays launched inside the plate), with three fast unbiasedness tests (scalar and Stokes, 256 seeds × 3 rays on a reduced plate) and three ignored benches run three times in release with medians and ranges on every clock column, and `docs/milestone-2-report.md` §16 (lines 1676–2014, additions only) reports all of it.

The tree is 1 795 / 7 295 / 117 455 / 1 992 417 / 3 219 974 branches per ray at cutoffs 1e-4 / 1e-6 / 1e-8 / 1e-9 / 1e-10 with the deepest branch 314 (315 at 1e-10), so the rim and not the cutoff closes it, and the map is converged: at 1e-10 it is bin-identical to the 1e-9 reference (rms exactly 0) and the extra 4.0e-4 of weight all lands on the rim; against the deterministic trace the eyebox-aware draw reaches 1 % RMS in 52.3 ms versus 73.7 ms at the 1 % cutoff `1e-7`, a ratio of 0.71, so the 10× target is missed by 7×, and against the F3 table form's own 0.1 %-converged row (`2e-9`, 310 610 hits/ray, 204 ms, 0.029 %) it is 0.26, missed by 2.6× — §16.6 turns that into one inequality, T_det = τ·N(c*) with τ = 0.64 µs/hit/ray against T_draw = (e₁/0.01)²·t_batch, so 10× needs N(c*) ≥ 7.9e5 at 80 mm where the plate offers 1.15e5, and the 40–120 mm sweep runs 4.89 / 10.05 / 0.70 / 1.35 / 1.69 (the last two are bounds).

Nothing of G2 is open: `cargo test --workspace` is 830 passed / 0 failed / 30 ignored, waveguide release 140 passed / 0 failed / 15 ignored, clippy `--workspace --all-targets` and `cargo doc --workspace --no-deps` are 0 warnings, and the only files I touched are the new test file and the §16 additions to the report, leaving G1's `PathStep::direction` and G3's taffeta-py work alone; the one decision the plan still has to record is which deterministic row the 10× target is charged against, because that choice alone moves the verdict between 7× and 2.6×.

