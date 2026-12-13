# Task C3 of docs/plan-2026-12.md (Phase C): sequential robustness. Read the pl...

Task `task_b81a3cf2b812`, first message 2026-12-11. Exported from the Orca inbox.

## worker_done: C3 sequential robustness: aiming fallback, telecentric launch, elliptical apertures, signed retardance

2026-12-11T12:52:58Z · from `term_3e48817f-26f5-49a4-9856-fb8639b1dc24` to `run:run_50cc0fa66d3a`

Added the multi-start aiming fallback (AimPath reports Paraxial/Newton/MultiStart) and the telecentric launch parameterisation to aiming.rs + paraxial.rs, elliptical solved clear apertures to footprint.rs, and signed retardance to analysis/polarized.rs, with 9 new tests and MILESTONE sections 1, 2 and 7 updated. The fisheye case is US 10,203,487 B2 Example 1 transcribed from Optiland's wide-angle aiming test: 0/20/40/60 degrees still converge on the direct path in 1/4/5/9 iterations with residuals 0/2.45e-10/6.92e-11/9.75e-12 mm, 70 and 80 degrees fail without the fallback (25 iterations, no stop hit) and converge through fallback start 13 to 1.02e-11 and 8.08e-10 mm; the telecentric relay's chief rays leave the object at slopes 8.8e-18 and 2.2e-17 (goal 1e-12) with image heights matching m = -f2/f1 to 1e-12 paraxially, and the elliptical Cooke apertures (front surface 8.125133 x 8.876160 mm) keep every one of 5280 re-traced footprint points inside with no recorded number moved. cargo test --workspace green (765 passed, 13 ignored, three consecutive runs), clippy and cargo doc clean workspace-wide, nothing committed; the only in-flight hazard was C4's tests/seidel_zernike.rs and C1's waveguide roulette test failing transiently mid-edit, both green now.
