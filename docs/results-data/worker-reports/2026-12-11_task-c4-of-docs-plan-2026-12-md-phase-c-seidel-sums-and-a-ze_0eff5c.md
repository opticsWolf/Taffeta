# Task C4 of docs/plan-2026-12.md (Phase C): Seidel sums and a Zernike fit of t...

Task `task_04e1d40eff5c`, first message 2026-12-11. Exported from the Orca inbox.

## worker_done: C4 done: Seidel sums + Zernike fit, pinned to Optiland 0.6.3

2026-12-11T12:52:33Z · from `term_5b6b2bfb-bc18-4618-97d4-8160c5c0eaf5` to `run:run_50cc0fa66d3a`

Built crates/taffeta-seq/src/analysis/seidel.rs (S I-S V and C I/C II per surface plus totals: Welford's sign and normalisation, the marginal ray at the entrance pupil's semi-diameter and the paraxial chief ray through the pupil centre, conic and even-asphere r^4 terms, mirrors in the unfolded n'=n convention) and crates/taffeta-seq/src/analysis/zernike.rs (Fringe and Noll orderings, 37 terms, least squares on the Wavefront samples, rms(fit)^2 + rms(residual)^2 = rms(OPD)^2 to 1e-9), exported both from analysis/mod.rs, pinned both against Optiland 0.6.3 with a new docs/optiland_seidel_zernike_oracle.py, and appended MILESTONE section 8.
Found that Optiland's five sums are exactly the negatives of Welford's, so on the Cooke triplet the per-surface sums match to 2e-5 (the residual is the two codes' SK16/F2 Sellmeier fits) and the on-axis Zernike list to 3.8e-4, with the chromatic sums looser at 2e-2 because they differentiate the indices, and three defects outside my files: analysis/opd.rs reports the negative of the standard wavefront, its off-axis reference sphere picks up a 396-wave spurious tilt because Reference::sample weights the launch offset by the chief ray's exit direction instead of the launch direction, and it silently falls back to a 1e6 mm sphere when the stop carries no clear semi-diameter; the bench target is met at a 127-ray pupil (0.366-0.370 ms: Seidel 0.001 + OPD 0.279 + 37-term fit 0.090) and missed at Optiland's default 721 rays (2.00-2.09 ms), where the OPD trace alone is 1.59 ms.
Left: fix those three opd.rs issues and flip the pinned assertions (the tests state the negated convention rather than forcing it), and make the OPD trace 1.6x faster if the 1 ms target must hold at 721 rays; cargo test --workspace is 766 passed and 0 failed, cargo test -p taffeta-seq 152 and 0 (19 new tests), clippy --all-targets and cargo doc both 0 warnings, nothing committed and no file outside my list touched.

