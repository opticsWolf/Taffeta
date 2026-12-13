# M1: exact polygon beam tracing for planar waveguides

Task `task_8e30304ee578`, first message 2026-12-13. Exported from the Orca inbox.

## worker_done: M1 exact polygon beam tracing complete

2026-12-13T17:54:35Z · from `structworker_74e5c872-5e36-4f27-8994-2d54e4e73a48` to `run:run_50cc0fa66d3a`

Implemented M1 exact polygon beam tracing for planar waveguides in crates/taffeta-waveguide/src/beam/ (including the addendum's 2-D slab fast path and re-weightable PathSignature) with i_overlay 9.3 (i64 engine) and full validation/speed tests in crates/taffeta-waveguide/tests/beam.rs. All verification gates pass (fmt, clippy -D warnings, rustdoc -D warnings, taffeta-py check, 1046 passed / 0 failed / 56 ignored vs 1033/0/55 baseline), every ledger closes to <= 5.6e-16, polarized Stokes totals match to < 1e-9, 1.05M-ray roulette agrees within 95% CI (1.90 sigma), and 2-D grating plate speed-up is 535.5x (1.17 ms vs 628.35 ms roulette; slab fast path 2.39x over general 3-D). What is left for later stages: M1b beam merging into polygon arrangements (on the 40-facet array unmerged beam count reaches 13,911 at cutoff 1e-4, giving 12.5x vs roulette), M1c re-weighting optimizer, and finite-pixel Gauss-Legendre quadrature.

Branch/Worktree: opticsWolf/m1-beams at C:\Users\Main\orca\workspaces\Taffeta\m1-beams (uncommitted).
git diff --stat: Cargo.lock (+43), Cargo.toml (+1), NOTICE.md (+1), crates/taffeta-py/NOTICE.md (+1), crates/taffeta-waveguide/Cargo.toml (+1), crates/taffeta-waveguide/src/lib.rs (+5), plus untracked crates/taffeta-waveguide/src/beam/{mod,poly,aperture,visibility,eyebox}.rs and crates/taffeta-waveguide/tests/beam.rs. Interaction::regions was already present on taffeta_core::interaction::Interaction and implemented by Regional/Coated, so no core or grating.rs edits were needed.

API (taffeta_waveguide::beam):
- Beam, BeamConfig (energy_cutoff, max_depth, max_interactions, eyebox, polarized, use_slab_fast_path), BeamLaunch (new, with_jones, with_field, from_source_grid), LaunchPolarization, BeamPolarization, DetectorBeam, BeamResult (ledger + accounted/imbalance/closes/stokes_total/observed_weight + beam counts), BeamTracer (new rejects curved surfaces by name, uses_slab_fast_path, trace_field), EventKey, PathSignature (exponents, area_factor, evaluate_power).
- beam::eyebox: pupil_power (exact closed-form circle-polygon area), cell_map (exact polygon-rectangle overlap, Eyebox layout), pupil_sweep (rayon parallel).

Validation tables (release, --ignored --nocapture):
- Partial-mirror cascade (beam del=0.883883476 esc=0.116116524 imbal=1.11e-16): 4x4 |Δdel|=1.16e-1 RMS=1.39e-1; 8x8 1.16e-1 / 1.26e-1; 16x16 8.88e-3 / 1.65e-2; 64x64 8.88e-3 / 1.65e-2.
- 40-mirror cascade (beam del=0.215506118 edge=0.784493882 imbal=0): 4x4 |Δdel|=2.14e-1; 8x8 3.56e-2; 32x32 2.68e-2; 64x64 4.42e-3.
- 8-facet array (beam del=0.430425200 edge=0.444048405 esc=0.125445816 cut=8.06e-5 imbal=5.55e-16): 4x4 |Δdel|=4.29e-2; 8x8 8.35e-3; 16x16 2.70e-3; 64x64 2.79e-4.
- 1-D expansion plate (beam del=0.639282816 edge=0.194050517 esc=0.166666667 imbal=0): 4x4 |Δdel|=1.39e-1 RMS=2.30e-1; 8x8 6.04e-2 / 1.62e-1; 16x16 3.01e-2 / 1.12e-1; 32x32 1.74e-2 / 1.10e-1; 64x64 8.64e-3 / 1.06e-1.
- 10^6-ray roulette CI (8-facet array, 1,048,576 rays, 6.935 s): roulette=0.4305863 +/- 0.0001504 (95% CI) vs beam=0.4304405 (|diff|=1.46e-4, 1.90 sigma).
- Polarized: single 30-deg Fresnel split and 1-D expansion plate match Tracer::trace_polarized Stokes (s0,s1,s2,s3) to < 1e-9 relative.
- Slab fast path vs general 3-D: agrees to < 1e-12 on open and absorbing rims; PathSignature re-weighting reproduces DetectorBeam::power to < 1e-12.

Speed table (release, beam + cell_map + Uniformity vs roulette < 0.1% rel SE on efficiency):
- 2-D expansion plate: slab-fast 1.17 ms (general-3d 2.80 ms, 2.39x fast-path), traced=458 split=122 culled=0 det=100 vs roulette 628.35 ms (359,424 rays) -> 535.5x speedup.
- 1-D expansion plate: slab-fast 0.168 ms vs general-3d 0.292 ms (1.73x fast-path), traced=73 det=9.
- 8-facet array (cut 1e-6): 17.23 ms, traced=3,668 split=2,230 culled=1,563 det=223 vs roulette 376.15 ms (52,224 rays) -> 21.8x speedup.
- 40-facet array (cut 1e-4): 119.03 ms, traced=13,911 split=10,848 culled=10,100 det=163 (cut_E=0.0387) vs roulette 1,487.09 ms (101,376 rays) -> 12.5x speedup (unmerged tree growth; M1b input).
- 40-mirror cascade: 2.78 ms, traced=85 split=46 culled=4 det=3 vs roulette 27.15 ms (10,240 rays) -> 9.8x speedup.
