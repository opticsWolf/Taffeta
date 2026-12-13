# Taffeta Phase K: K2 Sobol in core, then K1 unbiased roulette cutoff

Task `task_222ac65b0308`, first message 2026-12-12. Exported from the Orca inbox.

## worker_done: Phase K2 & K1 complete: scrambled Sobol in core and unbiased roulette cutoff (both K1 targets met)

2026-12-12T18:32:42Z · from `structworker_c5d6eab8-9ca3-406f-ba1a-c03928539e1d` to `run:run_50cc0fa66d3a`

Implemented Phase K2 (taffeta_core::sampling) and Phase K1 (unbiased CutoffPolicy::Roulette in taffeta-waveguide), verified all tests, clippy (0 warnings), and rustdoc (-D warnings) green across the workspace, and appended §22 to crates/taffeta-waveguide/docs/milestone-2-report.md.

K2 (taffeta_core::sampling):
- API: sobol::{MAX_SOBOL_DIMS, sobol_raw, sobol_unscrambled, sobol_scrambled, SobolIter} (32-D Joe-Kuo D6 + Laine-Karras/Burley hash Owen scrambling, Gray-code O(1)/step iterator, documented 2^m from index 0 guarantee); maps::{concentric_disk, rectangle, field_cone, wavelength_band, Spectrum} (zero-rejection, area/measure-preserving; field_cone maps concentric_disk onto transverse direction cosines l^2+m^2 <= sin^2(half_angle) for uniform projected solid angle; Spectrum uses exact cancellation-free piecewise-linear inverse CDF); sequence::{Sequence::{Pseudo, Sobol}, SequenceIter} with self-contained SplitMix64/xoshiro256**.
- Tests (15 new unit tests in taffeta-core, 229 passed): GF(2) primitivity, [0,1) range, 1-D and 2-D elementary-interval stratification for 2^m points, Gray-code iterator equivalence, 512-scramble unbiasedness for an 8-D integral, cross-scramble independence, histogram area/measure preservation for all five maps, and Spectrum inverse-CDF reproduction of a multi-segment table.

K1 (CutoffPolicy::{Truncate, Roulette} on TraceConfig, default Truncate):
- Applied at stack pop and Worth::Edge/Escape booking in both scalar and polarized loops (scaling field amplitude by sqrt(1/p) and Stokes by 1/p), booking E - energy_cutoff into roulette_adjustment for exact per-ray ledger closure, using the PRNG stream only; deterministic mode and depth/interaction caps remain truncations.
- Bias fixture (256 seeds, reduced 8-facet array, cutoff=0.04 vs 1e-12 ref): Truncate scalar RMS 45.73% (Stokes 59.06 SE) vs Roulette scalar RMS 1.83% (1.57 SE, Stokes 0.54 SE); every ray closes <= 1e-10; 1- vs 4-thread bit-identical.
- Phase H configuration (CUTOFF=1e-4, ref=1e-9, StopRule::Estimate, 16 seeds, EyeboxAware):
  40 facets: 512/1.0% Truncate 2,048 rays (16.7ms, est 0.819%, meas 0.768%, 12/16 <=1.1x) vs Roulette 2,048 rays (0.0%, 17.6ms, est 0.804%, meas 0.676%, 14/16); 512/0.3% Truncate 14,848 (meas 0.478%, 6/16) vs Roulette 15,360 (meas 0.301%, 11/16); 512/0.1% Truncate 143,872 (1,067ms, meas 0.505%, 0/16) vs Roulette 138,752 (-3.6%, 1,087ms, meas 0.0752%, 14/16); default 25/1.0% Truncate 1,475 (22.2ms, meas 0.949%, 10/16) vs Roulette 1,375 (-6.8%, 22.5ms, meas 0.860%, 11/16). Caps (4,096 rays): max_depth 213/1,048,576 (0 capped, share 0), max_inter 365/40M (0 capped).
  2-D facets: 512/1.0% Truncate 9,728 (37.9ms, est 0.982%, meas 1.279%, 6/16) vs Roulette 9,216 (-5.3%, 39.3ms, est 0.981%, meas 1.111%, 8/16); 512/0.3% Truncate 100,864 (meas 0.522%, 1/16) vs Roulette 103,424 (meas 0.276%, 12/16); 512/0.1% Truncate 923,648 (3,911ms, meas 0.470%, 0/16) vs Roulette 933,888 (+1.1%, 4,301ms, meas 0.0776%, 10/16); default 9/1.0% Truncate 9,486 (616ms, meas 1.065%, 9/16) vs Roulette 9,216 (-2.8%, 836ms, meas 1.026%, 9/16). Caps (4,096 rays): max_depth 90/1,048,576 (0 capped, share 0), max_inter 120/40M (0 capped).
- Targets: BOTH MET on both fixtures (0.1% median measured 0.0752% on 40 facets and 0.0776% on 2-D, well under 0.110%; 1% ray delta 0.0% / -6.8% on 40 facets and -5.3% / -2.8% on 2-D, well under +20%).
- Recommendation: Make CutoffPolicy::Roulette the default for TraceMode::RussianRoulette (while keeping deterministic mode always truncating) — it eliminates the 0.50% bias floor completely with no ray-count penalty at 1% and exact ledger closure. Left as Truncate for now pending owner decision.
- Files changed: crates/taffeta-core/src/lib.rs, crates/taffeta-core/src/sampling/{mod,sobol,maps,sequence}.rs, crates/taffeta-waveguide/src/{lib,trace}.rs, crates/taffeta-waveguide/tests/facet_array.rs, crates/taffeta-waveguide/docs/milestone-2-report.md. Ready for review; K3 awaits go-ahead.
