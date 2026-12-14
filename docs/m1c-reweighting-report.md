# M1c: Trace Once, Re-Weight Without Retracing — Scalar and Polarized

Date: 2026-12-14
Branch: `opticsWolf/m1c`

## 1. Architecture Summary

- **Design-variable model (`crates/taffeta-waveguide/src/beam/reweight.rs`):**
  - `RegionKey { surface, region }` addresses any optical surface or regional footprint.
  - `ScalarDesign` maps `EventKey { surface, region, kind }` to scalar branch efficiencies (unlisted events keep their observed base weights).
  - `CoatingDesign` maps `RegionKey` to any `Arc<dyn Coating>` (`NavetteCoating`, `CoatingLut`, `IdealCoating`, `FresnelCoating`; unlisted regions keep their base scene coating). `CoatingDesign::from_scene_diff(base, modified, λ)` extracts per-region coating changes while refusing geometry, refractive-index, or interaction-kind changes.
  - `SourcePolarization` supports any pure `JonesVector` (linear `s`, `p`, `±45°`, circular, arbitrary), `Unpolarized`, and arbitrary partially polarized `Stokes`.
- **Scalar re-weighting (`ScalarReweightTable`):**
  - Built from a signature-preserving `BeamResult` (`BeamTracer::trace_scalar_reweight` uses `MergePolicy::Signature` by default) and an eyebox grid.
  - Merges all detector beams sharing identical sparse `(surface, region, branch_kind)` exponent vectors into flat CSR arrays with exact precomputed polygon–cell overlap weights.
  - Symmetric topology check: any `ScalarDesign` assigning a non-zero efficiency to an `EventKey` absent from the table's traced events (e.g. a base `R = 0` cascade slab face or an untraced diffraction order) is refused with `Error::InvalidParameter`.
- **Polarized re-weighting (`PolarizedReweightTable`, `PolarizedReweightWorkspace`, `SpectralPolarizedReweightTable`):**
  - Traces geometry once using unpolarized branch weights so both `s` and `p` channels survive symmetrically (even near Brewster's angle).
  - Interns unique `(surface, region, cos θ_i, front_face, n1, n2)` interface hits into a flat `queries` table (recording `has_tir`, `has_reflected`, and `has_transmitted` strictly for branches with `weight > 0.0`, reducing 5,887–15,719 path events to 172–331 unique coating queries on the 40-facet array).
  - Interns ordered `(parent, R_k, edge)` prefixes into a topological prefix tree (trie), records every path cut by `energy_cutoff`, `max_depth`, or `max_interactions` as a terminal `CutLeaf`, and prunes dead-end branches that do not reach any detector leaf or cut point.
  - **Reusable evaluator workspace:** `PolarizedReweightWorkspace` (used via `evaluate_with_workspace` and automatically via a thread-local scratch buffer inside `evaluate` and `evaluate_mueller`) eliminates per-call heap allocations for `j_mats` and `query_amps`, making prefix-tree caching **`14.5–15.7×` faster** than an uncached per-leaf path walk.
  - Propagates 2×2 complex Jones matrices in one linear topological pass (`J_i = diag(amp_s, amp_p) · R_i · J_parent`, skipping `R_i` when identity), transforms source polarization at deduplicated detector leaves via the 2×2 coherency matrix `C' = J C J†` (and the fast `0.5 · J J†` path for unpolarized input), and evaluates the exact per-design **culled-tail power bound** (`culled_power_bound`, Stokes `S0` arriving at all cut points under the new design). Chosen over 4×4 Mueller transport by direct measurement: 2×2 coherency is **`3.04–3.19×` faster** than 4×4 Mueller on the 40-facet array.
  - **Spectral re-weighting:** `SpectralPolarizedReweightTable` detects whether the scene has any dispersive glass or diffractive grating across the discrete `(λ, w)` set (`EqualPower` from `SpectralSource`). Non-dispersive scenes trace geometry **once** and share one table across all wavelengths (`traced_per_wavelength == false`); dispersive scenes trace once per wavelength in parallel (`traced_per_wavelength == true`). Wavelengths evaluate in parallel with rayon and reduce sequentially in sample order for bit-identical results at 1 / 4 / 8 threads, returning `XyzMap`, `ColourMap`, `Δu′v′`, luminance-normalised chroma-only `ΔE₀₀`, and wavelength-weighted `culled_power_bound`.
  - **Symmetric validity checks:** Refuses out-of-range surfaces/regions, non-interface surfaces/regions (detectors, absorbers, diffractive gratings, thin lenses), geometry/index/interaction changes via `from_scene_diff`, and refuses any coating override that introduces transmission at a stored TIR or opaque reflector query (`max(Ts, Tp) > 1e-12`) OR introduces reflection where no reflected branch was traced (`max(Rs, Rp) > 1e-12`, e.g. base `R = 0` cascade slab faces).
- **Hot-path isolation:** `trace.rs`, `hero.rs`, `BeamTracer::trace_field`, and `BeamTracer::trace_field_merged` are **0 lines changed**. Only a default method `Interaction::coating_arc` (overridden by `Coated`, `Regional`, `GuidedGrating`) was added so `PolarizedReweightTable` is `'static + Send + Sync`.
- **Plan update:** Updated `docs/plan-2026-12.md` §M1c to overrule "monomials only, polarized left out" and record the polarized re-weighting specification and targets.
- **Python bindings (`crates/taffeta-py/src/reweight.rs`):**
  - Exposes `BeamConfig`, `BeamLaunch`, `BeamResult`, `BeamTracer`, `ScalarDesign`, `CoatingDesign`, `SourcePolarization`, `ScalarReweightTable`, `ScalarReweightResult`, `PolarizedReweightTable` (with `cut_leaves`), `PolarizedReweightResult` (with `culled_power_bound`), `SpectralPolarizedReweightTable`, and `SpectralReweightResult` (with `culled_power_bound`), all releasing the GIL via `py.detach` and returning NumPy arrays.
  - Updated `__init__.py`, `_taffeta.pyi` (184/184 names verified by `render_api_reference.py`), `CHANGELOG.md`, `examples/reweight_optimize.py` (monitors `culled_power_bound`, warns/retraces when it exceeds tolerance, and confirms the optimum by full retrace), and `tests/test_reweight.py`.

## 2. Validation Targets

| Target | Test | Threshold | Measured | Status |
|---|---|---|---|---|
| Scalar re-weighting vs full retrace (40-mirror cascade & 8-facet array) | `tests/beam_reweight.rs::scalar_reweight_matches_full_retrace_to_1e_12_on_cascade_and_facets` | `< 1e-12` rel | `< 1e-12` rel on delivered & every cell | **PASS** |
| Scalar evaluation speed on 40-facet array | `tests/beam_reweight.rs::m1c_speed_and_ablation_benchmarks` (release, 15 runs) | `< 1 ms` | **`0.0051 ms`** `[0.0050..0.0054]` (`196×` under target) | **PASS** |
| Polarized re-weighting vs full polarized M1 retrace (8-facet array & 40-mirror cascade × `s, p, ±45°, circular, unpolarized` + partially polarized × 3 coating designs each) | `tests/beam_reweight.rs::polarized_reweight_matches_full_retrace_to_1e_12_on_facet_array_and_cascade` | `< 1e-12` rel on Stokes per cell | `< 1e-12` rel across all 36 (scene × design × state) pairs; Mueller & uncached also `< 1e-12` | **PASS** |
| Polarized exactness on the **40-facet array** (all 6 inputs × 3 coating designs) | `tests/beam_reweight.rs::polarized_reweight_exactness_on_40_facet_array_all_six_states_and_three_designs` | `< 1e-12` rel at cutoff 0 (`max_depth=14`); bound covers full-depth (`cutoff=1e-6`) | `< 1e-12` rel on every cell across all 18 (design × state) pairs at cutoff 0; `culled_power_bound` covers full-depth difference on all 18 pairs | **PASS** |
| Culled-tail accounting bound on 40-facet array (`1e-4` & `1e-6`) | `tests/beam_reweight.rs::culled_tail_bound_covers_retrace_difference_on_40_facet_array` | `culled_power_bound >= \|reweight - retrace(0)\|` | Bound holds on base, steep ramp, and ghost-amplifying 65 nm uniform designs at both `1e-4` and `1e-6` | **PASS** |
| Polarized single-wavelength evaluation speed on 40-facet array | `tests/beam_reweight.rs::m1c_speed_and_ablation_benchmarks` (release, 15 runs) | `< 10 ms` | **`0.0858 ms`** (Jones, `1e-4`), **`0.0827 ms`** (unpol, `1e-4`), **`0.4691 ms`** (Jones, `1e-6`) (`21–116×` under target) | **PASS** |
| Spectral re-weighting (non-dispersive single trace & dispersive N-BK7 per-λ trace) vs independent `trace_spectral_xyz` | `tests/beam_reweight.rs::spectral_reweight_non_dispersive_and_dispersive_and_thread_determinism` | `< 1e-11` rel XYZ; `traced_per_wavelength` accurate | `< 1e-11` rel XYZ; non-dispersive `false`, dispersive N-BK7 `true`; `Δu′v′` & chroma-only `ΔE₀₀` computed | **PASS** |
| Parallelism & bit-identical determinism at 1 / 4 / 8 threads | `tests/beam_reweight.rs::spectral_reweight_non_dispersive_and_dispersive_and_thread_determinism` | Bit-identical (`to_bits()`) | Exact `to_bits()` match at 1, 4, and 8 threads | **PASS** |
| Symmetric validity checks (geometry change, non-interface, TIR → T, R=0 → R on cascade slab faces, scalar untraced event key) | `tests/beam_reweight.rs::validity_checks_refuse_geometry_changes_and_tir_to_transmission` | Clear `Err` | Refuses detector coating, out-of-range id, `ThinLens` diff, TIR → T, cascade slab-face R=0 → R (polarized & scalar), and untraced diffraction order | **PASS** |
| Optimisation demo (coordinate search over per-facet SiO₂ thicknesses, s-polarized, confirmed by full retrace) | `tests/beam_reweight.rs::coordinate_search_improves_polarized_eyebox_uniformity_and_matches_retrace` & `examples/reweight_optimize.py` | Improves uniformity; matches retrace; monitors `culled_power_bound` | `2.48×` uniformity improvement (`0.0983 → 0.2439`) in `15.47 ms` (101 evals); `actual \|reweight - retrace\| = 7.60e-6 <= culled_power_bound` | **PASS** |
| Python bindings, stubs, API reference, CHANGELOG, pytest, `mypy --strict` | `maturin build --release`, `pytest`, `mypy --strict`, `render_api_reference.py` | All pass, 0 mypy errors | `122/122` pytest pass, `mypy --strict` clean (18 files), `184/184` stub names match | **PASS** |
| Rust workspace gates (`test`, `clippy -D warnings`, `doc -D warnings`, `fmt --check`, `check -p taffeta-py`) | All cargo commands | 0 failures, 0 warnings | All pass cleanly | **PASS** |

## 3. Release Speed & Ablation Table (40-Facet Array, 15 Runs)

Measured in release mode (`cargo test --release -p taffeta-waveguide --test beam_reweight m1c_speed_and_ablation_benchmarks -- --ignored --nocapture --test-threads=1`), **15 independent runs per row** after warmup, quoting **median `[min..max]`**:

| Mode / Workload (40-facet array, 40×4 eyebox) | Trace-once build | Evaluation time (median `[min..max]`) | Structure counts | Ratio / Notes |
|---|---:|---:|---|---|
| **Scalar monomial (`1e-4`)** | `29.39 ms` | **`0.0051 ms`** `[0.0050..0.0054]` | 127 beams → 33 monomials, 62 events | **196× under `< 1 ms` target** |
| **Polarized Jones (`1e-4`, reusable workspace)** | `29.43 ms` | **`0.0858 ms`** `[0.0853..0.0865]` | 8,886 tree nodes, 127 leaves, 3,755 cut leaves, 172 queries | **116× under `< 10 ms` target** |
| **Polarized Unpolarized (`1e-4`, `0.5·JJ†`)** | `29.43 ms` | **`0.0827 ms`** `[0.0824..0.0838]` | Same | Fast coherency path |
| **Polarized 4×4 Mueller (`1e-4`, unpol)** | `29.43 ms` | `0.2513 ms` `[0.2492..0.2550]` | Same | **`3.04×` slower** than 2×2 coherency |
| **Polarized without prefix cache (`1e-4`)** | `29.43 ms` | `1.2427 ms` `[1.2359..1.2850]` | Same leaves + cut leaves walked unshared | Prefix cache is **`14.48×` faster** |
| **Polarized Jones (`1e-6`, reusable workspace)** | `222.34 ms` | **`0.4691 ms`** `[0.4618..0.4816]` | 54,098 tree nodes, 324 leaves, 21,262 cut leaves, 331 queries | **21× under `< 10 ms` target** |
| **Polarized Unpolarized (`1e-6`, `0.5·JJ†`)** | `222.34 ms` | **`0.4563 ms`** `[0.4492..0.4622]` | Same | Fast coherency path |
| **Polarized 4×4 Mueller (`1e-6`, unpol)** | `222.34 ms` | `1.4538 ms` `[1.4365..1.5005]` | Same | **`3.19×` slower** than 2×2 coherency |
| **Polarized without prefix cache (`1e-6`)** | `222.34 ms` | `7.3843 ms` `[7.3461..7.4573]` | Same leaves + cut leaves walked unshared | Prefix cache is **`15.74×` faster** |
| **Spectral Polarized, 16 `EqualPower` λ (`1e-4`)** | `29.43 ms` (1×) | **`0.3600 ms`** `[0.3281..0.4340]` | Non-dispersive single trace, rayon parallel | Full XYZ + `ColourMap` + chroma `ΔE₀₀` |
| **Spectral Polarized, 64 `EqualPower` λ (`1e-4`)** | `29.43 ms` (1×) | **`0.7097 ms`** `[0.6446..0.7537]` | Non-dispersive single trace, rayon parallel | **0.71 ms for all 64 wavelengths** |

**Key findings from the 15-run ablation:**
1. **Prefix-tree caching pays off dramatically (`14.48–15.74×` speedup)** once per-call `j_mats` allocation is removed via `PolarizedReweightWorkspace` / thread-local scratch — even while computing exact culled-tail bounds across 3,755–21,262 cut points!
2. **2×2 coherency beats 4×4 Mueller by `3.04–3.19×`** with zero accuracy loss (`< 1e-12` agreement on all Stokes components).
3. **Coating query deduplication** (`172` queries at `1e-4`, `331` at `1e-6`) keeps TMM solve overhead minimal, and thread-local workspace reuse cut 64-λ spectral evaluation from `1.11 ms` to **`0.71 ms`**.

## 4. What Failed and Why (Including Review Fixes)

1. **One-sided topology check (caught in review of `b245a6a`):** The initial `eval_queries` checked TIR → transmission and opaque → transmission, but not `R = 0` → reflection (and `has_reflected` was set even when `branch.weight == 0.0`), while `ScalarReweightTable::evaluate` ignored untraced event keys. Fixed symmetrically: `has_tir` / `has_reflected` / `has_transmitted` require `branch.weight > 0.0`, `eval_queries_into` refuses both untraced transmission and untraced reflection (`> 1e-12`), and `ScalarReweightTable::evaluate` refuses any non-zero weight on an `EventKey` absent from the table. Verified on cascade slab faces (`IdealCoating::splitter(0.0)`).
2. **Silent culled-tail omission (caught in review of `b245a6a`):** Paths cut by `energy_cutoff`, `max_depth`, or `max_interactions` were previously discarded, leaving no per-design bound when a new coating amplified culled ghost paths. Fixed by retaining every cut point as a terminal `CutLeaf` in the prefix tree and reporting `culled_power_bound` on every evaluation (Rust and Python); verified on the 40-facet array at `1e-4` and `1e-6` against cutoff-0 retraces.
3. **Per-call `j_mats` allocation masking prefix-cache gain (caught in review of `b245a6a`):** Allocating `vec![IDENTITY_2X2; n_nodes]` on every `evaluate` call caused the cached path (`0.0618 ms`) to lose to the uncached walk (`0.0517 ms`) on small trees. Adding `PolarizedReweightWorkspace` and a thread-local scratch buffer removed the allocation; the prefix cache now wins by **`14.48×`** (`1e-4`) and **`15.74×`** (`1e-6`) over 15 runs.
4. **Initial `energy_cutoff = 1e-12` on `IdealCoating` 8-facet array:** Isotropic 5% splitters reflect 5% on every ghost pass, hitting `max_interactions = 1_000_000`. Using finite `max_depth = 14` with `energy_cutoff = 0.0` for exactness tests (and `culled_power_bound` for full-depth cutoff traces) resolved this cleanly.

## 5. Deviations

- **Zero lines changed in `trace.rs`, `hero.rs`, `BeamTracer::trace_field`, and `BeamTracer::trace_field_merged`:** All M1c code lives in `crates/taffeta-waveguide/src/beam/reweight.rs`, so no A/B regression check against `main` on the default monochromatic or M1/M1b hot paths is needed.
- **Added `Interaction::coating_arc(&self) -> Option<Arc<dyn Coating>>` default method in `taffeta-core`:** Allows `PolarizedReweightTable` to own base coatings and be `'static + Send + Sync` without changing any existing `Interaction` implementor outside `Coated`, `Regional`, and `GuidedGrating`.
- **Plan text updated:** `docs/plan-2026-12.md` §M1c updated per owner direction to require polarized re-weighting.

## 6. Open Risks

- **Depth-limited `culled_power_bound` conservatism:** When a beam hits `max_depth` while still carrying large guided power (e.g. `max_depth = 14` on a 10-facet array where the main guided beam hasn't reached the absorbing end wall yet), `culled_power_bound` conservatively includes the full guided power arriving at the depth cut (e.g. `0.90` even if only `7.6e-6` would reach the eyebox). Using a `max_depth` large enough for the primary guided beam to exit or hit the end wall (e.g. `max_depth = 64`) keeps `culled_power_bound` tight to the actual `energy_cutoff` ghost tail.
- **Cold-cache `NavetteCoating` first evaluation:** `NavetteCoating` caches TMM solves internally; the first evaluation of a brand-new stack pays ~1–2 µs per unique query (~0.3 ms for 172 queries on 40 facets), still far below the `< 10 ms` target. For multi-layer stacks with many layers, wrapping in a `CoatingLut` avoids TMM solves altogether.
- **Prefix-tree quantization (`1e-13`):** `cos θ_i` and `R_k` are quantized at `1e-13` for trie deduplication. On all tested waveguides (up to 64 bounces, 40 facets, 40 mirrors), Stokes agreement against full retrace is `< 1e-12` (typically `1e-15`).
