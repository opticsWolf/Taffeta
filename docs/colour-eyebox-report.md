# C: Colour Metrics per Eyebox Cell

Date: 2026-12-14
Branch: `opticsWolf/colour-cells` (on top of `092b8c5`)

> **2026-12-24:** figures here that use pseudo-random points were taken before those
> points got their own seed domain. The same seeds now give slightly different numbers.
> Old and new values are in the [small-items report](followup-small-items-report.md), item a.

## 1. Architecture Summary

- **CIE metrology & McCamy validity helpers (`crates/taffeta-color`):**
  - Exported display-metrology JND constants (`DEFAULT_JND_DELTA_UV_PRIME = 0.004`, per IEC 62341 / ICDM IDMS 1.03, and `DEFAULT_JND_DELTA_E2000 = 1.0`), McCamy CCT range constants (`MCCAMY_CCT_MIN_K = 2000.0`, `MCCAMY_CCT_MAX_K = 12_500.0`, `MCCAMY_MAX_DUV = 0.05` CIE 1960 Planckian-locus distance via Krystek's 1985 rational locus approximation), `cct_mccamy_checked`, and `delta_e2000_xyz`.
- **Shared-bandwidth multi-channel L5 KDE (`crates/taffeta-core/src/irradiance/kde.rs`):**
  - Added `AdaptiveKde::estimate_channels<const C: usize>` returning `ChannelKdeMap<C>` with per-cell integrated totals (`cell_totals`), exact Neumaier-compensated `hit_totals` / `in_grid_totals` / `outside_totals`, and bit-identical fixed-chunk parallel reduction.
  - Computes **one shared adaptive bandwidth set** from the scalar sum of positive channels (`X + Y + Z` for CIE XYZ) and splats all channels with the exact same separable 1-D Gaussian kernels. Because all three tristimulus channels are smoothed identically, a pure luminance edge produces zero false chroma.
- **Per-cell eyebox colour report & uncertainty (`crates/taffeta-waveguide/src/colour.rs`):**
  - `trace.rs` and `hero.rs` tracing hot loops are **0 lines changed** (zero off-path cost).
  - One-call entry points on `Eyebox`: `colour_map_from_hero`, `colour_map_from_hero_batches`, `colour_map_from_hero_unpolarized`, `colour_map_from_hero_unpolarized_batches`, and `colour_map_from_beam` (M1 deterministic spectral quadrature).
  - **Absolute units:** `ColourMap::xyz` holds per-cell integrated CIE XYZ in `[traced flux] × CMF` per cell, scaled to `W · CMF` per cell when `PhotometricCalibration` is provided. `ColourMap::luminance` reports raw `Y` (`RelativeXyzY`), photopic illuminance in **lux** (`KM_PHOTOPIC * Y * 1e6 / cell_area_mm2`), or virtual-image luminance in **cd/m²** (`taffeta_color::luminance_cd_m2(lux, solid_angle_sr)`).
  - **Per-cell & summary metrics:** `xy`, `u′v′`, McCamy `cct_k` + `cct_valid`, `Δu′v′` and `ΔE₀₀` against `ColourWhite::{MapMean, SourceWhite, ExplicitXyz, ExplicitUvPrime}`, luminance uniformity (`min`, `max`, `mean`, `min/max`), and display-metrology summaries (`max`, `mean`, `p95`, fraction under JND). Dark cells with `Y < relative_luminance_threshold * max(Y)` (default `1e-6`) are excluded and counted.
  - **Uncertainty (`B >= 2` independent batches):** Point estimates are evaluated on the **pooled mean XYZ map** (avoiding finite-sample Jensen bias). Per-cell `[X, Y, Z]` and luminance SEs use exact batch sample standard error `sqrt(s² / B)`. Per-cell `u′`, `v′`, `ΔE₀₀` SEs and all 12 summary-metric 95 % Student-t confidence intervals (`t_{0.975, B-1}`) use the **leave-one-batch-out jackknife**, capturing within-cell `Cov(X, Y, Z)` and cross-cell covariance (for `MapMean`) without analytical CIEDE2000 derivatives; verified against the analytical multivariate delta method on `u′` and `v′` (`< 5 %` relative difference across all lit cascade cells).
- **Python bindings (`crates/taffeta-py/src/colour.rs`):**
  - Exposed `ColourWhite`, `PhotometricCalibration`, `ColourEstimator`, `ColourReportConfig`, `ConfidenceInterval`, `ColourSummary`, `ColourSummaryUncertainty`, `ColourMap` (all arrays returned as NumPy `ndarray`s with `nan` on excluded cells), `Eyebox.colour_map_from_hero`, and `Eyebox.colour_map_from_hero_batches` (releasing the GIL via `py.detach`).
  - Added `examples/colour_eyebox.py`, `tests/test_colour_eyebox.py`, `_taffeta.pyi` stubs (`171/171` names matched by `render_api_reference.py`), and `CHANGELOG.md` entries.

## 2. Validation Targets

| Target | Test | Threshold | Measured | Status |
|---|---|---|---|---|
| Achromatic lossless D65: `ΔE₀₀` & `Δu′v′` | `colour_eyebox::achromatic_lossless_d65_has_delta_e00_under_0_1_and_duv_under_1e_4` | `ΔE₀₀ ≤ 0.1`, `Δu′v′ ≤ 1e-4` everywhere | `ΔE₀₀ ≤ 0.1`, `Δu′v′ ≤ 1e-4` (both `MapMean` & `D65` white; CCT `6504 ± 50 K` valid; 532 nm flagged invalid) | **PASS** |
| TiO2 graded cascade hero `xy` vs deterministic per-λ sum | `colour_eyebox::tio2_cascade_hero_xy_agrees_with_deterministic_per_lambda_sum_within_3_sigma` | Within `3σ` per cell vs 200-λ `EqualPower` M1 | All lit cells within `3σ` (scalar + linear & unpolarized polarized hero verified) | **PASS** |
| Photometric units: collimated D65 lux & cd/m² | `colour_eyebox::photometric_units_collimated_d65_matches_analytic_lux_to_1e_6` | `< 1e-6` rel vs analytic lux | `< 1e-6` rel on M1 (`2.5 W` over `100 mm²`), `< 1e-5` rel on hero `16384×4` Sobol; `cd/m²` `< 1e-6` rel | **PASS** |
| Jackknife SE vs analytical multivariate delta method | `colour_eyebox::jackknife_uv_se_matches_multivariate_delta_method` | `< 5 %` rel across lit cascade cells | `< 5 %` rel for both `u′` and `v′` SE on all lit cells (`B = 20`) | **PASS** |
| 95 % CI coverage vs `10⁷`-ray reference | `colour_eyebox::bench_ci_coverage_95_against_1e7_reference` (release, 400 trials × 8 cells = 3,200 obs, `B = 16`) | `93–97 %` | `X: 93.41 %`, `Y: 93.50 %`, `Z: 93.41 %`, `u′: 93.75 %`, `v′: 94.78 %`, `ΔE₀₀: 94.56 %` | **PASS** |
| KDE colour: no false chroma at pure luminance edge | `colour_eyebox::kde_colour_no_false_chroma_at_pure_luminance_edge` | Edge `Δu′v′ ≤ 1e-3` | `≤ 1e-3` for both `KDE-Abramson` and `KDE-kNN` on hard half-aperture D65 edge | **PASS** |
| Determinism at 1 / 4 / 8 threads & energy/XYZ closure | `colour_eyebox::colour_map_determinism_1_4_8_threads_and_energy_xyz_closure` | Bit-identical; closure `< 1e-12` rel | Exact `to_bits()` match at 1, 4, 8 threads; XYZ & energy closure `< 1e-12` rel across Nearest, CIC, Abramson, k-NN | **PASS** |
| Python bindings, example, stubs, `mypy --strict`, `pytest` | `render_api_reference.py`, `mypy --strict`, `pytest crates/taffeta-py/tests` | 0 mypy errors, all pytest pass | `171/171` stub definitions match, `mypy --strict` clean (18 files), `118/118` pytest pass (including `colour_eyebox.py`) | **PASS** |

## 3. Smooth Colour Maps: Equal-Time Comparison & Sharp-Edge Bias

Measured in release mode (`cargo test --release -p taffeta-waveguide --test colour_eyebox bench_equal_time -- --ignored --nocapture --test-threads=1`). All stochastic estimators use Sobol hero sampling (`N = 2,048` bundles × 4 wavelengths, averaged over 16 seeds); error is true per-cell CIEDE2000 RMS (`ColourMap::delta_e2000_against`) against an independent reference.

### 3.1 TiO2 Graded Partial-Mirror Cascade (`16 × 4` eyebox)

**Reference:** deterministic `M1` (`BeamTracer::trace_spectral_xyz`) at **200 `EqualPower` wavelengths** (independent of every stochastic estimator and of the 16-λ / 64-λ M1 quadrature orders being ranked). Because the slab glass is non-dispersive (`n = 1.52`) and the mirrors are planar, M1 models the exact same geometry and thin-film `NavetteCoating` transfer matrices as the ray tracer with zero spatial noise.

| Method | Budget | Time / run | Per-cell `ΔE₀₀` RMS | Notes |
|---|---:|---:|---:|---|
| `M1 (BeamTracer)` | 16 `EqualPower` λ | **0.61 ms** | 0.4294 | Quadrature error vs 200-λ M1 reference |
| `M1 (BeamTracer)` | 64 `EqualPower` λ | **1.68 ms** | **0.0123** | **~10× faster and 31× lower error** than Binned Nearest |
| `Binned (CloudInCell)` | 2,048 × 4 Sobol | 16.17 ms | **0.1400** | Lowest stochastic error here (2.76× below Nearest); mirror edges land inside cells, avoiding boundary-aligned CIC leakage (see §3.3) |
| `Binned (Nearest)` | 2,048 × 4 Sobol | 16.39 ms | 0.3866 | Zero spatial bias, higher cell-scale variance |
| `KDE (Abramson)` | 2,048 × 4 Sobol | 17.18 ms | 2.1841 | Blurs sharp mirror apertures into dark gaps (lightness bias) |
| `KDE (k-NN)` | 2,048 × 4 Sobol | 17.87 ms | 2.0526 | Same aperture-edge blur |

### 3.2 Coated Diffractive Expansion Plate (`12 × 4` eyebox)

**Reference:** deterministic `M1` (`BeamTracer::trace_spectral_xyz`) at **100 `EqualPower` wavelengths** (independent of the stochastic estimators and of the 16-λ / 64-λ M1 rows). `BeamTracer` evaluates the **same** `GuidedGrating` grating equation and efficiency table (`GratingSpec::with_table`) and `NavetteCoating` filter as the ray tracer — there is no grating-model mismatch — verified at `65,536 × 4` Sobol rays (`rel_Y_diff = 3.30e-3`, per-cell `ΔE₀₀ RMS = 0.93`; the `7.90 %` raw radiant-energy difference is only the UV `< 360 nm` tail of D65 where `HeroDensity::Color` puts zero probability and `ȳ = 0`). Because a dispersive grating shifts exit positions continuously with `λ`, the 100-λ M1 reference still carries a small discrete-λ floor (`≲ 0.9 ΔE₀₀`) that is shared by all stochastic rows.

| Method | Budget | Time / run | Per-cell `ΔE₀₀` RMS | Notes |
|---|---:|---:|---:|---|
| `M1 (BeamTracer)` | 16 `EqualPower` λ | 2.33 ms | 13.0575 | Too few discrete λ for dispersive grating (chromatic stripes) |
| `M1 (BeamTracer)` | 64 `EqualPower` λ | **6.82 ms** | **1.4214** | **~9× faster** and lowest error once λ is resolved |
| `KDE (Abramson)` | 2,048 × 4 Sobol | 73.23 ms | **1.8245** | **Best stochastic estimator** (2.67× lower error than Nearest) |
| `KDE (k-NN)` | 2,048 × 4 Sobol | 82.11 ms | 1.9494 | Smooths continuous dispersive colour gradient |
| `Binned (CloudInCell)` | 2,048 × 4 Sobol | 65.26 ms | 2.0489 | Strong variance reduction over Nearest (2.38×) |
| `Binned (Nearest)` | 2,048 × 4 Sobol | 64.95 ms | 4.8684 | Highest cell-scale noise |

### 3.3 Bias at a Sharp Colour Edge (Coated / Uncoated Boundary at `x = 0`)

**Reference (independent closed-form analytic truth):** normal-incidence D65 (`illuminant_d65()`, unit-normalized) through the 65 nm TiO2 `NavetteCoating` (`T_coated(λ)` evaluated directly via `Coating::response` on `x < 0`) and uncoated air (`T = 1` on `x > 0`), integrated against `cmf(Cie1931_2deg, λ)` and multiplied by each cell's exact coated and uncoated area fractions. All four estimators are evaluated on the same `65,536 × 4` Sobol rays in two grid alignments:
- **Edge on bin boundary (`16 × 4`):** `x = 0` sits directly on the cell wall between `ix = 7` and `ix = 8`.
- **Edge mid-cell (`15 × 4`):** `x = 0` bisects cell `ix = 7` through its centre (the realistic non-aligned binning case; edge columns `ix = 6, 7, 8`, straddling cell `ix = 7`).

| Alignment | Method | All-cell `ΔE₀₀` RMS | Edge-cell `ΔE₀₀` RMS | Edge-cell `ΔE₀₀` Max | Straddle cell `ΔE₀₀` RMS |
|---|---|---:|---:|---:|---:|
| Edge on boundary (`16 × 4`) | `Binned (Nearest)` | **0.0054** | **0.0058** | **0.0087** | — |
| | `Binned (CloudInCell)` | 0.7428 | 2.0991 | 2.5632 | — |
| | `KDE (Abramson)` | 1.6940 | 4.7186 | 5.4887 | — |
| | `KDE (k-NN)` | 1.8135 | 4.9974 | 5.9069 | — |
| Edge mid-cell (`15 × 4`) | `Binned (Nearest)` | 0.1061 | 0.0628 | 0.1103 | 0.0788 |
| | `Binned (CloudInCell)` | **0.0324** | **0.0237** | **0.0394** | **0.0264** |
| | `KDE (Abramson)` | 0.7304 | 1.5838 | 2.3379 | 0.1948 |
| | `KDE (k-NN)` | 0.8836 | 1.9593 | 2.9225 | 0.0202 |

**Takeaway (from the corrected tables):**
- **Planar scenes with adequate wavelength resolution:** use **M1 (`BeamTracer::trace_spectral_xyz`)** (`0.012 ΔE₀₀` in `1.68 ms` on the cascade; `1.42 ΔE₀₀` in `6.82 ms` on the dispersive expansion plate at 64 `EqualPower` λ). Avoid too few wavelengths (`16 λ`) on dispersive gratings (`13.06 ΔE₀₀`).
- **Sharp colour or aperture boundaries (stochastic):** **`Binned (Nearest)`** is the only spatially unbiased estimator regardless of edge alignment (`0.0058 ΔE₀₀` MC noise on a cell boundary; `0.0628 ΔE₀₀` mid-cell). **`Binned (CloudInCell)`** cuts variance by `2.4–3.3×` away from cell-wall steps (winning on the cascade at `0.1400` vs `0.3866` and mid-cell at `0.0237` vs `0.0628`, where its 1-cell tent stays inside the straddling cell's neighbours), **but** adds `2.10 ΔE₀₀` RMS (`2.56` max) edge bias when a discontinuity aligns with a cell boundary.
- **Smooth stochastic eyebox colour gradients (e.g. dispersive expansion plate):** **shared-bandwidth `KDE (Abramson)`** eliminates false chroma on pure luminance edges (`Δu′v′ ≤ 1e-3`) and achieves the lowest stochastic error on the expansion plate (`1.8245` vs `2.0489` CIC and `4.8684` Nearest), at the cost of `1.58–4.72 ΔE₀₀` RMS smoothing bias across sharp colour or aperture discontinuities.

## 4. What Failed / Was Adjusted

- **Circular reference in initial §3.3 sharp-edge table (caught in review of `e649dcc`):** The first version compared against `Binned (Nearest)` on the same `65,536 × 4` rays, forcing `Nearest` to score `0.0000` by construction. Replaced with an independent closed-form analytic reference (exact area fractions × `S_D65 · T_coated · CMF`) and added the realistic mid-cell alignment (`15 × 4`), exposing both `Nearest`'s true MC floor (`0.0054` / `0.1061`) and `CIC`'s alignment-dependent edge bias (`2.10 ΔE₀₀` on a cell boundary vs `0.024 ΔE₀₀` mid-cell).

- **Benchmark pupil-axis swap in `StochasticSource::with_axes`:** Initial cascade benchmark used `half_x_mm: 1.5, half_y_mm: 0.4` with `dir = +x, up = +y`, where `axis_u = dir × up = +z`, placing `±1.5 mm` across the `2.0 mm` slab thickness and causing a `55.6 ΔE₀₀` mismatch against `BeamLaunch`. Swapping to `half_x_mm: 0.4, half_y_mm: 1.5` aligned the geometries identically (`0.1400` CIC, `0.0123` M1).
- **KDE far-tail spectral noise in dark regions:** On the Python half-aperture test with only `512` rays/batch, Gaussian tails (`3.5 σ`) reaching far into the dark half (`Y ~ 1e-5`) carried single-ray Monte Carlo spectral variance (`Δu′v′ = 0.0029`), while the actual luminance edge cells stayed `< 1e-3`.
- **Stub shadowing of `Sequence` in `_taffeta.pyi`:** Taffeta exports its own `class Sequence` (sampling sequence), shadowing `collections.abc.Sequence`; typed `colour_map_from_hero_batches` with `list[HeroTraceBatch]` to match `irradiance_map_batches` and keep `mypy --strict` clean.

## 5. Deviations

- **No changes to `trace.rs` or `hero.rs` hot loops:** `colour.rs` consumes `HeroTraceResult::detector_hits` directly, so no A/B regression test against `main` is required (0 lines changed in `trace.rs` and `hero.rs`).
- **Leave-one-batch-out jackknife for nonlinear cell & summary SEs:** Chosen over analytical delta method so `ΔE₀₀` and all 12 summary metrics (including `max`, `p95`, and `fraction_under_jnd`) share one covariance-aware estimator; cross-checked against the analytical multivariate delta method for `u′` and `v′` (`< 5 %`).

## 6. Open Risks

- **Order-statistic jackknife sensitivity (`max`, `p95`, `fraction_under_jnd`):** As documented for `UniformitySpread`, the delete-one jackknife is asymptotically exact for smooth means (`u′`, `v′`, `mean Δu′v′`, `mean L`) but can be noisy on `max` or `fraction_under_jnd` when `B < 8` or when a cell sits right on the JND threshold boundary. Use `B ≥ 8` independent batches for summary CIs.
- **Photopic `V(λ)` vs non-1931-2° observers:** `PhotometricCalibration` scales `Y` by `KM_PHOTOPIC = 683.002` lm/W, which is exact for `Observer::Cie1931_2deg` (where `ȳ(λ) ≡ V(λ)`); for `Cie1964_10deg` or `Cie2006_*`, `Y` reflects that observer's luminance channel rather than the 1924/1931 2° photopic curve.
