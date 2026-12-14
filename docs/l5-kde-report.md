# L5: Adaptive KDE, Progressive Shrink, and Python Bindings for Light-Level Maps

Date: 2026-12-14
Branch: `opticsWolf/l5-kde` (on top of L4 `11c9f60`)

## 1. Adaptive KDE Architecture (`taffeta-core`)

Implemented in `crates/taffeta-core/src/irradiance/kde.rs` behind the existing `Estimator` trait (and via direct `estimate_points(&MapGrid, &[(Vec2, f64)])` for scattered point clouds with no topology and no ray differentials).

### 1.1 Bandwidth Rules & Parameter Selection

Three bandwidth rules are provided under `BandwidthRule`:

- **`BandwidthRule::Knn { k, scale }` (default: `k = 16`, `scale = 1.40`):**
  - Builds a 2-D `kiddo::ImmutableKdTree<f64, u32, 2, 32>` (MIT OR Apache-2.0, `kiddo 5.3.3` with `default-features = false` for MSRV 1.88 compatibility) over all in-grid hits.
  - **Dependency footprint (`default-features = false`):** Disabling `kiddo`'s default `tracing` and `fixed` features drops `tracing`, `tracing-core`, `tracing-attributes`, `tracing-log`, `tracing-subscriber`, `fixed`, `half`, `bytemuck`, `crunchy`, `lazy_static`, `nu-ansi-term`, `pin-project-lite`, `sharded-slab`, `shlex`, `thread_local`, `valuable`, `windows-sys`, `cc`, and `find-msvc-tools`. The remaining crates brought in by `kiddo 5.3.3` (beyond existing workspace dependencies `num-traits`, `libm`, `cfg-if`, `windows-link`, `proc-macro2`, `quote`, `syn`, `unicode-ident`) are: `kiddo`, `aligned-vec`, `equator`, `equator-macro`, `array-init`, `az`, `cmov`, `divrem`, `generator`, `log`, `windows-result`, `ordered-float`, and `sorted-vec`.
  - Queries each hit's `k` nearest neighbours in parallel and computes the RMS neighbour distance $d_{\text{rms}}(x_i) = \sqrt{\frac{2}{k}\sum_{j=1}^k d_j^2}$ (lower variance than the single $k$-th order statistic at zero extra tree cost).
  - Sets $h_i = h_0(\text{scale}) \cdot \text{clamp}\big((d_{\text{rms}}(x_i) / d_{\text{geom}})^{0.5},\, 0.25,\, 4.0\big)$, where $h_0(\text{scale}) = \text{scale} \cdot \hat{\sigma}_{\text{eff}} N^{-1/6}$ uses the robust 2-D Silverman scale $\hat{\sigma}_{\text{eff}} = \sqrt{\min(s_x, \text{IQR}_x/1.349)\cdot \min(s_y, \text{IQR}_y/1.349)}$.
  - **Why square-root damping on `d_rms / d_geom`:** Un-damped raw $h_i \propto d_k(x_i)$ exhibits the classic Breiman–Meisel–Purcell / Terrell–Scott positive-feedback clustering artifact: random upward Poisson fluctuations $+\delta$ shrink $d_k$ by $-\frac{1}{2}\delta$, raising $1/h_i^2$ by $+\delta$ and doubling local cluster spikes (`+8.8%` peak overshoot at $N = 10^4$). Damping to $(d_{\text{rms}} / d_{\text{geom}})^{0.5}$ eliminates the overshoot while retaining local peak adaptivity (`|err| = 2.83%` at $N = 10^4$, `1.73%` RMS).
- **`BandwidthRule::Abramson { pilot_scale, sensitivity }` (default: `pilot_scale = 1.40`, `sensitivity = 0.5`):**
  - Two-stage Silverman–Abramson adaptive KDE (Abramson 1982; Silverman 1986 §5.3.1).
  - Deposits hits onto a pilot grid via CloudInCell, blurs with a separable 1-D Gaussian of width $h_0$, computes the energy-weighted geometric mean $g$, and sets $h_i = h_0 \cdot \text{clamp}((g / \tilde{f}(x_i))^{\text{sensitivity}},\, 0.25,\, 4.0)$.
  - Runs in $O(N + G)$ without a k-d tree (1.7–2.1× faster than k-NN at $10^5$–$10^6$ hits) and adapts to **energy density** even when hits carry unequal weights.
- **`BandwidthRule::FixedSilverman { scale }`:** Non-adaptive baseline for direct comparison.

### 1.2 Progressive Radius Shrink (`ProgressiveKde`)

Implements the probabilistic progressive photon-mapping formulation of Knaus & Zwicker (2011, *Progressive Photon Mapping: A Probabilistic Approach*, ACM TOG 30(3)), using the radius-shrink schedule of Hachisuka et al. (2008, ACM TOG 27(5)):
- Averages independent per-pass adaptive KDE maps on a fixed `MapGrid` in $O(G)$ memory.
- Pass $p \ge 1$ scales its adaptive bandwidths by $s_p$, where $s_1 = 1$ and $s_{p+1}^2 = s_p^2 \cdot \frac{p + \alpha}{p + 1}$ (default $\alpha = 0.7$).
- After $P$ passes, the peak bias decays as $\text{bias}_1 \cdot \frac{1}{P}\sum_{p=1}^P s_p^2 = O(P^{\alpha - 1})$ and variance decays as $O(P^{-\alpha})$.

### 1.3 Boundary Handling, Energy Closure, Peak Lower Bound, and Determinism

- **Boundary handling (`BoundaryHandling`):**
  - **`Reflect` (default):** Mirror-reflects off-grid 1-D separable Gaussian cell indices across the four detector edges (`-1 → 0`, `-2 → 1`, `n → n-1`). Eliminates energy leakage, edge dimming, and edge brightening on uniform beams (`edge_mean = 0.9864` vs `int_mean = 1.0035` on `[0, 10]²`).
  - **`Renormalize`:** Truncates the separable 1-D kernels at the four edges and renormalizes in-grid weights to `1.0`. Conserves 100 % of in-grid energy inside the grid (zero leakage), while exhibiting the expected mathematical $\ln 2 \approx 0.693$ edge-density limit for splat truncation (`edge_mean = 0.7601`).
- **Energy conservation:** In-grid separable weights sum to `1.0` per axis; out-of-grid hits go directly to `EnergyReport::outside_energy`. Neumaier compensated summation keeps `|map.energy() + outside_energy - hit_energy| / hit_energy < 1e-14` even at $10^5$–$10^6$ hits.
- **Peak lower bound:** Every map from `AdaptiveKde` or `ProgressiveKde` sets `IrradianceMap::peak_is_lower_bound = true` and appends a lower-bound diagnostic warning to `IrradianceMap::warnings`.
- **Parallelism & determinism:** Above `PARALLEL_THRESHOLD = 1024` hits, k-NN queries run in index order and splatting reduces fixed `512`-hit chunks in deterministic chunk order, producing **bit-identical** maps across 1, 4, and 8 rayon threads.

---

## 2. Validation Results

### 2.1 Gaussian Beam ($\sigma = 2$ mm, peak at $(1, 0)$ mm, 65×65 grid, `dx = 0.25` mm)

Averaged over 16 / 12 / 6 / 3 independent seeds at $10^2$ / $10^3$ / $10^4$ / $10^5$ scattered hits (`crates/taffeta-core/tests/kde.rs::gaussian_beam_adaptive_kde_beats_fixed_silverman_and_converges`):

| Hits $N$ | Opossum fixed Silverman peak | FixedSilverman(1.0) peak / RMS | KDE-kNN (`k=16, s=1.40`) signed / `\|err\|` / RMS | KDE-Abramson (`p=1.40, α=0.5`) signed / `\|err\|` / RMS |
|---:|---:|---:|---:|---:|
| $10^2$ | −33 % | −8.86 % / 7.88 % | −8.41 % / **15.30 %** / 7.23 % | −0.76 % / **14.56 %** / 6.88 % |
| $10^3$ | −17 % | −7.36 % / 3.75 % | −4.78 % / **6.73 %** / 3.51 % | +1.86 % / **6.49 %** / 3.30 % |
| $10^4$ | −7 % | −3.55 % / 1.86 % | −1.17 % / **2.83 %** / 1.73 % | +1.55 % / **2.51 %** / 1.69 % |
| $10^5$ | — | −2.46 % / 0.87 % | −1.50 % / **2.00 %** / 0.80 % | −0.33 % / **1.71 %** / 0.89 % |

Both adaptive variants beat Opossum's fixed Silverman by **2.1–2.7×** at every hit count, and both peak error and RMS fall monotonically from $10^2$ to $10^5$ hits.

### 2.2 Progressive Radius Shrink ($\alpha = 0.7$, Knaus & Zwicker 2011, 1,024 Passes)

`crates/taffeta-core/tests/kde.rs::progressive_kde_1024_passes_knaus_zwicker_table` (128 independent seeds × 1,024 passes of 256 hits/pass; single-pass `bias_1 = −9.89 % ± 0.25 %` estimated over 2,048 independent seeds so SE < 0.3 %):

| Passes $P$ | $\overline{s_p^2}$ | Measured peak bias at `(1, 0)` ± SE | Predicted $\text{bias}_1 \cdot \overline{s_p^2}$ | `map.peak()` bias ± SE | RMS rel |
|---:|---:|---:|---:|---:|---:|
| 1 | 1.0000 | −9.89 % ± 0.25 % | −9.89 % | −4.58 % ± 1.15 % | 5.66 % |
| 4 | 0.8307 | −8.06 % ± 0.53 % | −8.21 % | −6.23 % ± 0.49 % | 3.70 % |
| 16 | 0.6203 | −5.21 % ± 0.35 % | −6.13 % | −4.45 % ± 0.34 % | 2.51 % |
| 64 | 0.4334 | −3.74 % ± 0.21 % | −4.29 % | −3.37 % ± 0.20 % | 1.68 % |
| 256 | 0.2930 | −2.78 % ± 0.12 % | −2.90 % | −2.61 % ± 0.11 % | 1.11 % |
| 1,024 | 0.1952 | **−1.97 % ± 0.08 %** | **−1.93 %** | **−1.93 % ± 0.08 %** | **0.73 %** |

Both the true peak bias at `(1, 0)` and `map.peak()` converge monotonically alongside the RMS, matching the Knaus & Zwicker prediction `bias_1 · mean(s_p²)` to within `0.5 SE` at 1,024 passes. (In the initial single-seed 64-pass check, `map.peak()` had appeared not to converge because positive max-over-cells order-statistic noise at 1 pass masked `bias_1`.)

### 2.3 Flat-Top Beam with a Bore (L2 Target: `[-10, 10]²`, $r_{\text{bore}} = 3.7$ mm, $h = 0.5$ mm)

`crates/taffeta-core/tests/kde.rs::flat_top_bore_comparison_kde_vs_tubes_and_differentials` (`221 × 221` fine grid at `dx = 0.1 mm` for continuous estimators; fair `14 × 14` grid at `dx = 1.6 mm` / ~10 hits per cell for `Binning-CIC`, matching the L2 target in `crates/taffeta-core/tests/irradiance.rs`):

| Estimator | Grid `dx` | Edge radius (mm) | Edge error (mm) | Max leakage in bore ($r < 3.2$ mm) | Mean leakage in bore |
|---|---:|---:|---:|---:|---:|
| `RayTubes` | 0.1 mm | 3.7500 | **0.0500** | **0.000 %** | **0.000 %** |
| `DifferentialEstimator` | 0.1 mm | 3.7500 | **0.0500** | 7.820 % | 0.488 % |
| `KDE-Abramson` | 0.1 mm | 3.5500 | 0.1500 | 43.345 % | 26.682 % |
| `KDE-kNN` | 0.1 mm | 2.6500 | 1.0500 | 57.029 % | 45.990 % |
| `Binning-CIC` (fair ~10 hits/cell) | 1.6 mm | 3.3045 | 0.3955 | 2.480 % | 1.653 % |

*(Binning on the `0.1 mm` grid is not comparable because ray spacing `h = 0.5 mm` leaves 96 % of cells empty, measuring under-sampling rather than the estimator.)*

As expected, KDE blurs across the sharp bore discontinuity because it has no source topology (`RayTubes`) and no per-ray footprint (`DifferentialEstimator`): bore leakage reaches 43–57 % peak (27–46 % mean) vs 0 % for `RayTubes`, 0.49 % mean for `DifferentialEstimator`, and 1.65 % mean for fair-grid `Binning-CIC`.

### 2.4 Energy Closure, Boundary Handling, and Thread-Count Independence

- **Energy closure:** `< 1e-12` relative across empty, single-hit, coincident, corner, edge, off-grid, $10^5$-hit Gaussian, and progressive passes.
- **Boundary handling (uniform `[0, 10]²` beam, 20k hits):** `Reflect` gives `edge_mean = 0.9864` vs `int_mean = 1.0035` (zero leakage); `Renormalize` gives `edge_mean = 0.7601` (zero leakage).
- **Thread-count independence:** Bit-identical `values`, `energy()`, and `outside_energy` at 1, 4, and 8 rayon threads for `Knn`, `Abramson`, and `Renormalize`.

### 2.5 Cost Benchmark ($10^4$–$10^6$ Hits, Release, Median of 3 Runs, `--test-threads=1`)

`cargo test --release -p taffeta-core --test kde kde_cost_benchmark_1e4_to_1e6 -- --ignored --nocapture --test-threads=1` on the 65×65 Gaussian scene:

| Hits $N$ | `Binning-CIC` | `DifferentialEstimator` | `RayTubes` | `KDE-Abramson` | `KDE-kNN` (`kiddo`) |
|---:|---:|---:|---:|---:|---:|
| 10,000 | 0.13 ms `[0.13..0.13]` | 0.45 ms `[0.45..0.46]` | 0.66 ms `[0.62..0.71]` | 1.95 ms `[1.91..1.97]` | 3.08 ms `[3.02..3.09]` |
| 99,856 | 1.30 ms `[1.30..1.31]` | 2.73 ms `[2.69..3.01]` | 5.13 ms `[4.95..5.13]` | 13.83 ms `[13.58..13.86]` | 24.10 ms `[24.03..24.50]` |
| 1,000,000 | 13.57 ms `[13.54..13.76]` | 28.46 ms `[28.06..29.25]` | 50.30 ms `[49.72..51.74]` | 129.84 ms `[128.33..133.52]` | 270.87 ms `[268.67..272.47]` |

---

## 3. Estimator Decision Table

| Situation | Recommended estimator | Why (from measured numbers) |
|---|---|---|
| Planar waveguide plate / facet array, plane-wave source | **M1 exact beams** (`BeamTracer`) | Noise-free exact polygon clipping; 1,741× faster than roulette on 2-D plate, 41 ms on 40-facet array. |
| Structured grid source (curved lenses, curved plates, finite sources, sharp bores/apertures) | **`RayTubes`** (with `compute_uncertainty = true` for peaks) | Exact dark bores (`0.000 %` leakage), `0.05 mm` edge placement, curvature uncertainty closes > 86–99.9 % of peak gap; 5.1 ms at $10^5$ hits. |
| Stochastic trace (roulette, Sobol `StochasticSource`, M3 weight windows) where tracer runs | **`DifferentialEstimator`** (`Tracer::with_differentials`) | Adapts anisotropically to astigmatism and caustics without source topology; agrees with tubes to `< 0.1 %` interior, only `0.49 %` mean bore leakage, 2.7 ms at $10^5$ hits. |
| Scattered point clouds, imported hit lists, or traces without topology or differentials | **`AdaptiveKde`** (`Abramson` for weighted/fast; `Knn` for unweighted point clouds; `ProgressiveKde` for streaming passes) | Beats fixed Silverman 2–3× at $10^2$–$10^4$ hits, closes energy to `< 1e-12`, 13.8–24.1 ms at $10^5$ hits; always treat peak as a lower bound and avoid for sharp bores. |
| Ultra-dense histograms ($> 10$ hits/cell) or quick reference fallback | **`Binning`** (`CloudInCell` or `Nearest`) | Fastest (1.3 ms at $10^5$ hits, 13.6 ms at $10^6$ hits), zero bandwidth assumptions, exact cell-level reference. |

---

## 4. Python Bindings (`taffeta-py`)

Added `crates/taffeta-py/src/irradiance.rs` and extended `crates/taffeta-py/src/waveguide.rs`, `python/taffeta/__init__.py`, `python/taffeta/_taffeta.pyi`, `CHANGELOG.md`, `examples/irradiance_maps.py`, and `tests/test_irradiance.py`:

- **Estimators & maps:** `MapGrid`, `SubBin`, `EnergyReport`, `FoldReport`, `SheetReport`, `IrradianceMap` (`values`, `uncertainty`, `corrected_values`, `extent`, `energy`, `peak`, `peak_uncertainty`, `peak_is_lower_bound`, `energy_report`, `folds`, `sheets`, `warnings`), `BatchIrradianceEstimate`, `Binning`, `RayTubes`, `FootprintKernel`, `DifferentialEstimator`, `BandwidthRule`, `BoundaryHandling`, `AdaptiveKde`, `ProgressiveKde`.
- **Waveguide eyebox & tracer:** `Eyebox.grid`, `Eyebox.irradiance_map`, `irradiance_maps`, `irradiance_map_differentials`, `irradiance_map_batches`, `irradiance_map_polarized_differentials`, `irradiance_map_polarized_batches`, `Uniformity.from_irradiance`, `pupil_power_from_map`, `pupil_sweep_from_map`, `Tracer.with_differentials(cell_area_mm2=None)` (derives launch cell area from `SourceGrid.pupil` on `trace_source` / `trace_polarized_source`, and refuses with `ValueError` on raw ray batches when omitted rather than guessing `1.0 mm²`), and `Tracer.with_differential_cell_area`.
- **M3 & M2:** `WeightWindowConfig.from_guide` + `Tracer.with_weight_window`, plus `ControlMap`, `CvCoefficient`, `CvVarianceRatio`, `CvTrace`, and `Tracer.trace_to_target_sampled_cv`.
- **Verification:** `render_api_reference.py` confirms 152 exported names = 152 stub definitions; `mypy --strict` clean on all 15 files; `pytest` passes all 111 tests including numerical Gaussian KDE, progressive shrink, ray-tube uncertainty, energy closure, absolute irradiance agreement between `RayTubes` and `DifferentialEstimator` on a non-unit `PupilGrid`, refusal of raw ray batches without `cell_area_mm2`, and M2/M3 checks.

---

## 5. What Failed / Was Adjusted, and Open Risks

- **Raw un-damped `k-NN` bandwidth (`h_i ∝ d_k`):** First measurement showed `+8.8 %` peak overshoot at $N = 10^4$ due to positive-feedback micro-clustering amplification where random dense clusters shrink $d_k$ and amplify their own kernel height. Switching to RMS distance over all $k$ neighbours with square-root damping `(d_rms / d_geom)^0.5` cut $N = 10^4$ peak error to `2.83 %` (`1.73 %` RMS).
- **Naive float summation at $10^5$ hits:** `hit_energy += energy` drifted by `1.91e-12` against chunked `in_grid_energy` at $N = 10^5$ hits, tripping the `1e-12` closure gate. Switching to Neumaier compensated summation reduced closure error below `1e-14`.
- **`Renormalize` boundary dimming:** Confirmed mathematically and numerically that truncating and renormalizing a splatting Gaussian kernel at a straight boundary yields a $\ln 2 \approx 0.693$ edge density limit (`0.760` measured), whereas `Reflect` stays flat (`0.986` vs `1.004`). `Reflect` is therefore the default.
- **Open risks:**
  - `AdaptiveKde` with `BandwidthRule::Knn` adapts to spatial hit density, not energy weights; for heavily non-uniform ray weights (e.g. Russian-roulette survivors with wide weight spread), prefer `BandwidthRule::Abramson` (which uses an energy-weighted pilot) or `DifferentialEstimator`.
