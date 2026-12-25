# H: Multi-Line Spectral Source and Hero-Wavelength Sampling

Date: 2026-12-14
Branch: `opticsWolf/hero` (branched from `main` `7b8e987`)

> **2026-12-24:** figures here that use pseudo-random points were taken before those
> points got their own seed domain. The same seeds now give slightly different numbers.
> Old and new values are in the [small-items report](followup-small-items-report.md), item a.

## 1. Architecture Summary

- **Multi-line `SpectralSource` (`crates/taffeta-core/src/sampling/spectral.rs`):**
  - `LineShape::{Gaussian, Lorentzian, SplitGaussian, SkewNormal, Tabulated(Spectrum)}` with relative power `weight` and FWHM truncation `cutoff` (default `±3 FWHM`).
  - Zero-guard knots immediately outside each line's support ensure disjoint narrow lines (such as laser lines) have exact `0.0` density in the gaps between them.
  - Continuous inverse-CDF sampling (`SpectralSource::sample`) on the merged knot grid, wired as `WavelengthDomain::Spectral(SpectralSource)` in `taffeta-waveguide::source` so K3's 5-D Sobol layout is unchanged.
  - Discrete wavelength sets (`SpectralSource::discrete_samples`) with `DiscreteSpacing::EqualPower` (default; `(k + 1/2)/n` quantiles with equal per-sample weights) and `DiscreteSpacing::EqualSpacing { axis: Wavelength | Wavenumber }` (including the `λ²` Jacobian in wavenumber so moments stay unbiased), under `SampleAllocation::Total(n)` or `SampleAllocation::PerLine(Vec<usize>)`.
- **Closed-form visible PDF and `HeroWavelengths` (`crates/taffeta-core/src/sampling/hero.rs`):**
  - Adapted from pbrt-v4 (`20e41fd`, Apache-2.0) and Mitsuba 3 (`c174d23`, BSD-3-Clause); both added to `NOTICE.md` and `crates/taffeta-py/NOTICE.md`.
  - Uses exact `f64` endpoint constants (`tanh(1.2816)` and `tanh(2.1024)`) with a cancellation-free convex combination `(1 - u) * tanh_lo - u * tanh_hi` in `sample_visible_wavelengths`.
  - Carries `inv_pdf = 1 / p(λ_k)` alongside `wavelengths_nm` in `[f64; N]` (default `N = 4`), so detector accumulation multiplies and never divides.
- **Hero-wavelength waveguide tracer (`crates/taffeta-waveguide/src/hero.rs`):**
  - Dedicated module and CGU (`trace.rs` untouched, 0 lines changed) guaranteeing zero off-path layout or codegen cost on the default monochromatic scalar and polarized loops.
  - Importance densities (`HeroDensity`): `Color { observer }` (`S · (x̄ + ȳ + z̄)`), `Photometry` (`S · V`), `Radiometry` (`S`), `Response(Spectrum)` (`S · R`), and `VisibleFallback` (Radziszewski closed form). Product CDFs merge the `0.1 nm` grid with the source's own knot grid so narrow lines (`< 0.5 nm` FWHM, e.g. `0.05 nm` lasers) are resolved at their native knot density.
  - **Branch-aware separation:** companions survive every reflection, TIR, partial-mirror reflection/transmission, and absorption (with per-`λ` Fresnel/coating weights and polarized PRT operators). Only a `BranchKind::Refracted` crossing a dispersive index ratio `|n1(λ_k)/n2(λ_k) − n1(λ_0)/n2(λ_0)| > dispersion_tol` (default `DEFAULT_DISPERSION_TOL = 1e-9`) or a non-zero `BranchKind::Diffracted` order (or direction divergence `> dispersion_tol`) separates them under `DispersionPolicy::Split` (default for colour; common random numbers via cloned RNG) or `DispersionPolicy::Terminate` (default for flux; pbrt `× N` weight rule).
  - **Roulette & M3 weight windows:** applied to the infinity norm `max_k(weights[k])` of the `N`-vector (matching pbrt-v4 `MaxComponentValue` and Mitsuba 3 `dr::max`), preserving strict unbiasedness on every wavelength component while preventing variance blowup on dichroic/narrowband coatings.
  - **Downstream colour-map readiness:** `HeroDetectorHit<N>` carries `wavelengths_nm`, `weights` (already incorporating `S / (N p)` and any `Terminate` `× N` factor), diagnostic-only `inv_pdf` (consistent between `Terminate` and `Split` children; must not be multiplied into `weights` again), `terminated`, and optional `stokes: Option<[Stokes; N]>`. `Eyebox::xyz_map_from_hero` accumulates directly into `taffeta_color::XyzMap`, and `XyzMap::delta_e2000_against` computes true per-cell CIEDE2000 colour error between two maps against a common white point.
  - **M1 spectral quadrature:** `BeamTracer::trace_spectral_xyz` evaluates deterministic spectral quadrature over any discrete `(λ, w)` set (e.g. `EqualPower`) in parallel with rayon.
- **Python bindings (`crates/taffeta-py`):**
  - Exposes `SpectralLine`, `SpectralSource`, `WavelengthDomain.spectral`, `visible_wavelengths_pdf`, `visible_wavelengths_cdf`, `sample_visible_wavelengths`, `cie_xy`, `HeroDensity`, `HeroImportance`, `HeroConfig`, `HeroRayBatch`, `HeroTraceBatch`, `StochasticSource.sample_hero_batch`, `Tracer.trace_hero`, `Tracer.trace_hero_polarized`, and `Eyebox.xyz_map_from_hero`.

## 2. Validation Targets

| Target | Test / Benchmark | Threshold | Measured | Status |
|---|---|---|---|---|
| Closed-form visible PDF integral (360–830 nm) | `taffeta_core::sampling::hero::tests::visible_pdf_integrates_to_one_on_360_to_830` | `\|I - 1\| < 1e-6` | `< 1e-10` (Simpson 0.1 nm) | **PASS** |
| Closed-form visible inverse CDF round-trip | `taffeta_core::sampling::hero::tests::visible_inverse_cdf_round_trips_to_1e_9` | `< 1e-9` | `< 1e-12` (`u`), `< 1e-9` (`λ` across 360–830 nm) | **PASS** |
| Matches pbrt `VisibleWavelengthsPDF` at 10 points | `taffeta_core::sampling::hero::tests::visible_pdf_matches_pbrt_at_10_points` | `< 1e-6` rel (f32) | `< 1e-6` rel at all 10 points | **PASS** |
| `SpectralSource` weights sum to 1, moments converge, Gaussian FWHM, SplitGaussian peak at centre | `taffeta_core::sampling::spectral::tests::*` | sum = 1, monotonic convergence, exact peak | sum `1 ± 1e-14`, `n=600` EqualPower mean `< 1e-3 nm` / var `< 1e-3` rel, FWHM `< 1e-4` rel, peak strictly at `centre_nm` | **PASS** |
| Narrow laser lines (`0.05 nm` FWHM single & 3-line RGB) | `tests/hero.rs::narrow_laser_lines_product_density_matches_lines_to_xyz` | weights sum to 1; XYZ matches `lines_to_xyz` to `1e-6` | Single `0.05 nm` hero `256×4` `< 1e-6`; 3-line RGB discrete `< 1e-6`, hero `X+Y+Z` `< 1e-6` (per-channel `< 2e-5` at `16384×4` Sobol) | **PASS** |
| D65 product density xy with 256 × N = 4 (fair 6-way table in §3) | `tests/hero.rs::product_density_d65_reproduces_xy_with_256_samples_and_beats_uniform_by_10x` + `bench_d65_sample_ratio` | `\|x - 0.3127\|, \|y - 0.3290\| < 1e-4` | Hero `256×4` Sobol: `rms_xy = 7.71e-5` (exact `0.312727, 0.329023`); under Pseudo, Hero+prod beats Single+unif by `~59×`; under Sobol, by `~3–4×` (see §3) | **PASS** |
| Prism unbiasedness (`Terminate` & `Split`) | `tests/hero.rs::prism_unbiasedness_terminate_and_split_within_3_sigma` | Within `3σ` per cell vs independent λ | All illuminated cells `< 3σ` for both `Terminate` and `Split` (N-SF11 equilateral prism) | **PASS** |
| Branch-aware termination on dispersive cascade | `tests/hero.rs::branch_aware_termination_on_dispersive_cascade` | `terminations == refraction events` | `4 == 4` per bundle (N-BK7 4-mirror cascade; companions survive all 4 mirror reflections/transmissions) | **PASS** |
| Equal-time per-cell ΔE00 variance on partial-mirror cascade vs `10⁷`-ray ref | `tests/hero.rs::bench_variance_equal_time_cascade_delta_e00` | `≥ 4×` lower variance (`≥ 2×` lower RMS) | Non-dispersive cascade: **`9.32×`** FoM (`1.39×` product density × `6.71×` 4-λ rotation); dispersive N-BK7 guided cascade: **`8.12×`** (`Split`) / `0.31×` (`Terminate`); dispersive-entry prism: `3.77×` (`Split`) / `0.66×` (`Terminate`) (see §4) | **PASS** |
| M1 quadrature vs hero (`3σ`) and 1000-point sum (`1e-9`) | `tests/hero.rs::m1_quadrature_matches_hero_within_3_sigma_and_1000_point_sum_to_1e_9` | `< 3σ` vs hero; `< 1e-9` vs 1000-pt sum | `< 1e-9` vs 1000-pt sum; `< 3σ` vs hero (RGB 3-line Gaussian on coated cascade) | **PASS** |
| Polarized hero vs scalar + M3 weight windows | `tests/hero.rs::polarized_hero_matches_scalar_and_supports_roulette_and_weight_windows` | `< 1e-12` on ideal splitters; unbiased with M3 | `< 1e-12` unpolarized vs scalar; M3 scalar & polarized within tolerance of deterministic | **PASS** |
| Drift guard: monochromatic hero vs `Tracer::trace` / `trace_polarized` | `tests/hero.rs::monochromatic_hero_drift_guard_across_four_fixtures` | `< 1e-12` det. ledger & hits; unbiased roulette | Exact `< 1e-12` match on `cascade`, `facet_array`, `expansion_plate`, and `prism` (scalar & polarized, deterministic); `< 3.5σ` unbiased & `< 1e-11` ledger closure under `RussianRoulette` | **PASS** |
| Determinism at 1 / 4 / 8 threads | `tests/hero.rs::hero_determinism_bit_identical_at_1_4_8_threads` | Bit-identical | Exact `to_bits()` match at 1, 4, and 8 threads (scalar & polarized) | **PASS** |
| L4 differentials refusal (**replaced by C1**, see [C1 coverage report](c1-coverage-report.md)) | `tests/hero.rs::hero_refuses_differentials_clearly` (removed by C1) | Clear `Err` | Then: `Error::InvalidParameter` (scalar & polarized). Now: hero traces accept differentials | **PASS** at the time; **replaced** |
| Python bindings, D65 xy, stubs, `mypy --strict` | `pytest crates/taffeta-py/tests`, `mypy --strict`, `render_api_reference.py` | All pass, D65 xy `< 1e-4`, 0 mypy errors | 115 pytest pass, `mypy --strict` clean (17 files), 163/163 API stub definitions match | **PASS** |

## 3. Fair 6-Way D65 Chromaticity Comparison (64 Seeds)

Measured via `bench_d65_sample_ratio` (release, 64 seeds, exact D65 `xy = (0.312727, 0.329023)`), separating the QMC (`Sobol` vs `Pseudo`) gain from the importance-density and 4-wavelength hero-rotation gains:

| Samples `N` | `Sobol` Hero4+Prod | `Sobol` Single1+Prod | `Sobol` Single1+Unif | `Pseudo` Hero4+Prod | `Pseudo` Single1+Prod | `Pseudo` Single1+Unif |
|---:|---:|---:|---:|---:|---:|---:|
| 64 | `5.44e-4` | `1.31e-3` | `4.56e-3` | `7.02e-3` | `4.58e-2` | `6.62e-2` |
| 256 | **`7.71e-5`** | `2.16e-4` | `4.43e-4` | `3.72e-3` | `2.33e-2` | `3.27e-2` |
| 1,024 | `1.63e-5` | **`1.84e-5`** | **`4.66e-5`** | `1.93e-3` | `1.24e-2` | `1.79e-2` |
| 4,096 | `2.45e-6` | `5.08e-6` | `1.20e-5` | `9.71e-4` | `5.62e-3` | `8.04e-3` |
| 16,384 | `1.99e-6` | `2.01e-6` | `2.09e-6` | `4.25e-4` | `2.68e-3` | `4.05e-3` |
| 65,536 | `1.97e-6` | `1.97e-6` | `1.98e-6` | `2.40e-4` | `1.33e-3` | `1.84e-3` |

Samples required to reach `1e-4` RMS `xy` error:
- **`Sobol`:** Hero4+Prod needs **`256`** bundles (`7.71e-5`); Single1+Prod needs **`~512`** rays (`~2×`); Single1+Unif needs **`~700–1,024`** rays (`~3–4×`). All three Sobol curves hit the `1.97e-6` discretization floor of the 0.1 nm / 1 nm D65 table by `N = 16,384`.
- **`Pseudo` (extrapolated by `1/√N` from `N = 65,536`):** Hero4+Prod needs **`~3.8 × 10⁵`** bundles; Single1+Prod needs **`~1.16 × 10⁷`** rays (`~31×` more than Hero4+Prod); Single1+Unif needs **`~2.23 × 10⁷`** rays (`~59×` more than Hero4+Prod: `~1.9×` from product density and `~31×` from 4-wavelength stratified rotation).

## 4. Decomposed Equal-Time Per-Cell ΔE00 Variance (Non-Dispersive & Dispersive)

Measured with true per-cell CIEDE2000 (`XyzMap::delta_e2000_against`, both estimate and `10⁷`-ray reference converted to CIELAB against the reference map mean white), 32 seeds, equal wall-clock time (`FoM = (Var_ref · t_ref) / (Var_method · t_method)`):

| Fixture | Method | `N` | Time/run | RMS `ΔE00` | `FoM` vs `Single1+Src` | `FoM` vs `Single1+Prod` |
|---|---|---:|---:|---:|---:|---:|
| **Non-dispersive coated cascade** (`0.00` terms/ray) | `Hero4 + Prod (Split)` | 1,024 | 8.07 ms | **1.029** | **`9.32×`** | **`6.71×`** |
| | `Single1 + Prod` | 3,120 | 7.37 ms | 2.790 | `1.39×` | `1.00×` |
| | `Single1 + Src` | 3,120 | 6.62 ms | 3.468 | `1.00×` | — |
| **Dispersive N-BK7 guided cascade** (`4.00` terms/ray at exit) | `Hero4 + Prod (Split)` | 1,024 | 8.81 ms | **1.039** | **`8.12×`** | **`5.57×`** |
| | `Hero4 + Prod (Terminate)` | 1,024 | 6.59 ms | 6.147 | **`0.31×`** | `0.21×` |
| | `Single1 + Prod` | 4,648 | 11.11 ms | 2.183 | `1.46×` | `1.00×` |
| | `Single1 + Src` | 4,648 | 9.99 ms | 2.779 | `1.00×` | — |
| **Dispersive-entry N-SF11 prism** (`1.00` terms/ray at entry) | `Hero4 + Prod (Split)` | 1,024 | 1.96 ms | **5.333** | **`3.77×`** | **`3.75×`** |
| | `Hero4 + Prod (Terminate)` | 1,024 | 1.39 ms | 15.082 | **`0.66×`** | `0.66×` |
| | `Single1 + Prod` | 1,024 | 0.93 ms | 14.959 | `1.01×` | `1.00×` |
| | `Single1 + Src` | 1,024 | 0.81 ms | 16.055 | `1.00×` | — |

### When hero sampling pays — and when it does not
- **Pays strongly (`8–9×` FoM):** reflective/partial-mirror waveguides with `DispersionPolicy::Split`, where companions share geometry across many internal mirror/TIR bounces and only separate (if at all) at exit refraction. Roughly `1.4×` comes from the product density and `5.6–6.7×` from the 4-wavelength stratified rotation.
- **Still pays moderately (`~3.8×` FoM):** dispersive-entry systems (like a prism or refractive in-coupler) under `DispersionPolicy::Split`, because even though companions separate on the first face and pay `~2.4×` per-bundle time, the 4-wavelength stratified rotation correlates spatial/angular launch positions across the spectrum.
- **Does NOT pay (`0.31–0.66×` FoM):** `DispersionPolicy::Terminate` for colour metrics whenever rays cross a dispersive refraction before the detector. Dropping 3 of 4 wavelengths and scaling the survivor by `4×` inflates chromatic variance far more than the trace time it saves; use `Terminate` only for flux-only runs where chromaticity is not evaluated.

## 5. Off-Path A/B Benchmark Against `main` (`7b8e987`)

Interleaved release runs (`--test-threads=1`) comparing compiled release binaries from `main` (`7b8e987`) and `opticsWolf/hero` on the default monochromatic scalar and polarized loops (`trace.rs` is 0 lines changed):

| Workload (default monochromatic path) | Pairs | `main` (`7b8e987`) median `[min..max]` | `opticsWolf/hero` median `[min..max]` | Delta |
|---|---:|---|---|---|
| H2 40-facet det. scalar (25 rays, `1e-6`) | 5 | `5.77 ms` `[5.68..6.13]` | `5.66 ms` `[5.50..5.78]` | **−1.91 %** |
| H2 40-facet det. polarized (25 rays, `1e-6`) | 5 | `10.84 ms` `[10.59..11.26]` | `10.68 ms` `[10.64..11.19]` | **−1.48 %** |
| H2 40-facet roulette scalar (2,048 rays) | 5 | `24.29 ms` `[24.17..25.20]` | `24.13 ms` `[23.98..24.54]` | **−0.66 %** |
| H2 40-facet roulette polarized (2,048 rays) | 5 | `30.77 ms` `[30.47..31.40]` | `30.89 ms` `[30.52..31.04]` | **+0.39 %** |
| Expansion plate det. scalar (32T) | 15 | `43.00 ms` `[40.40..51.70]` | `44.90 ms` `[42.10..53.90]` | +4.42 % (28 % multi-thread jitter) |
| Expansion plate det. polarized (32T) | 15 | `66.80 ms` `[63.70..79.60]` | `71.90 ms` `[65.00..78.90]` | +7.63 % (25 % multi-thread jitter) |
| Expansion plate det. scalar (`RAYON_NUM_THREADS=1`) | 15 | `297.00 ms` `[293.70..309.60]` | `302.40 ms` `[299.00..318.60]` | **+1.82 %** (overlapping) |
| Expansion plate det. polarized (`RAYON_NUM_THREADS=1`) | 15 | `446.70 ms` `[438.10..462.70]` | `442.00 ms` `[435.80..451.30]` | **−1.05 %** (faster) |

The 15-pair single-threaded A/B (`+1.82 %` scalar, `−1.05 %` polarized) confirms that the wider 32-thread swing on the short ~43 ms expansion-plate test is rayon scheduling noise rather than a codegen regression.

## 6. Defects Caught During Implementation and Review

- **First-hit Jones launch basis mismatch in polarized hero (`hero.rs`):** Caught by the 4-fixture drift guard (`facet_array` oblique launch: `0.04778` vs `0.04125`). `trace.rs` resolves `JonesVector::to_field` in the first hit surface's own `(ŝ, p̂_in)` plane of incidence, whereas the initial `hero.rs` resolved it in `launch_basis(&ray.direction)` before the first hit. Deferring `JonesVector::to_field` to the first hit restored `< 1e-12` exact agreement across all four fixtures (`cascade`, `facet_array`, `expansion_plate`, `prism`).
- **Narrow-line undersampling on the 0.1 nm product grid:** Merging the source's own knot wavelengths into `build_product_spectrum` and adding zero-guard knots around disjoint lines in `SpectralSource::new` resolved `0.05 nm` FWHM laser lines with `< 1e-6` agreement against `lines_to_xyz`.
- **Incorrect `delta_e00_rms` metric in initial benchmark:** Replaced `|ΔE00(est, white) − ΔE00(ref, white)|` with true per-cell CIEDE2000 (`XyzMap::delta_e2000_against`) between each estimate cell and its reference cell against the common white point.
- **Endpoint rounding in Radziszewski inverse CDF at `λ = 830 nm`:** Replaced Mitsuba 3's rounded span constant with exact `f64` `tanh(1.2816)` / `tanh(2.1024)` and a cancellation-free convex combination.

## 7. Deviations from the Plan

- **`taffeta-waveguide` depends on `taffeta-color`:** Added `taffeta-color = { workspace = true }` to `taffeta-waveguide` (and re-exported `taffeta_color as color` from `taffeta`). No cycle exists because `taffeta-color` has no dependency on `taffeta-core`. Exposed `photopic_v`, `illuminant_d65`, and `XyzMap::delta_e2000_against` publicly from `taffeta-color`.
- **Dedicated `hero.rs` module instead of adding a const generic to `trace.rs`:** Keeps `trace.rs` 0 lines changed; guarded against future drift by `monochromatic_hero_drift_guard_across_four_fixtures`.
- ~~**L4 ray differentials refused on hero traces:** `Tracer::trace_one_hero` and `trace_one_hero_polarized` return `Error::InvalidParameter` when `with_differentials` is enabled.~~ **Replaced:** C1 removed this refusal. Hero traces now accept `with_differentials`; see the [C1 coverage report](c1-coverage-report.md).
- **Roulette & M3 weight-window scalar:** Uses `max_k(weights[k])` (infinity norm), matching pbrt-v4 and Mitsuba 3.
- **Dispersion tolerance:** `DEFAULT_DISPERSION_TOL = 1e-9` on `|n1(λ_k)/n2(λ_k) − n1(λ_0)/n2(λ_0)|` and `||d_k − d_0||`.

## 8. Open Risks

- **The absolute energy cutoff and wide bundles:** `TraceConfig::energy_cutoff` is an absolute weight by default. A slot carries `1/N` of a ray's weight, so a wider bundle reaches the cutoff sooner. In the N-BK7 cascade with 8192 bundles, `1e-6` dropped 0.8 % of the input at `N = 4` and 13 % at `N = 8` (Y 38 % low). `TraceConfig::with_relative_cutoff` measures the cutoff against each wavelength's launch weight; see the [cutoff and width report](hero-cutoff-and-width-report.md).
- **Near-critical-angle dispersion under `DispersionPolicy::Terminate`:** When a companion refracts across a dispersive interface while the hero undergoes TIR, `Terminate` terminates the reflected bundle as well to stay unbiased, increasing variance near the critical angle; `DispersionPolicy::Split` avoids this.
- **Product density support outside 360–830 nm:** `HeroDensity::Color` and `HeroDensity::Photometry` sample only where `x̄ + ȳ + z̄ > 0` or `V(λ) > 0`; callers needing UV/IR radiometric flux must use `HeroDensity::Radiometry`.
- **M1 quadrature on dispersive geometries:** `BeamTracer::trace_spectral_xyz` currently traces each quadrature wavelength in parallel with rayon; once M1c monomial re-weighting lands, non-dispersive scenes can skip per-wavelength geometry tracing.
