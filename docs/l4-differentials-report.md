# L4: Ray Differentials, Footprint Kernel, and Roulette Support

Date: 2026-12-14
Branch: `opticsWolf/l4-differentials` (rebased on `main` `c021995`)

> **2026-12-24:** figures here that use pseudo-random points were taken before those
> points got their own seed domain. The same seeds now give slightly different numbers.
> Old and new values are in the [small-items report](followup-small-items-report.md), item a.

## 1. Architecture & Representation Choice

- **Differential state (`taffeta_core::differential`):**
  - `ReducedDifferential` stores 6 `f64` at launch for collimated beams (`dp_du`, `dp_dv`; `dd = 0`) and point sources (`dd_du`, `dd_dv`; `dp = 0`).
  - `RayDifferential` tracks `DifferentialKind::{Collimated, PointSource, Full}`, mirror-adjusted orientation parity (`parity: i8`), and validity (`valid: bool`).
  - On planar waveguides (flat faces, flat mirrors, linear gratings) a collimated beam **never promotes** to `Full`, skipping all `dd` propagation and shape-operator multiplications. On curved surfaces, thin lenses, or point-source transfers, it promotes on the first interaction that makes the other pair non-zero.
  - **Measured representation A/B** (`bench_reduced_vs_full_representation`, 200k rays × 20 planar bounces, 10 interleaved release runs, `--test-threads=1`):
    - Reduced (`Collimated` fast path): **15.12 ms** `[14.87..15.62]`
    - Always-full 12-`f64` unbranched: **21.65 ms** `[21.17..21.98]`
    - Speedup: **1.43×** faster with the reduced representation.
- **Analytic shape operators & phase Hessians (`Geometry::shape_operator`, `PhaseProfile::phase_hessian`):**
  - Exact closed-form 3×3 symmetric Weingarten map `S` (`dn = S · dp`, `S · n = 0`, `S = Sᵀ`) implemented for `Conic`, `Asphere` (even & odd), `Biconic`, `Toroidal`, `ForbesQcon`, `ForbesQbfs`, and `XyPolynomial`.
  - Default central finite-difference fallback (`shape_operator_fd`) on `Geometry::shape_operator`, verified against all analytic implementations.
  - `PhaseProfile::phase_hessian` added (default `(0, 0, 0)` for `LinearGrating`, exact analytic Hessian for `RadialPhase`).
- **Exact `ThinLens` transport & refuse-rather-than-guess:**
  - `RayDifferential::thin_lens` differentiates `ThinLens::interact`'s exact local direction-tangent map `u' = (d_x / |d_z| − p_x / f, d_y / |d_z| − p_y / f, sign(d_z))`, `d_out = u' / |u'|`, including the `1/|d_z|` normalization and final unit-vector normalization.
  - If a `BranchKind::Transmitted` branch changes ray direction (`||d_out − d_in|| > 1e-12`) and the interaction is not a `ThinLens`, the differential is marked `valid = false` rather than silently passed through. `DifferentialEstimator` refuses to splat invalid hits, counts them in `EnergyReport::{invalid_rays, invalid_energy}`, and emits a warning.
- **Opt-in, zero cost when off (both scalar and polarized):**
  - `taffeta-seq`: dedicated `crates/taffeta-seq/src/differential.rs` module (`trace_differential`, `trace_with_differential`, `DifferentialSamples`) so `trace.rs` and `packet/` are unchanged in codegen and layout.
  - `taffeta-waveguide`: `Tracer::with_differentials` / `Tracer::with_differential_cell_area` / `Tracer::trace_with_differentials` with `const DIFFERENTIALS: bool` on both `trace_one_loop` (scalar) and `trace_polarized_loop` (polarized). Cold `DIFFERENTIALS = true` instantiations live in `trace_diff.rs` (separate CGU), `DetectorHit` and `LoopScratch` keep their exact `main` layouts, and `TraceResult::detector_footprints` is an 8-byte `Option<Box<Vec<Footprint2D>>>` (`None` when off). `TraceConfig` is unchanged.
- **Estimator (`taffeta_core::irradiance::DifferentialEstimator`):**
  - Anisotropic Gaussian (default: `sigma_scale = 0.7`, `cutoff_sigma = 3.5`) and Epanechnikov footprint kernels (Schjøth et al. 2007), regularized with a cell-scale eigenvalue floor (`min_sigma_cells = 0.35`) and discrete weight normalization over in-grid and off-grid support cells.
  - Wired into `Eyebox::irradiance_map`, `irradiance_map_differentials`, `irradiance_map_batches`, `irradiance_map_polarized_differentials`, and `irradiance_map_polarized_batches` (Welford online mean + Student-t 95 % CI).

## 2. Validation Results

### 2.1 Shape operator analytic vs finite-difference fallback

All 12 built-in analytic shapes (`plane`, `sphere`, `paraboloid`, `hyperboloid`, `oblate`, `even_asphere`, `odd_asphere`, `biconic`, `toroidal`, `forbes_qcon`, `forbes_qbfs`, `xy_polynomial`) satisfy `||S − Sᵀ|| < 1e-13`, `||S·n|| < 1e-13`, and agree with `shape_operator_fd` within `1e-7`–`1e-8` relative (`crates/taffeta-core/tests/differentials.rs`).

### 2.2 Generalized Coddington (Zhao & Burge IODC 2010; Kneisly 1964)

Independent 2×2 wavefront curvature matrix `Q` transport (`n₂ P_outᵀ Q_out P_out = n₁ P_inᵀ Q_in P_in + γ C_surf`) compared against `RayDifferential` per-ray intensity law across tilted, off-axis multi-surface chains and a tilted detector plane:

| System | Launch | Surfaces | Max relative error | Target |
|---|---|---|---|---|
| Tilted Conic doublet (sphere + hyperboloid) | Collimated & Point source | 2 refractive + tilted detector | `< 1e-10` | `< 1e-10` (pass) |
| Tilted Asphere (refractive + mirror) | Collimated & Point source | 1 refractive + 1 mirror + tilted detector | `< 1e-10` | `< 1e-10` (pass) |
| Tilted Biconic doublet (astigmatic) | Collimated & Point source | 2 refractive + tilted detector | `< 1e-10` | `< 1e-10` (pass) |

### 2.3 Central Finite-Difference O(h²) Convergence

Whole neighbour rays traced through a 4-surface chain (tilted biconic refraction + tilted linear grating + curved radial diffractive lens + tilted detector):

| Step `h` (mm) | `dp` max error | `dp` drop ratio | `dd` max error | `dd` drop ratio |
|---|---|---|---|---|
| `1e0` | `1.713e-5` | — | `4.391e-7` | — |
| `1e-1` | `1.713e-7` | `100.0×` | `4.390e-9` | `100.0×` |
| `1e-2` | `1.706e-9` | `100.4×` | `4.382e-11` | `100.2×` |
| `1e-3` | `1.541e-11` | `110.7×` | `1.590e-12` | (Newton/f64 floor) |

### 2.4 `ThinLens` Exact Transport & Invalid-Differential Refusal

- **Closed form (`f = 50 mm`):** on-axis and off-axis collimated rays focus stigmatically at `z = 50.0 mm` (`du = dv = 0`, `det = 0`, reversing sign across `z = 50 mm`); a 15°-tilted `ThinLens` focuses at distance `f / cos 15°` along the ray (`z_local = 50 mm`).
- **Whole-ray finite difference:** tilted oblique `ThinLens` pair (`f = 50 mm`, `f = −75 mm`) converges at `O(h²)` (`> 80×` per decade, `< 1e-9` on `dp` and `< 1e-10` on `dd` at `h = 1e-3`).
- **Unknown `Transmitted` deflector:** custom non-`ThinLens` `Transmitted` interaction sets `valid = false`, is excluded from splatting, counted in `energy_report.invalid_rays` / `invalid_energy`, and triggers a warning.

### 2.5 Differentials vs Tubes (Sequential Singlet)

Defocused f/40 plano-convex singlet (`32×32` rectangular pupil, `40×40` detector grid):

| Kernel | Interior cells | RMS rel vs `RayTubes` | Max rel vs `RayTubes` | Energy imbalance |
|---|---|---|---|---|
| Gaussian (`σ = 0.7`, default) | 268 | **0.0884 %** | **0.1811 %** | `< 1e-12` |
| Epanechnikov (`R = 2.2`) | 192 | 0.9924 % | 1.9319 % | `< 1e-12` |

### 2.6 Waveguide: M1 Beam Map, 10⁷-Ray Scalar & Polarized H2 References, M3 & Sobol

| Test | Reference | Metric | Result |
|---|---|---|---|
| Planar 4-mirror cascade (determ. diff vs M1) | M1 `BeamTracer` | Interior RMS rel (400 cells) | **0.0000 %** (total rel `0.0000 %`) |
| Polarized vs scalar diff (polarization-independent coatings) | Scalar diff map | Max rel diff (determ. & roulette; H, V, RCP) | **`< 1e-12`** |
| Scalar roulette diff (50 seeds × 100 batches × 256 Sobol rays) | 10⁷-ray binned ref (`0.499793`, 3.57 s) | Total energy 95 % t-CI coverage | **48/50 (96.0 %)** |
| Same (10⁷-ray scalar binned ref) | 10⁷-ray binned ref | Interior cell 95 % t-CI coverage | **1034/1100 (94.0 %)** |
| Polarized H2 8-facet array (`NavetteCoating` SiO₂, H-pol, 30 seeds × 100 batches × 128 Sobol rays) | 10⁷-ray polarized binned ref (`0.683437`, 10.18 s) | Mean energy `0.683410`, 95 % t-CI coverage | **28/30 (93.3 %)** |
| M3 weight windows + Sobol `StochasticSource` | M1 exact (`1.000000`) | Mean energy | `1.000000` (exact) |

### 2.7 Cubic Fold (`x → x − x³/48`, fold at `x' = 8/3 ≈ 2.67 mm`) & Energy Conservation

- Every ray with `|x| > 4.0` is flagged `folded == true`; every ray with `|x| < 4.0` has `folded == false`. Caustic peak lands at `~2.67 mm` with `folds.warn = true` and exact energy conservation.
- Across interior, boundary-straddling, off-grid, sub-cell/focus, degenerate 1-D caustic (`det = 0`), huge grazing, and invalidated footprints, `map.energy() + outside_energy + invalid_energy == hit_energy` holds to `< 1e-12` relative.

## 3. Off-Path A/B Benchmarks (`main` `c021995` vs Rebased Branch)

Interleaved 10 timed runs (+2 warmup) in `--release`, `--test-threads=1`, on an idle machine, running identical compiled harness binaries against `main` (`c021995`) and `opticsWolf/l4-differentials`:

| Workload (differentials OFF) | `main` (`c021995`) median `[min..max]` | Branch median `[min..max]` | Delta |
|---|---|---|---|
| Waveguide H2 40-facet, det. scalar (256 rays) | `1.981 ms` `[1.927..2.112]` | `1.860 ms` `[1.738..2.183]` | **−6.12 %** |
| Waveguide H2 40-facet, roulette scalar (4,096 rays) | `3.986 ms` `[3.801..4.372]` | `3.288 ms` `[3.145..3.354]` | **−17.52 %** |
| Waveguide H2 40-facet, roulette polarized (4,096 rays) | `5.562 ms` `[5.261..5.687]` | `5.661 ms` `[5.374..5.742]` | +1.78 % (within noise) |
| Waveguide 2-D plate, det. scalar (4,096 rays) | `2.300 ms` `[2.138..2.575]` | `2.194 ms` `[2.035..2.350]` | **−4.61 %** |
| Waveguide 2-D plate, roulette scalar (4,096 rays) | `2.245 ms` `[2.032..2.385]` | `2.097 ms` `[1.928..2.286]` | **−6.60 %** |
| Waveguide 2-D plate, det. polarized (4,096 rays) | `3.313 ms` `[3.124..3.869]` | `3.418 ms` `[3.267..3.733]` | +3.19 % (overlapping range) |
| `taffeta-seq` scalar `trace_with` (7,057 rays) | `3.156 ms` `[3.102..3.201]` | `3.144 ms` `[3.075..3.219]` | **−0.38 %** |
| `taffeta-seq` packet `trace_bundle` (7,057 rays) | `0.982 ms` `[0.975..0.997]` | `0.994 ms` `[0.985..1.019]` | +1.24 % (within noise) |

## 4. Differentials-On Cost Breakdown (Release, 10 Interleaved Runs)

| Benchmark | Off-path median `[min..max]` | Diff trace median `[min..max]` | Trace ratio | Estimator median `[min..max]` |
|---|---|---|---|---|
| `taffeta-core` repr (200k × 20 planar) | — | Reduced: `15.12 ms` `[14.87..15.62]` vs Full: `21.65 ms` `[21.17..21.98]` | **1.43×** faster reduced | — |
| `taffeta-seq` singlet (3,169 rays) | Packet: `0.579 ms`; Scalar: `1.815 ms` | `2.338 ms` `[2.312..2.464]` | **1.29×** vs scalar | `0.126 ms` `[0.119..0.239]` |
| `taffeta-waveguide` expansion plate (4,096 rays) | `1.450 ms` `[1.365..2.167]` | `1.634 ms` `[1.580..1.912]` | **1.13×** | `0.158 ms` `[0.151..0.205]` |

## 5. What Was Tried That Did Not Work, and Open Risks

- **Keeping `Option<Footprint2D>` on `DetectorHit` and `DIFFERENTIALS = true` in `trace.rs`:** Adding a 48-byte `Option<Footprint2D>` to `DetectorHit`, passing 112-byte `Option<RayDifferential>` by value, and instantiating all 8 const-generic arms in `trace.rs` caused a +6–13 % off-path regression on waveguide roulette/plate loops and +6.8 % on `taffeta-seq` scalar due to struct bloat and LLVM CGU inlining changes. Moving `taffeta-seq` differentials into `differential.rs`, moving `taffeta-waveguide`'s `DIFFERENTIALS = true` dispatch into `trace_diff.rs` (separate CGU), removing `pending_diff` from `LoopScratch`, and storing footprints in an 8-byte `Option<Box<Vec<Footprint2D>>>` on `TraceResult` eliminated every regression.
- **Epanechnikov vs Gaussian default:** Compact Epanechnikov exhibits ~1–3 % lattice ripple on regular grids from its boundary slope discontinuity, whereas Gaussian (`σ = 0.7`, `cutoff = 3.5 σ`) achieves `< 0.015 %` Poisson-summation ripple (`0.088 %` RMS vs `RayTubes`). Gaussian is the default, with Epanechnikov opt-in.
- **Seed independence between `StochasticSource` and `TraceConfig::roulette`:** Passing the same `u64` seed to both `StochasticSource::sample_batch` (`Sequence::Pseudo`) and `TraceConfig::roulette` correlates the pupil draw with the first roulette draw; callers should hash/salt the roulette seed relative to the source seed. **No longer needed since 2026-12-24:** `Sequence::Pseudo` points have their own seed domain.
- **Open risks:**
  - Near sharp beam edges on a coarse grid, the finite Gaussian footprint width introduces `O(σ h)` edge smoothing compared to M1 exact polygon clipping; when evaluating total energy inside a clipped sub-window that cuts through a bright beam, pad the window or use `RayTubes` / M1 if exact step-edge clipping is required.
