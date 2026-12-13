# milestone-2-report.md sections 20 and 21, copied read-only from
# D:/User/Documents/Rust/Taffeta-rqmc at a9a6504 (experiment/j2-rqmc).
# These sections do not exist on main.

## 20. Phase J2: randomized quasi-Monte Carlo (Owen-scrambled Sobol), 2026-12-12

**Go/no-go verdict: NO-GO on all three fixtures.** Owen-scrambled Sobol on the
leading roulette decisions (`dims = 8`) reduces median rays to 1 % by only
**1.09×** on the 40-facet array (1,350 vs 1,475 rays) and **1.20×** on the 2-D
facet array (7,803 vs 9,351 rays), and increases rays by 4 % (**0.96×**, 3,275
vs 3,150) on the returning fold — well below the plan's **≥ 1.5×** threshold.
On the 2-D expander, the median measured error under `StopRule::Estimate` also
crept above the 1.0 % request (1.093 %, with 13/24 seeds ≤ 1.1 %). The
implementation is kept strictly opt-in behind `TraceConfig::with_sampling`
(default `Sampling::Pseudo`, leaving every existing digest and test unchanged)
so the coordinator can re-measure on a quiet machine and decide whether to
keep it opt-in or drop it.

### Implementation and decision-dimension rule

- **`src/qmc.rs`** (no new crate dependency): 32-bit Sobol direction numbers
  precomputed at compile time from Joe & Kuo (2008) `new-joe-kuo-6.21201` for
  `MAX_SOBOL_DIMS = 32` dimensions (`DEFAULT_SOBOL_DIMS = 8`), paired with
  hash-based Owen nested uniform scrambling (Laine & Karras 2011; Burley 2020)
  using independent per-dimension 32-bit seeds derived from
  `Rng::stream_seed(scramble_seed, dim)`. Evaluation is index-based and
  stateless, so parallel Rayon traces are bit-identical across thread counts.
- **Configuration:** `Sampling::{Pseudo, ScrambledSobol { dims }}` on
  `TraceConfig` with `TraceConfig::with_sampling` and
  `Sampling::scrambled_sobol()` (default `Sampling::Pseudo`).
- **Rule for look-ahead splits and deterministic branches:** only a genuine
  stochastic roulette hit (`drawable_count >= 2`, at least two positive-energy
  `Worth::Draw` branches) on the input ray's main guided chain consumes a
  Sobol dimension (`dim = 0..dims` at `point_index = ray_index` within the
  batch). Deterministic single-branch hits (`drawable_count <= 1`, e.g. TIR
  bounces or facet crossings where look-ahead settles the other branch) do not
  consume Sobol dimensions. Branches spawned by look-ahead splits
  (`Worth::Split`) and any secondary reflections they produce carry
  `sobol_dim = None` and draw from the per-ray xoshiro256\*\* PRNG stream so
  they never steal or shift dimensions from the main chain. Decisions beyond
  `dims` fall back to the per-ray PRNG stream. Both scalar and polarized
  (Stokes) loops follow this exact rule.
- **Independent batches and J3 pilot:** in `Tracer::trace_to_target` and
  `trace_to_target_polarized`, batch `b` uses scramble seed
  `Rng::stream_seed(base, b)`, keeping `MapSpread` an honest error estimate
  under both `StopRule::Estimate` and `StopRule::Conservative`. The J3 pilot
  stays in its own PRNG seed domain (`Rng::stream_seed(base, u64::MAX)`) and
  keeps its frozen table across scrambled main batches.
- **Stochastic source skipped:** `PupilGrid` and `FieldGrid` store discrete
  sample vectors rather than continuous pupil/field domains, and
  `Tracer::trace_to_target` takes `&[Ray]` (fixed launch composition per batch
  so `MapSpread` measures sampler variance against the fixed-ray `1e-9`
  deterministic reference). Replacing `PupilGrid` with continuous scrambled
  samples would neither fit the existing `SourceGrid` API cleanly nor converge
  to the fixed-ray deterministic reference maps, so it was skipped.

### Go/no-go and calibration measurements (Phase H configuration)

Run `cargo test --release -p taffeta-waveguide --test facet_array --test
roulette_loop sobol_go_no_go_table -- --ignored --nocapture --test-threads=1`.
Measured at `cb03ec9` + Phase J2 edits, `CUTOFF = 1e-4`, `TargetError::default()`
(1 % RMS, 25 rays/batch on 40 facets and returning fold, 9 rays/batch on 2-D
facets, `min_batches = 16`, `max_rays = 100,000`), `1e-9` deterministic
reference, 24 seeds per row, Sobol `dims = 8`. Timings on the shared machine
are indicative.

**Stopped 1 % target (24 seeds):**

| Fixture | Rule | Sequence | Proposal | Rays median [range] | Ray ratio (pseudo/sobol) | Time ms [range] | Met | ≤ 1.0 % | ≤ 1.1 % | Declared med | Measured med [range] |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| 40 facets | estimate | pseudo | aware | 1,475 [1,125–1,950] | — | 22.44 [16.74–28.51] | 24/24 | 18/24 | 20/24 (83.3%) | 0.994% | 0.780% [0.323–2.516%] |
| 40 facets | estimate | sobol8 | aware | 1,350 [975–1,675] | **1.09×** | 20.09 [15.16–25.56] | 24/24 | 13/24 | 16/24 (66.7%) | 0.994% | 0.980% [0.308–1.829%] |
| 40 facets | estimate | pseudo | guided | 1,614 [1,314–2,164] | — | 24.80 [21.28–32.14] | 24/24 | 15/24 | 20/24 (83.3%) | 0.996% | 0.889% [0.349–2.568%] |
| 40 facets | estimate | sobol8 | guided | 1,439 [1,089–1,814] | **1.12×** | 22.30 [18.04–27.24] | 24/24 | 13/24 | 18/24 (75.0%) | 0.994% | 0.943% [0.483–1.913%] |
| 40 facets | conservative | pseudo | aware | 3,725 [3,125–4,725] | — | 54.85 [46.76–69.54] | 24/24 | 20/24 | 21/24 (87.5%) | 0.623% | 0.573% [0.169–1.349%] |
| 40 facets | conservative | sobol8 | aware | 3,525 [2,650–4,250] | **1.06×** | 52.49 [39.50–63.06] | 24/24 | 20/24 | 20/24 (83.3%) | 0.621% | 0.596% [0.278–1.650%] |
| 2-D facets | estimate | pseudo | aware | 9,351 [8,991–9,594] | — | 155.86 [149.89–160.23] | 24/24 | 15/24 | 17/24 (70.8%) | 1.000% | 0.967% [0.377–1.702%] |
| 2-D facets | estimate | sobol8 | aware | 7,803 [7,353–8,352] | **1.20×** | 130.29 [124.81–140.37] | 24/24 | 8/24 | 13/24 (54.2%) | 1.000% | 1.093% [0.477–1.967%] |
| 2-D facets | estimate | pseudo | guided | 9,433 [9,046–9,946] | — | 139.40 [134.97–145.81] | 24/24 | 15/24 | 17/24 (70.8%) | 1.000% | 0.973% [0.539–1.644%] |
| 2-D facets | estimate | sobol8 | guided | 7,912 [7,543–8,398] | **1.19×** | 116.32 [111.52–124.18] | 24/24 | 9/24 | 11/24 (45.8%) | 1.000% | 1.148% [0.421–1.959%] |
| 2-D facets | conservative | pseudo | aware | 21,897 [20,889–22,302] | — | 365.71 [350.55–373.79] | 24/24 | 21/24 | 24/24 (100%) | 0.657% | 0.780% [0.400–1.093%] |
| 2-D facets | conservative | sobol8 | aware | 17,973 [17,478–18,630] | **1.22×** | 301.93 [292.54–310.56] | 24/24 | 14/24 | 20/24 (83.3%) | 0.656% | 0.935% [0.444–1.335%] |
| Returning fold | estimate | pseudo | aware | 3,150 [2,600–4,100] | — | 50.42 [42.29–67.49] | 24/24 | 21/24 | 21/24 (87.5%) | 0.997% | 0.534% [0.177–1.739%] |
| Returning fold | estimate | sobol8 | aware | 3,275 [2,550–3,825] | **0.96×** | 53.42 [41.39–63.35] | 24/24 | 17/24 | 18/24 (75.0%) | 0.997% | 0.758% [0.237–1.979%] |
| Returning fold | estimate | pseudo | guided | 3,539 [3,064–4,664] | — | 55.45 [47.52–71.13] | 24/24 | 21/24 | 21/24 (87.5%) | 0.998% | 0.624% [0.187–2.030%] |
| Returning fold | estimate | sobol8 | guided | 3,639 [2,739–4,139] | **0.97×** | 55.29 [42.92–61.82] | 24/24 | 16/24 | 17/24 (70.8%) | 0.998% | 0.543% [0.135–2.459%] |
| Returning fold | conservative | pseudo | aware | 7,850 [6,750–9,350] | — | 129.26 [109.62–153.32] | 24/24 | 23/24 | 24/24 (100%) | 0.637% | 0.429% [0.109–1.061%] |
| Returning fold | conservative | sobol8 | aware | 7,800 [6,150–8,725] | **1.01×** | 126.23 [100.27–140.85] | 24/24 | 23/24 | 24/24 (100%) | 0.637% | 0.458% [0.155–1.038%] |

**Fixed-batch calibration for scrambled Sobol (24 seeds, no early stop):**

| Fixture | Proposal | Batches | Declared RMS | Measured RMS | Ratio (decl/meas) | Median meas | Max meas |
|---|---|---:|---:|---:|---:|---:|---:|
| 40 facets | aware | 16 | 1.782% | 1.991% | 0.895 | 1.648% | 3.600% |
| 40 facets | aware | 32 | 1.271% | 1.247% | 1.019 | 1.106% | 3.477% |
| 40 facets | aware | 64 | 0.905% | 0.921% | 0.983 | 0.849% | 1.829% |
| 40 facets | guided | 16 | 1.844% | 2.159% | 0.854 | 1.762% | 4.494% |
| 40 facets | guided | 32 | 1.315% | 1.263% | 1.041 | 0.929% | 3.225% |
| 40 facets | guided | 64 | 0.933% | 0.918% | 1.017 | 0.875% | 1.913% |
| 2-D facets | aware | 16 | 7.279% | 7.761% | 0.938 | 6.636% | 16.344% |
| 2-D facets | aware | 32 | 5.233% | 5.669% | 0.923 | 4.898% | 11.145% |
| 2-D facets | aware | 64 | 3.681% | 3.766% | 0.977 | 3.527% | 6.678% |
| 2-D facets | guided | 16 | 7.280% | 7.767% | 0.937 | 6.602% | 16.370% |
| 2-D facets | guided | 32 | 5.242% | 5.715% | 0.917 | 5.204% | 11.303% |
| 2-D facets | guided | 64 | 3.693% | 3.942% | 0.937 | 3.713% | 5.969% |
| Returning fold | aware | 16 | 2.896% | 2.343% | 1.236 | 1.438% | 5.458% |
| Returning fold | aware | 32 | 1.988% | 1.615% | 1.231 | 1.074% | 3.262% |
| Returning fold | aware | 64 | 1.402% | 1.342% | 1.045 | 1.133% | 2.776% |
| Returning fold | guided | 16 | 3.015% | 2.556% | 1.180 | 1.677% | 6.117% |
| Returning fold | guided | 32 | 2.093% | 1.997% | 1.048 | 1.615% | 3.764% |
| Returning fold | guided | 64 | 1.482% | 1.456% | 1.018 | 1.100% | 2.808% |

All declared/measured ratios stay within **0.854–1.236**, matching J3's
calibration band (0.849–1.241), confirming that `MapSpread` over independent
Owen scrambles remains an honest error estimator.

**Variance vs batch size `N` (32 independent scrambles, `EyeboxAware`,
multipliers `1×..16×` of the fixture's bundle):**

| Fixture | Sequence | `1×` RMS | `2×` RMS | `4×` RMS | `8×` RMS | `16×` RMS | Variance slope (`N^β`) | RMS slope (`N^α`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 40 facets (`N = 25..400`) | pseudo | 7.359% | 6.095% | 4.682% | 3.081% | 2.186% | −0.897 | −0.449 |
| 40 facets (`N = 25..400`) | sobol8 | 6.814% | 4.732% | 3.469% | 2.165% | 1.541% | **−1.083** | **−0.542** |
| 2-D facets (`N = 9..144`) | pseudo | 32.064% | 21.202% | 15.466% | 9.779% | 6.721% | −1.125 | −0.562 |
| 2-D facets (`N = 9..144`) | sobol8 | 29.230% | 19.553% | 14.113% | 9.245% | 5.607% | **−1.169** | **−0.585** |
| Returning fold (`N = 25..400`) | pseudo | 11.440% | 8.869% | 7.169% | 4.956% | 3.271% | −0.891 | −0.445 |
| Returning fold (`N = 25..400`) | sobol8 | 12.016% | 8.261% | 6.198% | 4.191% | 3.025% | **−0.992** | **−0.496** |

**Why RQMC does not clear 1.5× here.** Each roulette draw is a discrete step
discontinuity (`u < p`) on a long path of stochastic splits, so the
integrand is neither smooth nor low-dimensional; the convergence rate stays
near `N^(-1/2)` (RMS slopes −0.50 to −0.59, only marginally steeper than
pseudo-random). In addition, `TargetError::default()` traces small,
non-power-of-two batches (`25` or `9` rays per independent scramble) over
distinct pupil points and averages across independent batches (which always
scales as `B^(-1/2)`). At larger single-batch sizes (`N = 400` on 40 facets),
Sobol does reach a 2.0× variance reduction (1.54% vs 2.19% RMS), but at the
default batch sizes needed for adaptive stopping, the gain is only 1.09×–1.20×
and fails the 1.5× go/no-go gate.

### Verification

- `qmc::tests` (5 unit tests): GF(2) primitivity of all 31 Joe–Kuo
  polynomials and initial direction numbers, `[0, 1)` bounds, exact base-2
  stratification for `2^1..2^8` before and after Owen scrambling across all 32
  dimensions, unbiasedness over 512 scrambles for an 8-D integral, and
  cross-scramble independence.
- `tests/facet_array.rs`:
  - `sobol_roulette_is_unbiased_scalar_and_stokes_for_aware_and_guided`
    (256 seeds, 96-ray bundle): scalar 1.63 SE / Stokes 2.19 SE (`EyeboxAware`)
    and scalar 1.63 SE / Stokes 2.21 SE (`Guided`, reweighting asserted), with
    exact ledger closure (`≤ 1e-10`) on every ray.
  - `sobol_roulette_is_thread_count_independent`: bit-identical scalar and
    polarized `trace_to_target` results on 1 vs 4 Rayon threads for both
    `EyeboxAware`/`Estimate` and `Guided`/`Conservative`.
- All existing waveguide tests and digests pass unchanged.


## 21. J2b: the demanding RQMC check, 2026-12-12

J2 (§20) tested Owen-scrambled Sobol only on the waveguide's default target loop
(25- and 9-ray batches at 1 % RMS, discrete branch steps, deep roulette paths).
J2b tests the two regimes where RQMC is actually expected to pay: **high sample
counts** (`N = 2^8 .. 2^16`, powers of two, `R = 32` independent scrambles) and
**smooth, low-dimensional continuous integrands** (continuous stochastic
waveguide sources in 5-D, and sequential geometric MTF in 2-D/3-D/5-D).

All measurements ran in release mode (`--release -- --ignored --nocapture
--test-threads=1`). No production API was added; prototypes live in
`crates/taffeta-waveguide/tests/support/j2b.rs`,
`crates/taffeta-waveguide/tests/facet_array.rs` (`j2b_experiment_a`,
`j2b_exp_a_diag`, `j2b_experiment_b`), and
`crates/taffeta-seq/tests/j2b_mtf_rqmc.rs` (`j2b_experiment_c_geometric_mtf`).
No ratios are extrapolated beyond the measured `N` range; where one baseline
did not reach a target within the measured range, the direct error at the
endpoint `N` is reported instead.

### Summary table and verdicts

| Experiment | Dim | Slope (pseudo vs Sobol) | Rays ratio P/S @ 1 % | Rays ratio P/S @ 0.3 % | Rays ratio P/S @ 0.1 % | Verdict (N range) |
|---|---:|---|---:|---:|---:|---|
| **A.1** 40-facet roulette, fixed-N (`1e-4`, dims 8/16/32) | 8–32 | −0.342 vs −0.322 / −0.262 / −0.228 | 1.49× / 2.17× / **4.05×** | bias floor (~0.50 %) | bias floor (~0.50 %) | **Moderate** at 1 % (2.2–4.1×, N=256–4k); **blocked** below 0.5 % by `1e-4` cutoff bias |
| **A.1** 2-D facet roulette, fixed-N (`1e-4`, cycled `i % 9`) | 8–32 | −0.446 vs −0.283 / −0.292 / −0.288 | **0.26×** (worse; stride-9 alias) | unreachable | unreachable | **None / regression** on cycled batches; **4.0×** (`N=8192`, `1e-6`) when grouped |
| **A.2** Target loop (`batch=512`, `1e-4`, 40-facet / 2-D) | 8 | — (adaptive `B × 512`) | 1.00× / 1.06× | 1.32× / 1.02× (biased) | 1.31× / 1.03× (biased) | **None (< 1.5×)** on existing target loop (N=2k–924k) |
| **B1** 40-facet 5-D source, deterministic (`1e-6`, 3×3 eyebox) | 5 | −0.505 vs **−0.545** | **~31×** (S: 881; P: 3.60 % @ 2k) | S < 0.65 % @ 2k | — | **Large benefit (≥ 3×)** across N=256–2,048 (map ~31×, min/max ~29×, CV ~35×) |
| **B1** 2-D facet 5-D source, deterministic (`1e-6`, 3×3 eyebox) | 5 | −0.466 vs **−0.559** | **3.3–4.3×** (S: 0.43 % vs P: 0.89 % @ 1k) | — | — | **Large benefit (≥ 3×)** across N=256–1,024 (3.3–4.3×) |
| **B2** 40-facet 5-D Sobol source + PRNG roulette (`1e-6`) | 5 (+roulette) | −0.538 vs −0.488 | **5.3–7.6×** (S: 4,168; P: 1.20 % @ 16k) | S: 0.52 % @ 16k | — | **Large benefit (≥ 3×)** across N=256–16,384 (source variance dominates) |
| **B2** 2-D facet 5-D Sobol source + PRNG roulette (`1e-6`) | 5 (+roulette) | −0.457 vs −0.418 | **1.0–1.3×** (CV 1 %: 1.30×) | — | — | **None (< 1.5×)** across N=256–16,384 (roulette variance is 98 % of total) |
| **C** Cooke triplet geom. MTF, 2-D pupil (on / off 10°) | 2 | −0.525 / −0.505 vs **−1.236 / −1.192** | **> 200× / 122×** | S: 801 / 725 (P > 65k) | S: 1,950 / 1,822 (P > 65k) | **Large benefit (≥ 3×)** across N=256–65,536 (100×–890× error reduction) |
| **C** Cooke triplet geom. MTF, 3-D pupil + λ (on / off 10°) | 3 | −0.486 / −0.496 vs **−1.231 / −1.192** | **> 200× / 123×** | S: 818 / 824 (P > 65k) | S: 1,996 / 2,073 (P > 65k) | **Large benefit (≥ 3×)** across N=256–65,536 |
| **C** Cooke triplet geom. MTF, 5-D pupil + λ + field (on / off) | 5 | −0.535 / −0.504 vs **−1.229 / −1.158** | **> 200× / 99.7×** | S: 825 / 1,028 (P > 65k) | S: 2,016 / 2,654 (P > 65k) | **Large benefit (≥ 3×)** across N=256–65,536 |

**Decision in one sentence:** Do **not** invest further in RQMC on waveguide
roulette decisions alone (Experiment A), where discrete branch steps, `1e-4`
cutoff bias, and stride aliasing cap the target-loop gain at 1.0–1.3×; **do**
adopt Owen-scrambled Sobol for **continuous source sampling** (Experiment B:
5–35× fewer rays whenever source variance is material) and for **sequential
geometric MTF** (Experiment C: 100×+ fewer rays than pseudo-random and 3–87×+
fewer than fixed grids).

---

### Experiment A: waveguide roulette at high N

Fixtures: 40-facet 1-D array (25-ray bundle) and 2-D facet array (9-ray
bundle), `CUTOFF = 1e-4`, exact per-ray `1e-9` deterministic reference summed
with the exact batch multiplicity (eliminating composition bias from `N % M`).

#### A.1 Fixed-N sweep (`N = 2^8 .. 2^15`, `R = 32` scrambles, `EyeboxAware`)

| Fixture | Sequence | `256` | `512` | `1,024` | `2,048` | `4,096` | `8,192` | `16,384` | `32,768` | RMS slope |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 facets | pseudo | 2.490% | 2.138% | 1.473% | 0.929% | 0.770% | 0.628% | 0.570% | 0.552% | −0.342 |
| 40 facets | sobol8 | 2.241% | 1.663% | 1.225% | 0.798% | 0.690% | 0.638% | 0.499% | 0.493% | −0.322 |
| 40 facets | sobol16 | 1.786% | 1.383% | 1.026% | 0.761% | 0.689% | 0.583% | 0.531% | 0.518% | −0.262 |
| 40 facets | sobol32 | 1.621% | 1.019% | 0.879% | 0.701% | 0.606% | 0.523% | 0.505% | 0.511% | −0.228 |
| 40 facets | guided+sobol8 | 2.312% | 1.625% | 1.229% | 0.801% | 0.682% | 0.630% | 0.505% | 0.480% | −0.327 |
| 2-D facets | pseudo | 5.951% | 4.759% | 3.279% | 2.228% | 1.642% | 1.231% | 0.979% | 0.715% | −0.446 |
| 2-D facets | sobol8 | 6.101% | 3.843% | 3.275% | 2.377% | 2.292% | 2.009% | 1.497% | 1.407% | −0.283 |
| 2-D facets | sobol16 | 6.217% | 4.320% | 3.452% | 2.577% | 2.470% | 2.096% | 1.534% | 1.427% | −0.292 |
| 2-D facets | sobol32 | 6.130% | 4.265% | 3.449% | 2.608% | 2.490% | 2.093% | 1.540% | 1.439% | −0.288 |
| 2-D facets | guided+sobol8 | 6.060% | 3.871% | 3.303% | 2.365% | 2.322% | 1.999% | 1.480% | 1.400% | −0.285 |

Two root causes were uncovered and confirmed directly in `j2b_exp_a_diag`:

1. **A ~0.50 % deterministic cutoff bias floor at `CUTOFF = 1e-4`.** On
   40 facets (launch ray energy `1/25 = 0.04`), `Worth::Split` out-coupling
   branches are pushed deterministically without roulette reweighting, so once
   `guided_energy * R_facet < 1e-4` they are dropped into `out.cutoff`. At
   `N = 16,384` (`R = 16`), `CUTOFF = 1e-4` leaves `meas = 0.563%` vs
   `decl = 0.269%` (`decl/meas = 0.478`, pseudo) and `0.477%` vs `0.152%`
   (`0.318`, sobol32). Lowering `cutoff` to `1e-6` removes the bias completely:
   `pseudo` drops to `0.267%` (`decl/meas = 1.009`) and `sobol32` to `0.165%`
   (`decl/meas = 0.921`, **2.62×** variance reduction), matching `1e-8`
   (`0.268%` / `0.170%`). The same ~0.48 % floor appears on 2-D facets at
   `0.1 %` target.
2. **Stride-9 Sobol aliasing on 2-D facets.** `batch_of` cycles
   `rays[index % rays.len()]`. For `rays.len() = 9` (`64 ≡ 1 mod 9`), each ray
   sees a stride-9 subsequence of the base-2 Sobol sequence, breaking dyadic
   stratification and inflating variance by 3–4× at `N ≥ 4,096` (`sobol8`
   `1.407%` vs `pseudo` `0.715%` at `N = 32,768`). In `j2b_exp_a_diag` at
   `N = 8,192` (`cutoff = 1e-6`, `R = 16`), grouping copies of each ray into
   contiguous blocks flips `sobol8` from **1.929 %** (3.1× worse variance than
   pseudo's `1.101%`) to **0.574 %** (**4.03× better variance** than pseudo's
   `1.151%`); a single repeated ray gives **0.685 %** vs `1.109%` (**2.62×**).

#### A.2 Target loop at tight targets (`batch_rays = 512`, `min_batches = 4`, 16 seeds, caps 4M rays / 120 s)

No ray or time cap bit on any row. Best `dims` from A.1 (`dims = 8` at
`N = 32,768` under `1e-4` bias):

| Fixture | Rule | Target | Sequence | Proposal | Rays med [range] | Ratio P/S | Met | ≤ 1.1× | Decl med | Meas med [range] |
|---|---|---:|---|---|---:|---:|---:|---:|---:|---|
| 40 facets | estimate | 1.0% | pseudo | aware | 2,048 [2,048–3,584] | — | 16/16 | 12/16 | 0.819% | 0.768% [0.313–1.592%] |
| 40 facets | estimate | 1.0% | sobol8 | aware | 2,048 [2,048–2,560] | 1.00× | 16/16 | 12/16 | 0.678% | 0.758% [0.470–1.645%] |
| 40 facets | estimate | 1.0% | sobol8 | guided | 3,072 [3,072–3,584] | 0.67× | 16/16 | 13/16 | 0.637% | 0.731% [0.501–1.568%] |
| 40 facets | estimate | 0.3% | pseudo | aware | 14,848 [5,632–20,480] | — | 16/16 | 6/16 | 0.298% | 0.478% [0.235–1.119%] |
| 40 facets | estimate | 0.3% | sobol8 | aware | 11,264 [5,632–15,360] | 1.32× | 16/16 | 1/16 | 0.297% | 0.533% [0.316–0.851%] |
| 40 facets | estimate | 0.3% | sobol8 | guided | 11,264 [7,168–16,384] | 1.32× | 16/16 | 0/16 | 0.294% | 0.507% [0.376–0.746%] |
| 40 facets | estimate | 0.1% | pseudo | aware | 143,872 [126,464–155,136] | — | 16/16 | 0/16 | 0.100% | 0.505% [0.371–0.624%] |
| 40 facets | estimate | 0.1% | sobol8 | aware | 110,080 [97,792–122,368] | 1.31× | 16/16 | 0/16 | 0.100% | 0.496% [0.376–0.590%] |
| 40 facets | estimate | 0.1% | sobol8 | guided | 98,816 [88,064–109,568] | 1.46× | 16/16 | 0/16 | 0.100% | 0.494% [0.406–0.633%] |
| 40 facets | conservative | 1.0% | pseudo | aware | 6,144 [2,048–9,216] | — | 16/16 | 16/16 | 0.479% | 0.583% [0.301–1.047%] |
| 40 facets | conservative | 1.0% | sobol8 | aware | 2,048 [2,048–7,168] | 3.00×* | 16/16 | 13/16 | 0.550% | 0.671% [0.460–1.645%] |
| 40 facets | conservative | 0.3% | pseudo | aware | 43,008 [35,840–48,128] | — | 16/16 | 5/16 | 0.181% | 0.467% [0.251–0.792%] |
| 40 facets | conservative | 0.3% | sobol8 | aware | 33,280 [23,552–41,984] | 1.29× | 16/16 | 1/16 | 0.179% | 0.470% [0.313–0.703%] |
| 2-D facets | estimate | 1.0% | pseudo | aware | 9,728 [5,120–11,776] | — | 16/16 | 6/16 | 0.982% | 1.279% [0.417–2.316%] |
| 2-D facets | estimate | 1.0% | sobol8 | aware | 9,216 [2,560–11,776] | 1.06× | 16/16 | 10/16 | 0.983% | 1.044% [0.630–2.226%] |
| 2-D facets | estimate | 1.0% | sobol8 | guided | 10,240 [3,584–12,288] | 0.95× | 16/16 | 9/16 | 0.975% | 0.976% [0.421–2.516%] |
| 2-D facets | estimate | 0.3% | pseudo | aware | 100,864 [88,064–116,736] | — | 16/16 | 1/16 | 0.300% | 0.522% [0.286–0.674%] |
| 2-D facets | estimate | 0.3% | sobol8 | aware | 99,328 [89,600–106,496] | 1.02× | 16/16 | 0/16 | 0.300% | 0.519% [0.371–0.767%] |
| 2-D facets | estimate | 0.3% | sobol8 | guided | 101,376 [90,624–107,008] | 1.00× | 16/16 | 1/16 | 0.300% | 0.543% [0.305–0.761%] |
| 2-D facets | estimate | 0.1% | pseudo | aware | 923,648 [907,264–956,928] | — | 16/16 | 0/16 | 0.100% | 0.470% [0.369–0.538%] |
| 2-D facets | estimate | 0.1% | sobol8 | aware | 896,000 [878,080–919,040] | 1.03× | 16/16 | 0/16 | 0.100% | 0.483% [0.382–0.545%] |
| 2-D facets | estimate | 0.1% | sobol8 | guided | 898,048 [871,936–920,576] | 1.03× | 16/16 | 0/16 | 0.100% | 0.486% [0.394–0.541%] |
| 2-D facets | conservative | 1.0% | pseudo | aware | 26,112 [23,040–31,232] | — | 16/16 | 16/16 | 0.587% | 0.586% [0.321–1.004%] |
| 2-D facets | conservative | 1.0% | sobol8 | aware | 25,600 [21,504–30,208] | 1.02× | 16/16 | 15/16 | 0.588% | 0.711% [0.448–1.114%] |
| 2-D facets | conservative | 0.3% | pseudo | aware | 247,296 [229,888–260,608] | — | 16/16 | 0/16 | 0.193% | 0.473% [0.347–0.579%] |
| 2-D facets | conservative | 0.3% | sobol8 | aware | 239,616 [225,792–250,368] | 1.03× | 16/16 | 0/16 | 0.193% | 0.482% [0.384–0.633%] |

\* At `Conservative` 1.0% on 40 facets, `sobol8` frequently met the `1.40 * rms <= 1%`
first-check rule at `min_batches = 4` (2,048 rays), dropping coverage from 16/16
to 13/16; at binding targets (0.3% and 0.1%) the steady-state ratio is **1.29–1.32×**
on 40 facets and **1.02–1.03×** on 2-D facets. Because `MapSpread` averages across
independent 512-ray batches, the per-batch Sobol advantage is fixed at the 512-ray
variance ratio (~1.3× on 40 facets, ~1.03× on 2-D facets) and does not grow with
total rays.

---

### Experiment B: continuous 5-D stochastic source over a 3×3 eyebox

Prototype in `tests/support/j2b.rs`: 5-D continuous source with zero rejection
sampling — `(u0, u1)` via Shirley–Chiu concentric disk mapping onto a `r = 0.45 mm`
entrance pupil on the coupling face, `(u2, u3)` onto a `±3° × ±3°` field cone,
and `u4` onto `λ ∈ [512, 552] nm`. Every ray launches with `energy = 1.0` and
the accumulated `3 × 3` eyebox map is divided by `N`, keeping `energy_cutoff`
scale-invariant across `N`. Reference: `16 × N_max` deterministic Sobol rays
(`32,768` rays on 40 facets, `ref_SE = 0.140%`, `det_cutoff = 1e-6` with
`0.076% < 0.1%` bias vs `1e-8`, 9/9 reported bins; `16,384` rays on 2-D facets,
`ref_SE = 0.087%`, 8/9 reported bins).

#### 40-facet array (9/9 reported bins; ref `min/max = 0.3083`, `CV = 0.3311`)

| Mode | Sequence | `N` | Map RMS | Map `decl/meas` | `min/max` err | `CV` err | `CV decl/meas` |
|---|---|---:|---:|---:|---:|---:|---:|
| B1 det | pseudo | 256 / 1,024 / 2,048 | 10.33% / 5.11% / 3.60% | 0.989 / 0.993 / 0.996 | 15.43% / 8.28% / 5.44% | 10.39% / 4.97% / 3.70% | 1.009 / 1.015 / 1.001 |
| B1 det | **sobol5** | 256 / 1,024 / 2,048 | **2.08% / 0.94% / 0.65%** | **0.994 / 0.990 / 0.991** | **3.34% / 1.16% / 1.02%** | **1.86% / 0.80% / 0.62%** | **0.980 / 0.923 / 0.993** |
| B1 det | grid5 | 256 / 1,024 / 2,048 | 62.72% / 14.18% / 13.50% | — | 100.0% / 9.25% / 9.83% | 110.8% / 12.10% / 11.32% | — |
| B2 roul | pseudo | 256 / 4,096 / 16,384 | 11.44% / 2.66% / 1.20% | 0.990 / 0.972 / 0.976 | 15.82% / 3.46% / 1.74% | 10.36% / 2.41% / 1.33% | 0.987 / 0.960 / 0.960 |
| B2 roul | **sobol5** | 256 / 4,096 / 16,384 | **3.86% / 0.96% / 0.52%** | **1.004 / 0.968 / 0.925** | **4.59% / 0.90% / 0.70%** | **2.43% / 0.63% / 0.41%** | **1.015 / 0.898 / 0.577** |
| B2 roul | grid5 | 256 / 4,096 / 16,384 | 62.72% / 13.58% / 2.67% | 0.044 / 0.068 / 0.155 | 100.0% / 7.88% / 0.69% | 110.6% / 10.59% / 0.47% | 0.003 / 0.080 / 0.438 |

#### 2-D facet array (8/9 reported bins; ref `min/max = 0.0270`, `CV = 1.0046`)

| Mode | Sequence | `N` | Map RMS | Map `decl/meas` | `min/max` err | `CV` err | `CV decl/meas` |
|---|---|---:|---:|---:|---:|---:|---:|
| B1 det | pseudo | 256 / 512 / 1,024 | 1.70% / 1.27% / 0.89% | 0.998 / 1.000 / 0.998 | 3.24% / 1.83% / 1.32% | 0.88% / 0.58% / 0.43% | 1.008 / 1.008 / 1.014 |
| B1 det | **sobol5** | 256 / 512 / 1,024 | **0.93% / 0.62% / 0.43%** | **1.005 / 0.976 / 0.991** | **1.24% / 0.94% / 0.73%** | **0.43% / 0.31% / 0.24%** | **1.012 / 1.016 / 1.009** |
| B1 det | grid5 | 256 / 512 / 1,024 | 3.67% / 1.25% / 1.28% | — | 6.88% / 0.73% / 0.72% | 2.55% / 0.45% / 0.47% | — |
| B2 roul | pseudo | 256 / 4,096 / 16,384 | 11.78% / 3.01% / 1.83% | 0.938 / 0.822 / 0.708 | 51.23% / 15.14% / 10.48% | 4.64% / 1.39% / 0.80% | 1.015 / 0.940 / 0.763 |
| B2 roul | sobol5 | 256 / 4,096 / 16,384 | 10.40% / 3.28% / 1.82% | 0.985 / 0.868 / 0.686 | 42.28% / 18.03% / 10.46% | 5.08% / 1.50% / 0.73% | 1.010 / 0.967 / 0.876 |
| B2 roul | grid5 | 256 / 4,096 / 16,384 | 11.38% / 3.56% / 2.12% | 0.897 / 0.748 / 0.607 | 46.18% / 16.95% / 10.57% | 6.15% / 2.13% / 0.77% | 0.920 / 0.650 / 0.887 |

**Why B1 and B2 behave as they do:**
- In **B1 (deterministic)**, the integrand is smooth inside each eyebox bin and
  discontinuous only at bin/facet edges, so Sobol's slope is slightly steeper
  than Monte Carlo (`−0.545` to `−0.559` vs `−0.466` to `−0.505`), while the
  5-D stratification cuts the variance constant by **25–35× on 40 facets** and
  **3.3–4.3× on 2-D facets**.
- In **B2 (roulette)**, total variance is `Var_source + Var_roulette`. On
  40 facets, `Var_source` is ~90 % of total variance, so Sobol on the 5-D
  source cuts total rays by **5.3–7.6×** (1 % map RMS in 4,168 rays vs >16,384
  for pseudo; 1 % CV in 1,798 rays). On 2-D facets, `Var_roulette` (choosing
  one turn facet out of 16 per ray) is 98 % of total variance, so stratifying
  only the source yields 1.0–1.3×.
- **RQMC vs fixed 5-D tensor grid:** A 5-D tensor grid of `N = 256..8,192` rays
  places only 2–8 nodes per axis, creating severe discretization bias
  (13.5–14.7 % on 40 facets; 1.28 % on 2-D facets B1). Worse, in B2,
  `MapSpread` over a fixed grid only sees roulette noise (`decl/meas = 0.04–0.17`
  on 40 facets), so the grid reports a tiny error bar while being wrong by 14 %.
  Scrambled Sobol has both **5–21× lower error** and an **honest error bar**
  (`decl/meas = 0.93–1.01`).

---

### Experiment C: sequential geometric MTF on the Cooke triplet

Test: `crates/taffeta-seq/tests/j2b_mtf_rqmc.rs` on the unvignetted Cooke
triplet (`tutorial` prescription with `dispersive_catalogue()`, EPD 10 mm,
d-line 587.6 nm), evaluating `MTF(f) = |E[exp(i 2π f · Δx)]|` along sagittal
and tangential axes at `f ∈ [5, 10, 15, 25]` cycles/mm (useful passband,
valid entries `ref ≥ 0.05`: 6/8 on-axis, 7/8 at 10° off-axis). Variants:
**2-D** concentric pupil, **3-D** pupil + F–C band `[486.1, 656.3] nm`, and
**5-D** pupil + λ + `±0.5° × ±0.5°` field patch (centered on each ray's
field-dependent chief ray). Reference: `16 × 2^17 = 2^21` Sobol rays (32× max
`N`; reference SE `0.00014–0.00017 %`).

| Field & dim | Method | `256` | `1,024` | `4,096` | `16,384` | `65,536` | Slope | Rays @ 1 % | Rays @ 0.3 % | Rays @ 0.1 % | `decl/meas` range |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| On-axis 2-D | pseudo | 21.53% | 8.36% | 4.39% | 2.05% | 1.010% | −0.525 | > 65,536 | > 65,536 | > 65,536 | — |
| On-axis 2-D | **sobol** | **1.09%** | **0.177%** | **0.042%** | **0.0075%** | **0.00114%** | **−1.236** | **302** | **801** | **1,950** | **0.963–1.012** |
| On-axis 2-D | grid | 3.32% | 0.793% | 0.196% | 0.0489% | 0.01224% | −1.010 | 967 (3.2×) | 3,184 (4.0×) | 9,445 (4.8×) | — |
| On-axis 3-D | pseudo | 16.76% | 8.66% | 5.03% | 2.12% | 1.167% | −0.486 | > 65,536 | > 65,536 | > 65,536 | — |
| On-axis 3-D | **sobol** | **1.12%** | **0.181%** | **0.045%** | **0.0078%** | **0.00116%** | **−1.231** | **308** | **818** | **1,996** | **0.955–1.014** |
| On-axis 3-D | grid | 13.67% | 9.86% | 3.23% | 0.759% | 0.553% | −0.648 | 21,155 (68.8×) | > 65,536 | > 65,536 | — |
| On-axis 5-D | pseudo | 20.13% | 8.35% | 4.79% | 2.24% | 0.864% | −0.535 | > 65,536 | > 65,536 | > 65,536 | — |
| On-axis 5-D | **sobol** | **1.12%** | **0.183%** | **0.046%** | **0.0078%** | **0.00119%** | **−1.229** | **310** | **825** | **2,016** | **0.962–1.013** |
| On-axis 5-D | grid | 37.78% | 37.73% | 13.74% | 13.97% | 9.89% | −0.268 | > 65,536 | > 65,536 | > 65,536 | — |
| Off-axis 2-D | pseudo | 11.73% | 5.22% | 3.14% | 1.27% | 0.652% | −0.505 | 32,116 | > 65,536 | > 65,536 | — |
| Off-axis 2-D | **sobol** | **1.18%** | **0.169%** | **0.036%** | **0.0061%** | **0.00138%** | **−1.192** | **264 (122×)** | **725** | **1,822** | **0.978–1.015** |
| Off-axis 2-D | grid | 5.69% | 1.137% | 0.271% | 0.0669% | 0.01671% | −1.036 | 1,156 (4.4×) | 3,693 (5.1×) | 10,661 (5.9×) | — |
| Off-axis 3-D | pseudo | 11.42% | 5.60% | 3.39% | 1.48% | 0.716% | −0.496 | 36,869 | > 65,536 | > 65,536 | — |
| Off-axis 3-D | **sobol** | **1.22%** | **0.215%** | **0.042%** | **0.0073%** | **0.00153%** | **−1.192** | **300 (123×)** | **824** | **2,073** | **0.983–1.015** |
| Off-axis 3-D | grid | 31.05% | 9.54% | 5.55% | 1.131% | 0.483% | −0.766 | 26,143 (87.1×) | > 65,536 | > 65,536 | — |
| Off-axis 5-D | pseudo | 11.37% | 6.06% | 3.14% | 1.44% | 0.711% | −0.504 | 36,227 | > 65,536 | > 65,536 | — |
| Off-axis 5-D | **sobol** | **1.47%** | **0.279%** | **0.054%** | **0.0149%** | **0.00187%** | **−1.158** | **363 (99.7×)** | **1,028** | **2,654** | **0.984–1.016** |
| Off-axis 5-D | grid | 25.45% | 25.32% | 30.53% | 30.33% | 9.38% | −0.078 | > 65,536 | > 65,536 | > 65,536 | — |

Direct nearest-`N` checks confirm every interpolated ray count: e.g. off-axis
5-D at 1 % predicts `pseudo = 36,227` (direct `N = 32,768` gives `1.075%`) and
`sobol = 363` (direct `N = 256` gives `1.473%`, `N = 512` gives `0.666%`).
Even in 2-D, Owen-scrambled Sobol beats the equal-`N` concentric tensor grid by
**3.2–5.9×** (slope `−1.19` to `−1.24` vs `−1.01` to `−1.04`) while providing an
exact error bar (`decl/meas = 0.955–1.016`); in 3-D it beats the grid by
**69–87×**, and in 5-D the tensor grid is unusable (9–30 % error at 65,536 rays
vs 0.0019 % for Sobol).

---

### Calibration summary for Owen-scrambled Sobol

Across all unbiased regimes, independent Owen scrambles yield honest error bars:
- **Experiment A (unbiased `cutoff = 1e-6`):** `decl/meas = 0.921` on 40 facets
  (`N = 16,384`); at `cutoff = 1e-4`, `decl/meas` drops to `0.24–0.47` at high
  `N` solely because `MapSpread` measures variance around the biased `1e-4`
  mean rather than the `1e-9` reference.
- **Experiment B1 (deterministic 5-D source):** `decl/meas = 0.976–1.005` on map
  RMS and `0.909–1.016` on `CV` across both fixtures and all `N`.
- **Experiment B2 (5-D Sobol source + roulette, 40 facets):** `decl/meas =
  0.925–1.005` on map RMS across `N = 256..16,384`.
- **Experiment C (2-D/3-D/5-D geometric MTF):** `decl/meas = 0.955–1.016` across
  all 6 variants and all 9 values of `N` (`256..65,536`).

---

### What a production version would need (scope & crate placement)

1. **Shared Owen-scrambled Sobol primitive (`taffeta-core`, ~150 LOC):** move
   `qmc.rs` (currently in `taffeta-waveguide`) plus `concentric_disk` into
   `taffeta-core::qmc` so both `taffeta-waveguide` and `taffeta-seq` share one
   tested implementation with zero code duplication.
2. **Stochastic source API for Experiment B (`taffeta-waveguide`, ~250–350 LOC):**
   - Add a `ContinuousSource` (or `SourceDomain` / `StochasticSource` sibling to
     `SourceGrid` in `src/source.rs`) describing continuous pupil disk/rect,
     field cone/rect, and spectral band/CDF, with deterministic power-of-two
     `sample_sobol(n, scramble_seed)` and `sample_pseudo(n, seed)` methods
     emitting unit-energy rays (with `1/N` scaling applied at accumulation so
     `energy_cutoff` stays scale-invariant).
   - Add `Tracer::trace_source_to_target(&source, &eyebox, &target)` in
     `src/trace.rs`, drawing a fresh independent Owen scramble of `batch_rays`
     (power of two) per batch into `MapSpread`, so `StopRule::{Estimate,
     Conservative}` works out of the box on continuous sources.
   - Expose in `taffeta-py` if Python users need it (+~80 LOC).
3. **RQMC geometric MTF analysis for Experiment C (`taffeta-seq`, ~200–300 LOC):**
   - Add `Mtf::geometric_rqmc` (or a `GeometricMtfConfig` with frequencies,
     optional wavelength band/weights, optional field patch, `samples_per_batch`
     power of two, and `scrambles` / target error) in `src/analysis/mtf.rs`.
   - Evaluate `|E[exp(i 2π f · Δx)]|` directly without spot-histogram binning
     error, returning both the MTF curves and per-frequency standard errors from
     independent Owen scrambles. Uses `trace_bundle` / `PacketProgram` on the
     monochromatic 2-D path and parallel scalar trace on polychromatic 3-D/5-D.

---

### Honest caveats

- **Aperture edges and vignetting.** Experiment C used the unvignetted Cooke
  triplet (`aperture = None`, matching `tests/psf_mtf.rs::tutorial`). Real
  vignetting or hard aperture stops introduce step discontinuities in the pupil
  integrand, which will degrade Sobol's convergence slope from `~N^(-1.2)`
  toward `~N^(-0.75)` (still substantially steeper than Monte Carlo's
  `N^(-0.5)`, and still vastly better than a 3-D/5-D tensor grid, as B1's
  hard-edged eyebox bins already demonstrate).
- **Nonlinear uniformity figures (`min/max` vs `CV`).** Both `min/max` and `CV`
  are nonlinear functions of the bin map. When any reported bin is dim (as on
  2-D facets where `min/max = 0.027`), `min/max` amplifies relative noise by
  10× compared to `CV` (`10.5%` vs `0.73%` at `N = 16,384`), and nonlinear
  Jensen bias can cause the scramble spread of `CV` to under-report true error
  once the error approaches the reference floor (`cv_decl/meas = 0.577` at
  `N = 16,384` on 40-facet B2). Error bars on nonlinear figures should be
  computed by jackknife/bootstrap over scrambles or by converging the linear
  bin map first.
- **Cutoff bias at tight targets.** `TraceConfig::energy_cutoff = 1e-4` is fine
  for 1 % studies, but introduces a ~0.50 % bias floor on 40-facet and 2-D
  facet arrays against a `1e-9` reference (and on 2-D facets, even `1e-6`
  deterministic still carries 1.10 % bias vs `1e-8`). Any study targeting
  `≤ 0.3 %` must lower `energy_cutoff` accordingly (e.g. `1e-6` on 40 facets,
  `≤ 1e-8` on 2-D facets), because `MapSpread` measures variance, not cutoff
  bias.
- **No roulette benefit when roulette dominates.** On 2-D facets under
  roulette (B2), turn-facet branch variance is 98 % of total variance, so RQMC
  on the source alone does not help; reducing variance there still requires
  splitting at the turn array rather than QMC sampling.
