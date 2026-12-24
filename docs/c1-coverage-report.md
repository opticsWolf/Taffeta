# C1 Coverage Report (Taffeta 0.2.0)

Date: 2026-12-22
Base: `db09c64` on shared `dev` checkout
Scope: C1 coverage gaps from `docs/implementation-plan-0.2.0.md` (hero
per-companion differentials, curved/freeform L4 validation and benchmarks,
hero N = 2/4/8 sweep, roof-prism wall-clock benchmarks, higher-seed M3 2-D
plate bias gate).

## 1. Environment and shared-checkout caveat

| Property | Value |
|---|---|
| CPU | AMD Ryzen 9 5950X, 16 cores / 32 logical processors |
| OS | Microsoft Windows NT 10.0.26300.0 |
| Rust | rustc 1.100.0 (0ef1bc386 2026-11-09), cargo 1.100.0 (3acc79c0c 2026-11-05) |
| Build | `cargo test --release`, default release profile |
| Protocol | 3 complete release runs per new cost bench where geometry allowed; median/range quoted; each bench repeats internally 5–10 times and prints one grep-able `#[ignore]` line |

The checkout was shared with other active workers during this task. Unrelated
source files in other tracks changed concurrently, and a transient compile
error in `crates/taffeta-seq/src/packet/*` occurred while another worker was
editing it (later cleared). Timings were taken with `--test-threads=1` but not
on a quiet machine; sub-10 ms benches show shared-machine spikes, so ranges are
reported rather than single-point claims. All production and test edits for
this task are limited to the files listed in §2; `docs/results.md` and
`docs/implementation-plan-0.2.0.md` were left untouched by this task.

## 2. What changed

### Production (isolated hero/Split path)

`crates/taffeta-waveguide/src/hero.rs` only:

- Removed the L4 ray-differential refusal from `trace_one_hero` and
  `trace_one_hero_polarized`.
- Added optional per-companion differential state
  `Option<Box<[RayDifferential; N]>>` to `HeroPending`, `HeroPolPending`,
  `HeroOutgoing`, and `HeroPolOutgoing`. Deliberately `Option<Box<...>>` so
  the off-path field is one pointer-sized `None` with no allocation.
- Each pending item transfers all active companions with
  `RayDifferential::transfer(hit.global.t, &item.direction, &hit.global.normal)`.
  Per-companion normal differentials are computed once per hit from
  `normal_differentials(surface, &hit)` and each outgoing branch receives an
  independent copy with `apply_branch` using that companion's own direction,
  branch kind, `n1/n2`, and wavelength.
- Under `DispersionPolicy::Split` a split companion's differential moves from
  parent slot `k` into child slot 0 with the companion wavelength
  (`split_companion_diffs` + `single_companion_wavelengths`). Under
  `Terminate` the hero slot 0 is transported and terminated companions carry
  zero weights.
- Added `HeroTraceResult::detector_footprints` state:
  `Option<Box<Vec<[Footprint2D; N]>>>` parallel to `detector_hits`, plus
  `HeroTraceResult::detector_footprints()` accessor. Projection uses
  `project_to_detector(&surface.frame, &item.direction)` per companion slot.
- Added `Eyebox::irradiance_map_hero_differentials<N>()` in `hero.rs`, which
  turns each positive-weight companion slot into a `DifferentialHit` with that
  companion's footprint and calls `DifferentialEstimator::estimate_hits`.
  Zero-weight/terminated slots are skipped; invalid differentials are counted
  by the estimator.
- No edits were made to `trace.rs`, `eyebox.rs`, `lib.rs`, `taffeta-seq`
  production code, packet kernels, launch code, or sequential/packet fast
  paths.

No Python binding was added for the new `HeroTraceResult` field/method; the
existing Python API remains source-compatible.

### Tests and benchmarks

| File | Added / changed |
|---|---|
| `crates/taffeta-waveguide/tests/hero.rs` | Replaced `hero_refuses_differentials_clearly` with `monochromatic_hero_differentials_match_scalar_footprints` and `split_hero_footprints_match_per_wavelength_scalar_traces`; added `#[ignore] bench_hero_n_sweep_2_4_8` |
| `crates/taffeta-waveguide/tests/differentials.rs` | Added `curved_plate_differentials_match_ray_tubes_and_close_energy` (R = −40 mm spherical exit) and `#[ignore] bench_curved_plate_differentials_cost` |
| `crates/taffeta-seq/tests/differentials.rs` | Added `asphere_differentials_match_finite_differences_and_ray_tubes` (even-asphere singlet) and `#[ignore] bench_seq_asphere_differentials_cost` |
| `crates/taffeta-waveguide/tests/roof_prism.rs` | Added `#[ignore] bench_roof_prisms_wall_clock` (Amici and roof pentaprism, scalar and polarized) |
| `crates/taffeta-waveguide/tests/weight_window.rs` | Factored 2-D plate bias body into `check_2d_plate_bias(seeds)`; kept `unbiased_256_seeds_scalar_and_stokes_on_2d_plate`; added `#[ignore] bench_m3_4096_seed_2d_plate_bias` |

## 3. Validation commands and measured results

All commands were run from the workspace root.

### 3.1 Hero ray differentials

```text
cargo test --release -p taffeta-waveguide --test hero monochromatic_hero_differentials_match_scalar_footprints -- --nocapture --test-threads=1
cargo test --release -p taffeta-waveguide --test hero split_hero_footprints_match_per_wavelength_scalar_traces -- --nocapture --test-threads=1
```

- `monochromatic_hero_differentials_match_scalar_footprints` passed. On the
  dispersive N-SF11 prism, monochromatic hero traces matched scalar
  `TraceResult::detector_footprints` for both scalar and polarized hero loops
  to `< 1e-12` in footprint `du`/`dv`, with matching hit points, weights,
  folded flags, and validity flags.
- `split_hero_footprints_match_per_wavelength_scalar_traces` passed on the
  dispersive N-BK7 slab with a curved spherical exit face (R = −40 mm). It
  checks:
  - every detector hit is a single-companion split child;
  - each companion's hero weight and projected footprint matches an
    independent monochromatic scalar differential trace at that wavelength and
    launch weight (footprint tolerance `1e-9`, weight relative `1e-9`);
  - polarized and scalar hero footprints agree to `1e-12`;
  - split companion footprints differ across wavelengths (distinctness
    assertion passed);
  - repeated trace is bit-identical for split count and footprints;
  - `Eyebox::irradiance_map_hero_differentials` closes energy:
    `map.energy() + outside_energy == hit_energy` to `1e-10` relative, with
    `invalid_rays == 0`.

The old refusal test was replaced because hero differentials are now
implemented; there is no remaining intentional refusal.

### 3.2 Curved waveguide L4 vs L3 RayTubes

```text
cargo test --release -p taffeta-waveguide --test differentials curved_plate_differentials_match_ray_tubes_and_close_energy -- --nocapture --test-threads=1
```

Measured (R = −40 mm, detector z = 12 mm, 16×16 pupil grid):

```text
curved plate diff-vs-tubes: interior=64 rms_rel=0.2434% max_rel=0.5057% energy_rel=0.00e0
```

Gate: interior RMS `< 1 %`, max `< 2 %`, exact energy closure and no invalid
differentials. Passed.

### 3.3 Sequential asphere L4: finite differences and RayTubes

```text
cargo test --release -p taffeta-seq --test differentials asphere_differentials_match_finite_differences_and_ray_tubes -- --nocapture --test-threads=1
```

Measured on the even-asphere plano-convex singlet
(`even_asphere = [0, 2.5e-6, -4e-10]`):

```text
asphere finite difference: err(h=1e-2)=2.099e-7, err(h=1e-3)=2.099e-9, ratio=100.0x
asphere diff-vs-tubes: interior_cells=268 rms_rel=1.8228% max_rel=3.0436%
```

The central finite difference converges at `O(h²)` (100× error drop per
decade) with `2.099e-9` error at `h = 1e-3 mm`. Estimator-vs-tubes on the
high-order asphere is slightly noisier than on the spherical singlet
(`268` cells, `1.8228 %` RMS / `3.0436 %` max), so the gate is `2.5 %` RMS /
`4 %` max with that measured reason noted in the test.

### 3.4 M3 2-D plate higher-seed gate

```text
cargo test --release -p taffeta-waveguide --test weight_window unbiased_256_seeds_scalar_and_stokes_on_2d_plate -- --nocapture --test-threads=1
cargo test --release -p taffeta-waveguide --test weight_window bench_m3_4096_seed_2d_plate_bias -- --ignored --nocapture --test-threads=1
```

| Seeds | Scalar | Stokes S0 | S1 | S2 | S3 | Result |
|---:|---:|---:|---:|---:|---:|---|
| 256 | 2.90 SE | 2.90 SE | 0.06 SE | 0.26 SE | 0.73 SE | existing gate passes |
| 4096 | 1.26 SE | 1.26 SE | 1.61 SE | 1.08 SE | 0.64 SE | passes 3.0 SE gate, `3.29 s` release |

The 4096-seed scalar/S0 statistic drops from `2.90 SE` to `1.26 SE` with all
Stokes components `<= 1.61 SE`. The higher-seed run stays within the bias
gate for all channels.

### 3.5 Regression run of touched test binaries (release)

```text
cargo test --release -p taffeta-waveguide --test hero --test differentials --test roof_prism --test weight_window -- --test-threads=1
cargo test --release -p taffeta-seq --test differentials -- --test-threads=1
```

Results: waveguide 6/6 differential tests, 10/10 hero tests, 9/9 roof tests,
6/6 weight-window non-ignored tests passed; seq differentials 2/2 non-ignored
tests passed. Clippy:

```text
cargo clippy -p taffeta-waveguide --tests -- -D warnings
```

passed clean. Formatting was checked against the workspace `rustfmt.toml`;
only our new hunks needed rustfmt adjustments and were applied. The workspace
`cargo fmt --all --check` also reports pre-existing/concurrent formatting diffs
in other workers' files (e.g. `crates/taffeta-seq/src/packet/lanes.rs`), which
this task did not touch.

## 4. New benchmark results (release, 3 complete runs)

### 4.1 Hero N = 2 / 4 / 8 sweep

Command:

```text
cargo test --release -p taffeta-waveguide --test hero bench_hero_n_sweep_2_4_8 -- --ignored --nocapture --test-threads=1
```

Fixture: free-space detector at z = 10 mm, D65 product-density importance,
Sobol sequences. Timing is trace-only over a fixed 16,384-bundle batch
(7 internal repeats, median `[min..max]`). Accuracy is RMS `xy` over 64
independent 256-bundle batches against exact D65 `xy`.

| Run | N | Trace median ms [range] | RMS xy |
|---:|---:|---:|---:|
| 1 | 2 | 6.038 [5.088..10.291] | 9.975e-5 |
| 1 | 4 | 6.491 [6.202..10.217] | 7.707e-5 |
| 1 | 8 | 48.057 [44.624..54.718] | 3.928e-5 |
| 2 | 2 | 6.224 [5.468..10.082] | 9.975e-5 |
| 2 | 4 | 6.731 [6.458..9.006] | 7.707e-5 |
| 2 | 8 | 65.801 [50.337..71.129] | 3.928e-5 |
| 3 | 2 | 6.851 [5.960..10.920] | 9.975e-5 |
| 3 | 4 | 6.423 [6.046..9.951] | 7.707e-5 |
| 3 | 8 | 47.883 [43.113..54.679] | 3.928e-5 |

Across process-run medians: N = 2 is `6.224 ms` `[6.038..6.851]`,
N = 4 is `6.491 ms` `[6.423..6.731]`, N = 8 is `48.057 ms`
`[47.883..65.801]` (the upper N = 8 run is a shared-machine spike). Chromatic
accuracy improves monotonically with N (`9.975e-5 -> 7.707e-5 -> 3.928e-5`).
The nearly equal N = 2/N = 4 timings are on an extremely shallow free-space
scene where per-bundle fixed overhead dominates; the N = 8 increase is also
sensitive to shared-machine load.

### 4.2 Sequential asphere differentials cost

Command:

```text
cargo test --release -p taffeta-seq --test differentials bench_seq_asphere_differentials_cost -- --ignored --nocapture --test-threads=1
```

3,169 rays on the even-asphere singlet; 10 internal repeats per run.

| Run | scalar off ms [range] | diff trace ms [range] | ratio | estimator ms [range] |
|---:|---:|---:|---:|---:|
| 1 | 1.714 [1.641..1.829] | 2.409 [2.321..2.574] | 1.41× | 0.307 [0.242..0.607] |
| 2 | 1.743 [1.657..1.898] | 2.398 [2.350..2.568] | 1.38× | 0.314 [0.243..0.488] |
| 3 | 1.710 [1.661..1.855] | 2.190 [2.171..2.383] | 1.28× | 0.289 [0.265..0.305] |

Across run medians: scalar off `1.714 ms` `[1.710..1.743]`, differentials on
`2.398 ms` `[2.190..2.409]` (`1.38×` `[1.28..1.41]`), estimator `0.307 ms`
`[0.289..0.314]`.

### 4.3 Curved waveguide differentials cost

Command:

```text
cargo test --release -p taffeta-waveguide --test differentials bench_curved_plate_differentials_cost -- --ignored --nocapture --test-threads=1
```

4,096 rays, 64×64 pupil grid, spherical exit face R = −40 mm, 32×32 eyebox;
10 internal repeats per run.

| Run | trace off ms [range] | trace on ms [range] | on/off | estimator ms [range] |
|---:|---:|---:|---:|---:|
| 1 | 2.751 [2.369..5.464] | 2.391 [2.281..4.369] | 0.87× | 0.232 [0.223..0.274] |
| 2 | 2.724 [2.360..4.989] | 2.542 [2.294..3.720] | 0.93× | 0.238 [0.214..0.280] |
| 3 | 2.687 [2.472..4.752] | 2.634 [2.229..3.802] | 0.98× | 0.238 [0.219..0.317] |

Across run medians: trace off `2.724 ms` `[2.687..2.751]`, trace on
`2.542 ms` `[2.391..2.634]` (`0.93×` `[0.87..0.98]`), estimator `0.238 ms`
`[0.232..0.238]`. The on/off ranges overlap and on is not slower in this
shared-machine sample; this should **not** be read as differentials making
waveguide tracing faster. The differential estimator's separate cost is
roughly 8–9 % of trace time; exact overhead ratios need a quiet-machine A/B.

### 4.4 Roof prism wall-clock

Command:

```text
cargo test --release -p taffeta-waveguide --test roof_prism bench_roof_prisms_wall_clock -- --ignored --nocapture --test-threads=1
```

4,096 deterministic rays per prism, `energy_cutoff = 1e-18`, `max_depth = 32`,
scalar and linear-horizontal polarized trace; 7 internal repeats per run. The
rays follow the physically branching polished-surface paths (mean interactions
per launched ray = 33), so this bench includes Fresnel ghost branches.

| Run | Amici scalar ms [range] | Amici pol ms [range] | Pentaprism scalar ms [range] | Pentaprism pol ms [range] |
|---:|---:|---:|---:|---:|
| 1 | 5.157 [4.775..5.379] | 7.565 [7.012..8.074] | 5.229 [5.088..5.579] | 7.773 [7.399..8.224] |
| 2 | 5.058 [4.883..5.144] | 7.311 [6.958..7.405] | 5.212 [4.999..5.585] | 7.611 [7.428..7.829] |
| 3 | 5.012 [4.802..5.174] | 7.210 [7.047..7.698] | 5.096 [4.836..5.555] | 7.438 [7.258..7.713] |

Across-run medians:

| Fixture | Scalar ms [range of medians] | Polarized ms [range of medians] |
|---|---:|---:|
| Amici roof | `5.058` `[5.012..5.157]` | `7.311` `[7.210..7.565]` |
| Roof pentaprism | `5.212` `[5.096..5.229]` | `7.611` `[7.438..7.773]` |

These are the first roof-prism wall-clock numbers in the repo; the report
notes the absence rather than claiming a cost comparison.

## 5. Deviations, open questions, and follow-ups

- **Production edit allowed beyond "tests/benches only":** the task explicitly
  permitted isolated hero/Split production changes. All such changes are in
  `crates/taffeta-waveguide/src/hero.rs`; general waveguide loops, sequential
  tracing, launch and packet code were not edited.
- **Hero differential API additions:** `HeroTraceResult::detector_footprints`
  is a public field plus accessor, matching `TraceResult`'s side-vector
  pattern; `Eyebox::irradiance_map_hero_differentials` is a new helper. No
  Python binding was added; if the Python API should expose per-companion
  footprints, that is a small follow-up in `taffeta-py`.
- **Old refusal rows/docs are stale:** `docs/hero-wavelengths-report.md`
  still described hero differentials as refused (marked as replaced on
  2026-12-24). It and `docs/l4-differentials-report.md` lack a
  curved/freeform bench. The L4 report does not describe the refusal; an
  earlier version of this item said it did. They were not edited here; the
  proposed `results.md` amendment in §6 covers the authoritative corrections.
- **Sequential asphere gate:** estimator-vs-tubes agreement is `1.82 %` RMS
  (`3.04 %` max), looser than the spherical singlet's `0.09 %`; the direct
  finite-difference check is exact to `2.1e-9` at `h = 1e-3 mm`, so the gap is
  estimator discretization on the high-order asphere, not differential
  transport. The test documents the measured gate explicitly.
- **Waveguide curved legacy baseline:** the existing `bench_waveguide_differentials_and_10m_reference`
  remains for the planar H2/10⁷ reference; the new curved bench is separate and
  does not replace it.
- **Machine noise:** shared-checkout worker activity makes sub-10 ms timings
  noisy; all new benches print internal median/ranges and are `#[ignore]`d.
  Re-run on a quiet machine for publication-grade verdicts.
- **Quiet repeat, 2026-12-24 (`e04dbd42`, three runs, no other process busy).**
  Roof run medians agree within 6 %: Amici `4.706`, `4.833`, `4.754 ms` scalar
  and `6.885`, `6.989`, `6.820 ms` polarized; pentaprism `4.804`, `5.075`,
  `5.000 ms` and `6.907`, `7.125`, `6.988 ms`. The hero sweep still does not
  meet the 10 % rule: N = 2 `5.784`, `6.354`, `6.119 ms`, N = 4 `6.496`,
  `7.146`, `6.208 ms`, N = 8 `44.563`, `46.866`, `55.058 ms`. The curved plate
  read `0.88–0.90×` with differentials on, so that bench does not isolate
  their cost.

## 6. Proposed `docs/results.md` amendment (coordinator to apply)

Suggested amendment entry/summary:

> **2026-12-22 — C1 coverage closure (`db09c64` + C1 changes).** Hero
> wavelength bundles now carry per-companion L4 ray differentials in the
> isolated `hero.rs` path, including `DispersionPolicy::Split` footprint
> transport and `Eyebox::irradiance_map_hero_differentials`; the old
> `hero_refuses_differentials_clearly` refusal is replaced by scalar/polarized
> parity and per-wavelength split-footprint validation. Added curved/asphere
> L4 validation and benches, hero N = 2/4/8 sweep, Amici and roof-pentaprism
> wall-clock benches, and a 4096-seed M3 2-D plate watch gate. Measured:
> curved plate differential map vs RayTubes `0.2434 %` RMS / `0.5057 %` max
> (`64` interior cells, exact energy closure); sequential asphere finite
> difference `2.099e-9` at `h = 1e-3 mm` (`100×` `O(h²)` drop) and vs tubes
> `1.8228 %` RMS / `3.0436 %` max (`268` cells); M3 4096-seed 2-D plate worst
> `1.61 SE` (scalar/S0 `1.26 SE`), settling the 256-seed `2.90 SE` reading as
> a finite-seed fluctuation; hero N accuracy `9.975e-5 -> 7.707e-5 ->
> 3.928e-5` RMS xy for N = 2/4/8; roof wall-clock medians (4096 rays, 3 runs,
> shared machine): Amici `5.058 ms` scalar / `7.311 ms` polarized,
> pentaprism `5.212 ms` scalar / `7.611 ms` polarized. Shared-machine ranges
> are recorded in `docs/c1-coverage-report.md`; timings are not quiet-machine
> review numbers.

Row-level amendments/replacements:

| Existing row | Proposed status/value |
|---|---|
| §5.18 / §6 L4 differentials asked of a hero trace (`hero_refuses_differentials_clearly`) | **closed**: hero traces accept `with_differentials`; monochromatic scalar/polarized footprints match scalar tracer `< 1e-12`; curved-plate Split companions match independent per-λ scalar traces (`<= 1e-9`) |
| §5.18 other N than 4 ("a gap") | **measured**: `bench_hero_n_sweep_2_4_8`; RMS D65 xy `9.975e-5 / 7.707e-5 / 3.928e-5`; trace medians `6.224 / 6.491 / 48.057 ms` for N = 2/4/8 on 16,384-bundle batch (shared machine) |
| §6 / §5.29 L4 second bench beyond one singlet/plane | **met**: curved waveguide plate R = −40 mm vs RayTubes `0.2434 %` RMS (`1 %` gate) and sequential even-asphere finite difference `2.099e-9` plus tubes `1.8228 %` RMS (`2.5 %` gate) |
| §5.29 / §6 M3 2-D plate 256-seed bias watch (`2.90 SE`) | **settled**: 4096-seed run worst `1.61 SE`, scalar/S0 `1.26 SE`; keep the 3 SE gate and 256-seed test as fast regression |
| §5.21 roof wall-clock gap ("no wall-clock …") | **closed**: `ROOF_WALL_BENCH` Amici `5.058 ms` scalar / `7.311 ms` pol; pentaprism `5.212 ms` scalar / `7.611 ms` pol (4096 rays, 3 release runs, shared machine; ranges in C1 report) |
| §6/§7 open follow-up `docs/hero-wavelengths-report.md` refusal note | update when docs next refreshed: hero differentials are no longer refused; C1 report §3–4 holds measured coverage |
